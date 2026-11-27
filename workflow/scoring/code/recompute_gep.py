"""Recompute frozen Mouse Primary GEP scores from the bound CSR counts."""
from argparse import ArgumentParser
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import scipy
from scipy import sparse

from rc2 import score_cells
from tam_b import score_b, score_tam

HERE = Path(__file__).resolve().parents[1]
MODEL_TISSUE = "Tumor"
LOCK_NAMES = ("frozen_contract.json", "standardised_master_contract.json")
FROZEN_CELL_FIELDS = (
    "atlas_row_0based", "cell_id", "dataset_uid", "sample_uid", "model_uid",
    "tissue_status", "major_cell_type", "detailed_cell_type",
)


def require(check, message):
    if not check:
        raise ValueError(message)


def load_trusted_lock(path):
    """Resolve a caller-supplied path to a contract bundled with this release."""
    contents = path.read_bytes()
    approved = (HERE / "config" / name for name in LOCK_NAMES)
    require(any(p.is_file() and p.read_bytes() == contents for p in approved),
            "Input contract is not an approved bundled lock")
    return json.loads(contents)


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def reader(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        fields = rows.fieldnames or []
        require(fields and len(set(fields)) == len(fields), "Absent or duplicate TSV column names")
        yield from rows


def authoritative_cells(path, lock, sample_uids):
    """Hash the full canonical projection; retain only rows for requested samples."""
    digest = hashlib.sha256()
    selected = []
    n_rows = 0
    for row in reader(path):
        values = [row.get(field) for field in FROZEN_CELL_FIELDS]
        require(all(isinstance(value, str) for value in values), "Missing authoritative roster fields")
        require(values[0] == str(n_rows), "Authoritative roster is not in full matrix row order")
        line = json.dumps(values, ensure_ascii=False, separators=(",", ":"))
        digest.update(line.encode("utf-8") + b"\n")
        if row["sample_uid"] in sample_uids:
            selected.append({field: row[field] for field in FROZEN_CELL_FIELDS})
        n_rows += 1
    require(n_rows == lock["matrix_shape"][0] and digest.hexdigest() == lock["authoritative_roster_sha256"],
            "Authoritative roster SHA256 mismatch")
    return selected


def verify_authoritative_selection(cells, authority):
    expected = by_key(authority, ["cell_id"])
    submitted = by_key(cells, ["cell_id"])
    require(submitted.keys() == expected.keys(),
            "Scoring roster does not contain the exact authoritative cell set")
    for key, row in submitted.items():
        require(all(row[field] == expected[key][field] for field in FROZEN_CELL_FIELDS),
                "Scoring roster differs from authoritative cell fields")


def table(path, rows, names=None):
    if names is None:
        names = list(rows[0])
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, names, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: "NA" if v is None else v for k, v in row.items()} for row in rows)


def digest_sequence(values):
    return hashlib.sha256(json.dumps(list(values), sort_keys=True, default=str).encode()).hexdigest()


def by_key(rows, fields):
    records = {}
    for row in rows:
        key = tuple(row[field] for field in fields)
        require(key not in records, f"Non-unique key on fields {fields}")
        records[key] = row
    return records


def text_axis(group):
    axis = group[group.attrs["_index"]]
    require(isinstance(axis, h5py.Dataset) and axis.ndim == 1, "Expected a plain string H5AD axis")
    return axis.asstr()[:]


class Counts:
    def __init__(self, handle, lock, axis, cells):
        self.x = handle[lock["matrix_slot"]]
        require(self.x.attrs.get("encoding-type") == "csr_matrix", "Counts must be stored as H5AD CSR")
        self.shape = tuple(int(v) for v in self.x.attrs["shape"])
        require(self.shape == tuple(lock["matrix_shape"]), "Unexpected frozen counts shape")
        features = text_axis(handle["var"])
        require(np.array_equal(features, [r["gene_id"] for r in axis]), "Frozen feature IDs/order mismatch")
        obs = text_axis(handle["obs"])
        require(len(obs) == self.shape[0] and len(set(obs)) == len(obs), "Unexpected or duplicate H5AD obs IDs")
        require(digest_sequence(obs) == lock["ordered_obs_SHA256_historical"], "Frozen full cell axis hash differs")
        require(digest_sequence(features) == lock["ordered_var_SHA256_historical"], "Frozen full feature axis hash differs")
        at = np.array([int(c["atlas_row_0based"]) for c in cells], dtype=np.int64)
        require(len(np.unique(at)) == len(at) and np.all((at >= 0) & (at < self.shape[0])), "Invalid/duplicate cell row indices")
        require(np.array_equal(obs[at], [c["cell_id"] for c in cells]), "Roster index and obs ID disagree")
        self.indptr = self.x["indptr"][:].astype(np.int64)
        require(self.indptr.size == self.shape[0]+1 and self.indptr[0] == 0
                and (np.diff(self.indptr) >= 0).all() and self.indptr[-1] == self.x["data"].size
                and self.x["indices"].size == self.x["data"].size, "Invalid H5AD CSR pointers")
        self.rows_read = 0

    def take(self, at, columns, max_gap=8):
        # A bounded read can cover adjacent rows. Only explicitly listed rows are scored.
        require(at.size and np.all(np.diff(at) > 0), "Read rows must be increasing")
        split = np.flatnonzero(np.diff(at) > max_gap) + 1
        pieces = []
        for part in np.split(at, split):
            lo = int(part[0])
            hi = int(part[-1])+1
            start = int(self.indptr[lo])
            end = int(self.indptr[hi])
            values = self.x["data"][start:end]
            indices = self.x["indices"][start:end]
            require(np.isfinite(values).all() and (values >= 0).all() and
                    (values == np.floor(values)).all(), "Scoring input contains an invalid raw count")
            require(np.all((indices >= 0) & (indices < self.shape[1])), "Invalid count-column index")
            block = sparse.csr_matrix((values, indices, self.indptr[lo:hi+1]-start), shape=(hi-lo,self.shape[1]))
            pieces.append(block[part-lo, :][:, columns].tocsr())
            self.rows_read += hi-lo
        return sparse.vstack(pieces, format="csr")


def load_inputs(root, lock):
    for name, fingerprint in lock["frozen_files_sha256"].items():
        require(sha256(root/name) == fingerprint, f"Frozen input checksum mismatch for {name}")
    axis = list(reader(root/lock["feature_axis"]))
    require([int(r["feature_index_0based"]) for r in axis] == list(range(len(axis))), "Feature manifest is out of sequence")
    column = {r["gene_symbol"]: n for n, r in enumerate(axis)}
    require(len(column) == len(axis) == len({r["gene_id"] for r in axis}), "Frozen mouse gene axis is not one-to-one")
    references = by_key(reader(root/lock["references"]), ["lineage","GEP"])
    member = by_key(reader(root/lock["top50_membership"]), ["lineage","GEP","rank"])
    models = by_key(reader(root/lock["model_mapping"]), ["model_uid"])
    specs = {}
    coverage = []
    matched_rows = []
    for name, details in lock["lineages"].items():
        background = list(reader(root/details["background"]))
        definitions = list(reader(root/details["signatures"]))
        genes = [r["mouse_gene"] for r in background]
        position = {g:n for n,g in enumerate(genes)}
        require(len(position) == len(genes) == details["background_size"], f"Incorrect frozen rank axis for {name}")
        require(len({r["human_gene"] for r in background}) == len(genes), f"Nonunique human partner in {name}")
        columns = np.array([column[g] for g in genes], dtype=np.int64)
        index_sha = hashlib.sha256(json.dumps(columns.tolist(),separators=(",",":")).encode()).hexdigest()
        require(index_sha == details["background_feature_indices_SHA256"], f"Production background positions differ in {name}")
        signature = {}
        for gep in details["programmes"]:
            rows = sorted((d for d in definitions if d["GEP"] == gep), key=lambda d: int(d["rank"]))
            effective = {str(int(d["rank"])):d for d in rows}
            require(len(rows) == len(effective) and len({d["mouse_gene"] for d in rows}) == len(rows),
                    f"Nonunique effective signature {name}/{gep}")
            signature[gep] = np.array([position[d["mouse_gene"]] for d in rows], dtype=np.int64)
            require(0 < len(rows) <= 50, f"Invalid signature size {name}/{gep}")
            ref = references[name,gep]
            require(ref["raw_version"] == details["score_version"], f"Reference/raw version mismatch {name}/{gep}")
            require(all(d["signature_gene_weight"] == "EQUAL" and int(d["max_rank"]) == lock["rank_cutoff"]
                        for d in rows), f"Signature weights or cutoff changed for {name}/{gep}")
            coverage.append(dict(lineage=name,GEP=gep,top50_slots=50,background_pairs=len(genes),
                                 effective_signature_n=len(rows),excluded_slots=50-len(rows),
                                 weight_per_signature_gene=1/len(rows),score_version=details["score_version"]))
            for rank in range(1,51):
                source = member[name,gep,str(rank)]
                d = effective.get(str(rank))
                require((d is not None) == (source["in_current_effective_signature"] == "True"), 
                        f"Inconsistent Top50 coverage {name}/{gep}/{rank}")
                if d is not None:
                    g = d["mouse_gene"]
                    require(g == source["mouse_gene"] and background[position[g]]["pair_id"] == d["pair_id"],
                            f"Signature mapping differs from background or membership {name}/{gep}/{rank}")
                matched_rows.append(dict(
                    lineage=name,GEP=gep,rank=rank,human_gene=source["human_gene"],mouse_gene=source["mouse_gene"],
                    in_effective_signature=d is not None,ordered_background_pos_0based=position[g] if d else None,
                    mouse_feature_id=axis[column[g]]["gene_id"] if d else None,
                    fixed_weight=1/len(rows) if d else None,absence_reason=source["not_retained_reason"]))
        require(set(details["programmes"]) == {d["GEP"] for d in definitions}, f"Programme set drift: {name}")
        specs[name] = (columns, signature)
    require(len(references) == len(coverage) == 30 and len(member) == len(matched_rows) == 1500
            and sum(r["effective_signature_n"] for r in coverage) == 1163, "Frozen Primary coverage changed")
    return axis, references, models, specs, coverage, matched_rows


def select_lineage(cell, lock):
    hits = [lineage for lineage, rule in lock["lineage_selection"].items()
            if all(cell[k] in values for k, values in rule["include"].items())
            and all(cell[k] not in values for k, values in rule.get("exclude",{}).items())]
    require(len(hits) <= 1, "Multiple frozen scoring lineages matched one cell")
    return hits[0] if hits else ""


def validate_roster(cells, sample_rows, lock, frozen_samples):
    samples = by_key(sample_rows, ["sample_uid"])
    require(samples and cells, "Scoring samples and complete-cell roster are required")
    keys = [s["sample_group_key"] for s in sample_rows]
    require(len(set(keys)) == len(keys) and all(k and k != "NA" for k in keys),
            "Each selected sample must bind to a distinct frozen grouping key")
    for sample in sample_rows:
        uid = (sample["sample_uid"],)
        require(uid in frozen_samples, "Sample has no entry in the bound frozen manifest")
        require(all(sample[k] == frozen_samples[uid][k] for k in ("dataset_uid","model_uid","tissue_status","n_retained_cells")),
                "Sample metadata differs from the bound frozen manifest")
        require(all(sample[k] == v for k,v in lock["frozen_unknown_group_fields"].items()), "A frozen UNKNOWN context field changed")
        key = digest_sequence(sample[k] for k in lock["sample_group_fields"])[:20]
        require(sample["sample_group_key"] == key, "Sample manifest group hash mismatch")
    require(len({c["cell_id"] for c in cells}) == len(cells), "Duplicate roster cell ID")
    by_sample = Counter()
    for cell in cells:
        require((cell["sample_uid"],) in samples, "Roster contains a cell outside the supplied sample manifest")
        sample = samples[cell["sample_uid"],]
        for field in ("dataset_uid","model_uid","tissue_status"):
            require(cell[field] == sample[field], f"Cell/sample binding mismatch on {field}")
        require(cell["projection_cell_lineage"] == select_lineage(cell,lock),
                "Roster membership differs from the bound Mouse lineage policy")
        require(cell["sample_group_key"] == sample["sample_group_key"], "Cell historical grouping key mismatch")
        by_sample[cell["sample_uid"]] += 1
    for sample in sample_rows:
        require(by_sample[sample["sample_uid"]] == int(sample["n_retained_cells"]), 
                f"Incomplete cell roster for sample {sample['sample_uid']}")
    return samples


def fixed_rz(raw, n, minimum, reference):
    if n == 0:
        return None, "NO_SCORED_LINEAGE_RECORD"
    if n < minimum:
        return None, "BELOW_TECHNICAL_COUNT_GATE"
    center, scale = (float(reference[k]) for k in ("human_reference_median","robust_scale"))
    if not np.isfinite(center) or not np.isfinite(scale) or scale <= 0:
        return None, "INVALID_HUMAN_REFERENCE_SCALE"
    if not np.isfinite(raw):
        return None, "NONFINITE_RAW_SCORE"
    value = (float(raw) - center) / scale
    if not np.isfinite(value):
        return None, "NONFINITE_CALIBRATED_SCORE"
    return value, "AVAILABLE"


def aggregate(rows, scores, depth, samples, name, signature, minimum, refs):
    lookup = {}
    for pos, row in enumerate(rows):
        lookup.setdefault(row["sample_uid"], []).append(pos)
    result = []
    for (_,), sample in samples.items():
        loc = lookup.get(sample["sample_uid"], [])
        # Maintain float32 through the even-median operation, as in production.
        sample_raw = np.median(scores[loc,:],axis=0) if loc else [None]*len(signature)
        detection = float(np.median(depth[loc])) if loc else None
        for gep, value in zip(signature, sample_raw):
            raw = float(value) if loc else None
            r_z, status = fixed_rz(raw, len(loc), minimum, refs[name,gep])
            result.append(dict(
                lineage=name,GEP=gep,sample_uid=sample["sample_uid"],
                sample_group_key=sample["sample_group_key"] if loc else None,
                dataset_uid=sample["dataset_uid"],model_uid=sample["model_uid"],tissue_status=sample["tissue_status"],
                n_lineage_cells=len(loc) if loc else None,technical_eligible=bool(loc) and len(loc)>=minimum,
                raw_score=raw,detection_complexity=detection,calibrated_score=r_z,
                calibrated_available=r_z is not None,calibrated_true_zero=r_z==0.0,calibration_status=status))
    return result


def model_summaries(sample_scores, models):
    groups = {}
    for row in sample_scores:
        model = row["model_uid"]
        if (model,) not in models or row["tissue_status"] != MODEL_TISSUE:
            continue
        require(row["dataset_uid"] == models[model,]["dataset_uid"], f"Unexpected model/dataset pair {model}")
        groups.setdefault((model,row["lineage"],row["GEP"]), []).append(row)
    rows = []
    for (model,lineage,gep), sample_rows in groups.items():
        values = {r["sample_uid"]:r["calibrated_score"] for r in sample_rows if r["calibrated_available"]}
        frozen_total = int(models[model,]["sample_records"])
        require(len(sample_rows) <= frozen_total, f"Too many tumour records for {model}")
        rows.append(dict(model_uid=model,lineage=lineage,GEP=gep,
                         n_figure6_tumor_records=len(sample_rows),n_frozen_model_records=frozen_total,
                         complete_model_scope=len(sample_rows)==frozen_total,
                         n_lineage_raw=sum(r["raw_score"] is not None for r in sample_rows),
                         n_technical_eligible=sum(r["technical_eligible"] for r in sample_rows),
                         n_sample_records_available=len(values),
                         unavailable_status_counts=json.dumps(dict(Counter(r["calibration_status"] for r in sample_rows
                                                                         if not r["calibrated_available"])),sort_keys=True),
                         available_sample_UIDs=";".join(sorted(values)),
                         model_median_all_available_samples=float(np.median(list(values.values()))) if values else None))
    return rows


def run(args):
    lock = load_trusted_lock(args.lock)
    axis, refs, models, specs, coverage, mapped = load_inputs(args.resource,lock)
    cells = list(reader(args.cells))
    frozen_samples = by_key(reader(args.resource/lock["sample_metadata"]), ["sample_uid"])
    samples = validate_roster(cells, list(reader(args.samples)), lock, frozen_samples)
    authority = authoritative_cells(args.atlas_roster, lock, {uid for (uid,) in samples})
    verify_authoritative_selection(cells, authority)
    bytes_observed = args.counts.stat().st_size
    require(bytes_observed == lock["matrix_file_bytes"], "Frozen H5AD file size differs")
    counts_hash = sha256(args.counts) if args.verify_counts_sha else None
    if counts_hash is not None:
        require(counts_hash == lock["matrix_SHA256_historical"], "Frozen H5AD SHA256 mismatch")
    args.out.mkdir(parents=True, exist_ok=False, mode=0o700)
    expected = {name:0 for name in specs}
    calibrated = []
    with h5py.File(args.counts,"r") as handle, gzip.open(args.out/"cell_scores.tsv.gz","wt",encoding="utf-8",newline="") as raw_output:
        counts = Counts(handle, lock, axis, cells)
        writer = csv.writer(raw_output,delimiter="\t",lineterminator="\n")
        writer.writerow(["cell_id","sample_uid","lineage","GEP","raw_score","n_background_genes_expressed","n_signature_genes_expressed"])
        for name, (columns, signature) in specs.items():
            chosen = sorted((c for c in cells if c["projection_cell_lineage"] == name),key=lambda c: int(c["atlas_row_0based"]))
            n = expected[name] = len(chosen)
            scores = np.empty((n,len(signature)),dtype=np.float32)
            depth = np.empty(n,dtype=np.int32)
            for start in range(0,n,args.chunk_rows):
                window = chosen[start:start+args.chunk_rows]
                stop = start+len(window)
                at = np.array([int(c["atlas_row_0based"]) for c in window])
                block = counts.take(at,columns)
                # Production detection is the count of positive genes on the full effective background.
                canonical = block.copy()
                canonical.sum_duplicates()
                canonical.eliminate_zeros()
                depth[start:stop] = np.diff(canonical.indptr)
                if name == "TAM":
                    y = score_tam(block,signature)
                elif name == "B_cell":
                    y = score_b(block,signature)
                else:
                    y = score_cells(name,block,signature)
                require(y.dtype == np.float32 and np.isfinite(y).all(), f"Invalid cell scores for {name}")
                scores[start:stop] = y
                hit_counts = np.column_stack([canonical[:,idx].getnnz(axis=1) for idx in signature.values()])
                for cell, row, detected, hits in zip(window,y,depth[start:stop],hit_counts):
                    writer.writerows((cell["cell_id"],cell["sample_uid"],name,gep,float(value),detected,hit)
                                     for gep,value,hit in zip(signature,row,hits))
            calibrated.extend(aggregate(chosen,scores,depth,samples,name,signature,lock["lineages"][name]["min_mouse_cells"],refs))
            print(f"{name}: {n} cells, {len(signature)} GEPs",flush=True)
        source_rows_read = counts.rows_read
    model = model_summaries(calibrated,models)
    table(args.out/"signature_coverage.tsv",coverage)
    table(args.out/"signature_feature_matching.tsv",mapped)
    table(args.out/"sample_scores.tsv",calibrated)
    table(args.out/"model_summary.tsv",model,[
        "model_uid","lineage","GEP","n_figure6_tumor_records","n_frozen_model_records","complete_model_scope",
        "n_lineage_raw","n_technical_eligible","n_sample_records_available","unavailable_status_counts",
        "available_sample_UIDs","model_median_all_available_samples"])
    summary = dict(
        sample_records=len(samples),roster_cells=len(cells),scored_cells_by_lineage=expected,
        bounded_source_rows_read_including_repeated_lineage_windows=source_rows_read,
        sample_gep_positions=len(calibrated),finite_sample_scores=sum(r["calibrated_available"] for r in calibrated),
        model_gep_positions=len(model),finite_model_scores=sum(r["n_sample_records_available"]>0 for r in model),
        counts_validation="FULL_SHA256_VERIFIED" if counts_hash is not None else "STRUCTURE_ONLY",
        full_counts_SHA256_checked=counts_hash,full_counts_bytes=bytes_observed,
        authoritative_roster_sha256=lock["authoritative_roster_sha256"],
        input_sha256={k:sha256(v) for k,v in [("cell_roster",args.cells),("sample_manifest",args.samples),("contracts",args.lock)]},
        environment=dict(numpy=np.__version__,scipy=scipy.__version__,h5py=h5py.__version__),
    )
    (args.out/"run_receipt.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    for name in ("counts","cells","samples","resource","out"):
        ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--atlas-roster", type=Path, required=True,
                    help="Full release-bound authoritative mouse cell roster")
    ap.add_argument("--lock",type=Path,default=HERE/"config"/"frozen_contract.json")
    ap.add_argument("--chunk-rows",type=int,default=256)
    ap.add_argument("--verify-counts-sha",action="store_true",help="Read the full H5AD once to verify its byte digest.")
    args = ap.parse_args()
    require(1 <= args.chunk_rows <= 1024, "Bounded chunk size must be 1–1024 scoring cells")
    run(args)

