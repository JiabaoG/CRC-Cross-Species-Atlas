"""Prepare complete-record Mouse scoring inputs from the bound annotation and sample manifests."""
from argparse import ArgumentParser
from pathlib import Path

from recompute_gep import (
    FROZEN_CELL_FIELDS as CELLS, HERE, authoritative_cells, by_key, digest_sequence,
    load_trusted_lock, reader, require, select_lineage, sha256, table, validate_roster,
)


def prepare(args):
    lock = load_trusted_lock(args.lock)
    name = lock["sample_metadata"]
    path = args.resource/name
    require(sha256(path) == lock["frozen_files_sha256"][name],"Frozen sample metadata checksum differs")
    universe = by_key(reader(path),["sample_uid"])
    samples = set(args.sample_uid)
    for model in args.model_uid:
        part = {uid for (uid,), row in universe.items() if row["model_uid"] == model and row["tissue_status"] == "Tumor"}
        require(part,f"No frozen tumour samples for model {model}")
        samples.update(part)
    require(samples and samples <= {uid for (uid,) in universe},"Specify known --model-uid or --sample-uid values")
    manifest = []
    group_keys = {}
    for (uid,), row in universe.items():
        if uid not in samples:
            continue
        record = {k:row[k] for k in ("sample_uid","dataset_uid","model_uid","tissue_status","n_retained_cells")}
        record.update(lock["frozen_unknown_group_fields"])
        group_keys[uid] = record["sample_group_key"] = digest_sequence(record[k] for k in lock["sample_group_fields"])[:20]
        manifest.append(record)
    roster = []
    for selected in authoritative_cells(args.atlas_roster, lock, samples):
        selected["sample_group_key"] = group_keys[selected["sample_uid"]]
        selected["projection_cell_lineage"] = select_lineage(selected,lock)
        roster.append(selected)
    validate_roster(roster,manifest,lock,universe)
    args.out.mkdir(parents=True,exist_ok=False,mode=0o700)
    table(args.out/"mouse_cells.tsv.gz",roster)
    table(args.out/"mouse_samples.tsv",manifest)
    print(f"Prepared {len(manifest)} complete Mouse sample records and {len(roster)} frozen cells")


if __name__ == "__main__":
    ap=ArgumentParser(description=__doc__)
    for name in ("resource","atlas-roster","out"):
        ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--lock",type=Path,default=HERE/"config"/"frozen_contract.json")
    ap.add_argument("--model-uid",action="append",default=[])
    ap.add_argument("--sample-uid",action="append",default=[])
    prepare(ap.parse_args())

