"""Reproduce primary rZ, Figure 6c medians and Figure 6b availability from frozen tables."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
from statistics import median
import sys
from xml.sax.saxutils import escape

TOLERANCE = 1e-12
ABSENT = (None, "", "NA", "NaN", "nan")
LINEAGES = ("TAM", "Fibroblast", "Epithelial", "T_cell", "B_cell", "Endothelial")
FIXED = "fixed_human_reference_robust_z"
EXPECTED_REFERENCE = "fixed_human_reference_rZ_all30_20261126"
SAMPLE = ("lineage", "GEP", "sample_uid")
MODEL = ("lineage", "GEP", "model_uid")
PROGRAMME = ("lineage", "GEP")


def require(valid, message):
    if not valid:
        raise ValueError(message)


def key(row, fields):
    return tuple(row[f] for f in fields)


def keyed(table, fields):
    result = {key(r, fields): r for r in table}
    require(len(result) == len(table), f"Duplicate keys for {fields}")
    return result


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: "NA" if v is None else v for k, v in row.items()} for row in rows)


def number(value):
    if value in ABSENT:
        return None
    result = float(value)
    require(isfinite(result), f"Nonfinite numeric value {value!r}")
    return result


def flag(value):
    require(value in ("True", "False"), f"Invalid boolean flag {value!r}")
    return value == "True"


def compare(lhs, rhs, location):
    if lhs is None or rhs is None:
        require(lhs is None and rhs is None, f"Missingness differs at {location}")
        return 0.0
    discrepancy = abs(lhs - rhs)
    require(discrepancy <= TOLERANCE, f"Value differs at {location}: {discrepancy:g}")
    return discrepancy


def key_hash(keys):
    return sha256("".join("\t".join(k) + "\n" for k in sorted(keys)).encode()).hexdigest()


def uid_set(serialized):
    return {x for x in serialized.split(";") if x not in ABSENT}


def reference_check(refs, sample_index):
    result = {}
    errors = []
    for k,r in sample_index.items():
        ref = refs[k[:2]]
        before = number(r["raw_score"])
        centre = number(ref["human_reference_median"])
        scale = number(ref["robust_scale"])
        require(centre is not None and scale is not None and scale>0, f"Invalid reference {k[:2]}")
        if ref["scale_method"] == "MAD":
            expected_scale = number(ref["MAD_multiplier"]) * number(ref["unscaled_MAD"])
            compare(scale, expected_scale, k[:2])
        require(r["raw_version"] == ref["raw_version"] and r["calibration_method"] == FIXED
                and r["calibration_release_version"] == EXPECTED_REFERENCE
                and r["eligible_human_PIDs"] == ref["eligible_human_patients"], f"Reference binding differs at {k}")
        cell_count = number(r["n_lineage_cells"])
        valid = before is not None and cell_count is not None and (
            k[0] == "Epithelial" or cell_count >= 10)
        require(valid == flag(r["technical_eligible"]), f"Eligibility differs at {k}")
        value = (before-centre)/scale if valid else None
        original = number(r["calibrated_score"])
        expected_status = "AVAILABLE" if valid else (
            "NO_SCORED_LINEAGE_RECORD" if before is None else "BELOW_TECHNICAL_COUNT_GATE")
        require(r["calibration_status"] == expected_status
                and valid == flag(r["calibrated_available"])
                and flag(r["calibrated_true_zero"]) == (original == 0), f"Score flags differ at {k}")
        errors.append(compare(value, original, k))
        require((value == 0) == (original == 0), f"Exact zero flag differs at {k}")
        result[k] = value
    return result, max(errors)


def check_programmes(data, programmes, samples):
    cat=read(data/"gep_catalogue/GEP_role_decision_evidence.tsv")
    roles={(r["cell_group"].replace(" ","_"),r["GEP"]):r["frozen_role"] for r in cat}
    require(len(roles)==len(cat)==65 and Counter(roles.values())==dict(PRIMARY=30, SECONDARY=4,
            CONTEXTUAL=17, EXCLUDED=14), "Programme catalogue counts")
    require({k for k,v in roles.items() if v=="PRIMARY"}==set(programmes), "Primary identities")
    originals=keyed(read(data/"gep_catalogue/Human_original_Primary_Top50.tsv"),(*PROGRAMME,"frozen_rank"))
    crosswalk=keyed(read(data/"orthology/Primary_top50_orthologue_membership.tsv"),(*PROGRAMME,"rank"))
    require(len(originals)==len(crosswalk)==1500 and set(originals)==set(crosswalk), "Frozen Top50 key range")
    require(all(r["human_gene"]==crosswalk[k]["human_gene"] for k,r in originals.items()), "Original Top50 names")
    target={k:r for k,r in crosswalk.items() if flag(r["in_current_effective_signature"])}
    require(len(target)==1163, "Effective signature coverage")
    definitions={}
    for lineage in LINEAGES:
        path = data/"orthology"/lineage
        bg_file=path/"effective_shared_background.tsv"
        def_file=path/"effective_program_definitions.tsv"
        bg=keyed(read(bg_file),("pair_id",))
        signatures=read(def_file)
        bg_hash, signature_hash = file_sha(bg_file), file_sha(def_file)
        for r in (v for k,v in samples.items() if k[0] == lineage):
            require(int(r["effective_background_pairs"])==len(bg)
                    and r["effective_background_SHA256"] == bg_hash
                    and r["effective_signature_SHA256"] == signature_hash, f"Axis version {lineage}")
        for r in signatures:
            k=(lineage,r["GEP"],r["rank"])
            require(k not in definitions, f"Duplicated effective member {k}")
            require(bg[(r["pair_id"],)]["mouse_gene"] == r["mouse_gene"]
                    and bg[(r["pair_id"],)]["human_gene"] == r["human_gene"], f"Orthologue pair mismatch {k}")
            definitions[k]=r
    require(set(definitions)==set(target), "Effective identities differ from crosswalk")
    require(all(definitions[k]["mouse_gene"]==r["mouse_gene"]
            and definitions[k]["human_gene_original"]==r["human_gene"] for k,r in target.items()),
            "Effective member symbols")
    return dict(candidate_GEPs=len(roles),retained_GEPs=51,primary_GEPs=len(programmes),
                Top50_positions=len(originals),effective_positions=len(target),effective_key_SHA256=key_hash(target))


def file_sha(path):
    return sha256(path.read_bytes()).hexdigest()


def model_check(samples, accepted, replayed, figure_c, figure_b, models):
    scope={k for k,r in samples.items() if flag(r["figure6_tumor_scope"])}
    require(len({k[2] for k in scope})==63 and len(scope)==1890, "Figure 6 sample roster")
    require(all(samples[k]["tissue_status"]=="Tumor" and samples[k]["model_uid"] in models for k in scope),
            "Figure 6 cohort label or model mismatch")
    available = {k for k,v in replayed.items() if v is not None}
    archived_available = {k for k,r in samples.items() if flag(r["calibrated_available"])}
    require(available==archived_available and len(available)==1683 and len(available&scope)==1463,
            "Sample availability keys differ")
    buckets=defaultdict(dict)
    any_raw=defaultdict(set)
    full_coverage=defaultdict(set)
    for k in sorted(scope):
        r=samples[k]
        m=r["model_uid"]
        t=(k[0],k[1],m)
        buckets[t][k[2]]=replayed[k]
        if number(r["raw_score"]) is not None:
            any_raw[(m,k[0])].add(k[2])
        if replayed[k] is not None:
            full_coverage[(m,k[0])].add(k[2])
    require(len(models)==17 and len(buckets)==510 and set(buckets)==set(accepted)==set(figure_c), "Model keys differ")
    for m,r in models.items():
        require(r["frozen_tissue_label"]=="Tumor"
                and len({u for k in scope if samples[k]["model_uid"]==m for u in [k[2]]})==int(r["sample_records"]),
                f"Model sample roster differs {m}")
    finite_keys=set()
    output=[]
    ep=[]
    ec=[]
    covered={}
    for k,s in buckets.items():
        original=accepted[k]
        displayed=figure_c[k]
        f={u:v for u,v in s.items() if v is not None}
        val=median(f.values()) if f else None
        if val is not None:
            finite_keys.add(k)
        ep.append(compare(val,number(original["model_median_all_available_samples"]),k))
        ec.append(compare(val,number(displayed["model_median_rZ"]),k))
        require(set(f)==uid_set(original["available_sample_UIDs"])
             and len(f)==int(original["n_sample_records_available"])==int(displayed["n_available_sample_records"]),
                f"Model contributing records differ at {k}")
        require(set(f)==full_coverage[(k[2],k[0])], f"Different eligibility per programme at {k}")
        covered[(k[2],k[0])]=f
        output.append(dict(lineage=k[0],GEP=k[1],model_uid=k[2],model_median_rZ=val,
                           n_available_sample_records=len(f),available_sample_UIDs=";".join(sorted(f)),
                           plot_order=int(models[k[2]]["new_row"]),column=int(displayed["new_c_column"])))
    historical_finite={k for k,r in accepted.items() if number(r["model_median_all_available_samples"]) is not None}
    source_c_finite={k for k,r in figure_c.items() if number(r["model_median_rZ"]) is not None}
    require(finite_keys==historical_finite==source_c_finite and len(finite_keys)==486,
            "Finite model–GEP keys differ")
    require(len(figure_b)==102 and set(figure_b)==set(covered),"Figure 6b coverage keys")
    tally=Counter()
    out_b=[]
    for k,f in covered.items():
        r=figure_b[k]
        display=len(f) if any_raw[k] else None
        require(len(f)==int(r["n_available_sample_records"])
                and display==number(r["display_count"]) and len(any_raw[k])==int(r["n_source_sample_records"]),
                f"Figure 6b counts or NA states differ at {k}")
        tally[k[1]]+=len(f)
        out_b.append(dict(model_uid=k[0],lineage=k[1],display_count=display,n_available_sample_records=len(f),
                          available_sample_UIDs=";".join(sorted(f))))
    require([tally[k] for k in LINEAGES]==[59,19,63,60,44,31], "Figure 6b lineage counts")
    require([len(covered[("Apc_intracolonic",l)]) for l in LINEAGES]==[4,0,4,4,4,1], "Apc counts")
    require(sum(1 for k in finite_keys if k[:2]==("B_cell","GEP1"))==14, "B-cell model count")
    report=dict(sample_records=76,figure6_tumour_records=63,sample_GEP_positions=len(samples),
                available_sample_GEP_positions=len(available),figure6_sample_GEP_positions=len(scope),
                figure6_available_sample_GEP_positions=len(available&scope),
                model_GEP_positions=len(buckets),available_model_GEP_positions=len(finite_keys),
                full_available_sample_keys_SHA256=key_hash(available),
                figure6_available_sample_keys_SHA256=key_hash(available&scope),
                available_model_keys_SHA256=key_hash(finite_keys),
                max_model_replay_difference_vs_primary_archive=max(ep),
                max_model_replay_difference_vs_final_figure6c=max(ec),figure6b_lineage_totals=dict(tally))
    return sorted(output,key=lambda r:(r["plot_order"],r["column"])),out_b,report


def shade(value):
    if value is None:
        return "#eeeeee"
    val = max(-4,min(4,value))
    target = (55,97,125) if val<0 else (143,63,55)
    centre = (255,255,255)
    return "#" + "".join(f"{round(c+(t-c)*abs(val)/4):02x}" for c,t in zip(centre,target,strict=True))


def svg(output, rows, models):
    """Render an independent diagnostic from the verified table."""
    x0,y0,step=180,94,22
    width,height=x0+30*step+30,y0+17*step+46
    parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="Arial, sans-serif" fill="black" font-size="11">',
           '<text x="12" y="23" font-size="16" font-weight="bold">Figure 6c numerical replay</text>']
    for r in rows:
        col,row=r["column"],r["plot_order"]
        x,y=x0+(col-1)*step,y0+(row-1)*step
        val = r["model_median_rZ"]
        parts.append(f'<rect x="{x}" y="{y}" width="{step-1}" height="{step-1}" fill="{shade(val)}"><title>{escape(r["model_uid"])} {r["lineage"]} {r["GEP"]} {val}</title></rect>')
        if val is None:
            parts.append(f'<text x="{x+6}" y="{y+15}" fill="#777">–</text>')
        if row==1:
            parts.append(f'<text x="{x+10}" y="{y0-8}" text-anchor="middle">{r["GEP"][3:]}</text>')
        if col==1:
            parts.append(f'<text x="{x0-9}" y="{y+15}" text-anchor="end">{escape(models[r["model_uid"]]["display_label"])}</text>')
    for lineage in LINEAGES:
        cols=[r["column"] for r in rows if r["plot_order"]==1 and r["lineage"]==lineage]
        mid=x0+(median(cols)-.5)*step
        parts.append(f'<text x="{mid}" y="{y0-27}" text-anchor="middle">{lineage.replace("_"," ")}</text>')
    for idx,val in enumerate([-4,-2,0,2,4,None]):
        xx=x0+idx*75
        line="NA" if val is None else str(val)
        parts.append(f'<rect x="{xx}" y="{height-24}" width="14" height="14" fill="{shade(val)}" stroke="#888" stroke-width=".6"/>')
        parts.append(f'<text x="{xx+19}" y="{height-12}">{line}</text>')
    parts.append("</g></svg>")
    with output.open("x",encoding="utf-8") as f:
        f.write("\n".join(parts)+"\n")


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,required=True,help="Path to the release data directory")
    parser.add_argument("--out",type=Path,required=True,help="New output directory")
    args=parser.parse_args()
    data=args.data
    score_dir=data/"scores"
    figure_dir=data/"figures/Figure6"
    samples=keyed(read(score_dir/"Primary_fixed_rZ_sample_scores.tsv.gz"),SAMPLE)
    refs=keyed(read(score_dir/"Fixed_human_reference_parameters.tsv"),PROGRAMME)
    require(len(samples)==2280 and len(refs)==30 and {k[:2] for k in samples}==set(refs)
            and len({k[2] for k in samples})==76,"Input grid")
    models={r["model_uid"]:r for r in read(score_dir/"Figure6_model_mapping.tsv")}
    accepted=keyed(read(score_dir/"Primary_fixed_rZ_model_summary.tsv"),MODEL)
    figure_c=keyed(read(figure_dir/"Panel_c_primary_rZ_30GEP.tsv"),MODEL)
    figure_b=keyed(read(figure_dir/"Panel_b_primary_rZ_coverage.tsv"),("model_uid","lineage"))
    scored,max_error=reference_check(refs,samples)
    gene_report=check_programmes(data,refs,samples)
    model_rows,coverage,model_report=model_check(samples,accepted,scored,figure_c,figure_b,models)
    alternative=keyed(read(score_dir/"Alternative_conditional_percentile_sample_scores.tsv.gz"),(*SAMPLE,"matching_factor"))
    zero_summary={"primary":sum(v==0 for v in scored.values())}
    for window,n in (("1.25",1482),("1.4",1509)):
        subset={k[:-1]:r for k,r in alternative.items() if k[-1]==window}
        require(set(subset)==set(samples) and sum(flag(r["calibrated_available"]) for r in subset.values())==n,
                f"Alternative {window} coverage")
        zero_summary[window]=sum(flag(r["calibrated_true_zero"]) for r in subset.values())
        for r in subset.values():
            v=number(r["calibrated_score"])
            require(flag(r["calibrated_available"]) == (v is not None) and
                 flag(r["calibrated_true_zero"]) == (v == 0) and (v is None or 0<=v<=1), "Alternate score state")
    require(len(alternative)==4560,"Conditional table dimensions")
    require(number("0")==0 and number("NA") is None and shade(0)!=shade(None),
            "Finite-zero and missing states must be distinct")
    args.out.mkdir(parents=True,exist_ok=False)
    write(args.out/"model_medians_rebuilt.tsv",model_rows)
    write(args.out/"model_coverage_rebuilt.tsv",coverage)
    svg(args.out/"Figure6c_replay.svg",model_rows,models)
    report=dict(status="PASS",calibration_release=EXPECTED_REFERENCE,python_version=sys.version.split()[0],
                absolute_tolerance=TOLERANCE,scope="frozen raw sample scores plus archived aggregate patient reference constants",
                max_sample_rZ_error=max_error,orthologue_and_programme_QA=gene_report,figure6_QA=model_report,
                finite_exact_zero_counts=zero_summary,per_cell_training_or_scoring_replayed=False,conditional_percentiles_recomputed=False)
    (args.out/"verification.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
