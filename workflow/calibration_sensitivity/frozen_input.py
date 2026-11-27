"""Validate the six frozen Figure 6 branches from eligible patient/sample intermediates."""
from collections import Counter, defaultdict
from statistics import median
from zipfile import ZipFile
import json
import math
import struct

ORDER = ("TAM", "Fibroblast", "Epithelial", "T_cell", "B_cell", "Endothelial")
RAW_ELIGIBLE_FINITE = {
    "TAM": (62, 59, 59), "Fibroblast": (62, 25, 25), "Epithelial": (76, 76, 76),
    "T_cell": (76, 73, 73), "B_cell": (71, 57, 55), "Endothelial": (72, 38, 38),
}
FROZEN_PATIENT_ROWS = {"TAM": 62, "Fibroblast": 38, "Epithelial": 62,
                       "T_cell": 62, "B_cell": 62, "Endothelial": 60}
MULTIPLIER = {"TAM": 1.4826000000000013, "Fibroblast": 1.4826, "Epithelial": 1.4826,
              "T_cell": 1.4826, "B_cell": 1.4826, "Endothelial": 1.482602218505602}
FALLBACK = dict.fromkeys(ORDER, "NONE")
FALLBACK["T_cell"] = "If MAD scale <= 0: IQR/1.349, then sample SD (ddof=1) if still <= 0"


def fixed_constants(lineage, scores):
    """Production order of scale branches, plus the prespecified pilot rule for B cells."""
    if not scores:
        return None, None, None, "EMPTY_HUMAN_REFERENCE"
    centre = median(scores)
    mad = median(abs(value - centre) for value in scores)
    scale = mad * MULTIPLIER[lineage]
    method = "MAD"
    if lineage == "T_cell" and scale <= 0:
        import numpy as np
        scale = float((np.quantile(scores, 0.75) - np.quantile(scores, 0.25)) / 1.349)
        method = "IQR_FALLBACK"
        if scale <= 0:
            scale = float(np.std(scores, ddof=1))
            method = "SAMPLE_SD_FALLBACK"
    if not math.isfinite(scale) or scale <= 0:
        method = "INVALID_FIXED_REFERENCE_MAD" if lineage == "B_cell" else "INVALID_HUMAN_REFERENCE_SCALE"
    return centre, mad, scale, method


def _table_by(rows, *key):
    result = {tuple(row[k] for k in key): row for row in rows}
    if len(result) != len(rows) or any("" in k for k in result):
        raise ValueError(f"Duplicate or empty keys {key}")
    return result


def _groups(rows, key):
    result = defaultdict(list)
    for row in rows:
        result[row[key]].append(row)
    return result


def _uid_set(value):
    return set(value.split(";")) - {"", "NA"}


def _numbers_close(a, b, tolerance):
    return a == b or (a is not None and b is not None and abs(a - b) <= tolerance)


def _from_float32_export(value):
    """Recover the original B-cell float32 medians from their shortest decimal strings."""
    return struct.unpack("f", struct.pack("f", value))[0]


def load_frozen(P):
    """Return frozen model rows, pilot-compatible program objects and formal replay receipts.

    Uses the pilot module P's readers and original conditional-percentile function.
    Performs only formal branch replays. No rank scoring or expanded alternative methods.
    """
    require, num = P.require, P.num
    source = P.METHODS4 / "evidence_SHA256.tsv"
    receipts = {r["path"]: r["SHA256"] for r in P.tsv(P.local(source, "Methods 4 verification receipts"))}
    version_receipt = P.BASE / "Figure6_final_20261124/Modification_summary.md"
    final_order = P.BASE / "Figure6_final_20261124/Figure6_model_order_final.tsv"
    final_pdf = P.BASE / "Figure6_final_20261124/Figure6_final.pdf"
    P.local(version_receipt, "Figure 6 final layout and frozen-data receipt")
    P.local(final_pdf, "Final Figure 6 displayed PDF")
    methods = _table_by(P.tsv(P.local(P.AUDIT / "03_six_lineage_methods_comparison.tsv",
                                     "Audited scoring, eligibility and calibration rules")), "cell_group")
    specs = {(r["cell_group"].replace(" ", "_"), r["GEP"]): r
             for r in P.tsv(P.local(P.AUDIT / "02_all30_GEP_depth_association.tsv", "Audited Figure 5c scopes"))}
    formal_centre_rows = _table_by(P.tsv(P.local(P.METHODS4 / "Methods4_27GEP_reference_constants.tsv",
                                              "Methods 4 previously audited fixed constants")), "cell_group", "GEP")
    model_rows = P.tsv(P.local(P.FIG6 / "model_label_crosswalk.tsv", "Figure 6 sample scope and IDs"))
    models = {m["model_uid"]: m for m in model_rows}
    plot_order = _table_by(P.tsv(P.local(final_order, "Final Figure 6 layout model order")), "model_uid")
    require(len(models) == len(model_rows) == len(plot_order) == 17 and set(models) == {k[0] for k in plot_order},
            "Final model keys differ from frozen baseline")
    for uid, row in models.items():
        new = plot_order[uid,]
        require(row["dataset_uid"] == new["dataset_uid"] and
                row["composition_sample_records"] == new["sample_records"], f"Final model metadata changed: {uid}")
    frozen_models = []
    for row in sorted(plot_order.values(), key=lambda row: int(row["new_row"])):
        model = dict(models[row["model_uid"]])
        model.update(final_display_label=row["display_label"], final_figure6_order=row["new_row"],
                     final_figure_group=row["figure_group_label"])
        frozen_models.append(model)

    depth_file = P.FIG5 / "Source_Data/TAM_depth_unit_inputs.tsv"
    depth_loc = "Source_Data/TAM_depth_unit_inputs.tsv"
    depth_hash = next(line.split()[0] for line in (P.FIG5 / "SHA256SUMS").read_text().splitlines()
                      if line.strip().endswith(depth_loc))
    depth_rows = _table_by(P.tsv(P.local(depth_file, "TAM audited UID/PID score and complexity bind",
                                     depth_hash, "TAM")), "GEP", "species", "unit_id")
    outputs = {}
    replays = []
    with ZipFile(P.ARCHIVE) as z:
        manifest = json.loads(P.member(z, "full_run_manifest.json", "all",
                                      prior=receipts.get(f"{P.ARCHIVE}!{P.PREFIX}full_run_manifest.json")))
        hashes = manifest["output_file_SHA256"]
        P.member(z, "execution_code/full_aggregation.py", "all", hashes)
        P.member(z, "execution_code/figure6_assembly.py", "all", hashes)
        panel = _table_by(P.tsv(P.local(P.FIG6 / "Figure6_panel_data.tsv",
                                       "Frozen Figure 6 model medians and UID sets",
                                       hashes["Figure6/Figure6_panel_data.tsv"])), "lineage", "GEP", "model_uid")
        frame_table = P.tsv(P.local(P.FIG6 / "score_availability_76UID_30GEP.tsv",
                                     "Frozen 76-UID sample frame and values",
                                     hashes["Figure6/score_availability_76UID_30GEP.tsv"]))
        frames = _table_by(frame_table, "lineage", "GEP", "sample_uid")
        require(len(panel) == 510 and len(frames) == 2280 and len(specs) == 30,
                "Expected 17x30 Figure 6 and 76x30 sample frames")
        sample_universe = {r["sample_uid"] for r in frame_table}
        require(len(sample_universe) == 76, "Frozen UID universe is not 76")
        require(set(specs) == {k[:2] for k in panel} == {k[:2] for k in frames}, "Frozen GEP identities changed")

        for lineage in ORDER:
            reuse = lineage in ("TAM", "B_cell")
            is_b = lineage == "B_cell"
            folder = f"{'reused_components' if reuse else 'lineages'}/{lineage}/"
            meta = json.loads(P.member(z, folder + ("reuse_manifest.json" if reuse else "acceptance_manifest.json"),
                                       lineage, hashes))
            require(meta["lineage"] == lineage and
                    meta["status"] == ("PASS_UNCHANGED_COMPONENT_REUSE" if reuse else
                                       "PASS_FULL_TARGETED_UPDATE_ACCEPTANCE"), f"Unaccepted branch {lineage}")
            version = meta["score_version" if reuse else "raw_score_version"]
            cal_version = meta.get("calibration_version", version)
            require(manifest["states"][lineage] == meta, f"{lineage} RC2 acceptance receipts differ")

            def read(name, component=None):
                full = folder + name
                prior = receipts.get(f"{P.ARCHIVE}!{P.PREFIX}{full}")
                if reuse and component:
                    recorded = meta["source_files"][component]["SHA256"]
                    require(prior in (None, recorded), f"Methods 4 / reuse hash conflict at {full}")
                    prior = recorded
                return P.tsv(P.member(z, full, lineage, hashes, prior))

            bg = read("effective_shared_background.tsv")
            programs = read("effective_program_definitions.tsv")
            lin_methods = methods[lineage.replace("_", " "),]
            geps = lin_methods["primary_GEP_ids"].split(";")
            require(set(geps) == {r["GEP"] for r in programs} == {g for l, g in specs if l == lineage},
                    f"Inconsistent GEP set for {lineage}")
            background_sha = hashes[folder + "effective_shared_background.tsv"]
            signature_sha = hashes[folder + "effective_program_definitions.tsv"]
            require(background_sha == lin_methods["L1_background_sha256"] and
                    signature_sha == lin_methods["L1_signature_sha256"] and
                    len(bg) == int(lin_methods["L1_effective_ortholog_background_pairs"]) and
                    len({r["pair_id"] for r in bg}) == len({r["human_gene"] for r in bg})
                    == len({r["mouse_gene"] for r in bg}) == len(bg) and
                    set(r["pair_id"] for r in programs) <= {r["pair_id"] for r in bg},
                    f"{lineage} background/signature mismatch")
            patient_file = "patient_human_patient_scores.tsv" if reuse else "human/human_patient_scores.tsv"
            sample_file = "raw_sample_scores.tsv" if reuse else "mouse/sample_scores.tsv"
            cal_file = "cal_sample_calibrated.tsv" if reuse else "mouse/sample_calibrated.tsv"
            ref_file = "reference_human_reference_summary.tsv" if reuse else "human/human_reference_summary.tsv"
            h = read(patient_file, "patient")
            human = P.key_index(h, "PID")
            raw_groups = _groups(read(sample_file, "raw"), "GEP")
            cal_groups = _groups(read(cal_file, "cal"), "GEP")
            reference = P.key_index(read(ref_file, "reference"), "GEP")
            require(len(human) == FROZEN_PATIENT_ROWS[lineage]
                    and set(raw_groups) == set(cal_groups) == set(reference) == set(geps),
                    f"{lineage} reference or score roster")
            calibration_sha = hashes[folder + cal_file]
            formal_field = "conditional_percentile" if is_b else "human_reference_rZ"
            for gep in geps:
                spec = specs[lineage, gep]
                require(spec["score_version"] == version and spec["background_SHA256"] == background_sha,
                        f"{lineage} {gep} audit mismatch")
                raw = P.key_index(raw_groups[gep], "sample_uid")
                cal = P.key_index(cal_groups[gep], "sample_uid")
                frame = {row["sample_uid"]: row for row in frame_table if
                         row["lineage"] == lineage and row["GEP"] == gep}
                baselines = {uid: panel[lineage, gep, uid] for uid in models}
                require(set(raw) == set(cal) and set(raw) <= set(frame) == sample_universe,
                        f"{lineage}/{gep} sample roster mismatch")
                require(all(r["score_type"] == formal_field and r["input_SHA256"] == calibration_sha
                            for r in baselines.values()), f"{lineage}/{gep} Figure 6 input changed")

                patients = []
                for pid, row in human.items():
                    require(row["score_version"] == version, f"{lineage} Human score version mismatch")
                    s = num(row[gep])
                    if lineage == "TAM":
                        drow = depth_rows[gep, "human", pid]
                        require(drow["score_version"] == version and drow["included_in_panel"] == "True"
                                and P.close(s, num(drow["raw_score"])), f"TAM Human PID complexity bind {pid}")
                        depth = num(drow["detected_background_genes"])
                    else:
                        depth = num(row["n_background_genes_expressed"])
                    if s is None:
                        require(is_b and depth is None and int(row["n_cells"]) == 0,
                                f"{lineage} unexpected missing Human score at {pid}")
                        continue
                    require(depth is not None and 0 <= depth <= len(bg), f"{lineage} finite Human complexity")
                    if lineage in ("B_cell", "Fibroblast", "T_cell"):
                        require(int(row["n_cells"]) >= 10, f"{lineage} Human eligibility at {pid}")
                    patients.append((pid, s, depth))
                require(len(patients) == int(spec["human_n"]), f"{lineage} Human PID count")
                conditional_patients = (
                    [(pid, _from_float32_export(s), depth) for pid, s, depth in patients] if is_b else patients)
                saved_ref = reference[gep]
                require(saved_ref["score_version"] == version, f"{lineage}/{gep} reference version")
                if is_b:
                    require(saved_ref["summary_role"] == "DESCRIPTIVE_ONLY_NOT_B_CALIBRATION",
                            "B-cell descriptive constants cannot be used as a frozen fixed calibration")
                    centre = mad = scale = centre_error = mad_error = None
                    scale_method = "MATCHED_LOO_MID_PERCENTILE"
                else:
                    ref_centre, ref_mad, ref_scale, scale_method = fixed_constants(
                        lineage, [score for _, score, _ in patients])
                    centre, mad, scale = (num(saved_ref[k]) for k in ("median", "MAD", "robust_scale"))
                    centre_error, mad_error = abs(ref_centre - centre), abs(ref_mad - mad)
                    require(int(saved_ref["n_patients"]) == len(patients) and centre_error < 2e-7 and mad_error < 2e-7,
                            f"{lineage}/{gep} exported Human centre/MAD outside audit tolerance")
                    require(scale > 0 and saved_ref["scale_method"] == scale_method and
                            (abs(scale - MULTIPLIER[lineage] * mad) < 1e-12 if scale_method == "MAD"
                             else abs(scale - ref_scale) < 2e-7), f"{lineage}/{gep} invalid formal scale")
                    audit_ref = formal_centre_rows[lineage, gep]
                    require(all(P.close(num(audit_ref[k]), num(saved_ref[k])) for k in ("median", "MAD", "robust_scale")),
                            f"{lineage}/{gep} constants disagree with Methods 4")
                sample_values = {}
                arithmetic_max = 0.
                export_delta_max = 0.
                for uid, f in frame.items():
                    require(f["raw_score_version"] == version and f["calibration_version"] == cal_version and
                            f["source_score_SHA256"] == calibration_sha and f["score_type"] == formal_field,
                            f"{lineage}/{gep}/{uid} Figure 6 source binding changed")
                    if uid not in raw:
                        require(f["raw_available"] == f["calibrated_available"] == "False" and
                                f["NA_reason"] == "NO_SCORED_LINEAGE_RECORD_NOT_BIOLOGICAL_ABSENCE" and
                                num(f["calibrated_score"]) is None and num(f["raw_score"]) is None,
                                f"{lineage}/{gep}/{uid} no-score row changed")
                        sample_values[uid] = None
                        continue
                    r, c = raw[uid], cal[uid]
                    require(r["score_version"] == c["score_version"] == version and
                            c.get("human_reference_score_version", version) == version and
                            c.get("calibration_version", version) == cal_version,
                            f"{lineage}/{gep}/{uid} sample versions")
                    keys = ("sample_group_key", "dataset_uid", "model_uid", "tissue_status", "n_cells", "technical_eligible")
                    require(all(r[k] == c[k] == f[k] for k in keys), f"{lineage}/{gep}/{uid} source metadata")
                    eligible = r["technical_eligible"] == "True"
                    require(r["technical_count_rule"] == ("NO_HISTORICAL_COMMON_MIN10" if lineage == "Epithelial" else "MIN10")
                            and eligible == (lineage == "Epithelial" or int(r["n_cells"]) >= 10),
                            f"{lineage}/{gep}/{uid} technical gate mismatch")
                    s, depth = num(r["sample_median_score"]), num(r["median_background_genes_expressed"])
                    require(s is not None and P.close(s, num(f["raw_score"])) and
                            P.close(s, num(c["sample_median_score"])) and f["raw_available"] == "True" and
                            depth is not None and 0 <= depth <= len(bg) and
                            P.close(depth, num(c["median_background_genes_expressed"])),
                            f"{lineage}/{gep}/{uid} raw score or complexity changed")
                    if lineage == "TAM":
                        drow = depth_rows[gep, "mouse", uid]
                        require(drow["score_version"] == version and P.close(s, num(drow["raw_score"]))
                                and P.close(depth, num(drow["detected_background_genes"]))
                                and r["technical_eligible"] == drow["included_in_panel"],
                                f"TAM sample complexity bind {uid}")
                    formal, reason = None, "BELOW_TECHNICAL_COUNT_GATE"
                    if eligible:
                        if is_b:
                            match = P.conditional(depth, s, conditional_patients)
                            formal, reason = match["percentile"], match["status"]
                            if reason != "OUTSIDE_FINITE_HUMAN_COMPLEXITY_RANGE":
                                require(num(c["n_matched_human_patients"]) == match["n"],
                                        f"B-cell formal match count at {uid}")
                            else:
                                require(num(c["n_matched_human_patients"]) is None,
                                        f"B-cell outside-range match should not be saved at {uid}")
                                reason = "OUTSIDE_HUMAN_DEPTH_RANGE"
                            if formal is not None:
                                export = P.conditional(depth, s, patients)
                                require(P.close(formal, export["percentile"]),
                                        f"B-cell decimal-to-float32 percentile drift at {uid}")
                                export_delta_max = max(export_delta_max,
                                                       abs(num(c["conditional_delta"]) - export["delta"]))
                                require(P.close(num(c["conditional_delta"]), match["delta"]) and
                                        num(c["matching_factor"]) == 1.25 and
                                        c["reference_support"] == ("Strong" if match["n"] >= 10 else "Limited"),
                                        f"B-cell conditional delta or support drift at {uid}")
                            else:
                                require(c["reference_support"] == "Unsupported", f"B-cell unsupported status at {uid}")
                        else:
                            formal, reason = (s - centre) / scale, "AVAILABLE"
                            require(all(P.close(num(c[k]), val) for k, val in [
                                ("human_reference_n", len(patients)), ("human_reference_median", centre),
                                ("human_reference_MAD", mad), ("human_reference_robust_scale", scale)]),
                                f"{lineage}/{gep}/{uid} reference constants")
                    saved = num(c[formal_field])
                    available = formal is not None
                    tolerance = 1e-12 if is_b else 1e-9
                    require(_numbers_close(formal, saved, tolerance) and P.close(saved, num(f["calibrated_score"]))
                            and f["calibrated_available"] == str(available)
                            and c["calibration_status"] == ("CALIBRATED" if available else reason)
                            and f["NA_reason"] == ("NOT_APPLICABLE" if available else reason),
                            f"{lineage}/{gep}/{uid} formal calibration value/availability/status")
                    if available:
                        arithmetic_max = max(arithmetic_max, abs(formal - saved))
                    sample_values[uid] = formal
                count_tuple = (len(raw), sum(r["technical_eligible"] == "True" for r in raw.values()),
                               sum(v is not None for v in sample_values.values()))
                require(count_tuple == RAW_ELIGIBLE_FINITE[lineage], f"{lineage} historical sample counts changed")

                max_model_difference = 0.
                finite_models = 0
                scope = [r for r in frame.values() if r["tissue_status"] == "Tumor" and r["model_uid"] in models]
                require(len(scope) == 63, "Figure 6 sample universe is no longer 63 original Tumor records")
                for model_uid, model in models.items():
                    subset = {r["sample_uid"] for r in scope if r["model_uid"] == model_uid}
                    require(len(subset) == int(model["composition_sample_records"]) and
                            {frame[uid]["dataset_uid"] for uid in subset} == {model["dataset_uid"]},
                            f"{model_uid} Figure 6 sample source scope")
                    baseline = baselines[model_uid]
                    observed = subset.intersection(raw)
                    finite = {uid for uid in observed if sample_values[uid] is not None}
                    require(_uid_set(baseline["source_sample_UIDs"]) == observed and
                            _uid_set(baseline["finite_score_sample_UIDs"]) == finite and
                            int(baseline["n_source_sample_records"]) == len(observed) and
                            int(baseline["n_finite_sample_records"]) == len(finite),
                            f"{lineage}/{gep}/{model_uid} Figure 6 UID sets drift")
                    reconstructed = median(sample_values[uid] for uid in finite) if finite else None
                    published = num(baseline["display_median"])
                    require(_numbers_close(reconstructed, published, 1e-9),
                            f"{lineage}/{gep}/{model_uid} formal median drift")
                    if published is not None:
                        finite_models += 1
                        max_model_difference = max(max_model_difference, abs(reconstructed - published))
                ref_meta = dict(multiplier=None if is_b else MULTIPLIER[lineage],
                                fallback="NONE" if is_b else FALLBACK[lineage],
                                centre=centre, unscaled_MAD=mad, scale=scale, formal_scale_method=scale_method)
                replays.append(dict(
                    lineage=lineage, GEP=gep, formal_method=formal_field, score_version=version,
                    calibration_version=cal_version, n_human_frozen_rows=len(human), n_human_eligible=len(patients),
                    formal_human_centre=centre, formal_unscaled_MAD=mad, formal_scale=scale,
                    formal_MAD_multiplier=ref_meta["multiplier"], formal_scale_method=scale_method,
                    formal_fallback_rule=ref_meta["fallback"], human_centre_export_absolute_error=centre_error,
                    human_MAD_export_absolute_error=mad_error, sample_universe=len(frame), sample_raw=count_tuple[0],
                    sample_technical_eligible=count_tuple[1], sample_formal_finite=count_tuple[2],
                    sample_formal_max_absolute_error=arithmetic_max, figure6_tumor_sample_records=len(scope),
                    B_cell_max_archived_decimal_LOO_delta_error=export_delta_max if is_b else None,
                    figure6_models_total=len(baselines), figure6_models_finite=finite_models,
                    figure6_model_median_max_absolute_error=max_model_difference,
                    background_SHA256=background_sha, signature_SHA256=signature_sha,
                    raw_score_input_SHA256=hashes[folder+sample_file],
                    human_patient_input_SHA256=hashes[folder+patient_file],
                    formal_calibration_input_SHA256=calibration_sha, status="PASS",
                ))
                outputs[lineage, gep] = dict(
                    gep=gep, ver=version, spec=spec, patients=patients, raw=raw, cal=cal,
                    reference=saved_ref, frame=frame, baselines=baselines, current_type=formal_field,
                    conditional_patients=conditional_patients, fixed_reference_audit=ref_meta,
                    formal_replayed=sample_values, signature_sha256=signature_sha,
                )
    require(len(outputs) == len(replays) == 30 and sum(r["figure6_models_finite"] for r in replays) == 486,
            "Frozen official Figure 6 total expected 486 finite model medians")
    P.record("all", "Figure 6 formal calibration replay", str(P.FIG6), "PASS",
             "30 GEP, 76 sample UIDs, 17 models and 63 tumour-labeled records in model scope, 486/510 finite model medians.")
    return frozen_models, outputs, replays

