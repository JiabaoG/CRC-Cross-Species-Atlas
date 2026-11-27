#!/usr/bin/env python3
"""Prepare accepted Figure 4b main-scenario plotting inputs and update the author vector marks."""
import argparse
import csv
import hashlib
import io
import json
from decimal import Decimal
from pathlib import Path
from zipfile import ZipFile

from pypdf import PdfReader, PdfWriter
from pypdf.generic import ContentStream, FloatObject, NameObject, RectangleObject

PLOT_NAME = "Figure4B_plotting_source_with_evidence_scope.tsv"
DETAIL_NAME = "Figure4_panelB_stratum_detail_current_return.tsv"
COMPARE_NAME = "Figure4b_statistics_comparison.tsv"
T_CELL = "T cell"
T_GEPS = {f"GEP{i}" for i in range(1, 7)}
AXIS_START = Decimal("503.0049")
AXIS_SPAN = Decimal("149.802")
T_CIRCLE_COLOUR = [0.196, 0.549, 0.612]
# Existing right-lane solid-circle transforms, in frozen GEP order.
T_CIRCLE_Y = {
    "GEP1": Decimal("491.1792"),
    "GEP2": Decimal("477.4355"),
    "GEP3": Decimal("463.6924"),
    "GEP4": Decimal("449.9492"),
    "GEP5": Decimal("436.2061"),
    "GEP6": Decimal("422.4624"),
}
EXPECTED_ZIP_SHA = "60d2ceafef96bba9dcd8b7aa21207c59b678ebf11701b55b03bdee177c095537"

def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read_tsv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows):
    assert rows, path
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def unique_index(rows, keys):
    indexed = {tuple(row[k] for k in keys): row for row in rows}
    assert len(indexed) == len(rows), keys
    return indexed


def near(a, b, tol="2e-12"):
    return abs(Decimal(a) - Decimal(b)) <= Decimal(tol)


def prepare_panel_b(source_dir, gate_path, server_zip, output_dir):
    """Read original frozen inputs and MAIN return only; do not replay statistical analysis."""
    output_dir.mkdir(parents=True, exist_ok=True)
    assert sha256(server_zip) == EXPECTED_ZIP_SHA
    historical_path = source_dir / PLOT_NAME
    historical_detail_path = source_dir / DETAIL_NAME
    old = read_tsv(historical_path)
    detail = read_tsv(historical_detail_path)
    gate = [r for r in read_tsv(gate_path) if r["scenario"] == "V2_MAIN"]
    with ZipFile(server_zip) as archive:
        assert archive.testzip() is None
        folder = "results/figure4b_tcell/"
        receipt = json.loads(archive.read(folder + "Tcell_replay_receipt.json"))
        return_member = folder + "Figure4b_Tcell_pooled_replay.tsv"
        reviewed = list(csv.DictReader(io.StringIO(archive.read(return_member).decode("utf-8")),
                                       delimiter="\t"))
    assert receipt["evidence"]["plot_baseline"]["sha256"] == sha256(historical_path)
    assert receipt["v1_checks"] == dict(primary_pooled_replay_count=6,
                                        all_candidate_strata_replay_count=171,
                                        all_sample_counts_match=True)
    assert [receipt["sizes"][ver]["eligible_samples"] for ver in ("V1", "V2_MAIN")] == [253, 253]
    assert [receipt["sizes"][ver]["pooled_patients"] for ver in ("V1", "V2_MAIN")] == [147, 147]
    assert [receipt["sizes"][ver]["n_cells_after_gate"] for ver in ("V1", "V2_MAIN")] == [
        200390, 196531
    ]
    main = [r for r in reviewed if r["scenario"] == "V2_MAIN"]
    v1 = [r for r in reviewed if r["scenario"] == "V1"]
    assert len(main) == len(v1) == 6 and {r["program_id"] for r in main} == T_GEPS
    assert all(r["level"] == "POOLED" and r["stratum"] == "ALL" and r["lineage"] == T_CELL
               and r["replay_status"] == "RECOMPUTED_WITH_FROZEN_CELL_SCORES_V1_CHECKED"
               and r["included_after"].lower() == "true" for r in main + v1)
    main_idx = unique_index(main, ["program_id"])
    v1_idx = unique_index(v1, ["program_id"])
    for key, row in main_idx.items():
        anchor = v1_idx[key]
        for before, after in [("rho_v1", "rho_after"), ("p_value_v1", "p_value_after"),
                              ("n_patients_v1", "n_patients_after")]:
            assert row[before] == anchor[before] == anchor[after], (key, before)
    assert len(old) == 27
    unique_index(old, ["lineage", "program_id"])
    gate_idx = unique_index(gate, ["lineage", "program_id", "level", "stratum"])
    comparison = []
    plot = []
    for row in old:
        lineage, gep = row["lineage"], row["program_id"]
        k = lineage, gep
        pooled_gate = gate_idx[(*k, "POOLED", "ALL")]
        strat_gate = gate_idx[(*k, "STRATIFIED_MEDIAN", "ALL")]
        rho_authored = row["pooled_patient_spearman_rho"]
        stratified_rho = row["stratified_median_spearman_rho"]
        n, n_strata = row["n_unique_patients"], row["n_evaluable_strata"]
        assert near(rho_authored, pooled_gate["rho_v1"])
        assert near(stratified_rho, strat_gate["rho_v1"]) and near(stratified_rho, strat_gate["rho_after"])
        assert pooled_gate["n_patients_after"] == n and Decimal(strat_gate["n_evaluable_strata_after"]) == Decimal(n_strata)
        carried = dict(row)
        if lineage == T_CELL:
            main_row = main_idx[(gep,)]
            assert near(rho_authored, main_row["rho_v1"], "5.00001e-7")
            assert main_row["n_patients_after"] == main_row["n_patients_v1"] == n == "147"
            touched = gate_idx[(*k, "STRATUM", "Borras_2023_KUL5_CD45Pos")]
            assert touched["replay_status"] == "UNEVALUABLE_ORIGINAL_N_LT3"
            assert touched["n_patients_after"] == "2" and row["stratum_min_patients"] == "5"
            assert strat_gate["replay_status"] == "INVARIANT_ONLY_NON_EVALUABLE_STRATUM_TOUCHED"
            rho_v1, rho_v2, delta = [main_row[c] for c in ["rho_v1", "rho_after", "delta_rho"]]
            p_v1, p_v2 = main_row["p_value_v1"], main_row["p_value_after"]
            pooled_status = main_row["replay_status"]
            pooled_source = f"{server_zip.name}::{return_member}::{gep}::V2_MAIN"
            carried.update(
                pooled_patient_spearman_rho=rho_v2,
                pooled_current_patient_level_recomputed="True",
                pooled_source_scope="SERVER_RETURN_V2_MAIN_POOLED",
                pooled_precision="Full serialized precision in V1-checked server replay",
                pooled_dedup_evidence=pooled_source,
            )
        else:
            assert pooled_gate["replay_status"] == strat_gate["replay_status"] == "INVARIANT_NO_SCORING_COHORT_CHANGE"
            assert near(rho_authored, pooled_gate["rho_after"])
            rho_v1 = rho_v2 = rho_authored
            delta = "0"
            p_v1 = p_v2 = "NA"
            pooled_status = pooled_gate["replay_status"]
            pooled_source = historical_path.name
        plot.append(dict(carried, pooled_patient_spearman_p=p_v2, scenario="V2_MAIN",
                         plotting_source_pooled=pooled_source, pooled_v2_status=pooled_status,
                         stratified_v2_status=strat_gate["replay_status"]))
        comparison.append(dict(
            panel="b", lineage=lineage, program_id=gep, scenario="V2_MAIN",
            pooled_rho_v1_as_drawn=rho_authored, pooled_rho_v1=rho_v1,
            pooled_rho_v2=rho_v2, delta_pooled_rho=delta, pooled_p_v1=p_v1, pooled_p_v2=p_v2,
            n_patients_v1=n, n_patients_v2=n, stratified_median_rho_v1=stratified_rho,
            stratified_median_rho_v2=stratified_rho, stratified_delta="0",
            stratification_unit=row["stratification_unit"], n_strata_v1=n_strata, n_strata_v2=n_strata,
            stratum_min_patients=row["stratum_min_patients"],
            top1_50_n_available=row["top1_50_n_available"],
            ranks51_100_n_available=row["ranks51_100_n_available"],
            pooled_v2_status=pooled_status, stratified_v2_status=strat_gate["replay_status"],
            pooled_source=pooled_source, stratified_source=gate_path.name,
        ))
    assert len([r for r in plot if r["lineage"] != T_CELL]) == 21
    assert all(Decimal(r["rho_after"]) > 0 for r in main)
    max_changed = max(main, key=lambda r: abs(Decimal(r["delta_rho"])))
    assert max_changed["program_id"] == "GEP3"
    assert abs(Decimal(max_changed["delta_rho"])).quantize(Decimal("0.00001")) == Decimal("0.00083")
    for row in detail:
        gate_row = gate_idx[(row["lineage"], row["program_id"], "STRATUM", row["dataset"])]
        assert row["n_patients"] == gate_row["n_patients_after"]
        if row["spearman_rho"] == "NA":
            assert gate_row["rho_after"] == "NA"
        else:
            assert near(row["spearman_rho"], gate_row["rho_after"])
        row.update(scenario="V2_MAIN", dedup_status=gate_row["replay_status"])
    write_tsv(output_dir / PLOT_NAME, plot)
    write_tsv(output_dir / DETAIL_NAME, detail)
    write_tsv(output_dir / COMPARE_NAME, comparison)
    write_tsv(output_dir / "Figure4B_Tcell_pooled_MAIN_verified.tsv", main)
    note = {
        "plot_input_v1_sha256": sha256(historical_path),
        "stratum_detail_v1_sha256": sha256(historical_detail_path),
        "gate_table_sha256": sha256(gate_path),
        "server_zip_sha256": sha256(server_zip),
        "server_return_member": return_member,
        "historical_replay_checks": receipt["v1_checks"],
        "main_tcell_pooled_patients": 147,
        "main_tcell_eligible_samples": 253,
        "main_tcell_eligible_cells": 196531,
        "v1_tcell_eligible_cells": 200390,
        "main_tcell_evaluable_strata_per_gep": 13,
        "max_abs_tcell_rho_delta": str(abs(Decimal(max_changed["delta_rho"]))),
        "max_abs_tcell_rho_delta_program": max_changed["program_id"],
        "unchanged_non_t_plot_programs": 21,
        "t_stratum_note": "Touched Borras_2023_KUL5_CD45Pos has 2 patients and meets neither the original >=3 computational nor the displayed >=5 summary rule.",
        "recalculation": "None; selections, invariance comparisons, and vector positioning only.",
    }
    (output_dir / "Figure4b_preparation_QA.json").write_text(json.dumps(note, indent=2) + "\n")
    return note


def patch_panel_b(content, plot_input):
    """Patch the six existing solid marks only in a writer-owned author PDF ContentStream."""
    if isinstance(plot_input, (str, Path)):
        plot_input = read_tsv(plot_input)
    table = {r["program_id"]: r for r in plot_input if r["lineage"] == T_CELL}
    assert set(table) == T_GEPS
    y_to_gep = {y: gep for gep, y in T_CIRCLE_Y.items()}
    found = set()
    moved = []
    ops = content.operations
    for i, (args, op) in enumerate(ops):
        if op != b"cm" or len(args) != 6:
            continue
        gep = y_to_gep.get(Decimal(str(args[5])))
        if gep is None or i < 2:
            continue
        previous_args, previous_op = ops[i - 2]
        if previous_op != b"rg" or list(map(float, previous_args)) != T_CIRCLE_COLOUR:
            continue
        assert list(map(float, args[:4])) == [1.0, 0.0, 0.0, 1.0]
        next_ops = [o for _, o in ops[i + 1:i + 11]]
        assert next_ops == [b"m"] + [b"c"] * 8 + [b"f"], (gep, next_ops)
        assert gep not in found
        found.add(gep)
        x_old = Decimal(str(args[4]))
        row = table[gep]
        rho_main = Decimal(row["pooled_patient_spearman_rho"])
        assert row["scenario"] == "V2_MAIN"
        x_new = AXIS_START + AXIS_SPAN * rho_main
        # Existing author PDF stored vector coordinates to four decimal places. Preserve that precision.
        assert abs(x_old - x_new) < Decimal("0.13"), (gep, x_old, x_new)
        x_out = x_new.quantize(Decimal("0.0001"))
        args[4] = FloatObject(str(x_out))
        moved.append(dict(program_id=gep, operation_index=i, old_x_pt=str(x_old),
                          new_x_pt=str(x_out), y_pt=str(args[5]), main_rho=str(rho_main)))
    assert found == T_GEPS, found
    return moved


def crop_panel_b(full_pdf, cropped_pdf):
    """Extract the versioned panel without changing its vector content or mark positions."""
    writer = PdfWriter()
    writer.append_pages_from_reader(PdfReader(full_pdf))
    page = writer.pages[0]
    bounds = [0, 358, 704, 631]
    page.mediabox = RectangleObject(bounds)
    page.cropbox = RectangleObject(bounds)
    for name in ("/TrimBox", "/BleedBox", "/ArtBox"):
        if name in page:
            page[NameObject(name)] = RectangleObject(bounds)
    with Path(cropped_pdf).open("wb") as handle:
        writer.write(handle)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    prepare = sub.add_parser("prepare")
    for k in ("source-dir", "gate-path", "server-zip", "output-dir"):
        prepare.add_argument("--" + k, type=Path, required=True)
    patch = sub.add_parser("patch")
    for k in ("baseline", "plot-input", "output"):
        patch.add_argument("--" + k, type=Path, required=True)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare_panel_b(args.source_dir, args.gate_path, args.server_zip, args.output_dir)
    else:
        writer = PdfWriter(clone_from=PdfReader(args.baseline))
        page = writer.pages[0]
        content = ContentStream(page.get_contents(), writer)
        edits = patch_panel_b(content, args.plot_input)
        page[NameObject("/Contents")] = writer._add_object(content)
        with args.output.open("wb") as handle:
            writer.write(handle)
        print(json.dumps(edits, indent=2))


if __name__ == "__main__":
    main()

