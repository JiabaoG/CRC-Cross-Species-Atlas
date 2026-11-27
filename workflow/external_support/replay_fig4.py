"""Gate Figure 4b and 4c sensitivity analyses on both historical replays."""

import argparse
import contextlib
import csv
import sys
import traceback
from pathlib import Path

import recompute_figure4b_tcell as tcell
import run_figure4c as bcell



def branches(out, INPUT, tcell_scores, bcell_counts, bcell_gene_map):
    manifest = str(INPUT / "Deduplicated_cell_manifest.tsv.gz")
    return {
        "figure4b_tcell": (tcell, tcell.parse_args([
            "--scores", str(tcell_scores),
            "--manifest", manifest,
            "--top50-map", str(INPUT / "019_Tcell_external_Top50_mapping_v1.tsv"),
            "--top100-map", str(INPUT / "020_Tcell_external_Top100_mapping_v1.tsv"),
            "--plot-baseline", str(INPUT / "Figure4B_plotting_source_with_evidence_scope.tsv"),
            "--strata-baseline", str(INPUT / "017_Tcell_external_dataset_Top50_vs_Rank51to100_v1.tsv"),
            "--eligibility-baseline", str(INPUT / "005_Tcell_external_sampleSupport_eligibleMin10_v1.tsv"),
            "--outdir", str(out / "figure4b_tcell"),
        ])),
        "figure4c": (bcell, bcell.parse_args([
            "--source", str(bcell_counts),
            "--gene-map", str(bcell_gene_map),
            "--sig50", str(INPUT / "0054_Human_Bcell_K7_consensusTop50_FREEZE_v1.tsv"),
            "--sig100", str(INPUT / "0055_Human_Bcell_K7_consensusTop100_FREEZE_v1.tsv"),
            "--frozen-source-dir", str(INPUT),
            "--manifest", manifest,
            "--output-dir", str(out / "figure4c"),
            "--block-rows", "512",
        ])),
    }


def execute(out, steps):
    status = {name: ["FAILED", "SKIPPED_V1_GATE"] for name in steps}
    prepared = {}
    with (out / "branch_status.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["branch", "v1_status", "v2_status"])
        try:
            for name, (module, args) in steps.items():
                print(f"{name}: V1 replay", flush=True)
                with (out / f"{name}.log").open("w", buffering=1) as log:
                    with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
                        try:
                            prepared[name] = module.prepare_v1(args)
                        except Exception:
                            traceback.print_exc()
                        else:
                            status[name][0] = "PASS"
                print(f"{name}: V1 {status[name][0]}", flush=True)
            if len(prepared) == len(steps):
                for name, (module, args) in steps.items():
                    status[name][1] = "FAILED"
                    print(f"{name}: V2 main and reciprocal", flush=True)
                    with (out / f"{name}.log").open("a", buffering=1) as log:
                        with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
                            try:
                                module.finish(args, prepared.pop(name))
                            except Exception:
                                traceback.print_exc()
                            else:
                                status[name][1] = "PASS"
                    print(f"{name}: V2 {status[name][1]}", flush=True)
        finally:
            for name, results in status.items():
                writer.writerow([name, *results])
    return 0 if all(results == ["PASS", "PASS"] for results in status.values()) else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_directory", type=Path)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--tcell-scores", required=True, type=Path)
    parser.add_argument("--bcell-counts", required=True, type=Path)
    parser.add_argument("--bcell-gene-map", required=True, type=Path)
    args = parser.parse_args()
    sys.exit(execute(args.result_directory, branches(args.result_directory, args.inputs, args.tcell_scores, args.bcell_counts, args.bcell_gene_map)))
