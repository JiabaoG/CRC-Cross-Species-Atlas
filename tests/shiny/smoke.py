"""Validate the Shiny entry point with synthetic aggregate data and no serving process."""
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
APP = ROOT / "workflow/shiny/app"
VERSION = "fixed_human_reference_rZ_all30_20261126"
LINEAGES = (("TAM", 9), ("Fibroblast", 5), ("Epithelial", 4), ("T", 6), ("B", 3), ("Endothelial", 3))
MODELS = tuple(f"Fixture{i:02d}" for i in range(1, 18))


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        table.writerow(fields)
        table.writerows(rows)


def write_json(path, value):
    path.write_text(json.dumps(value) + "\n", encoding="utf-8")


def manifest(path):
    entries = {
        child.name: hashlib.sha256(child.read_bytes()).hexdigest()
        for child in path.iterdir()
        if child.name != "DEV_DATA_MANIFEST.json"
    }
    write_json(path / "DEV_DATA_MANIFEST.json", {"format": 1, "files": entries})


def fixture(path):
    """Mirrors the frozen validator's shape with made-up keys and values."""
    programs = [
        (lineage, f"FixtureGEP{i}", "rZ", VERSION, "synthetic-cell-layer")
        for lineage, n in LINEAGES
        for i in range(1, n + 1)
    ]
    counts = {(model, lineage): int(not (lineage == "T" and model in MODELS[-4:]))
              for model in MODELS for lineage, _ in LINEAGES}
    write_tsv(path / "coverage.tsv",
              ("model", "lineage", "n_source", "n_eligible", "n_calibrated", "composition_n"),
              ((model, lineage, n, n, n, 1) for (model, lineage), n in counts.items()))
    write_tsv(path / "programs.tsv", ("lineage", "program", "scale", "version", "cell_layer_version"), programs)
    write_tsv(path / "figure6.tsv",
              ("model", "lineage", "program", "score", "scale", "n_records", "missing_reason", "version"),
              ((model, lineage, program, "0" if counts[model, lineage] else "", scale,
                counts[model, lineage], "" if counts[model, lineage] else "Synthetic missing", version)
               for model in MODELS for lineage, program, scale, version, _ in programs))
    write_tsv(path / "model_sources.tsv", ("model", "dataset"), ((model, "Synthetic") for model in MODELS))
    write_json(path / "figure3_program_info.json", {"version": "synthetic", "programs": [
        {"lineage": lineage, "program": program, "genes": "SYNTH1", "supported": [],
         "testedNoSupport": 10, "unassessed": 0}
        for lineage, program, *_ in programs
    ]})
    write_json(path / "homepage_about.json", dict.fromkeys(
        ("analysis_visualization", "research_guidance", "research_unit"), "Synthetic"))
    manifest(path)


R_ASSERTIONS = """
args <- commandArgs(trailingOnly = TRUE)
assets <- new.env()
app <- source("app.R", local = assets)$value
stopifnot(inherits(app, "shiny.appobj"))
if (args[[1L]] == "code_only") {
  stopifnot(identical(assets$payload$full, FALSE),
            identical(assets$payload$state, "approved_payload_required"))
} else {
  stopifnot(identical(assets$payload$full, TRUE),
            length(assets$payload$scores) == 510L,
            sum(vapply(assets$payload$scores, function(row) identical(row$score, "0"), logical(1))) == 486L,
            sum(vapply(assets$payload$scores, function(row) is.null(row$score), logical(1))) == 24L,
            length(assets$payload$programs) == 30L,
            length(assets$payload$coverage) == 102L)
}
"""


def inspect_app(rscript, data=None, expected_error=None):
    env = os.environ.copy()
    env.pop("CRC_SHINY_PAYLOAD_DIR", None)
    env["ATLAS_LANGUAGE_MODE"] = "public-en"
    if data is not None:
        env["CRC_SHINY_PAYLOAD_DIR"] = str(data)
    result = subprocess.run([rscript, "--vanilla", "-e", R_ASSERTIONS, "code_only" if data is None else "fixture"],
                            cwd=APP, env=env, text=True, capture_output=True, timeout=40)
    if expected_error is None:
        assert result.returncode == 0, result.stderr
    else:
        assert result.returncode != 0 and expected_error in result.stderr, result.stderr


def main():
    assert not (APP / "data").exists()
    for excluded in ("generated", "reference"):
        assert not (APP / "www/umap/assets" / excluded).exists()
    rscript = shutil.which("Rscript")
    assert rscript, "Rscript must be on PATH"
    inspect_app(rscript)
    inspect_app(rscript, APP / "www", "outside the served www directory")
    with TemporaryDirectory(prefix="crc-shiny-fixture-") as scratch:
        data = Path(scratch)
        fixture(data)
        inspect_app(rscript, data)
        names = data / "programs.tsv"
        text = names.read_text()
        names.write_text(text.replace(VERSION, "invalid-calibration-version", 1))
        inspect_app(rscript, data, "failed its checksum")
        manifest(data)
        inspect_app(rscript, data, "program catalog differs from the frozen Figure 6 design")
    print("PASS: code-only and synthetic aggregate startup; retained zero, missing, checksum and calibration guards")


if __name__ == "__main__":
    main()
