"""Verify the frozen 51-programme pathway result package without rerunning tests."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from collections import Counter
from pathlib import Path


FILES = {
    "catalogue": "frozen_retained_catalogue.tsv",
    "summary": "Retained51_functional_annotation.tsv",
    "branches": "Retained51_programme_database_branch_coverage.tsv",
    "matrix": "Retained51_functional_evidence_matrix.tsv",
    "pathways": "Retained51_complete_enrichment_long.tsv.gz",
}


def records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def require(test, message):
    if not test:
        raise ValueError(message)


def programme(row):
    return row["cell_group"], row["GEP"]


def branch(row):
    return (*programme(row), row["database"], row["TopN"])


def indexed(rows, key):
    result = {}
    for row in rows:
        identity = key(row)
        require(identity not in result, f"Duplicate frozen key {identity}")
        result[identity] = row
    return result


def validate(source):
    paths = {name: source / filename for name, filename in FILES.items()}
    catalogue = indexed(records(paths["catalogue"]), programme)
    summary = indexed(records(paths["summary"]), programme)
    branches = indexed(records(paths["branches"]), branch)
    categories = indexed(records(paths["matrix"]), lambda row: (*programme(row), row["category_id"]))
    require(len(catalogue) == 51 and set(catalogue) == set(summary), "Frozen programme key set differs")
    roles = Counter(row["role"] for row in catalogue.values())
    require(roles == {"PRIMARY": 30, "SECONDARY": 4, "CONTEXTUAL": 17}, "Incorrect retained role split")
    methods = Counter(row["method"] for row in summary.values())
    require(methods == {"GSEA": 45, "ORA": 6}, "Incorrect retained method split")
    require(len(branches) == 171 and len(categories) == 663, "Incorrect branch or category cardinality")
    require(Counter(key[:2] for key in categories) == {key: 13 for key in catalogue},
            "Functional category grid differs from frozen programmes")
    require(all(row["role"] == catalogue[key[:2]]["role"] for key, row in categories.items()),
            "Functional category role differs from catalogue")
    category_states = Counter(row["evidence_state"] for row in categories.values())
    require(category_states["UNVERIFIED_NOT_ASSESSED"] == 8, "Unverified categories were relabelled")

    counts, main_rows, main_support = Counter(), Counter(), Counter()
    origins = Counter()
    observed_pathways = set()
    for row in records(paths["pathways"]):
        key = programme(row)
        slot = branch(row)
        pathway = (*slot, row["pathway"])
        require(key in catalogue and row["role"] == catalogue[key]["role"] == summary[key]["role"],
                "Pathway programme or role differs from catalogue")
        require(slot in branches and row["method"] == branches[slot]["method"] == summary[key]["method"],
                "Pathway method or branch differs from coverage table")
        require(pathway not in observed_pathways, "Duplicate frozen pathway key")
        observed_pathways.add(pathway)
        for field in ("pvalue", "padj"):
            value = float(row[field])
            require(math.isfinite(value) and 0 <= value <= 1, f"Invalid native {field}")
        counts[slot] += 1
        origins[row["result_origin"]] += 1
        if row["branch"] == "main":
            main_rows[key] += 1
            main_support[key] += row["native_support"] == "ENRICHMENT_SUPPORTED"
    require(len(observed_pathways) == 239_782, "Incorrect complete-pathway row count")
    require(origins == {"HISTORICAL_REUSED": 224_035, "SUPPLEMENTAL_SERVER_GSEA_20261118": 15_747},
            "Pathway result provenance split differs")
    for key, row in branches.items():
        require(0 < counts[key] == int(row["result_rows"]) and row["coverage_status"].startswith("COMPLETE"),
                f"Coverage differs for {key}")
    for key, row in summary.items():
        require(main_rows[key] == int(row["main_result_rows"]) and
                main_support[key] == int(row["main_significant_terms"]) and
                int(row["expected_branches"]) == int(row["complete_branches"]),
                f"Summary differs for {key}")
    checksums = {}
    for name, path in paths.items():
        with path.open("rb") as handle:
            checksums[name] = hashlib.file_digest(handle, "sha256").hexdigest()
    return {
        "status": "PASS", "scope": "READ_ONLY_FROZEN_RESULT_VALIDATION",
        "programmes": len(summary), "roles": dict(roles), "methods": dict(methods),
        "programme_database_branches": len(branches), "complete_pathways": len(observed_pathways),
        "pathway_provenance": dict(origins), "programme_categories": len(categories),
        "category_states": dict(category_states), "SHA256": checksums,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-data", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(validate(args.source_data), indent=2))
