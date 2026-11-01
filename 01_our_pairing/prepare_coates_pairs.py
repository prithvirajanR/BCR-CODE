#!/usr/bin/env python3
"""Apply Nora's three Coates filters and pair productive chains by barcode."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "source" / "bcr_file_manifest.tsv"
OUT = ROOT / "output"
META = ["study_id", "geo_sample_id", "sample_title", "tissue", "subject_id"]
CATEGORIES = [
    "clear_pair",
    "heavy_only",
    "light_only",
    "multiple_heavy_single_light",
    "single_heavy_multiple_light",
    "multiple_heavy_multiple_light",
]


def true_flag(frame: pd.DataFrame, column: str) -> pd.Series:
    return frame[column].astype(str).str.strip().str.lower().eq("true")


def subject_from_title(title: str) -> str:
    return title.split("_Blood", 1)[0].split("_Nasal", 1)[0]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(MANIFEST, sep="\t", dtype=str, keep_default_na=False)
    annotations = manifest[manifest["filename"].str.contains("annotations")].copy()
    if len(annotations) != 34:
        raise ValueError(f"Expected 34 annotation files, found {len(annotations)}")

    filtered_parts = []
    input_counts = {}
    for row in annotations.itertuples(index=False):
        path = ROOT / "source" / row.relative_path
        frame = pd.read_csv(path, sep=",", dtype=str, keep_default_na=False)
        input_counts[row.geo_sample_id] = len(frame)
        keep = (
            true_flag(frame, "productive")
            & true_flag(frame, "high_confidence")
            & true_flag(frame, "is_cell")
            & frame["chain"].isin(["IGH", "IGK", "IGL"])
        )
        part = frame.loc[keep].copy()
        part.insert(0, "subject_id", subject_from_title(row.sample_title))
        part.insert(0, "tissue", row.tissue)
        part.insert(0, "sample_title", row.sample_title)
        part.insert(0, "geo_sample_id", row.geo_sample_id)
        part.insert(0, "study_id", "GSE287808")
        part["cell_id"] = part["geo_sample_id"] + ":" + part["barcode"]
        part["sequence_id"] = part["geo_sample_id"] + ":" + part["contig_id"]
        part["chain_role"] = np.where(part["chain"].eq("IGH"), "heavy", "light")
        filtered_parts.append(part)

    filtered = pd.concat(filtered_parts, ignore_index=True)
    filtered.to_csv(OUT / "filtered_chains.tsv.gz", sep="\t", index=False)

    counts = (
        filtered.groupby(META + ["barcode", "cell_id", "chain_role"], as_index=False)
        .size()
        .pivot_table(
            index=META + ["barcode", "cell_id"],
            columns="chain_role",
            values="size",
            fill_value=0,
        )
        .reset_index()
        .rename(columns={"heavy": "n_productive_heavy", "light": "n_productive_light"})
    )
    for column in ["n_productive_heavy", "n_productive_light"]:
        if column not in counts:
            counts[column] = 0
    heavy = counts["n_productive_heavy"]
    light = counts["n_productive_light"]
    counts["pairing_category"] = np.select(
        [
            heavy.eq(1) & light.eq(1),
            heavy.ge(1) & light.eq(0),
            heavy.eq(0) & light.ge(1),
            heavy.gt(1) & light.eq(1),
            heavy.eq(1) & light.gt(1),
            heavy.gt(1) & light.gt(1),
        ],
        CATEGORIES,
        default="review_other",
    )
    counts.to_csv(OUT / "cell_categories.tsv.gz", sep="\t", index=False)

    clear = counts[counts["pairing_category"].eq("clear_pair")][META + ["barcode", "cell_id"]]
    heavy_rows = filtered[filtered["chain_role"].eq("heavy")]
    light_rows = filtered[filtered["chain_role"].eq("light")]
    pair_keys = META + ["barcode", "cell_id"]
    # The clear-cell subset is one-to-one by construction; the full chain
    # tables also contain multi-chain barcodes, so global merge validation
    # is inappropriate here. Final pair uniqueness is checked below.
    pairs = clear.merge(heavy_rows, on=pair_keys, how="left", suffixes=("", "_heavy"))
    pairs = pairs.merge(light_rows, on=pair_keys, how="left", suffixes=("_heavy", "_light"))
    pair_columns = pair_keys + [
        "contig_id_heavy", "contig_id_light", "chain_heavy", "chain_light",
        "v_gene_heavy", "j_gene_heavy", "c_gene_heavy", "cdr3_heavy",
        "v_gene_light", "j_gene_light", "c_gene_light", "cdr3_light",
    ]
    pairs = pairs[pair_columns].rename(
        columns={
            "contig_id_heavy": "heavy_contig_id",
            "contig_id_light": "light_contig_id",
            "chain_heavy": "heavy_chain",
            "chain_light": "light_chain",
            "v_gene_heavy": "heavy_v_gene",
            "j_gene_heavy": "heavy_j_gene",
            "c_gene_heavy": "heavy_c_gene",
            "cdr3_heavy": "heavy_cdr3",
            "v_gene_light": "light_v_gene",
            "j_gene_light": "light_j_gene",
            "c_gene_light": "light_c_gene",
            "cdr3_light": "light_cdr3",
        }
    )
    pairs.to_csv(OUT / "pairs.tsv.gz", sep="\t", index=False)

    category_counts = (
        counts.groupby(META + ["pairing_category"], as_index=False)
        .size()
        .pivot_table(index=META, columns="pairing_category", values="size", fill_value=0)
        .reset_index()
    )
    for category in CATEGORIES:
        if category not in category_counts:
            category_counts[category] = 0
    sample_summary = category_counts[META + CATEGORIES].copy()
    sample_summary["n_input_chains"] = sample_summary["geo_sample_id"].map(input_counts)
    filtered_counts = filtered.groupby("geo_sample_id").size()
    sample_summary["n_filtered_chains"] = sample_summary["geo_sample_id"].map(filtered_counts).fillna(0).astype(int)
    sample_summary["n_candidate_barcodes"] = sample_summary[CATEGORIES].sum(axis=1)
    sample_summary = sample_summary[
        META + ["n_input_chains", "n_filtered_chains", "n_candidate_barcodes"] + CATEGORIES
    ]
    sample_summary.to_csv(OUT / "sample_summary.tsv", sep="\t", index=False)

    checks = {
        "34_libraries_present": len(sample_summary) == 34,
        "all_three_flags_true": bool(
            true_flag(filtered, "productive").all()
            and true_flag(filtered, "high_confidence").all()
            and true_flag(filtered, "is_cell").all()
        ),
        "only_IGH_IGK_IGL": bool(filtered["chain"].isin(["IGH", "IGK", "IGL"]).all()),
        "pair_cell_ids_unique": bool(pairs["cell_id"].is_unique),
        "one_heavy_one_light_per_pair": bool(
            pairs["heavy_chain"].eq("IGH").all()
            and pairs["light_chain"].isin(["IGK", "IGL"]).all()
        ),
        "pair_count_matches_clear_cells": len(pairs) == int(counts["pairing_category"].eq("clear_pair").sum()),
        "category_total_matches_candidate_barcodes": int(sample_summary["n_candidate_barcodes"].sum()) == len(counts),
        "input_partition_reconciles": int(sample_summary["n_input_chains"].sum()) >= len(filtered),
    }
    if not all(checks.values()):
        raise AssertionError(checks)

    summary = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "study_id": "GSE287808",
        "scope": "All 34 GEO BCR libraries; blood and nasal kept separate",
        "filters": ["productive == True", "high_confidence == True", "is_cell == True", "chain in IGH/IGK/IGL"],
        "pairing_rule": "Within one GEO library and barcode: exactly one productive IGH contig and exactly one productive IGK/IGL contig",
        "not_applied": ["full_length filter", "V/J/CDR3 completeness filter", "gene-expression cell validation", "doublet removal", "clonal inference", "neutralization inference"],
        "n_libraries": len(sample_summary),
        "n_subjects": int(sample_summary["subject_id"].nunique()),
        "n_input_chains": int(sample_summary["n_input_chains"].sum()),
        "n_filtered_chains": len(filtered),
        "n_candidate_barcodes": len(counts),
        "n_clear_pairs": len(pairs),
        "pairing_categories": {key: int(value) for key, value in counts["pairing_category"].value_counts().items()},
        "by_tissue": {
            tissue: {
                "libraries": int(group["geo_sample_id"].nunique()),
                "filtered_chains": int(group["n_filtered_chains"].sum()),
                "candidate_barcodes": int(group["n_candidate_barcodes"].sum()),
                "clear_pairs": int(group["clear_pair"].sum()),
            }
            for tissue, group in sample_summary.groupby("tissue")
        },
        "validation_checks": checks,
    }
    (OUT / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
