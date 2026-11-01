#!/usr/bin/env python3
"""Offline cross-check of the research bundle against the saved local baseline."""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BUNDLE = ROOT / "research_review" / "GSE287808_BCR_analysis"
RESULTS = BUNDLE / "results"

checks: dict[str, bool | int | float] = {}

# The report distributed separately is identical to the bundle README.
checks["report_matches_bundle_readme"] = (
    (ROOT / "GSE287808_BCR_QC_report.md").read_bytes()
    == (BUNDLE / "README.md").read_bytes()
)

# All 68 compressed public inputs are byte-identical between the two runs.
local_manifest = pd.read_csv(ROOT / "source" / "bcr_file_manifest.tsv", sep="\t")
research_downloads = pd.DataFrame(json.loads((BUNDLE / "download_manifest.json").read_text()))
local_inputs = local_manifest[["source_url", "bytes", "sha256"]].rename(columns={"source_url": "url"})
research_inputs = research_downloads[["url", "bytes", "sha256"]]
input_comparison = local_inputs.merge(research_inputs, on="url", suffixes=("_local", "_research"), validate="one_to_one")
checks["input_urls"] = len(input_comparison)
checks["all_68_input_hashes_and_sizes_match"] = bool(
    len(input_comparison) == 68
    and input_comparison.bytes_local.eq(input_comparison.bytes_research).all()
    and input_comparison.sha256_local.eq(input_comparison.sha256_research).all()
)

# Check every compressed audit table can be read to its gzip end marker.
compressed = sorted(RESULTS.glob("*.csv.gz"))
for path in compressed:
    with gzip.open(path, "rb") as handle:
        while handle.read(1024 * 1024):
            pass
checks["gzip_tables_checked"] = len(compressed)
checks["all_gzip_tables_complete"] = True

# Compare exact cell and contig identities, not only counts.
ours = pd.read_csv(
    ROOT / "output" / "pairs.tsv.gz",
    sep="\t",
    usecols=["cell_id", "heavy_contig_id", "light_contig_id"],
)
ours["cell_id"] = ours.cell_id.str.replace(":", "::", n=1)
ours["heavy_contig_id"] = ours.cell_id.str.split("::").str[0] + "::" + ours.heavy_contig_id
ours["light_contig_id"] = ours.cell_id.str.split("::").str[0] + "::" + ours.light_contig_id
core = pd.read_csv(
    RESULTS / "core_pairs.csv.gz",
    usecols=["cell_id", "baseline_heavy_id", "baseline_light_id", "dandelion_heavy_id", "dandelion_light_id", "decision"],
)
core = core.rename(columns={"baseline_heavy_id": "heavy_contig_id", "baseline_light_id": "light_contig_id"})
key = ["cell_id", "heavy_contig_id", "light_contig_id"]
ours_keys = set(map(tuple, ours[key].itertuples(index=False, name=None)))
core_keys = set(map(tuple, core[key].itertuples(index=False, name=None)))
checks["our_pairs"] = len(ours)
checks["research_core_pairs"] = len(core)
checks["exact_pair_triples_match"] = ours_keys == core_keys
checks["pair_cells_unique_in_both"] = bool(ours.cell_id.is_unique and core.cell_id.is_unique)
checks["core_dandelion_ids_equal_baseline"] = bool(
    core.heavy_contig_id.eq(core.dandelion_heavy_id).all()
    and core.light_contig_id.eq(core.dandelion_light_id).all()
    and core.decision.eq("core_same_pair").all()
)

# Compare library-level totals against our independently generated summary.
our_summary = pd.read_csv(ROOT / "output" / "sample_summary.tsv", sep="\t")
research_summary = pd.read_csv(RESULTS / "sample_summary.csv")
summary_comparison = our_summary.merge(
    research_summary, left_on="geo_sample_id", right_on="sample_id", validate="one_to_one"
)
checks["sample_rows_compared"] = len(summary_comparison)
checks["all_library_counts_match"] = bool(
    len(summary_comparison) == 34
    and summary_comparison.n_input_chains.eq(summary_comparison.raw_contigs).all()
    and summary_comparison.n_filtered_chains.eq(summary_comparison.eligible_contigs).all()
    and summary_comparison.n_candidate_barcodes.eq(summary_comparison.eligible_cells).all()
    and summary_comparison.clear_pair.eq(summary_comparison.baseline_pairs).all()
)

additional = pd.read_csv(RESULTS / "additional_pairs_for_review.csv.gz", low_memory=False)
dominant = pd.read_csv(RESULTS / "count_dominant_pairs_for_review.csv.gz", low_memory=False)
checks["additional_pairs"] = len(additional)
checks["additional_cells_unique_and_disjoint_from_core"] = bool(
    additional.cell_id.is_unique and not set(additional.cell_id).intersection(core.cell_id)
)
checks["count_dominant_pairs"] = len(dominant)
checks["count_dominant_is_subset_of_additional"] = set(dominant.cell_id).issubset(set(additional.cell_id))

# Independently recompute count-support metrics from the per-library contig audits.
contigs = pd.concat(
    [
        pd.read_csv(path, usecols=["sequence_id", "barcode", "chain", "umis", "full_length"])
        for path in sorted(RESULTS.glob("GSM*_contigs.csv.gz"))
    ],
    ignore_index=True,
)
by_sequence = contigs.set_index("sequence_id")
recomputed = additional[["cell_id", "dandelion_heavy_id", "dandelion_light_id"]].copy().set_index("cell_id")
for side, loci in [("heavy", ["IGH"]), ("light", ["IGK", "IGL"])]:
    subset = contigs[contigs.chain.isin(loci)]
    selected = recomputed[f"dandelion_{side}_id"]
    selected_umi = selected.map(by_sequence.umis).astype(float)
    total_umi = subset.groupby("barcode").umis.sum().reindex(recomputed.index)
    other = subset[subset.sequence_id.ne(selected.reindex(subset.barcode).to_numpy())]
    max_other = other.groupby("barcode").umis.max().reindex(recomputed.index).fillna(0)
    ratio = selected_umi / max_other.replace(0, np.nan)
    ratio[max_other.eq(0)] = np.inf
    fraction = selected_umi / total_umi
    checks[f"{side}_ratios_reproduce"] = bool(
        np.allclose(ratio, additional.set_index("cell_id")[f"{side}_umi_ratio"], equal_nan=True)
    )
    checks[f"{side}_fractions_reproduce"] = bool(
        np.allclose(fraction, additional.set_index("cell_id")[f"{side}_umi_fraction"], equal_nan=True)
    )

# Verify that the saved script is the one named in the validation record.
validation = json.loads((RESULTS / "validation.json").read_text())
script_hash = hashlib.sha256((BUNDLE / "compare_bcr_qc.py").read_bytes()).hexdigest()
checks["script_hash_matches_validation"] = script_hash == validation["script_sha256"]
checks["supplied_validation_passed"] = bool(validation["all_checks_passed"])

boolean_checks = {key: value for key, value in checks.items() if isinstance(value, bool)}
checks["all_boolean_checks_passed"] = all(boolean_checks.values())
out = ROOT / "research_review" / "independent_audit.json"
out.write_text(json.dumps(checks, indent=2) + "\n")
print(json.dumps(checks, indent=2))
if not checks["all_boolean_checks_passed"]:
    raise SystemExit(1)
