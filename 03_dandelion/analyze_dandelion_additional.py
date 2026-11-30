#!/usr/bin/env python3
"""Trace Dandelion additional pairs using saved cell and contig audits only."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "comparison" / "results"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

CELL_COLS = [
    "cell_id", "sample_id", "donor_id", "tissue", "configuration",
    "original_H", "original_L", "post_H", "post_L", "decision",
    "dandelion_heavy_id", "dandelion_light_id",
    "heavy_selected_umis", "heavy_max_other_umis", "heavy_umi_ratio", "heavy_umi_fraction",
    "light_selected_umis", "light_max_other_umis", "light_umi_ratio", "light_umi_fraction",
    "additional_ratio_2", "additional_ratio_5", "additional_ratio_10",
    "additional_ratio_10_fraction_90",
]
CONTIG_COLS = [
    "sequence_id", "barcode", "chain", "umis", "reads", "v_gene", "j_gene", "c_gene",
    "extra", "ambiguous", "dandelion_selected", "full_length", "productive",
]

cells = pd.concat(
    [pd.read_csv(path, usecols=CELL_COLS) for path in sorted(RESULTS.glob("GSM*_cells.csv.gz"))],
    ignore_index=True,
)
additional = cells[cells.decision.eq("dandelion_additional_review")].copy()
assert len(additional) == 22832
assert additional.post_H.eq(1).all() and additional.post_L.eq(1).all()
assert additional.original_H.ge(1).all() and additional.original_L.ge(1).all()
assert (additional.original_H.gt(1) | additional.original_L.gt(1)).all()

configuration_totals = additional.groupby("configuration").size().rename("additional_pairs").reset_index()
configuration_totals["percent"] = 100 * configuration_totals.additional_pairs / len(additional)
configuration_totals.to_csv(OUT / "additional_by_original_configuration.csv", index=False)

multi_with_both = cells[cells.original_H.ge(1) & cells.original_L.ge(1) & (cells.original_H.gt(1) | cells.original_L.gt(1))]
assert len(multi_with_both) == 23569
remaining_multi = multi_with_both.decision.eq("no_pair").sum()
assert remaining_multi == 737

support = {
    "additional_pairs": len(additional),
    "original_multichain_with_both_classes": len(multi_with_both),
    "additional_as_percent_of_multichain_with_both": 100 * len(additional) / len(multi_with_both),
    "multichain_with_both_still_no_pair": int(remaining_multi),
    "selected_heavy_below_strongest_competitor": int(additional.heavy_umi_ratio.lt(1).sum()),
    "selected_light_below_strongest_competitor": int(additional.light_umi_ratio.lt(1).sum()),
    "heavy_exact_umi_tie": int(additional.heavy_umi_ratio.eq(1).sum()),
    "light_exact_umi_tie": int(additional.light_umi_ratio.eq(1).sum()),
    "either_side_below_twofold": int((additional.heavy_umi_ratio.lt(2) | additional.light_umi_ratio.lt(2)).sum()),
    "both_sides_at_least_twofold_and_min_umi3": int(additional.additional_ratio_2.sum()),
    "both_sides_at_least_fivefold_and_min_umi3": int(additional.additional_ratio_5.sum()),
    "both_sides_at_least_tenfold_and_min_umi3": int(additional.additional_ratio_10.sum()),
    "ratio10_fraction90": int(additional.additional_ratio_10_fraction_90.sum()),
    "heavy_selected_umis_median": float(additional.heavy_selected_umis.median()),
    "light_selected_umis_median": float(additional.light_selected_umis.median()),
}

# Keep only contigs from additional cells and identify selected versus rejected alternatives.
selected_ids = set(additional.dandelion_heavy_id) | set(additional.dandelion_light_id)
additional_ids = set(additional.cell_id)
contig_parts = []
for path in sorted(RESULTS.glob("GSM*_contigs.csv.gz")):
    part = pd.read_csv(path, usecols=CONTIG_COLS)
    contig_parts.append(part[part.barcode.isin(additional_ids)])
contigs = pd.concat(contig_parts, ignore_index=True)
for column in ["extra", "ambiguous"]:
    contigs[column] = contigs[column].astype(str).str.strip().str.lower().isin(["true", "t"])
contigs["side"] = np.where(contigs.chain.eq("IGH"), "heavy", "light")
contigs["selected_in_final_pair"] = contigs.sequence_id.isin(selected_ids)
assert contigs.selected_in_final_pair.sum() == 2 * len(additional)
assert contigs.groupby("barcode").selected_in_final_pair.sum().eq(2).all()

rejected = contigs[~contigs.selected_in_final_pair].copy()
rejected["flag_category"] = np.select(
    [rejected.extra & rejected.ambiguous, rejected.extra, rejected.ambiguous],
    ["extra_and_ambiguous", "extra_only", "ambiguous_only"],
    default="neither_flag",
)
flag_counts = rejected.groupby(["side", "flag_category"]).size().rename("rejected_contigs").reset_index()
flag_counts.to_csv(OUT / "rejected_contig_flags.csv", index=False)
assert not rejected.flag_category.eq("neither_flag").any()
support["rejected_alternative_contigs"] = len(rejected)
support["rejected_flagged_extra"] = int(rejected.extra.sum())
support["rejected_flagged_ambiguous"] = int(rejected.ambiguous.sum())
support["selected_contigs_flagged_extra_or_ambiguous"] = int(
    (contigs.loc[contigs.selected_in_final_pair, "extra"] | contigs.loc[contigs.selected_in_final_pair, "ambiguous"]).sum()
)

# Choose real, traceable examples: common configurations plus a tied competitor case.
examples = []
example_reasons = []
for config in ["1H_multiL", "multiH_1L", "multiH_multiL"]:
    candidates = additional[additional.configuration.eq(config)].sort_values(
        ["light_umi_ratio" if config == "1H_multiL" else "heavy_umi_ratio", "cell_id"]
    )
    # Use a middle-support example rather than an extreme outlier.
    row = candidates.iloc[len(candidates) // 2]
    examples.append(row)
    example_reasons.append(f"representative_{config}")
tied = additional[additional.light_umi_ratio.eq(1) | additional.heavy_umi_ratio.eq(1)].sort_values("cell_id")
if len(tied):
    examples.append(tied.iloc[0])
    example_reasons.append("exact_umi_tie_example")
example_cells = pd.DataFrame(examples)
example_cells.insert(0, "example_reason", example_reasons)
example_cells.to_csv(OUT / "example_cells.csv", index=False)
example_contigs = contigs[contigs.barcode.isin(example_cells.cell_id)].copy()
example_contigs = example_contigs.merge(example_cells[["cell_id", "example_reason"]], left_on="barcode", right_on="cell_id")
example_contigs = example_contigs.drop(columns="cell_id").sort_values(["example_reason", "barcode", "side", "umis"], ascending=[True, True, True, False])
example_contigs.to_csv(OUT / "example_contigs.csv", index=False)

support["all_additional_had_multiple_heavy_or_light"] = True
support["all_additional_have_exactly_one_selected_heavy_and_light"] = True
support["all_rejected_alternatives_have_extra_or_ambiguous_flag"] = True
(OUT / "summary.json").write_text(json.dumps(support, indent=2) + "\n")
print(json.dumps(support, indent=2))
print("\nBy original configuration:")
print(configuration_totals.to_string(index=False))
print("\nExample cells:")
print(example_cells[["example_reason", "cell_id", "configuration", "original_H", "original_L", "heavy_umi_ratio", "light_umi_ratio"]].to_string(index=False))
