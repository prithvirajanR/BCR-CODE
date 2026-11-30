#!/usr/bin/env python3
"""Exploratory paired donor-level comparisons of blood and nasal isotype percentages."""
from pathlib import Path
import pandas as pd
from scipy.stats import wilcoxon

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"
df = pd.read_csv(OUT / "blood_nasal_isotype_composition.tsv", sep="\t")
rows = []
for isotype in ["IgM", "IgD", "IgG", "IgA"]:
    col = isotype + " percent"
    wide = df.pivot(index="donor_id", columns="tissue", values=col).dropna()
    blood = wide["Blood"].to_numpy()
    nasal = wide["Nasal"].to_numpy()
    test = wilcoxon(nasal, blood, zero_method="wilcox", alternative="two-sided", method="auto")
    rows.append({"isotype": isotype, "paired_donors": len(wide),
                 "median_blood_percent": pd.Series(blood).median(),
                 "median_nasal_percent": pd.Series(nasal).median(),
                 "median_paired_nasal_minus_blood": pd.Series(nasal-blood).median(),
                 "wilcoxon_statistic": test.statistic, "p_value": test.pvalue})
out = pd.DataFrame(rows)
m = len(out)
order = out.p_value.sort_values().index
adjusted = pd.Series(index=out.index, dtype=float)
running = 0.0
for rank, idx in enumerate(order):
    running = max(running, (m-rank)*out.loc[idx, "p_value"])
    adjusted.loc[idx] = min(running, 1.0)
out["p_value_holm"] = adjusted
out.to_csv(OUT / "paired_tissue_tests.tsv", sep="\t", index=False, float_format="%.6g")
print(out.to_string(index=False))
