#!/usr/bin/env python3
"""Donor-aware blood/nasal isotype composition for default-density clone groups."""
from pathlib import Path
import json
import re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"
OUT.mkdir(exist_ok=True)

pairs = pd.read_csv(BASE.parent / "01_our_pairing" / "output" / "pairs.tsv.gz", sep="\t",
                    usecols=["cell_id", "heavy_c_gene"], dtype=str, keep_default_na=False)
clones = pd.read_csv(BASE.parent / "04_clonal_analysis" / "results" / "clone_assignments.tsv.gz", sep="\t",
                     usecols=["cell_id", "clone_id", "donor_id", "tissue"], dtype=str)
df = clones.merge(pairs, on="cell_id", validate="one_to_one")
df["clone_size"] = df.groupby("clone_id")["cell_id"].transform("size")
df["clone_status"] = np.where(df.clone_size.eq(1), "Singleton", "Expanded")
class_map = {"IGHM": "IgM", "IGHD": "IgD", "IGHG1": "IgG", "IGHG2": "IgG",
             "IGHG3": "IgG", "IGHG4": "IgG", "IGHA1": "IgA", "IGHA2": "IgA", "IGHE": "IgE"}
df["isotype"] = df.heavy_c_gene.map(class_map).fillna("Unknown")
classes = ["IgM", "IgD", "IgG", "IgA", "IgE"]

# Long-form subclass audit, retaining all calls.
subclass = df.groupby(["donor_id", "tissue", "heavy_c_gene"]).size().reset_index(name="cells")
subclass.to_csv(OUT / "constant_gene_calls_by_donor_tissue.tsv", sep="\t", index=False)

# Donor/tissue/clone-status counts and percentages among annotated cells only.
counts = df.groupby(["donor_id", "tissue", "clone_status", "isotype"]).size().unstack(fill_value=0)
counts = counts.reindex(columns=classes + ["Unknown"], fill_value=0)
counts["Total cells"] = counts[classes + ["Unknown"]].sum(axis=1)
counts["Annotated cells"] = counts[classes].sum(axis=1)
for c in classes:
    counts[c + " percent"] = counts[c] / counts["Annotated cells"] * 100
counts["Class-switched percent"] = (counts["IgG"] + counts["IgA"] + counts["IgE"]) / counts["Annotated cells"] * 100
counts.reset_index().to_csv(OUT / "isotype_composition_long.tsv", sep="\t", index=False, float_format="%.4f")

main = df.groupby(["donor_id", "tissue", "isotype"]).size().unstack(fill_value=0)
main = main.reindex(columns=classes + ["Unknown"], fill_value=0)
main["Total cells"] = main.sum(axis=1)
main["Annotated cells"] = main[classes].sum(axis=1)
main_pct = main[classes].div(main["Annotated cells"], axis=0) * 100
main_out = main.join(main_pct, rsuffix=" percent")
main_out.reset_index().to_csv(OUT / "blood_nasal_isotype_composition.tsv", sep="\t", index=False, float_format="%.4f")

def donor_key(x):
    m = re.fullmatch(r"Subject_(\d+)", x)
    return (0, int(m.group(1))) if m else (1, int(x.split("C")[1]))
donors = sorted(df.donor_id.unique(), key=donor_key)
colors = {"IgM": "#416F96", "IgD": "#A7ADB4", "IgG": "#D88C3D", "IgA": "#3E8E7E", "IgE": "#8B6BA8"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5,
                     "axes.labelsize": 10.5, "pdf.fonttype": 42, "ps.fonttype": 42})
fig, axes = plt.subplots(1, 2, figsize=(13, 8.8), sharey=True)
y = np.arange(len(donors))[::-1]
for ax, tissue in zip(axes, ["Blood", "Nasal"]):
    left = np.zeros(len(donors))
    for c in classes:
        vals = np.array([main_pct.loc[(d, tissue), c] if (d, tissue) in main_pct.index else 0 for d in donors])
        ax.barh(y, vals, left=left, height=0.67, color=colors[c], label=c, zorder=3)
        left += vals
    ax.set_title(tissue, fontsize=12, fontweight="semibold", pad=7)
    ax.set_xlim(0, 118)
    ax.xaxis.set_major_formatter(PercentFormatter(100))
    ax.set_xlabel("Annotated cells (%)")
    ax.grid(axis="x", color="#E2E5E8", linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    for yi, donor in zip(y, donors):
        n = int(main.loc[(donor, tissue), "Annotated cells"]) if (donor, tissue) in main.index else 0
        ax.text(102, yi, f"n={n:,}", va="center", fontsize=7.8, color="#4B5157")
axes[0].set_yticks(y, donors)
axes[0].set_ylabel("Donor")
handles, labels_ = axes[0].get_legend_handles_labels()
fig.legend(handles, labels_, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 0.015))
fig.subplots_adjust(left=0.10, right=0.985, top=0.94, bottom=0.11, wspace=0.23)
for ext in ["png", "pdf", "svg"]:
    fig.savefig(OUT / f"blood_nasal_isotype_composition.{ext}", dpi=400 if ext == "png" else None, facecolor="white")
plt.close(fig)

# Compact descriptive summaries; no pooled significance claim.
summary_by_tissue = main_pct.groupby("tissue").agg(["median", "min", "max"])
summary_by_tissue.to_csv(OUT / "donor_percentage_ranges.tsv", sep="\t", float_format="%.4f")
stats = {"total_cells": len(df), "annotated_cells": int(df.isotype.ne("Unknown").sum()),
         "unknown_cells": int(df.isotype.eq("Unknown").sum()),
         "unknown_by_tissue": df[df.isotype.eq("Unknown")].groupby("tissue").size().to_dict(),
         "donors": len(donors), "denominator": "Percentages exclude unknown constant-gene calls and are calculated within donor and tissue",
         "median_donor_percentages": {t: main_pct.xs(t, level="tissue").median().to_dict() for t in ["Blood", "Nasal"]}}
(OUT / "isotype_summary.json").write_text(json.dumps(stats, indent=2) + "\n")
print(json.dumps(stats, indent=2))
