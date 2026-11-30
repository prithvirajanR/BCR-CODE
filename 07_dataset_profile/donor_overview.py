#!/usr/bin/env python3
"""Donor-level profile of the strict-pair cells used for clonal analysis."""
from pathlib import Path
import json
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

BASE = Path(__file__).resolve().parent
DATA = BASE.parent / "04_clonal_analysis" / "input" / "clonal_input.tsv.gz"
OUT = BASE / "results"
OUT.mkdir(exist_ok=True)
cols = ["cell_id", "donor_id", "sample_id", "tissue"]
df = pd.read_csv(DATA, sep="\t", usecols=cols)
assert len(df) == 75250 and df["cell_id"].is_unique

counts = df.pivot_table(index="donor_id", columns="tissue", values="cell_id", aggfunc="count", fill_value=0)
for tissue in ["Blood", "Nasal"]:
    if tissue not in counts:
        counts[tissue] = 0
counts["Total cells"] = counts["Blood"] + counts["Nasal"]
counts["Percentage of dataset"] = counts["Total cells"] / len(df) * 100
counts["Samples"] = df.groupby("donor_id")["sample_id"].nunique()
counts["Blood percentage within donor"] = counts["Blood"] / counts["Total cells"] * 100
counts["Nasal percentage within donor"] = counts["Nasal"] / counts["Total cells"] * 100
counts = counts.sort_values("Total cells", ascending=True)
summary = counts.reset_index().rename(columns={"donor_id": "Donor", "Blood": "Blood cells", "Nasal": "Nasal cells"})
summary = summary[["Donor", "Total cells", "Percentage of dataset", "Blood cells", "Nasal cells",
                   "Blood percentage within donor", "Nasal percentage within donor", "Samples"]]
summary.to_csv(OUT / "donor_overview.tsv", sep="\t", index=False, float_format="%.3f")
summary.to_csv(OUT / "donor_overview.csv", index=False, float_format="%.3f")

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10.5, "axes.titlesize": 17,
    "axes.labelsize": 11.5, "xtick.labelsize": 10, "ytick.labelsize": 10.5,
    "legend.fontsize": 10.5, "pdf.fonttype": 42, "ps.fonttype": 42,
})
fig, ax = plt.subplots(figsize=(10.2, 8.4))
y = range(len(counts))
blood = counts["Blood"].to_numpy()
nasal = counts["Nasal"].to_numpy()
total = counts["Total cells"].to_numpy()
colors = {"Blood": "#35618F", "Nasal": "#D48A3A"}
ax.barh(y, blood, color=colors["Blood"], height=0.68, label="Blood", zorder=3)
ax.barh(y, nasal, left=blood, color=colors["Nasal"], height=0.68, label="Nasal", zorder=3)
ax.set_yticks(list(y), counts.index)
ax.set_xlim(0, max(total) * 1.20)
ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{int(x):,}"))
ax.set_xlabel("Strict heavy–light paired cells")
ax.set_ylabel("Donor")
ax.xaxis.grid(True, color="#D9DDE2", linewidth=0.7, zorder=0)
ax.set_axisbelow(True)
for spine in ["top", "right", "left"]:
    ax.spines[spine].set_visible(False)
ax.spines["bottom"].set_color("#858585")
ax.tick_params(axis="y", length=0, pad=7)
ax.tick_params(axis="x", colors="#444444")
for i, value in enumerate(total):
    ax.text(value + max(total) * 0.012, i, f"{value:,}", va="center", ha="left",
            fontsize=9.5, color="#333333")
ax.legend(loc="lower right", frameon=False, ncol=2, title="Tissue", title_fontsize=10.5)
fig.subplots_adjust(left=0.14, right=0.97, top=0.98, bottom=0.09)
fig.savefig(OUT / "donor_contribution.png", dpi=400, facecolor="white")
fig.savefig(OUT / "donor_contribution.pdf", facecolor="white")
fig.savefig(OUT / "donor_contribution.svg", facecolor="white")
plt.close(fig)

stats = {
    "donors": len(counts), "total_cells": len(df),
    "median_cells_per_donor": float(counts["Total cells"].median()),
    "minimum_cells_per_donor": int(total.min()),
    "maximum_cells_per_donor": int(total.max()),
    "largest_donor": counts["Total cells"].idxmax(),
    "largest_donor_percentage": float(counts["Percentage of dataset"].max()),
    "top_three_donor_percentage": float(counts["Percentage of dataset"].nlargest(3).sum()),
    "blood_cells": int(counts["Blood"].sum()), "nasal_cells": int(counts["Nasal"].sum()),
}
(OUT / "donor_overview_summary.json").write_text(json.dumps(stats, indent=2) + "\n")
print(json.dumps(stats, indent=2))
