#!/usr/bin/env python3
"""CDR3 length distributions and exact amino-acid sequence sharing."""
from pathlib import Path
import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"
OUT.mkdir(exist_ok=True)

pairs = pd.read_csv(BASE.parent / "01_our_pairing" / "output" / "pairs.tsv.gz", sep="\t",
                    usecols=["cell_id", "heavy_cdr3", "light_cdr3"], dtype=str, keep_default_na=False)
clones = pd.read_csv(BASE.parent / "04_clonal_analysis" / "results" / "clone_assignments.tsv.gz", sep="\t",
                     usecols=["cell_id", "clone_id", "donor_id", "tissue"], dtype=str)
df = clones.merge(pairs, on="cell_id", validate="one_to_one")
df["heavy_length"] = df.heavy_cdr3.str.len()
df["light_length"] = df.light_cdr3.str.len()
df["paired_cdr3"] = df.heavy_cdr3 + "|" + df.light_cdr3
assert len(df) == 75250 and df.heavy_cdr3.ne("").all() and df.light_cdr3.ne("").all()

# Length frequency tables and donor/tissue summaries.
freq = []
for chain in ["heavy", "light"]:
    for tissue in ["Blood", "Nasal"]:
        values = df.loc[df.tissue.eq(tissue), chain + "_length"].value_counts().sort_index()
        for length, n in values.items():
            freq.append({"chain": chain, "tissue": tissue, "length_aa": length,
                         "cells": n, "percentage": n / values.sum() * 100})
pd.DataFrame(freq).to_csv(OUT / "cdr3_length_frequencies.tsv", sep="\t", index=False, float_format="%.5f")
donor_freq = []
for (chain, donor, tissue), part in df.melt(id_vars=["donor_id", "tissue"], value_vars=["heavy_length", "light_length"], var_name="chain").groupby(["chain", "donor_id", "tissue"]):
    counts = part.value.value_counts().sort_index()
    for length, n in counts.items():
        donor_freq.append({"chain": chain.replace("_length", ""), "donor_id": donor,
                           "tissue": tissue, "length_aa": length, "cells": n,
                           "percentage": n / counts.sum() * 100})
donor_freq = pd.DataFrame(donor_freq)
donor_freq.to_csv(OUT / "cdr3_length_frequencies_by_donor.tsv", sep="\t", index=False, float_format="%.5f")
donor_curve = donor_freq.groupby(["chain", "tissue", "length_aa"]).percentage.agg(
    median="median", q25=lambda x: x.quantile(.25), q75=lambda x: x.quantile(.75)).reset_index()
length_summary = df.groupby(["donor_id", "tissue"]).agg(
    cells=("cell_id", "size"), heavy_median=("heavy_length", "median"),
    heavy_q25=("heavy_length", lambda x: x.quantile(.25)), heavy_q75=("heavy_length", lambda x: x.quantile(.75)),
    light_median=("light_length", "median"), light_q25=("light_length", lambda x: x.quantile(.25)),
    light_q75=("light_length", lambda x: x.quantile(.75))).reset_index()
length_summary.to_csv(OUT / "cdr3_length_by_donor_tissue.tsv", sep="\t", index=False, float_format="%.3f")

# Exact AA sharing, explicitly distinguishing cells from donor-collapsed sequences.
sharing_tables = {}
metrics = {}
for name, column in [("heavy", "heavy_cdr3"), ("light", "light_cdr3"), ("paired", "paired_cdr3")]:
    g = df.groupby(column)
    table = g.agg(cells=("cell_id", "size"), donors=("donor_id", "nunique"),
                  donor_ids=("donor_id", lambda x: ";".join(sorted(set(x)))),
                  tissues=("tissue", lambda x: ";".join(sorted(set(x)))),
                  clones=("clone_id", "nunique")).reset_index().rename(columns={column: "cdr3_aa"})
    table = table.sort_values(["donors", "cells"], ascending=[False, False])
    table.to_csv(OUT / f"exact_{name}_cdr3_sharing.tsv.gz", sep="\t", index=False)
    sharing_tables[name] = table
    metrics[name] = {
        "unique_aa_sequences": len(table),
        "sequences_in_multiple_cells": int(table.cells.gt(1).sum()),
        "sequences_in_multiple_donors": int(table.donors.gt(1).sum()),
        "donor_sequence_combinations": int(df[[column, "donor_id"]].drop_duplicates().shape[0]),
        "maximum_donors_per_sequence": int(table.donors.max()),
    }

# Public-sequence candidates are counted once per donor, not weighted by expansion.
public = []
for name, column in [("heavy", "heavy_cdr3"), ("light", "light_cdr3"), ("paired", "paired_cdr3")]:
    table = sharing_tables[name]
    for k in [2, 3, 4, 5]:
        public.append({"cdr3_type": name, "minimum_donors": k,
                       "sequences": int(table.donors.ge(k).sum())})
pd.DataFrame(public).to_csv(OUT / "cross_donor_sharing_counts.tsv", sep="\t", index=False)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.labelsize": 11, "pdf.fonttype": 42, "ps.fonttype": 42})
colors = {"Blood": "#35618F", "Nasal": "#D48A3A"}
fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5))
for ax, chain, title in zip(axes, ["heavy", "light"], ["Heavy-chain CDR3", "Light-chain CDR3"]):
    for tissue in ["Blood", "Nasal"]:
        x = donor_curve[(donor_curve.chain == chain) & (donor_curve.tissue == tissue)]
        ax.fill_between(x.length_aa, x.q25, x.q75, color=colors[tissue], alpha=.16, linewidth=0)
        ax.plot(x.length_aa, x["median"], marker="o", markersize=3.2, linewidth=1.6,
                color=colors[tissue], label=tissue)
    ax.set_title(title, fontsize=12, fontweight="semibold")
    ax.set_xlabel("CDR3 length (amino acids)")
    ax.set_ylabel("Median donor percentage (IQR)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#E2E5E8", linewidth=.6)
    ax.set_axisbelow(True)
    ax.yaxis.set_major_formatter(PercentFormatter(100))
axes[0].legend(frameon=False)
fig.subplots_adjust(left=.08, right=.985, top=.88, bottom=.15, wspace=.26)
for ext in ["png", "pdf", "svg"]:
    fig.savefig(OUT / f"cdr3_length_distributions.{ext}", dpi=400 if ext == "png" else None, facecolor="white")
plt.close(fig)

fig, ax = plt.subplots(figsize=(7.2, 4.5))
labels = ["Heavy CDR3", "Light CDR3", "Paired heavy + light"]
values = [metrics[x]["sequences_in_multiple_donors"] for x in ["heavy", "light", "paired"]]
ax.bar(labels, values, color=["#416F96", "#4D8C8A", "#D88C3D"], width=.62, zorder=3)
ax.set_ylabel("Exact amino-acid sequences\nobserved in ≥2 donors")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#E2E5E8", linewidth=.6, zorder=0)
ax.set_axisbelow(True)
for i, v in enumerate(values):
    ax.text(i, v + max(values)*.015, f"{v:,}", ha="center", fontsize=10)
ax.set_ylim(0, max(values)*1.12)
fig.subplots_adjust(left=.16, right=.97, top=.95, bottom=.17)
for ext in ["png", "pdf", "svg"]:
    fig.savefig(OUT / f"cdr3_cross_donor_sharing.{ext}", dpi=400 if ext == "png" else None, facecolor="white")
plt.close(fig)

(OUT / "cdr3_summary.json").write_text(json.dumps(metrics, indent=2) + "\n")
print(json.dumps(metrics, indent=2))
