#!/usr/bin/env python3
"""Prepare donor-aware heavy-chain AIRR input from the strict pairs."""
from pathlib import Path
import json
import re
import pandas as pd

BASE = Path(__file__).resolve().parent
SOURCE = BASE.parent / "01_our_pairing" / "output"
OUT = BASE / "input"
OUT.mkdir(exist_ok=True)
(OUT / "by_donor").mkdir(exist_ok=True)

pairs = pd.read_csv(SOURCE / "pairs.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
assert len(pairs) == 75250, len(pairs)
assert pairs["cell_id"].is_unique
# Cell Ranger contig IDs are only unique within a sample, so always join with cell_id too.
pair_keys = set(zip(pairs["cell_id"], pairs["heavy_contig_id"]))
selected_light_keys = set(zip(pairs["cell_id"], pairs["light_contig_id"]))

cols = ["geo_sample_id", "subject_id", "tissue", "barcode", "contig_id", "chain",
        "v_gene", "d_gene", "j_gene", "c_gene", "productive", "cdr3", "cdr3_nt",
        "reads", "umis", "cell_id", "sequence_id", "chain_role"]
chunks = []
light_counts = {}
for chunk in pd.read_csv(SOURCE / "filtered_chains.tsv.gz", sep="\t", usecols=cols,
                         dtype=str, keep_default_na=False, chunksize=100000):
    keys = list(zip(chunk["cell_id"], chunk["contig_id"]))
    heavy = chunk[[key in pair_keys for key in keys]]
    chunks.append(heavy)
    extra = chunk[(chunk["chain_role"] == "light") &
                  pd.Series([key not in selected_light_keys for key in keys], index=chunk.index)]
    for cell, count in extra.groupby("cell_id").size().items():
        light_counts[cell] = light_counts.get(cell, 0) + int(count)
heavy = pd.concat(chunks, ignore_index=True)
assert len(heavy) == len(pairs), (len(heavy), len(pairs))
assert not heavy.duplicated(["cell_id", "contig_id"]).any()

m = pairs[["cell_id", "heavy_contig_id", "light_contig_id"]].merge(
    heavy, left_on=["cell_id", "heavy_contig_id"], right_on=["cell_id", "contig_id"],
    how="left", validate="one_to_one")
assert len(m) == 75250 and m["sequence_id"].notna().all()

df = pd.DataFrame({
    "sequence_id": m["sequence_id"],
    "cell_id": m["cell_id"],
    "locus": "IGH",
    "productive": m["productive"].str.lower().map({"true": True, "false": False}),
    "v_call": m["v_gene"],
    "d_call": m["d_gene"],
    "j_call": m["j_gene"],
    "junction": m["cdr3_nt"].str.upper(),
    "junction_aa": m["cdr3"],
    "donor_id": m["subject_id"],
    "sample_id": m["geo_sample_id"],
    "tissue": m["tissue"],
    "barcode": m["barcode"],
    "consensus_count": pd.to_numeric(m["reads"], errors="coerce").fillna(0).astype(int),
    "umi_count": pd.to_numeric(m["umis"], errors="coerce").fillna(0).astype(int),
    "heavy_contig_id": m["heavy_contig_id"],
    "selected_light_contig_id": m["light_contig_id"],
    "other_light_chain_records": m["cell_id"].map(light_counts).fillna(0).astype(int),
})
assert len(df) == 75250 and df["cell_id"].is_unique and df["sequence_id"].is_unique

junction = df["junction"]
reasons = pd.DataFrame({
    "missing_v_call": df["v_call"].eq(""),
    "missing_j_call": df["j_call"].eq(""),
    "missing_junction": junction.eq(""),
    "nonproductive_or_unknown": df["productive"].ne(True),
    "non_acgt_in_junction": junction.str.contains(r"[^ACGT]", regex=True, na=False),
    "junction_length_not_multiple_of_3": junction.str.len().mod(3).ne(0),
})
df["exclusion_reason"] = reasons.apply(lambda r: ";".join(r.index[r]), axis=1)
valid = df[df["exclusion_reason"] == ""].copy()
excluded = df[df["exclusion_reason"] != ""].copy()

df.to_csv(OUT / "all_strict_pairs_airr.tsv.gz", sep="\t", index=False)
valid.to_csv(OUT / "clonal_input.tsv.gz", sep="\t", index=False)
excluded.to_csv(OUT / "excluded_records.tsv.gz", sep="\t", index=False)
for donor, part in valid.groupby("donor_id", sort=True):
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", donor)
    part.to_csv(OUT / "by_donor" / f"{safe}.tsv", sep="\t", index=False)

summary = {
    "strict_pair_cells": len(df),
    "clonal_input_cells": len(valid),
    "excluded_cells": len(excluded),
    "exclusion_reasons": {col: int(reasons[col].sum()) for col in reasons},
    "donors": valid.groupby("donor_id").size().to_dict(),
    "tissues": valid.groupby("tissue").size().to_dict(),
    "cells_with_other_light_chain_records": int(df["other_light_chain_records"].gt(0).sum()),
    "other_light_chain_records_total": int(df["other_light_chain_records"].sum()),
    "productive_values_in_source": m["productive"].value_counts(dropna=False).to_dict(),
}
(OUT / "input_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
