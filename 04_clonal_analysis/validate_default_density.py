#!/usr/bin/env python3
"""Validate default-density Change-O assignments and optionally compare with a prior GMM run."""
from argparse import ArgumentParser
from pathlib import Path
import json
import math
import pandas as pd
import numpy as np

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"


def comb2(x):
    return np.sum(x * (x - 1) / 2)


def compare_gmm(df, metrics, reference):
    old = pd.read_csv(
        reference / "results/clone_assignments.tsv.gz", sep="\t",
        usecols=["cell_id", "clone_id"], dtype=str,
    ).rename(columns={"clone_id": "gmm_clone"})
    new = df[["cell_id", "clone_id", "tissue"]].rename(columns={"clone_id": "density_clone"})
    merged = old.merge(new, on="cell_id", validate="one_to_one")
    if len(merged) != len(old) or len(merged) != len(new):
        raise ValueError("The GMM and density assignments must cover the same cells.")
    cont = merged.groupby(["gmm_clone", "density_clone"]).size().to_numpy()
    sum_comb = comb2(cont)
    a = comb2(merged.groupby("gmm_clone").size().to_numpy())
    b = comb2(merged.groupby("density_clone").size().to_numpy())
    total = math.comb(len(merged), 2)
    expected = a * b / total
    ari = (sum_comb - expected) / (0.5 * (a + b) - expected)
    threshold_old = json.loads((reference / "shazam/threshold_details.json").read_text())["threshold"]["value"]
    threshold_new = json.loads((BASE / "shazam_default_density/threshold_details.json").read_text())["threshold"]["value"]
    gmm_groups = merged.groupby("gmm_clone")
    gmm_sizes = gmm_groups.size()
    comparison = {
        "gmm_threshold": threshold_old,
        "default_density_threshold": threshold_new,
        "gmm_metrics": {
            "total_clones": len(gmm_sizes),
            "singleton_clones": int(gmm_sizes.eq(1).sum()),
            "expanded_clones": int(gmm_sizes.gt(1).sum()),
            "cells_in_expanded_clones": int(gmm_sizes[gmm_sizes.gt(1)].sum()),
            "largest_clone_size": int(gmm_sizes.max()),
            "blood_nasal_shared_clones": int(gmm_groups.tissue.nunique().gt(1).sum()),
        },
        "default_density_metrics": metrics,
        "adjusted_rand_index": float(ari),
    }
    (OUT / "comparison_to_gmm.json").write_text(json.dumps(comparison, indent=2) + "\n")
    print(json.dumps(comparison, indent=2))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--gmm-reference", type=Path,
        help="Directory containing the earlier GMM results/ and shazam/ folders.",
    )
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    parts = []
    failed = 0
    for f in sorted((BASE / "changeo_default_density").glob("*/*_clone-pass.tsv")):
        parts.append(pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False))
        fail = f.with_name(f.name.replace("clone-pass", "clone-fail"))
        if fail.exists():
            failed += len(pd.read_csv(fail, sep="\t"))
    df = pd.concat(parts, ignore_index=True)
    assert len(df) == 75250 and failed == 0 and df.cell_id.is_unique
    assert df.clone_id.ne("").all()
    df["clone_id"] = df.donor_id + ":" + df.clone_id
    df["junction_length"] = df.junction.str.len()
    df["v_gene_group"] = df.v_call.str.split(",").str[0].str.split("*").str[0]
    df["j_gene_group"] = df.j_call.str.split(",").str[0].str.split("*").str[0]
    g = df.groupby("clone_id")
    checks = {
        "assigned_cells": len(df), "failed_or_unassigned_cells": failed,
        "duplicate_cell_ids": int(df.cell_id.duplicated().sum()),
        "clones_spanning_multiple_donors": int(g.donor_id.nunique().gt(1).sum()),
        "clones_with_inconsistent_v_gene": int(g.v_gene_group.nunique().gt(1).sum()),
        "clones_with_inconsistent_j_gene": int(g.j_gene_group.nunique().gt(1).sum()),
        "clones_with_inconsistent_junction_length": int(g.junction_length.nunique().gt(1).sum()),
    }
    assert all(v == 0 for k, v in checks.items() if k.startswith(("duplicate", "clones_")))
    sizes = g.size()
    metrics = {
        "total_clones": len(sizes), "singleton_clones": int(sizes.eq(1).sum()),
        "expanded_clones": int(sizes.gt(1).sum()),
        "cells_in_expanded_clones": int(sizes[sizes.gt(1)].sum()),
        "largest_clone_size": int(sizes.max()),
    }
    shared = df.groupby("clone_id").tissue.nunique().gt(1)
    metrics["blood_nasal_shared_clones"] = int(shared.sum())
    df.to_csv(OUT / "clone_assignments.tsv.gz", sep="\t", index=False)
    (OUT / "validation.json").write_text(json.dumps({**checks, **metrics}, indent=2) + "\n")
    print(json.dumps({**checks, **metrics}, indent=2))
    if args.gmm_reference is not None:
        compare_gmm(df, metrics, args.gmm_reference)


if __name__ == "__main__":
    main()
