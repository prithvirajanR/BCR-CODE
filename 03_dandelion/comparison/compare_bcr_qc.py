"""Reproducible contig-only comparison for public GSE287808 BCR libraries.

No antigen specificity or biological pairing accuracy is inferred. The baseline
is the rule stated in the conversation; no user-provided GEX whitelist is used.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.metadata
import inspect
import json
import platform
import time
from pathlib import Path
import numpy as np
import pandas as pd

# The numbered folders are presentation stages rather than Python packages.
# Resolve them from this file so the entry point works from any current directory.
import sys
PROJECT_ROOT = Path(__file__).resolve().parents[2]
for module_dir in (PROJECT_ROOT, PROJECT_ROOT / "02_scirpy", PROJECT_ROOT / "03_dandelion"):
    sys.path.insert(0, str(module_dir))

from bcr_common import flag, eligibility, configurations, pairs
from scirpy_pairing import run_scirpy
from dandelion_pairing import PARAMS, run_dandelion, run_default_allowances

def process_sample(row, root, out, run_defaults=True):
    from Bio import SeqIO
    sample = row["sample_id"]
    started = time.time()
    raw = pd.read_csv(root/row["annotations"],low_memory=False)
    if not raw.contig_id.is_unique:
        raise ValueError(f"Duplicate sequence IDs in {sample}")
    f = raw.loc[eligibility(raw)].copy()
    for name in ("umis","reads"):
        f[name] = pd.to_numeric(f[name],errors="raise")
        if f[name].isna().any() or f[name].lt(0).any():
            raise ValueError(f"Missing/negative {name} in {sample}")
    f["original_barcode"] = f.barcode
    f["original_contig_id"] = f.contig_id
    ids = set(f.contig_id)
    seqs = {r.id:str(r.seq) for r in SeqIO.parse(root/row["fasta"],"fasta") if r.id in ids}
    f["sequence"] = f.contig_id.map(seqs)
    if f.sequence.isna().any():
        raise ValueError(f"Eligible sequence missing from FASTA in {sample}")
    f["sequence_sha256"] = f.sequence.map(lambda s:hashlib.sha256(s.encode()).hexdigest())
    f["barcode"] = sample+"::"+f.barcode
    f["contig_id"] = sample+"::"+f.contig_id
    cfg = configurations(f)
    baseline = pairs(f)

    q, chosen, dp, pcfg, support, input_airr = run_dandelion(f)
    sq = run_scirpy(f, out)

    cells = cfg.rename(columns={"H":"original_H","L":"original_L","single_pair":"baseline_strict"}).copy()
    cells = cells.join(baseline.add_prefix("baseline_")).join(dp.add_prefix("dandelion_"))
    cells["dandelion_single_pair"] = cells.index.isin(dp.index)
    cells = cells.join(sq.add_prefix("scirpy_")).join(support)
    cells["scirpy_single_pair"] = cells.scirpy_receptor_type.eq("BCR") & cells.scirpy_chain_pairing.eq("single pair")
    cells["same_pair"] = (cells.baseline_strict & cells.dandelion_single_pair
                          & cells.baseline_heavy_id.eq(cells.dandelion_heavy_id)
                          & cells.baseline_light_id.eq(cells.dandelion_light_id))
    cells["decision"] = np.select(
        [cells.same_pair, cells.baseline_strict & cells.dandelion_single_pair,
         cells.baseline_strict & ~cells.dandelion_single_pair,
         ~cells.baseline_strict & cells.dandelion_single_pair],
        ["core_same_pair","both_pair_changed","baseline_only","dandelion_additional_review"],
        default="no_pair")
    cells["post_H"] = pcfg.H.reindex(cells.index).fillna(0).astype(int)
    cells["post_L"] = pcfg.L.reindex(cells.index).fillna(0).astype(int)
    for threshold in [2,5,10]:
        cells[f"additional_ratio_{threshold}"] = (
            cells.decision.eq("dandelion_additional_review")
            & cells.heavy_umi_ratio.ge(threshold) & cells.light_umi_ratio.ge(threshold)
            & cells.heavy_selected_umis.ge(3) & cells.light_selected_umis.ge(3)
            & cells.heavy_full_length.eq(True) & cells.light_full_length.eq(True))
    cells["additional_ratio_10_fraction_90"] = (cells.additional_ratio_10
               & cells.heavy_umi_fraction.ge(.9) & cells.light_umi_fraction.ge(.9))
    cells["gex_qc_available"] = False
    cells["antigen_binding_status"] = "not_tested_here"
    cells["neutralization_status"] = "not_tested_here"
    for k in ["sample_id","donor_id","tissue","group"]:
        cells[k] = row[k]
    cells["original_barcode"] = cells.index.str.split("::",n=1).str[1]
    # Possible isotype equivalence is deliberately NOT accepted from V/J/CDR3 alone.
    h = f[f.chain.eq("IGH")]
    possible_md = set()
    for cell, group in h.groupby("barcode",sort=False):
        if (len(group)>1 and set(group.c_gene.dropna())=={"IGHM","IGHD"}
            and group.v_gene.nunique(dropna=False)==1 and group.j_gene.nunique(dropna=False)==1
            and group.cdr3_nt.nunique(dropna=False)==1):
            possible_md.add(cell)
    cells["possible_igm_igd_same_vj_junction_unverified"] = cells.index.isin(possible_md)
    exact_dupes = f.duplicated(["barcode","chain","sequence_sha256"],keep=False)
    cells["has_identical_full_contig_duplicates"] = cells.index.isin(f.loc[exact_dupes,"barcode"])

    defaults_count = None
    if run_defaults:
        q, defaults_count = run_default_allowances(input_airr, q, cells)

    # Provenance-first contig audit; raw sequences remain in the public FASTA input.
    raw_audit = f.drop(columns=["sequence"]).rename(columns={"contig_id":"sequence_id"})
    qc_cols = ["sequence_id","extra","ambiguous","umi_count","rearrangement_status"]
    qc_cols += [k for k in ["default_extra","default_ambiguous"] if k in q]
    audit = raw_audit.merge(q[qc_cols],on="sequence_id",how="left",validate="one_to_one")
    audit["dandelion_selected"] = audit.sequence_id.isin(chosen.sequence_id)
    audit["sample_id"] = sample
    audit.to_csv(out/f"{sample}_contigs.csv.gz",index=False)
    cells.index.name = "cell_id"
    cells.to_csv(out/f"{sample}_cells.csv.gz")
    numeric = dict(raw_contigs=len(raw),eligible_contigs=len(f),eligible_cells=len(cfg),
                   baseline_pairs=len(baseline),original_multichain_cells=int(cfg.multiple.sum()),
                   original_orphan_single_chain_cells=int((~cfg.single_pair&~cfg.multiple).sum()),
                   dandelion_pairs=len(dp),core_same_pair=int(cells.same_pair.sum()),
                   baseline_only=int(cells.decision.eq("baseline_only").sum()),
                   additional_pairs=int(cells.decision.eq("dandelion_additional_review").sum()),
                   scirpy_single_pairs=int(cells.scirpy_single_pair.sum()),
                   scirpy_vs_baseline_disagreements=int(cells.scirpy_single_pair.ne(cells.baseline_strict).sum()),
                   dandelion_default_exact_pairs=defaults_count,
                   eligible_not_full_length=int((~flag(f.full_length)).sum()),
                   eligible_missing_junction=int(f.cdr3.fillna("").eq("").sum()),
                   possible_igm_igd_cells=len(possible_md),
                   identical_full_contig_duplicate_cells=int(cells.has_identical_full_contig_duplicates.sum()))
    for name in ["additional_ratio_2","additional_ratio_5","additional_ratio_10","additional_ratio_10_fraction_90"]:
        numeric[name] = int(cells[name].sum())
    result = {k:row[k] for k in ["sample_id","donor_id","tissue","group"]} | numeric
    (out/f"{sample}_summary.json").write_text(json.dumps(result,indent=2))
    print(f"{sample}: baseline={len(baseline)} Dandelion={len(dp)} core={result['core_same_pair']} additional={result['additional_pairs']} ({time.time()-started:.1f}s)",flush=True)
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest",type=Path,default=Path(__file__).parent/"sample_manifest.csv")
    parser.add_argument("--out",type=Path,default=Path(__file__).parent/"results")
    parser.add_argument("--samples",nargs="*")
    parser.add_argument("--skip-defaults",action="store_true")
    args=parser.parse_args()
    import dandelion as ddl
    ddl.set_backend("pandas")
    if importlib.metadata.version("sc-dandelion") != "1.0.1":
        raise RuntimeError("This audited benchmark is pinned to sc-dandelion==1.0.1")
    args.out.mkdir(parents=True,exist_ok=True)
    root=args.manifest.resolve().parent
    manifest=pd.read_csv(args.manifest).fillna("")
    if args.samples:
        manifest=manifest[manifest.sample_id.isin(args.samples)]
    provenance={"python":platform.python_version(),"backend":ddl.get_backend(),
                "packages":{p:importlib.metadata.version(p) for p in ["sc-dandelion","scirpy","pandas","numpy","anndata","airr"]},
                "parameters":PARAMS,"check_contigs_signature":str(inspect.signature(ddl.pp.check_contigs)),
                "gex_whitelist":None,"annotation":"Cell Ranger 6.0.1 calls; no IgBLAST reannotation", 
                "input_eligibility":"is_cell AND high_confidence AND productive AND chain in IGH/IGK/IGL",
                "baseline":"Exactly one eligible IGH contig and exactly one eligible IGK-or-IGL contig",
                "default_arm":"ntop_vj=2, allow_exceptions=True; same other parameters; exact-one pair recounted",
                "scirpy":"Independent 10x CSV reader; index_chains(filter=('productive',)); chain_qc; BCR single pair"}
    (args.out/"run_provenance.json").write_text(json.dumps(provenance,indent=2))
    rows=[]
    for _,row in manifest.iterrows():
        result=process_sample(row.to_dict(),root,args.out,not args.skip_defaults)
        rows.append(result)
        pd.DataFrame(rows).to_csv(args.out/"sample_summary.csv",index=False)
    summary=pd.DataFrame(rows)
    numeric=summary.select_dtypes(include="number").columns
    summary.groupby("tissue")[numeric].sum().to_csv(args.out/"tissue_summary.csv")
    summary.groupby(["group","tissue"])[numeric].sum().to_csv(args.out/"group_tissue_summary.csv")
    print(summary[numeric].sum().to_json(indent=2),flush=True)

if __name__ == "__main__":
    main()
