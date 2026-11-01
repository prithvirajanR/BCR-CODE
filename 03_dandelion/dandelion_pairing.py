"""Dandelion constrained pairing, default-allowance arm and support calculations.

Called by comparison/compare_bcr_qc.py on the same eligible contigs as Scirpy.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from bcr_common import flag, pairs, configurations

PARAMS = dict(library_type="ig", productive_only=True, min_umi=1,
              umi_foldchange_cutoff=2, consensus_foldchange_cutoff=5,
              ntop_vdj=1, ntop_vj=1, allow_exceptions=False,
              filter_missing=False, filter_extra=False, filter_ambiguous=False,
              verbose=False)

def selected_rows(checked):
    return checked[~flag(checked["ambiguous"]) & ~flag(checked["extra"])
                   & flag(checked["productive"]) & checked.locus.isin(LOCI)].copy()

def support_table(frame, selected_pairs):
    """Selected chain vs strongest OTHER eligible chain of the same H/L class.

    This custom measure is independent of Dandelion's internal fold-change rule.
    Raw contigs are not collapsed by CDR3, V/J identity or isotype.
    """
    out = pd.DataFrame(index=selected_pairs.index)
    for tag, loci in [("heavy",["IGH"]),("light",["IGK","IGL"])]:
        sub = frame[frame.chain.isin(loci)].copy()
        ranking = sub.sort_values(["umis","reads","contig_id"],ascending=[False,False,True])
        ranking["rank"] = ranking.groupby("barcode").cumcount()
        top = ranking[ranking["rank"].eq(0)].set_index("barcode")
        second = ranking[ranking["rank"].eq(1)].set_index("barcode")
        lookup = sub.set_index("contig_id")
        picked = selected_pairs[f"{tag}_id"]
        selected_umi = picked.map(lookup.umis).astype(float)
        selected_reads = picked.map(lookup.reads).astype(float)
        largest_other = top.umis.reindex(out.index).astype(float)
        is_top = picked.eq(top.contig_id.reindex(out.index))
        largest_other.loc[is_top] = second.umis.reindex(out.index[is_top]).fillna(0).values
        out[f"{tag}_selected_umis"] = selected_umi
        out[f"{tag}_selected_reads"] = selected_reads
        out[f"{tag}_max_other_umis"] = largest_other
        out[f"{tag}_umi_ratio"] = selected_umi / largest_other.replace(0,np.nan)
        out.loc[largest_other.eq(0),f"{tag}_umi_ratio"] = np.inf
        out[f"{tag}_umi_fraction"] = selected_umi / sub.groupby("barcode").umis.sum().reindex(out.index)
        out[f"{tag}_full_length"] = flag(picked.map(lookup.full_length))
        out[f"{tag}_cdr3_aa"] = picked.map(lookup.cdr3)
        out[f"{tag}_c_gene"] = picked.map(lookup.c_gene)
    return out

def run_dandelion(f):
    import dandelion as ddl
    vdj = ddl.read_10x_vdj(f,remove_malformed=True)
    input_airr = vdj.data.copy(deep=True)
    checked = ddl.pp.check_contigs(vdj,**PARAMS)
    q = checked.data.copy(deep=True).reset_index(drop=True)
    chosen = selected_rows(q)
    dp = pairs(chosen,"cell_id","locus","sequence_id")
    pcfg = configurations(chosen,"cell_id","locus")
    support = support_table(f,dp)
    return q, chosen, dp, pcfg, support, input_airr


def run_default_allowances(input_airr, q, cells):
    import dandelion as ddl
    defaults = ddl.pp.check_contigs(ddl.Dandelion(input_airr.copy(deep=True)),
          **(PARAMS | {"ntop_vj":2,"allow_exceptions":True}))
    defaults_df = defaults.data.copy().reset_index(drop=True)
    default_pairs = pairs(selected_rows(defaults_df),"cell_id","locus","sequence_id")
    cells["dandelion_default_exact_pair"] = cells.index.isin(default_pairs.index)
    defaults_count = len(default_pairs)
    flags = defaults_df[["sequence_id","extra","ambiguous"]].rename(
        columns={"extra":"default_extra","ambiguous":"default_ambiguous"})
    q = q.merge(flags,on="sequence_id",how="left",validate="one_to_one")
    return q, defaults_count
