"""Scirpy validation on the identical eligible CSV rows used by our rule.

Called by 03_dandelion/comparison/compare_bcr_qc.py.
"""

def run_scirpy(f, out):
    import scirpy as ir
    # Independent reader and chain_qc, from the identical eligible CSV rows.
    scirpy_input = out / "temporary_eligible_contigs.csv"
    f.drop(columns=["sequence","sequence_sha256"],errors="ignore").to_csv(scirpy_input,index=False)
    sc = ir.io.read_10x_vdj(scirpy_input,filtered=False)
    # Harmonized: the baseline did not impose an additional junction-AA filter.
    ir.pp.index_chains(sc,filter=("productive",))
    ir.tl.chain_qc(sc)
    sq = sc.obs[["receptor_type","receptor_subtype","chain_pairing"]].copy()
    scirpy_input.unlink()
    return sq
