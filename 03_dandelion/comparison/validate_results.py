"""Validate completed sample/cell/contig audits and assemble review tables."""
from pathlib import Path
import hashlib
import json
from datetime import datetime, timezone
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
OUT=ROOT/"results"

def main():
    manifest=pd.read_csv(ROOT/"sample_manifest.csv")
    summary=pd.read_csv(OUT/"sample_summary.csv").set_index("sample_id")
    assert len(summary)==34 and summary.index.is_unique
    assert set(summary.index)==set(manifest.sample_id)
    cells_all=[]
    validations=[]
    for sample,row in summary.iterrows():
        cells=pd.read_csv(OUT/f"{sample}_cells.csv.gz",low_memory=False).set_index("cell_id")
        contigs=pd.read_csv(OUT/f"{sample}_contigs.csv.gz",low_memory=False)
        assert cells.index.is_unique and contigs.sequence_id.is_unique
        assert len(cells)==row.eligible_cells and len(contigs)==row.eligible_contigs
        assert set(cells.index)==set(contigs.barcode)
        assert contigs[["extra","ambiguous","default_extra","default_ambiguous"]].notna().all().all()
        assert cells.scirpy_chain_pairing.notna().all()
        assert cells.baseline_strict.sum()==row.baseline_pairs
        assert cells.same_pair.sum()==row.core_same_pair
        assert cells.dandelion_single_pair.sum()==row.dandelion_pairs
        assert cells.scirpy_single_pair.sum()==row.scirpy_single_pairs
        assert cells.dandelion_default_exact_pair.sum()==row.dandelion_default_exact_pairs
        assert cells.decision.eq("both_pair_changed").sum()==0
        assert row.baseline_pairs==row.core_same_pair+row.baseline_only
        assert row.dandelion_pairs==row.core_same_pair+row.additional_pairs
        assert ((cells.post_H==1)&(cells.post_L==1)).equals(cells.dandelion_single_pair)
        assert not (cells.additional_ratio_10 & ~cells.additional_ratio_5).any()
        assert not (cells.additional_ratio_5 & ~cells.additional_ratio_2).any()
        assert not (cells.additional_ratio_10_fraction_90 & ~cells.additional_ratio_10).any()
        by_id=contigs.set_index("sequence_id")
        paired=cells[cells.dandelion_single_pair]
        for side,allowed in [("heavy",["IGH"]),("light",["IGK","IGL"])]:
            picked=by_id.loc[paired[f"dandelion_{side}_id"]]
            assert np.array_equal(picked.barcode.to_numpy(),paired.index.to_numpy())
            assert picked.chain.isin(allowed).all()
            assert picked.dandelion_selected.all()
            assert np.array_equal(picked.umis.to_numpy(),paired[f"{side}_selected_umis"].to_numpy())
        validations.append({"sample_id":sample,"checks":"passed","umi_changes":int(contigs.umis.ne(contigs.umi_count).sum())})
        cells_all.append(cells)
    cells=pd.concat(cells_all)
    assert cells.index.is_unique
    assert len(cells)==summary.eligible_cells.sum()
    for flag in ["additional_ratio_2","additional_ratio_5","additional_ratio_10","additional_ratio_10_fraction_90"]:
        assert int(cells[flag].sum())==int(summary[flag].sum())
    cells[cells.same_pair].to_csv(OUT/"core_pairs.csv.gz")
    additional=cells[cells.decision.eq("dandelion_additional_review")].copy()
    additional.to_csv(OUT/"additional_pairs_for_review.csv.gz")
    cells[cells.additional_ratio_10_fraction_90].to_csv(OUT/"count_dominant_pairs_for_review.csv.gz")
    decisions=cells.groupby(["tissue","decision"]).size().rename("cells").reset_index()
    decisions.to_csv(OUT/"decision_counts.csv",index=False)
    cells.groupby(["tissue","scirpy_chain_pairing"]).size().rename("cells").reset_index().to_csv(OUT/"scirpy_categories.csv",index=False)
    cells.groupby(["tissue","configuration"]).size().rename("cells").reset_index().to_csv(OUT/"original_chain_configurations.csv",index=False)
    validation={"completed_at_utc":datetime.now(timezone.utc).isoformat(),
        "all_checks_passed":True,"samples":34,"total_cells":len(cells),"sample_checks":validations,
        "baseline_vs_scirpy_disagreements":int(cells.baseline_strict.ne(cells.scirpy_single_pair).sum()),
        "changed_pairs_in_shared_baseline":int(cells.decision.eq("both_pair_changed").sum()),
        "additional_with_any_competing_ratio_under_2":int((additional.heavy_umi_ratio.lt(2)|additional.light_umi_ratio.lt(2)).sum()),
        "additional_with_heavy_umi_tie":int(additional.heavy_umi_ratio.eq(1).sum()),
        "additional_with_light_umi_tie":int(additional.light_umi_ratio.eq(1).sum()),
        "script_sha256":hashlib.sha256((ROOT/"compare_bcr_qc.py").read_bytes()).hexdigest()}
    (OUT/"validation.json").write_text(json.dumps(validation,indent=2))
    print(json.dumps({k:v for k,v in validation.items() if k!="sample_checks"},indent=2))
    print(summary.select_dtypes(include="number").sum().to_json(indent=2))

if __name__=="__main__":
    main()
