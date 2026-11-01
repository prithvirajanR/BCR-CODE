"""Shared eligibility, barcode counting and strict pairing rules, unchanged."""
from __future__ import annotations
import numpy as np
import pandas as pd

TRUE_VALUES = {"true", "t", "1"}
FALSE_VALUES = {"false", "f", "0", "", "none", "nan", "<na>"}
LOCI = {"IGH", "IGK", "IGL"}

def flag(series: pd.Series) -> pd.Series:
    """Parse explicit flags; never cast strings directly to bool."""
    values = series.astype(str).str.strip().str.lower()
    unexpected = set(values.unique()) - TRUE_VALUES - FALSE_VALUES
    if unexpected:
        raise ValueError(f"Unexpected boolean flags: {sorted(unexpected)}")
    return values.isin(TRUE_VALUES)

def eligibility(raw: pd.DataFrame) -> pd.Series:
    return (flag(raw["is_cell"]) & flag(raw["high_confidence"])
            & flag(raw["productive"]) & raw["chain"].isin(LOCI))

def configurations(frame: pd.DataFrame, cell="barcode", locus="chain") -> pd.DataFrame:
    x = frame.assign(H=frame[locus].eq("IGH").astype(int),
                     L=frame[locus].isin(["IGK", "IGL"]).astype(int))
    c = x.groupby(cell, sort=False)[["H", "L"]].sum()
    c["single_pair"] = c.H.eq(1) & c.L.eq(1)
    c["multiple"] = c.H.gt(1) | c.L.gt(1)
    c["configuration"] = np.select(
        [c.single_pair, c.H.eq(1)&c.L.eq(0), c.H.eq(0)&c.L.eq(1),
         c.H.eq(1)&c.L.gt(1), c.H.gt(1)&c.L.eq(1), c.H.gt(1)&c.L.gt(1)],
        ["1H_1L", "1H_0L", "0H_1L", "1H_multiL", "multiH_1L", "multiH_multiL"],
        default="multiple_orphans")
    return c

def pairs(frame, cell="barcode", locus="chain", sequence_id="contig_id"):
    conf = configurations(frame, cell, locus)
    z = frame[frame[cell].isin(conf.index[conf.single_pair])]
    h = z[z[locus].eq("IGH")].set_index(cell)[sequence_id].rename("heavy_id")
    l = z[z[locus].isin(["IGK","IGL"])].set_index(cell)[sequence_id].rename("light_id")
    return pd.concat([h,l],axis=1)
