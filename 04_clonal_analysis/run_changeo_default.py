#!/usr/bin/env python3
"""Run Change-O with the threshold from SHazaM's default density method."""
from pathlib import Path
import json
import subprocess
import sys
import sysconfig
BASE = Path(__file__).resolve().parent
define_clones = Path(sysconfig.get_path("scripts")) / "DefineClones.py"
if not define_clones.is_file():
    raise FileNotFoundError(f"Install Change-O in the active Python environment: {define_clones}")
threshold = json.loads((BASE / "shazam_default_density/threshold_details.json").read_text())["threshold"]["value"]
out = BASE / "changeo_default_density"
out.mkdir(exist_ok=True)
for source in sorted((BASE / "input/by_donor").glob("*.tsv")):
    donor = source.stem
    donor_out = out / donor
    donor_out.mkdir(exist_ok=True)
    expected = donor_out / f"{donor}_clone-pass.tsv"
    if expected.exists():
        continue
    cmd = [sys.executable, str(define_clones),
           "-d", str(source), "--outdir", str(donor_out), "--outname", donor,
           "--format", "airr", "--model", "ham", "--dist", str(threshold),
           "--norm", "len", "--sym", "avg", "--link", "single", "--mode", "gene",
           "--act", "first", "--maxmiss", "0", "--nproc", "4", "--failed",
           "--log", str(donor_out / f"{donor}.log")]
    print(f"Change-O default density: {donor}", flush=True)
    subprocess.run(cmd, check=True)
    if not expected.exists():
        raise RuntimeError(f"Missing output: {expected}")
print("All default-density donor assignments completed.")
