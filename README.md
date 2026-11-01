# BCR CODE

Code for Coates GSE287808 BCR heavy–light pairing, followed by a Scirpy check and Dandelion exploration.

| Step | Script | Purpose |
|---|---|---|
| Download | `01_our_pairing/download_coates_bcr.py` | Retrieve the authors’ processed BCR annotation and FASTA files |
| Our pairing rule | `01_our_pairing/prepare_coates_pairs.py` | Retain eligible contigs and select exactly one heavy and one light per library/barcode |
| Scirpy and Dandelion | `03_dandelion/comparison/compare_bcr_qc.py` | Check strict pairing with Scirpy and explore additional Dandelion selections |
| Comparison validation | `03_dandelion/comparison/validate_results.py` | Check saved comparison tables and assemble review sets |

The strict rule requires `productive`, `high_confidence`, and `is_cell` to be true, with chain IGH, IGK, or IGL. It produced 75,250 strict pairs. Scirpy reproduced that count with zero baseline disagreements. The constrained Dandelion arm retained the same core and selected 22,832 additional pairs for review; these remain separate from the strict result.

## Files and environment

Open `bcr code.code-workspace` in VS Code. Downloaded data, metadata tables, and generated results are excluded from Git; they remain in the local working folder. A fresh clone therefore does not contain the saved analysis results or downloaded inputs.

The baseline dependencies are in `01_our_pairing/requirements.txt`. For the baseline workflow, install those dependencies, then run the downloader and pairing script in that order. Each script resolves paths relative to its own location.

The comparison has a separate recorded environment in `03_dandelion/comparison/environment_lock.txt`. Its downloader is `fetch_geo.py`; its scripts expect an uncompressed `data/` layout and a generated sample manifest. See [methods and decisions](03_dandelion/comparison/METHODS_AND_DECISIONS.md) and each script’s arguments before reproducing the comparison.

`03_dandelion/independent_audit.py` is retained as historical code. Its original paths and documentation dependencies have not been adapted to this reorganized folder.

Computational pairs and tool agreement do not establish biological pairing accuracy, singlet status, antigen binding, or neutralization. No analysis was rerun when preparing this repository.
