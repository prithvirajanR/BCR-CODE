# BCR CODE

Open this folder or `bcr code.code-workspace` in VS Code.

| Stage | Code | Purpose |
|---|---|---|
| 01 | [Initial pairing](01_our_pairing/prepare_coates_pairs.py) | Require exactly one eligible heavy and one eligible light chain per library and barcode |
| 02 | [Scirpy check](02_scirpy/scirpy_pairing.py) | Check the strict pairing calls using Scirpy |
| 03 | [Dandelion audit](03_dandelion/analyze_dandelion_additional.py) | Review the additional pairs selected in the separate Dandelion analysis |
| 04 | [Clonal analysis](04_clonal_analysis) | Estimate a threshold with SHazaM and group heavy chains by donor with Change-O |
| 05 | [Isotype analysis](05_isotype_analysis) | Summarize constant-gene classes and compare paired blood and nasal samples |
| 06 | [CDR3 analysis](06_cdr3_analysis) | Summarize CDR3 lengths and exact amino-acid sharing |
| 07 | [Donor profile](07_dataset_profile) | Show how many strict-pair cells each donor contributed |

Stages 04–07 use the strict-pair dataset. The heavy-chain clone assignments are exploratory. Exact CDR3 sharing alone does not establish antigen specificity.

## Run the analysis

Use a Python environment with `04_clonal_analysis/requirements.txt` installed. For stage 04, put `Rscript` on your PATH and install Change-O in the active Python environment. The saved clonal run used R 4.5.3, SHazaM 1.1.2, and Change-O 1.3.5. The R scripts also use `jsonlite` and `ggplot2`.

Run from the repository root:

```sh
python 01_our_pairing/download_coates_bcr.py
python 01_our_pairing/prepare_coates_pairs.py
python 04_clonal_analysis/prepare_input.py
Rscript 04_clonal_analysis/run_shazam_distances.R 04_clonal_analysis
Rscript 04_clonal_analysis/run_shazam_default.R 04_clonal_analysis
python 04_clonal_analysis/run_changeo_default.py
python 04_clonal_analysis/validate_default_density.py
python 05_isotype_analysis/analyze_isotypes.py
python 05_isotype_analysis/paired_tissue_tests.py
python 06_cdr3_analysis/analyze_cdr3.py
python 07_dataset_profile/donor_overview.py
```

The baseline scripts use `01_our_pairing/source/` for downloaded files and `01_our_pairing/output/` for strict pairing tables. Downstream scripts write to their stage's `results/` directory. Use a fresh clonal stage directory for a different input, since SHazaM and Change-O reuse existing per-donor outputs.

For the optional historical GMM comparison, pass `--gmm-reference /path/to/prior/clonal_analysis` to the validation script. The reference directory must have `results/clone_assignments.tsv.gz` and `shazam/threshold_details.json`.

## Scirpy and Dandelion comparison

The [comparison coordinator](03_dandelion/comparison/compare_bcr_qc.py) runs both tools. It uses the separate [comparison environment](03_dandelion/comparison/environment_lock.txt) and inputs prepared by [fetch_geo.py](03_dandelion/comparison/fetch_geo.py). Run the Dandelion audit after the coordinator has produced the per-library cell and contig tables under `03_dandelion/comparison/results/`. See the [comparison methods](03_dandelion/comparison/METHODS_AND_DECISIONS.md).

Study inputs, intermediate files, figures, and results are kept outside Git.
