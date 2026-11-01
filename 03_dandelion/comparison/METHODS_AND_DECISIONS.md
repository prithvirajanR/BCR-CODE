# GSE287808: contig QC and pairing methods

## Scope of this benchmark

This is an executed comparison of the **public Cell Ranger contig files** with the baseline rule described in the conversation. The user's existing output and any post-gene-expression-QC whitelist were not supplied. Consequently, `is_cell` means the **Cell Ranger V(D)J cell call**, not an independently verified transcriptomic singlet. No antigen binding, neutralization, structure prediction, or affinity estimation was performed.

The input is the 34 BCR libraries in [GSE287808](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287808), GSM9131806–GSM9131839, using the exact FASTA and annotation URLs in GEO's SOFT record. There are 17 blood and 17 nasal libraries across 18 deposited subject labels. Sixteen labels have both tissues; Subject_11 has only blood and Subject_C26 only nasal. These are library/subject-label counts, not the number of participants across all modalities in the paper.

Each library's raw barcode and contig ID are retained. Analysis identifiers use `GSM::original_identifier`, preventing collisions when the same 10x barcode appears in different libraries. Input files have URL, compressed byte count, and SHA-256 records in `download_manifest.json`.

## Common input eligibility

All three arms begin with the same contigs:

1. `is_cell` is true.
2. `high_confidence` is true.
3. `productive` is true.
4. `chain` is IGH, IGK, or IGL.

Boolean strings are parsed explicitly. Python's `bool('False')` or `astype(bool)` on nonempty strings must not be used. No additional full-length, junction, gene-expression, or UMI threshold is silently added to the baseline. Those properties are audited separately.

All counts describe **cells with paired contigs**, not unique antibodies, unique clonotypes, antigen-specific B cells, or biological pairing accuracy. Multiple cells can encode the same variable-domain pair.

## Comparison arms

| Arm | Operational definition |
|---|---|
| Baseline strict | Exactly one eligible IGH contig and exactly one eligible IGK-or-IGL contig per library-prefixed barcode |
| Dandelion constrained | Same input; Dandelion QC with one top heavy and one top light; exclude `extra` and `ambiguous` flags, then explicitly recount exactly one heavy and one light |
| Dandelion default allowances | Same eligible input and flags retained, but two top light chains and IgM/IgD exceptions allowed; exactly-one-pair status recounted afterward |
| Scirpy strict | Independent 10x reader on identical eligible rows; productive-chain indexing; `receptor_type == BCR` and `chain_pairing == single pair` |

The Dandelion comparison uses **sc-dandelion 1.0.1, explicitly selecting the pandas backend**. Scirpy is 0.25.1. `environment_lock.txt` records the complete environment, and `results/run_provenance.json` records the API signature and parameters. Version 1.0 introduced backend/API changes; mixing examples from stable, latest, and older tutorials can change behavior. See the [official release notes](https://github.com/tuonglab/dandelion/releases/tag/v1.0.0).

The primary call is:

```python
ddl.set_backend("pandas")
checked = ddl.pp.check_contigs(
    vdj,
    library_type="ig",
    productive_only=True,
    min_umi=1,
    umi_foldchange_cutoff=2,
    consensus_foldchange_cutoff=5,
    ntop_vdj=1,
    ntop_vj=1,
    allow_exceptions=False,
    filter_missing=False,
    filter_extra=False,
    filter_ambiguous=False,
    verbose=False,
)
```

`allow_exceptions=False` makes the main comparison explicit; potentially equivalent IgM/IgD rearrangements are flagged for later sequence review. The separate default-allowances arm sets `ntop_vj=2` and `allow_exceptions=True`. Neither arm provides GEX QC because no GEX object is supplied. The default-allowances arm is not a fully untouched end-to-end default workflow.

Scirpy normally requires a junction amino-acid sequence during indexing. For matching eligibility in this experiment it uses `ir.pp.index_chains(adata, filter=("productive",))`. Its `multichain` label alone is not a sufficient exclusion criterion: additional-chain configurations exist below its multichain threshold. See [chain_qc](https://scirpy.scverse.org/en/stable/generated/scirpy.tl.chain_qc.html) and [index_chains](https://scirpy.scverse.org/en/stable/generated/scirpy.pp.index_chains.html).

## Why an additional selected pair is not automatically resolved

Dandelion's base implementation does **not** interpret `umi_foldchange_cutoff=2` as requiring the leading chain to have twice the runner-up's UMI count. It evaluates support relative to a capped minimum, then ranks qualifying chains; a substantial competing chain can be labeled `extra`. Therefore, removing extras can produce an apparently unique pair from an ambiguous cell. This is documented by the [current implementation](https://sc-dandelion.readthedocs.io/en/latest/_modules/dandelion/base/preprocessing/_preprocessing.html).

The benchmark keeps all flags and original UMI/read values. `core_same_pair` means the baseline and Dandelion retain the exact same two original contig IDs. `dandelion_additional_review` means Dandelion returns one selected pair from a cell that was not a baseline pair. Agreement is not accuracy: there is no independently measured ground truth for these multi-chain cells.

### Custom sensitivity analysis

For each selected heavy or light chain, calculate:

`ratio = selected_chain_UMIs / largest_other_eligible_chain_UMIs`

and:

`fraction = selected_chain_UMIs / total_eligible_UMIs_in_that_chain_class`

Heavy is compared with other IGH contigs; light is compared with all IGK/IGL alternatives together. The ratio is infinite when no competitor exists. If the selected chain is not the strongest, its ratio reflects that. These calculations use original counts and do not collapse different contigs by CDR3 alone.

For additional Dandelion pairs, the ratio-2, ratio-5 and ratio-10 sets require both heavy and light to meet the threshold, both selected chains to have at least three UMIs, and both to be marked full length. A further sensitivity set requires ratio ≥10 and fraction ≥0.90 for both classes. **These are proposed count-based review criteria, not validated biological rescue thresholds or Dandelion defaults.** Missing GEX evidence means even the strictest set remains provisional.

## Recommended multi-chain policy

| Observed configuration | Proposed decision |
|---|---|
| One suitable heavy and one suitable light | Keep in the pairing core after cell QC and complete sequence checks |
| Duplicate assemblies of one variable sequence | Consolidate biological identity with provenance; do not blindly sum UMIs if molecule overlap is unknown |
| IgM and IgD with the same verified complete variable sequence and one light | Preserve both isotypes, representing one VH/VL specificity |
| Two distinct heavy variable sequences | Exclude from the primary antibody set; inspect multiplet or contamination evidence |
| One heavy and two distinct lights | Keep ambiguous; selected top light is a hypothesis |
| Both kappa and lambda | Separate review category; count support cannot establish native pairing |
| Missing heavy or light | Keep for repertoire summaries if useful; do not claim a native paired antibody |
| Strong count-dominance case | Review using GEX singlet status, complete sequence identity and within-donor replication; retain a separate confidence tier |

The code labels matching V/J/junction IgM/IgD cases as **unverified**. Neither shared CDR3 nor shared V/J proves full variable-region identity. Exact full-contig duplicates are counted separately without automatically merging them.

CSV plus FASTA import supplies raw contig sequences; it does not itself generate IgBLAST `sequence_alignment`. Dandelion's alignment-dependent duplicate consolidation is therefore not available in this arm. The next comparison should run a pinned reannotation workflow on the FASTA, retain original Cell Ranger calls, and distinguish reannotation effects from changes in pairing rules. The [Dandelion paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10791579/) describes its reannotation approach; [Change-O](https://changeo.readthedocs.io/en/latest/) is complementary for clonal and germline analysis.

## Study-specific interpretation and joins

Coates et al. used an older Dandelion workflow and reported computational SARS-CoV-2 reference matching. This benchmark is a comparison with the stated Cell Ranger baseline; it is not a reproduction of their complete reannotation and GEX analysis. See the [paper](https://www.nature.com/articles/s41590-024-02064-9) and [software supplement](https://api.repository.cam.ac.uk/server/api/core/bitstreams/e7590078-1c3b-485e-b0b8-07010f6d1ac6/content).

Condition follows the deposited GEO metadata. **GEO subject labels must not be joined numerically to the clinical supplement without a crosswalk.** For example, [GSM9131821](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9131821) labels Subject_8_Nasal as convalescent, whereas supplementary participant 8 is active COVID. This identifies an unresolved mapping discrepancy, not which source is erroneous. No age, severity, vaccination, or treatment data are joined here.

The cohort is cross-sectional by the GEO design. Blood/nasal sharing may be evaluated within a correctly mapped donor, but acute and convalescent groups are not a within-person time series. Use donor-level replication for group inference. Healthy-control labels are not experimentally measured negative-antibody labels.

The deposited raw GEX barcode lists are not post-QC singlet lists. For the next integrated pass, use a sample-aware cell table with retained-cell status, cell type and doublet calls, or reconstruct and document that QC. Preserve antibody-secreting cells whose marker expression differs from conventional B cells.

## Validation and outputs

The analysis is checked for unique prefixed identifiers, matched input sets, cell/contig-to-summary reconciliation, pair identity, missing QC flags, correct pairing counts, nested sensitivity sets and original-count provenance. A separate review tested the support calculation on synthetic top/non-top/tied cases. The final validation results are in `validation.json`.

Per-library contig audits contain original annotations, original counts, sequence hashes and both Dandelion flag sets. Cell audits contain original/post-QC counts, selected contig IDs, exact pair agreement, Scirpy categories, count-support ratios, possible isotype-equivalence flags and explicit untested binding/neutralization statuses. No new neutralizer, epitope, paratope or hotspot is claimed from this comparison.

The next concrete deliverable should be a GEX-validated, fully reannotated paired sequence table. `ANTIBODY_ROADMAP.md` explains how to move from that table to candidate selection, binding/neutralization evidence, structural mapping and hotspot analysis.
