# Data Directory and Primary Cohort Provenance

This directory contains lightweight summary tables, locked pre-analysis gene sets, curated clinical metadata tables, and Phase A extra-check outputs for `io-sc-loco-benchmark`. Raw single-cell count matrices (`~46.5 GB` across 35 deposited files) and intermediate donor pseudobulk arrays (`77.54 MB` across 30 compressed `.npz` bundles) are **not** committed to this repository; they are documented below with exact open-access URLs so every step can be reproduced directly from public archives without login walls or controlled-access portals.

## Directory Layout

- `cohorts_manifest.json`: Pre-analysis Phase 0 open-access eligibility and URL manifest across Tier 1A, Tier 1B, Tier 2, and gated/excluded cohorts.
- `signatures.json`: Pre-specified literature gene sets, HGNC alias map, and deterministic lineage marker panels locked prior to scoring any cohort.
  - **Citation erratum note:** The comment string inside the locked `signatures.json` file lists `PMID 37248640` for `Chu_2023_TSTR`. Live NCBI PubMed verification caught that `37248640` points to an unrelated plant-stress paper; the correct identifier for Chu et al. 2023 *Nature Medicine* (`doi:10.1038/s41591-023-02371-y`) is **`PMID 37248301`**. We preserve `signatures.json` verbatim for audit provenance and use `PMID 37248301` throughout `README.md` and `MANUSCRIPT.md`.
- `metadata/`: Primary-verified clinical annotation tables (`clinical_gse123813_bcc.csv`, `clinical_gse169246.csv`, `clinical_gse205506.csv`, `clinical_gse235863.csv`, `clinical_gse236581.csv`, `clinical_gse246613.csv`, `clinical_gse266919.csv`, `clinical_gse266919_verified.csv`, `clinical_gse286827.csv`).
- `results/`: Archived Study 4A-v2 summary tables copied read-only from `study-4a-v2-loco/results/` (`19` files, `~2.2 MB`):
  - `cohort_qc_summary.csv`, `donor_qc_all.csv`, `stage2_summary.json`, `tier1b_curation_audit.md`
  - `meta_pooled_tier1.csv`
  - `per_cohort_tier1_all_raw.csv`, `per_cohort_tier1_all_z.csv`, `per_cohort_tier1_imm_raw.csv`, `per_cohort_tier1_tnk_raw.csv`
  - `per_cohort_tier1_sensitivities.csv`, `per_cohort_tier2_sensitivity.csv`
  - `tnbc_predictive_vs_prognostic.csv`, `continuous_spearman_audits.csv`
  - `biopsy_site_confounding.csv`, `gse266919_p040_paired_breast_vs_ln.csv`, `gse286827_platform_5p_vs_3p.csv`
  - `pseudoreplication_audit.csv`, `pseudoreplication_audit.json`
  - `pancancer_donor_meta_de_top200.csv` (full `12,921`-gene pan-cancer donor Meta-DE table sorted by `meta_p`)
- `extra_checks/`: New Phase A local checks produced by `scripts/run_extra_checks.py` directly from the saved donor pseudobulk bundles (`study-4a-v2-loco/processed/`):
  - `metade_compartments_all_genes.csv`, `metade_spotlight_genes.csv`, `metade_compartment_summary.json`, `unsorted_nonimmune_fraction_vs_response.csv`
  - `meta_pooled_mandard12.csv`, `per_cohort_mandard12_all_raw.csv`, `per_cohort_mandard12_tnk_raw.csv`
  - `meta_pooled_familyc_and_anchor.csv`, `per_cohort_familyc_complete_all.csv`, `per_cohort_familyc_complete_imm.csv`, `per_cohort_familyc_complete_tnk.csv`
  - `calibrated_revisions/`: Calibrated Welch-df Meta-DE (`metade_calibrated_all_genes.csv`, `metade_calibrated_spotlight.csv`, `metade_calibrated_summary.json`), unified fixed-weight (`w = n`) and Holm-Bonferroni tables (`stable_weighting_and_influence.csv`, `stable_weighting_tnk_tcell_only.csv`, `endpoint_specific_fixed_weights.csv`), cohort endpoint crosstabs (`gse314906_group_mandard_crosstab.csv`, `gse236581_endpoint_crosstab.csv`), signature gene coverage (`signature_coverage_matrix.csv`), `GSE286827` chemistry tests (`gse286827_platform_tests.csv`), and TNBC 10,000-permutation arm-label interaction tests (`tnbc_perm_interaction.csv`) produced by `scripts/run_calibrated_checks.py`.

## Open-Access Primary Cohort Sources

All primary cohorts below were verified `HTTP 200` (or `HTTP 206` byte-range `GET` on Figshare presigned URLs) with zero login walls.

### Tier 1 Core (`10` cohorts, `187` pre-treatment IO/IO+combo donors, `1,091,107` cells)

| Cohort | Cancer | Primary Reference | Accession | Primary Files (NCBI GEO FTP) |
| - | - | - | - | - |
| `GSE169246_IO` | TNBC | Zhang et al. 2021 *Cancer Cell* (`PMID 34653365`) | `GSE169246` | `GSE169246_TNBC_RNA.counts.mtx.gz`, `.barcode.tsv.gz`, `.feature.tsv.gz` (`2.01 GB`) |
| `GSE266919_IO` | TNBC | Zhang et al. 2025 *Cancer Cell* (`PMID 39919737`) | `GSE266919` | `Bcell`, `CD4Tcell`, `CD8Tcell`, `Myeloid`, `NKcell` `.rds.gz` + `GSE266919_family.soft.gz` (`1.41 GB`) |
| `GSE123813_BCC` | BCC | Yost et al. 2019 *Nat Med* (`PMID 31359002`) | `GSE123813` | `GSE123813_bcc_scRNA_counts.txt.gz`, `GSE123813_bcc_all_metadata.txt.gz` (`0.11 GB`) |
| `GSE232240` | HNSCC | van der Leun et al. 2023 *Cancer Discov* (`PMID 37548431`) | `GSE232240` | `GSM7324294_Count_data_IMCISION.txt.gz`, `GSM7324295_Meta_data_IMCISION.txt.gz` (`0.06 GB`) |
| `GSE314906_IO` | ESCC | Zhao et al. 2026 *Nat Commun* (`PMID 42768014`) | `GSE314906` | `GSE314906_whole.h5ad`, `GSE314906_whole_obs.csv.gz` (`26.85 GB`; raw UMIs in `.raw.X`) |
| `GSE235863` | HCC (HBV+) | Guo et al. 2025 *Cancer Cell* (`PMID 39889705`) | `GSE235863` | `nine_patients_scRNAseq_cd45_raw_counts.h5ad.gz`, `five_patients_scRNAseq_cd8t_raw_counts.h5ad.gz`, `family.soft.gz` (`1.09 GB`) |
| `GSE205506` | CRC (dMMR) | Li et al. 2023 *Cancer Cell* (`PMID 37172580`) | `GSE205506` | `GSE205506_RAW.tar` (`1.59 GB`) + publisher Table S1 (`mmc2.xlsx`) |
| `GSE236581` | CRC (20) + Duodenal (2) | Chen et al. 2024 *Cancer Cell* (`PMID 38981439`) | `GSE236581` | `counts.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`, `CRC-ICB_metadata.txt.gz` (`4.25 GB`) + Table S1 |
| `GSE286827` | HNSCC (4 sites) | Cha et al. 2025 *Cell Rep Med* (`PMID 41045934`) | `GSE286827` | `GSE286827_RAW.tar`, `metadata_immunecells_broad.rds.gz` (`3.72 GB`) + Table S1 |
| `GSE246613` | TNBC | Shiao et al. 2024 *Cancer Cell* (`PMID 38194915`) | `GSE246613` | `PembroRT_immune_R100_final.h5ad.gz`, `PembroRT_non_immune_cells.h5ad.gz`, `TCRtable...csv.gz` (`2.65 GB`) + Table S1 |

### Matched Controls (`25` donors, `148,053` cells)

- `GSE169246_Chemo` (`n=6`: `3 R / 3 NR`, paclitaxel) from `GSE169246`.
- `GSE266919_Chemo` (`n=12`: `5 R / 7 NR`, nab-paclitaxel; `P040` paired Breast and Lymph Node stored separately) from `GSE266919`.
- `GSE314906_seq` (`n=7`: `5 R / 2 NR`, PD-1+chemo followed by chemo) from `GSE314906`.

### Tier 2 Sensitivity Panel (`4` cohorts / `7` split bundles, `257,135` cells; never pooled with Tier 1)

| Bundle(s) | Cancer | Primary Reference | Access / Files |
| - | - | - | - |
| `Bassez2021` (`26`: `9 E / 17 NE`) | Breast (mixed) | Bassez et al. 2021 *Nat Med* (`PMID 33958794`) | Figshare `10.6084/m9.figshare.31456522.v4` (`files/62339533`, `Bassez.rds`, `0.81 GB`) |
| `GSE120575_Pre` (`19`), `GSE120575_Post` (`29`) | Melanoma | Sade-Feldman et al. 2018 *Cell* (`PMID 30388456`) | GEO `GSE120575` Smart-seq2 TPM matrix + `patient_ID_single_cells.txt.gz` (`0.13 GB`) |
| `GSE207422_Post` (`12`), `GSE207422_Pre` (`3`, `0 R`) | NSCLC | Hu et al. 2023 *Genome Med* (`PMID 36869384`) | GEO `GSE207422` UMI matrix + `metadata.xlsx` (`0.18 GB`) |
| `GSE200996_Post` (`19`), `GSE200996_Pre` (`6`) | HNSCC | Luoma et al. 2022 *Cell* (`PMID 35803260`) | GEO `GSE200996_RAW.tar` + `CD45.tumor.single.cell.meta.data.txt.gz` (`1.59 GB`) |

## Key Primary-Data Traps Caught Before Analysis

1. `GSE266919`: `.rds.gz` files contain both disjoint `Nab-PTX` (`P031` to `P062`) and overlapping `PTX` (`GSE169246`, `P002` to `P025`); `colData$Response` encodes any shrinkage `< 0` (`13/3` IO) rather than verified RECIST PR (`biopsy <= -0.34`, `7/9` IO and `5/7` Chemo); `P040` has paired Breast and Lymph Node biopsies.
2. `GSE314906`: `whole.h5ad` `.X` stores `log_normalized` values (`0.63` to `4.60`), so raw integer UMIs were sliced strictly from `.raw.X`; clinical/RECIST `group` (`26 R / 6 NR`) disagrees strongly with pathologic `mandard_score` (`1` to `2`: `20` vs `3` to `5`: `11`).
3. `GSE246613`: Deposited `TCRtable` mislabels `RCB 0` to `1` as `pCR="R"` and marks 5 donors `unknown`; primary Table S1 sheet `GEO Submission Identifiers` resolves all `34` Baseline donors (`18` `RCB 0` vs `16` `RCB 1` to `3`), and `Patient03` combines two Baseline biopsies (`h03A1_P`, `h03A2_P`).
4. `GSE286827`: Table S1 `Partial.pathologic.response` contradicts itself between Pre and Post rows for 7 donors; labels were derived verbatim from `Tumor.regression >= 50%` (`7 R / 21 NR`). Samples also split across `15` `5-prime` and `13` `3-prime` 10x chemistries.
5. `GSE236581`: `P11` and `P24` are duodenal carcinoma rather than CRC; `P08` contains `6,580` `TN` border cells excluded strictly before pseudobulking.
6. `GSE169246`: Responder `P010` (lung) contributes only `8` pre-treatment tumor cells; all `9/9` IO+chemo biopsies are metastatic/non-breast while `5/6` chemo-only biopsies are primary breast.

## Exact Reproduction of Upstream Processing

The upstream harmonization, QC, pseudoreplication, and Stage 2 scripts are archived read-only in the sibling `study-4a-v2-loco/` directory (`scripts/download_all.sh`, `scripts/curate_tier1b.py`, `scripts/export_rds_to_mtx.R`, `scripts/harmonize_part1.py`, `scripts/harmonize_gse314906.py`, `scripts/harmonize_tier2.py`, `scripts/run_qc_and_pseudorep.py`, `scripts/stage2_loco_benchmark.py`, and `scripts/extra_audits.py`). Compact donor bundles (`30` bundles, `90` files, `77.54 MB`) reside in `../study-4a-v2-loco/processed/`.

Figure rendering and automated number/dash verification run standalone from `data/` inside this repository. Re-running `scripts/run_extra_checks.py` and `scripts/run_calibrated_checks.py` reads the `30` compact donor bundles (`77.54 MB`) in `../study-4a-v2-loco/processed/` (or `LOCO_PROCESSED_DIR`):

```bash
python3 scripts/make_figures.py
python3 scripts/verify_numbers.py
python3 scripts/run_extra_checks.py
python3 scripts/run_calibrated_checks.py
```
