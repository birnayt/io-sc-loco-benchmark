# io-sc-loco-benchmark

**Multi-Cancer Donor-Level Leave-One-Cohort-Out (LOCO) Benchmark of Single-Cell Immunotherapy Signatures**

**Author:** Lucas Farias Rodrigues ([ORCID](https://orcid.org/0009-0006-5816-4771)) | Correspondence: `research@birnayt.com`

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25548308.svg)](https://doi.org/10.5281/zenodo.25548308)

**Archived dataset and preprint (v1.0.0):** [Zenodo](https://doi.org/10.5281/zenodo.25548308) | [GitHub Release](https://github.com/birnayt/io-sc-loco-benchmark/releases/tag/v1.0.0). Cite the versioned DOI for the archived manuscript, donor bundles, and checksums.

This open benchmark evaluates whether published multi-gene immune-state signatures and tested cross-cohort linear/top-K LOCO models outperform single-gene and cell-fraction baselines across **10 independent, open-access, pre-treatment 10x single-cell RNA-seq immunotherapy cohorts** (`187` IO or IO-combination donors: `104 R / 83 NR`, `1,091,107` cells across 6 cancer types), **`25` non-randomized comparator donors** (`148,053` cells, including `18` TNBC chemotherapy-only donors), and **`4` separated Tier 2 sensitivity cohorts** (`7` split bundles, `257,135` cells; **`1,496,295` total harmonized cells**).

> **Scope and central claim:** Across nine heterogeneous open cohorts (`177` donors), single-gene `CXCL13` showed moderate pooled discrimination, and we did not detect a statistically significant improvement from any tested published multi-gene signature, linear/top-K LOCO model, or `CXCL13` anchor-stacking variant. Equivalence, immunotherapy specificity, and generalization to melanoma, NSCLC, RCC, and urothelial carcinoma remain unestablished.

## Headline Summary

- **Co-primary endpoint-specific discrimination (fixed sample-size weighting `w = n`, `AllCells raw`):**
  - **`RECIST` (`k = 4`, `43` donors; bootstrap SEs are approximate on 4 small cohorts `n = 7` to `16`):** `CXCL13` **`0.741`** (`95% CI 0.589` to `0.893`; DL `0.766`; substituting `GSE266919` `targetPR30` `8/8`: `0.702`), numerically higher than `Simple3` (`0.657`, `Δ = -0.084`, `Holm6 p = 0.155`), `IRAT_CXCL13_T` (`0.551`, `Δ = -0.189`, `raw p = 0.039`, `Holm6 p = 0.155`), `TLS_12gene_Bcell` (`0.549`, `Δ = -0.191`, `raw p = 0.044`, `Holm6 p = 0.155`), `CD274` (`0.527`, `Holm6 p = 0.155`), `Ayers_2017_GEP18` (`0.503`, `Δ = -0.238`, `Holm6 p = 0.030`), and `IFNG` (`0.420`, `Δ = -0.320`, `Holm6 p = 0.011`).
  - **Pathologic-only, heterogeneous thresholds (`k = 5`, `133` donors; post hoc `GSE314906_Mandard12` replacement):** `CXCL13` **`0.670`** (`95% CI 0.574` to `0.766`; DL `0.695`), `Simple3` `0.667` (`Δ = -0.003`, `p = 0.884`), `IRAT_CXCL13_T` `0.660` (`Δ = -0.010`, `p = 0.797`), `Ayers_2017_GEP18` `0.647` (`Δ = -0.023`, `p = 0.528`), `TLS_12gene_Bcell` `0.602` (`Δ = -0.068`, `p = 0.124`). In the original `group`-based pathologic (`k = 5`) and unsorted (`k = 4`) pools, `IRAT_CXCL13_T` (`0.737`, `0.752`) and `Simple3` (`0.727`, `0.746`) ranked slightly above `CXCL13` (`0.716`, `0.733`) by marginal DL without significant paired differences.
- **Exploratory multi-endpoint `k = 9` summary (`177` donors, `AllCells raw`):**
  - Under unified sample-size weighting (`w = n`, identical weights for marginal AUROC and paired `Δ`), `CXCL13` achieved **`0.706` (`95% CI 0.623` to `0.789`; leave-one-cohort-out range `0.689` to `0.721`; unweighted mean `0.712`; DL `0.730`, `95% CI 0.652` to `0.809`, `I² = 0.0%`)**. Adding Smart-seq2 pre-treatment melanoma (`GSE120575_Pre`, `n = 19`, `CXCL13 = 0.156`) drops `k = 10` `w = n` `CXCL13` to **`0.652`**.
  - After Holm-Bonferroni adjustment across the `16` non-anchor `AllCells` comparisons (`w = n`; full `30`-signature archived table including cell fractions, `TLS_12chemokine_only`, `SPP1`, and `Proliferation_MKI67` resides in `data/results/meta_pooled_tier1.csv`), only `SadeFeldman_2018_TCF7_vs_Ex` (`Δ = -0.264`, `Holm p = 0.00016`), `SPP1_TREM2_TAM` (`Δ = -0.202`, `Holm p = 0.024`), and `Chu_2023_TSTR` (`Δ = -0.189`, `Holm p = 0.050`) were significantly lower than `CXCL13`. `Ayers_2017_GEP18` (`Δ = -0.064`, `95% CI -0.135` to `+0.007`, `p = 0.077`, `Holm p = 0.622`), `TLS_12gene_Bcell` (`Δ = -0.062`, `p = 0.133`), `IRAT_CXCL13_T` (`Δ = -0.035`, `p = 0.371`), and `LOCO_L2_raw` (`Δ = -0.150`, `p = 0.0067`, `Holm p = 0.087`) did not survive multiplicity control. Minimum detectable `|Δ|` at unadjusted two-sided `alpha = 0.05` and 80% power (`MDD80`) ranged from `0.061` to `0.181` across the `16` comparators (`0.015` to `0.058` for anchors), so equivalence is not established.
  - Across `36` `CXCL13` anchor-stacking variants (`18` convex unpenalized-`CXCL13` + L2 models and `18` fixed 50/50 blends across compartments and inductive/transductive scalings), **0/36** showed a statistically significant paired gain over `CXCL13` alone (`Anchor_CXCL13_plus_TopK25noCX_all_raw`: `w = n` `0.708`, `Δ = +0.002`, `95% CI -0.039` to `+0.043`, `p = 0.920`; marginal DL `0.756` reflects Hanley-McNeil variance weighting on `n = 7` `HCC` = `1.000`).
- **T/NK-Only compartment (`T-cell-applicable` comparators only, `w = n`, Holm across `7`):** `CXCL13` (`0.719` `w = n`; DL `0.745`) significantly outperformed `CD8A` (`Holm p = 0.0016`), `IFNG` (`Holm p = 0.0067`), `Chu_2023_TSTR` (`Holm p = 0.0016`), and `SadeFeldman_2018_TCF7_vs_Ex` (`Holm p = 0.000019`); non-T-cell signatures (`SPP1_TREM2_TAM`, `TLS_12gene_Bcell`, myeloid/tumor `CD274`, bulk `GEP18`) are marked not applicable by design in `T/NK-Only`.
- **Calibrated Meta-DE (`k = 9`, `12,921` shared genes; exact Welch-Satterthwaite df to signed normal `z`):** `27` genes reached `FDR < 0.05` in `AllCells` (`14` after detection filtering `>= 25%` donors in `>= 5/9` cohorts), while **`CXCL13` was the sole gene reaching `FDR < 0.05` inside `ImmuneOnly` (`z = +4.802`, `FDR = 0.0203`, `9/9`) and `T/NK-Only` (`z = +4.781`, `FDR = 0.0226`, `9/9`)**. Epithelial TF `KLF5` was **`7.7x` higher in `Non_immune` linear CP10k** (`2.449` vs `0.319` CP10k) yet stronger in sorted cohorts (calibrated `sorted5_z = -3.389` vs `unsorted4_z = -2.212`, exact Stouffer `all_z = -3.780`), indicating tumor purity alone does not account for its signal without ambient/doublet checks.
- **Pseudoreplication and confounders:** Cell-level Welch tests produced a **mean null call fraction of `36.2%` to `79.2%`** (`25` donor-label permutations x `2,000` genes) even at `n = 34` donors (`GSE246613`: real `77.2%` vs null `69.2%`), whereas donor-level Welch and Mann-Whitney mean null call fractions were `<= 0.18%`. Separate biological endpoints (`Bassez2021` clonal expansion: `+0.18` to `+0.29` above Tier 1 clinical DL AUROCs), Smart-seq2 melanoma inversion (`GSE120575_Pre`: `CXCL13 = 0.156` vs `TCF7_vs_Ex = 0.944`), biopsy-site non-identifiability (`GSE169246_IO`: only `3` within-LN R/NR pairs), and nominal underpowered `5-prime` vs `3-prime` chemistry differences (`GSE286827` `CXCL13`: `0.818` vs `0.467`, `p = 0.144`) all contribute to cross-study AUROC instability.

## Figures

### Figure 1: Open-Access Cohort Landscape and Six Pre-Analysis Data-Integrity Traps
![Cohort landscape and six primary-metadata traps](figures/fig1_cohort_landscape.png)

### Figure 2: Multi-Cancer LOCO Leaderboard, Paired Bootstrap Deltas, and Per-Cohort Heatmap
![Multi-cancer LOCO leaderboard and anchor ablation](figures/fig2_loco_leaderboard.png)

### Figure 3: Endpoint, Sorting, Surrogate, Platform, Biopsy-Site, and Chemistry Stratifications
![Confounders and endpoint stratification](figures/fig3_confounders_endpoints.png)

### Figure 4: Non-Randomized TNBC Chemotherapy Comparator Audit
![Non-randomized TNBC comparator audit](figures/fig4_predictive_vs_prognostic.png)

### Figure 5: Multi-Cohort Pseudoreplication Audit and Calibrated Compartment Meta-DE
![Pseudoreplication audit and calibrated Meta-DE](figures/fig5_pseudoreplication_metade.png)

## Summary Tables

### Table 1: Unified Sample-Size-Weighted (`w = n`) and DL `AllCells raw` Leaderboard (`k = 9`, `177` donors)

| Signature (Family) | `w = n` AUROC (`95% CI`) | LCO Range | `w = n` `Δ` vs `CXCL13` (`95% CI`) | `w = n` `p` (`Holm16`) | `MDD80` | DL AUROC (`I²`) |
| - | - | - | - | - | - | - |
| `C::Anchor_CXCL13+TopK25noCX` (raw, blend) | 0.708 (`0.625` to `0.790`) | `0.693` to `0.726` | `+0.002` (`-0.039` to `+0.043`) | `0.920` (n/a) | 0.058 | 0.756 (`37.5%`) |
| `C::Anchor_CXCL13+CLR` (raw, convex) | 0.706 (`0.623` to `0.789`) | `0.689` to `0.720` | `+0.000` (`-0.010` to `+0.011`) | `0.969` (n/a) | 0.015 | 0.727 (`0.0%`) |
| `A::CXCL13` | **0.706** (`0.623` to `0.789`) | `0.689` to `0.721` | ref | ref | ref | **0.730** (`0.0%`) |
| `A::Simple3_IFNG_CXCL13_CD274` | 0.695 (`0.613` to `0.776`) | `0.673` to `0.713` | `-0.011` (`-0.054` to `+0.032`) | `0.612` (`0.742`) | 0.061 | 0.717 (`0.0%`) |
| `C::Anchor_CXCL13+L2resid` (raw, convex) | 0.688 (`0.603` to `0.774`) | `0.672` to `0.703` | `-0.017` (`-0.052` to `+0.017`) | `0.318` (n/a) | 0.049 | 0.701 (`0.0%`) |
| `B::IRAT_CXCL13_T` | 0.670 (`0.589` to `0.752`) | `0.645` to `0.696` | `-0.035` (`-0.113` to `+0.042`) | `0.371` (`0.742`) | 0.111 | 0.662 (`51.9%`) |
| `B::TLS_12gene_Bcell` | 0.644 (`0.559` to `0.728`) | `0.616` to `0.662` | `-0.062` (`-0.143` to `+0.019`) | `0.133` (`0.622`) | 0.116 | 0.656 (`0.0%`) |
| `B::Ayers_2017_GEP18` | 0.642 (`0.558` to `0.726`) | `0.605` to `0.662` | `-0.064` (`-0.135` to `+0.007`) | `0.077` (`0.622`) | 0.102 | 0.639 (`38.2%`) |
| `C::LOCO_CLR_raw` (composition) | 0.640 (`0.552` to `0.727`) | `0.629` to `0.662` | `-0.066` (`-0.162` to `+0.030`) | `0.179` (`0.622`) | 0.137 | 0.654 (`0.0%`) |
| `C::LOCO_TopK25_DE_all_raw` | 0.633 (`0.544` to `0.723`) | `0.610` to `0.654` | `-0.073` (`-0.154` to `+0.009`) | `0.080` (`0.622`) | 0.116 | 0.654 (`0.0%`) |
| `A::CD274` | 0.617 (`0.533` to `0.701`) | `0.589` to `0.645` | `-0.089` (`-0.184` to `+0.007`) | `0.069` (`0.622`) | 0.136 | 0.607 (`51.4%`) |
| `A::IFNG` | 0.593 (`0.506` to `0.680`) | `0.560` to `0.611` | `-0.113` (`-0.210` to `-0.016`) | `0.023` (`0.250`) | 0.139 | 0.574 (`33.0%`) |
| `C::LOCO_L2_all_raw` | 0.556 (`0.464` to `0.649`) | `0.540` to `0.577` | `-0.150` (`-0.258` to `-0.042`) | `0.0067` (`0.087`) | 0.155 | 0.571 (`0.0%`) |
| `B::Chu_2023_TSTR` (inv.) | 0.517 (`0.424` to `0.610`) | `0.498` to `0.542` | `-0.189` (`-0.315` to `-0.062`) | `0.0036` (`0.050`) | 0.181 | 0.524 (`0.0%`) |
| `B::SPP1_TREM2_TAM` (inv.) | 0.504 (`0.412` to `0.597`) | `0.479` to `0.531` | `-0.202` (`-0.327` to `-0.077`) | `0.0016` (`0.024`) | 0.179 | 0.522 (`0.0%`) |
| `B::SadeFeldman_2018_TCF7_vs_Ex` | 0.442 (`0.353` to `0.530`) | `0.387` to `0.474` | `-0.264` (`-0.381` to `-0.147`) | `1.0e-5` (`0.00016`) | 0.168 | 0.433 (`62.4%`) |

### Table 2: Co-Primary Endpoint-Specific Stratification (`AllCells raw`)

| Signature | `RECIST` (`k = 4`) `w = n` (DL) | `Pathologic` (`group`, `k = 5`) DL | `Pathologic-Only` (`Mandard12`, `k = 5`) `w = n` (DL) | `Unsorted_Mandard12` (`k = 4`) DL |
| - | - | - | - | - |
| `A::CXCL13` | **0.741** (**0.766**) | 0.716 | **0.670** (**0.695**) | **0.707** |
| `A::Simple3_IFNG_CXCL13_CD274` | 0.657 (0.675) | 0.727 | 0.667 (0.691) | 0.706 |
| `B::IRAT_CXCL13_T` | 0.551 (0.560) | **0.737** | 0.660 (0.684) | 0.693 |
| `B::Ayers_2017_GEP18` | 0.503 (0.511) | 0.704 | 0.647 (0.661) | 0.697 |
| `A::IFNG` | 0.420 (0.407) | 0.662 | 0.601 (0.616) | 0.626 |
| `A::CD274` | 0.527 (0.515) | 0.663 | 0.593 (0.612) | 0.634 |
| `B::TLS_12gene_Bcell` | 0.549 (0.575) | 0.681 | 0.602 (0.610) | 0.598 |

## Repository Structure and Reproduction

- [MANUSCRIPT.md](MANUSCRIPT.md) and [MANUSCRIPT.pdf](MANUSCRIPT.pdf): Full preprint-style manuscript (Abstract, Introduction, Results, Discussion, Limitations, 7-point checklist, Methods, Data Availability, verified References).
- [data/README.md](data/README.md): Primary cohort URLs, metadata provenance, data-integrity traps, and citation erratum note (`Chu 2023` verified `PMID 37248301`).
- `data/results/`: Archived Study 4A-v2 summary CSV/JSON tables (`19` files).
- `data/metadata/`: Verified primary clinical annotation tables (`9` CSVs).
- `data/extra_checks/`: Phase A extra checks plus `calibrated_revisions/` calibrated Meta-DE, unified fixed-weight, Holm-Bonferroni, and reconciliation tables.
- `figures/`: All 5 figures (`300 DPI` PNG and editable vector PDF).
- `scripts/make_figures.py` and `scripts/verify_numbers.py`: **Run standalone from `data/` inside this repository** on local CPU (`$0` cloud compute).
- `scripts/run_extra_checks.py` and `scripts/run_calibrated_checks.py`: Recompute the Phase A and calibrated revision checks directly from the `30` compact donor bundles (`77.54 MB` uncompressed; packaged as `io-sc-loco-benchmark-donor-bundles-v1.0.0.tar.gz` with `SHA256SUMS.txt` in the `v1.0.0` GitHub Release assets; extract and point `LOCO_PROCESSED_DIR` to `processed/`). Raw scRNA-seq matrices (`~46.5 GB`) remain at their original open-access GEO/Figshare URLs listed in [data/README.md](data/README.md).

```bash
# Standalone from this repository (regenerates all 5 figures and verifies numbers/dashes):
python3 scripts/make_figures.py
python3 scripts/verify_numbers.py

# Re-run donor-bundle checks (requires ../study-4a-v2-loco/processed/ or LOCO_PROCESSED_DIR):
python3 scripts/run_extra_checks.py
python3 scripts/run_calibrated_checks.py
```

## Related OpenEvidence Pull Requests

During parallel single-cell tooling audits connected to this line of work, edge-case fixes were submitted to open-source repositories: [openevidence/panbiota#11](https://github.com/openevidence/panbiota/pull/11) (merged: `Forward sample_key in pb.pp and block in pb.de`), [openevidence/fulcrum#13](https://github.com/openevidence/fulcrum/pull/13) (merged: `Avoid RuntimeWarning on zero-support leaves in compute_heat_trace_weights`), [openevidence/fulcrum#15](https://github.com/openevidence/fulcrum/pull/15) (open: `fix(quantize): resist ultra-low-count donor collapse without distorting balanced arms`), and [openevidence/isocline#9](https://github.com/openevidence/isocline/pull/9) (closed, adopted for `v0.6.0`: `fix(eb): replace unanchored half-normals with symmetric zero-centered shrinkage to prevent lfsr collapse`).
