# Baseline SOFA 2 and Early SOFA 2 Trajectories Stratify Mortality Risk in Older Patients With Sepsis

This repository provides the author-owned cohort-construction, data-processing, statistical-analysis, external-validation, reviewer-analysis, and figure-generation code supporting the study **Baseline SOFA 2 and Early SOFA 2 Trajectories Stratify Mortality Risk in Older Patients With Sepsis**.

The final development cohort contains **12,643 ICU admissions from 11,138 patients** in MIMIC-IV v3.1. The final external-validation cohort contains **11,437 ICU admissions** in eICU-CRD v2.0. Individual-level patient data are not distributed in this repository.

## Important final-cohort clarification

**No exclusion criterion in the final study cohort was based on SOFA-2 availability, a SOFA-2 total of 0, or SOFA-2 score range.** Earlier working versions described a post-derivation SOFA-2 filter; that description was removed from the final manuscript and is not part of the final cohort definition.

The final flow-count anchors are:

- **MIMIC-IV:** 23,174 admissions remained after age, first-ICU, and ICU-length-of-stay eligibility; 10,531 did not meet Sepsis-3 within 0–48 h; final cohort = 12,643.
- **eICU-CRD:** 34,481 admissions remained after age, first-ICU, and ICU-length-of-stay eligibility; 21,844 did not enter the final adult sepsis-source cohort, leaving 12,637; 1,200 had missing or out-of-window sepsis timing; final cohort = 11,437.

These counts are cohort-construction audit anchors; SOFA-2 values are analyzed after cohort membership is established.

## Replay for manuscript_3.0_R2_final.docx

This local reconstruction targets the submitted results. Use the steps below with the retained inputs. The SQL and data preparation files are historical source material. The raw database extraction was not rerun. Preserve original record order, field types, factor coding and seeds. Use a separate writable working copy. Generated intermediate files can contain patient data and must stay private.

The manuscript SHA-256 is b7fa61605b6716f6c24549e80a21fa262d7b96ca324d612cf3b84c67a20b7adb.

## Requirements

MIMIC-IV and eICU-CRD are credentialed, deidentified databases distributed through PhysioNet. Researchers must obtain access independently and comply with the corresponding data-use agreements. Raw, intermediate, and analysis-ready patient-level files must not be committed to this repository.

## SOFA-2 scoring dependency

The MIMIC-IV SOFA-2 implementation used locally during the study was supplied as third-party code whose accompanying terms prohibit public redistribution. It is therefore not included. The public release documents the required input/output interface and all author-owned downstream processing and analysis code. See `THIRD_PARTY_CODE.md`.

For eICU, the retained analysis materials do **not** establish a fully auditable upstream rule for every missing hourly organ measurement. The public specification therefore does not assert that an unmeasured component was scored as normal or that a general LOCF rule was used. Final derived component completeness and recoverable source-field proxies should be interpreted separately.

## Software environment

- R 4.4.2 for the final analyses.
- PostgreSQL for database extraction.
- Default reproducibility seed 2026 unless a script documents another fixed seed.

Install R dependencies with:

```r
source("R/install_dependencies.R")
```

Copy `config/.Renviron.example` to a private local environment file and provide only local database credentials. Never commit passwords or tokens.

Use Python with numpy and pandas. Set SOFA2_PYTHON to the Python executable. Start in the extracted project root and set SOFA2_PROJECT_ROOT to its absolute path. Set SOFA2_ORIGINAL_INPUTS to the local directory containing the following private inputs.

- data/analysis_ready_current/MIMIC_SOFA2_analysis_master_current.rds
- data/analysis_ready_current/eICU_SOFA2_external_validation_master_current.rds
- data/processed/SOFA2_latest_sofa_with_outcomes.rds
- data/processed/eicu_external_prediction_cleaned.rds
- outputs/tables/SOFA2_cleaning_decision_report.csv
- outputs/tables/SOFA2_modeling_reference_sofa_score_sources.csv
- outputs/internal_part4_cutoff_trajectory_subgroup_sensitivity/models/Part4_cutoff_trajectory_subgroup_sensitivity_objects.rds

The original Part 4 object was used for downstream figures. Script 42 also reconstructs it in the working copy. Its trajectory data and four cluster centers matched the saved object exactly. To rebuild without a saved object, stage the data and cleaning reports in a fresh working copy and set both roots to that copy. Run 42 before the trajectory analyses.

For the paired bootstrap set SOFA2_SCORE_OUTCOMES to the absolute path of SOFA2_trajectory_python_pilot_outputs.zip and SOFA2_SCORE_BASELINE to analysis_dataset_baseline_imputed.csv from the original analysis. These inputs preserve historical row order. The comparison script reads the reference table only after estimation.

## Run each command from the project root

~~~sh
Rscript --vanilla R/figures/figure1_original_counts.R
Rscript --vanilla R/analysis/10_baseline_table_mimic.R
Rscript --vanilla R/analysis/11_missingness_table.R
Rscript --vanilla R/analysis/20_secondary_outcomes.R
Rscript --vanilla R/analysis/21_primary_mortality_models.R
Rscript --vanilla R/figures/figure2_rcs_km.R
Rscript --vanilla R/analysis/40_maxstat_cutoff_km.R
Rscript --vanilla R/analysis/41_table3_maxstat_cox.R
Rscript --vanilla R/analysis/30_prediction_performance.R
Rscript --vanilla R/figures/figure4_calibration_dca.R
Rscript --vanilla R/figures/figure3_prediction_composite.R
Rscript --vanilla R/analysis/31_part3.R
Rscript --vanilla R/analysis/42_part4.R
Rscript --vanilla R/analysis/50_subgroup_analysis.R
Rscript --vanilla R/analysis/70_mimic_trajectory_analysis.R
Rscript --vanilla R/analysis/71_mimic_trajectory_free_days.R
Rscript --vanilla R/analysis/60_sensitivity_analyses.R
Rscript --vanilla R/analysis/61_sensitivity_publication_outputs.R
Rscript --vanilla R/analysis/82_eicu_trajectory_outcomes.R
Rscript --vanilla R/analysis/83_eicu_external_validation.R
Rscript --vanilla R/figures/supplementary_figure6_original.R
Rscript --vanilla R/reviewer_analyses/maxstat_patient_cluster_bootstrap.R
Rscript --vanilla R/reviewer_analyses/trajectory_stability.R
Rscript --vanilla R/reviewer_analyses/paired_prediction_bootstrap.R
python -B tests/compare_s4.py
~~~

## Figure 4 output map

| Target | R script | Output under outputs/ |
|---|---|---|
| A, adjusted complete cases | analysis/30_prediction_performance.R | manuscript_figure3/ |
| B and C, standalone scores | figures/figure4_calibration_dca.R | manuscript_figure4/ |
| A through C, manuscript curves | figures/figure3_prediction_composite.R | manuscript_figure3/Fig3_prediction_performance_SOFA2_vs_SOFA_ABC.pdf |
| B and C, separate full-cohort adjusted refit | figures/optional_figure4BC_adjusted.R | optional_figure4BC_adjusted/ |

To obtain the separate adjusted results after running R/analysis/31_part3.R, run the following command from the project root.

~~~sh
Rscript --vanilla R/figures/optional_figure4BC_adjusted.R
~~~

The refit includes the score, eight clinical covariates and a missingness indicator for median-imputed lactate. Its calibration and net benefit CSV files and PDF are isolated from the manuscript workflow.

## Reading the outputs

- Figure 1 draws transcribed flow counts. Figure 2 uses figure2_rcs_km. Figure 3 uses 40, with Table 3 from 41. Figure 4 uses 30, figure4_calibration_dca and figure3_prediction_composite. Figure 5 and Supplementary Table 8 use 50. Figure 6 uses 70. Figure 7 uses 60 and 61. Figure 8 uses 83. File names reflect historical numbering.
- Figure 4A uses eight covariates in complete cases. B and C use each score alone. Use only MIMIC rows from 31 for the full-cohort seven-covariate clinical models in supplementary analyses. The intermediate eICU cohort in 31 predates the final inclusion criteria. Use 83 and the paired bootstrap with the final eICU master.
- Figure 5 deliberately replays the original character comparison on the historical input. It misclassified missing and some measured lactate values. Its P values use three decimals and Supplementary Table 8 uses five. Preserve model warnings for review. These estimates document the historical computation.
- Figure 7C compares recorded day 3 with the historical day 2 carry-forward rule for early exits with day 3 recorded as zero. Supplementary Figure 6B uses successive CDF area differences. Some manuscript descriptions differ from these computations.
- Original input data and credentials are excluded. The archived LICENSE and author attribution apply.


## R2 figure labels

This local copy uses the historical replay with revised display labels. It has not been uploaded. Run the scripts in the order above with the same retained inputs. Figure 7 reads the tables produced by script 60. Windows users should run R in its native UTF-8 locale. The manuscript uses the following six regenerated figures. Figures 1 and 4 are unchanged from the submission.

- Figure 2 from outputs/manuscript_figure2/Figure2_RCS_KM_SOFA2_28d_mortality.tiff
- Figure 3 from outputs/manuscript_figure4_maxstat_km/Fig4_MaxStat_KM_SOFA2_cutoff.tiff
- Figure 5 from outputs/manuscript_subgroup_mimic/Figure5_MIMIC_SOFA2_subgroup_forest.tiff
- Figure 6 from outputs/manuscript_figure5_trajectory_km/Fig5_MIMIC_SOFA2_trajectory_KM.tiff
- Figure 7 from outputs/manuscript_sensitivity_mimic/publication/FigureS9_MIMIC_sensitivity_summary.tiff
- Figure 8 from outputs/manuscript_figure7_eicu_external_validation/Fig7_eICU_external_validation_ABC.tiff
