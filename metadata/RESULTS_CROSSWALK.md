# Results crosswalk — script output to manuscript result

Each row maps a script in `code/` to the manuscript item whose number it re-derives. Running a script prints only aggregate quantities; no individual-level record is exported.

| Script | Manuscript item | What is re-derived | Data used |
| --- | --- | --- | --- |
| `code/HRS_replication_v2.R` | HRS replication (Results; Table 3 / Table 4 HRS rows) | Two-reading sample, reproduction, distance gradient, confirmed-vs-single contrasts | `HRS_DATA` (fixed-width modules + 2022 tracker/weights) |
| `code/hrs_agreement_addendum.R` | HRS agreement indices (Results) | 2×2 agreement, reproduction, incidence, kappa, PABAK, positive/negative agreement, prevalence and bias indices | `HRS_DATA` |
| `code/a2_sex_case_load.R` | Table 8 (sex-specific case load) | Sex-stratified landmark case loads and confirmed counts, CHARLS and HRS | `CHARLS_DATA` (`final_frames.rds`), `HRS_DATA` |
| `code/b3_smoking_subset.R` | Table 5; Supplementary S2 | Smoking-restricted subset counts and confirmed counts | `HRS_DATA` |
| `code/b5_stratum_intervals.R` | Table 6 | Glycaemic-stratum case load with confidence intervals | `CHARLS_DATA`, `CHARLS_TMP` (local blood extract) |
| `code/e1_stratum_bootstrap.R` | Bootstrap uncertainty (Table 6 / Table 3) | Stratum- and household-cluster bootstrap hazard ratios | `HRS_DATA` |
| `code/m3_disability_denominator.R` | ADL disability denominators (Results) | Observed denominators and event counts for the disability analysis | `CHARLS_DATA` (`final_frames.rds`) |
| `code/m4_reproduce_table3.R` | Table 3 | Confirmed and single hazard ratios, retained fraction | `CHARLS_DATA` (`cohort_w.rds`) |
| `code/m5_age_standardisation.R` | Age-standardised reproduction (Results) | Direct age-standardised reproduction across the four interval cells | `CHARLS_DATA`, `HRS_DATA` |
| `code/s18_discrimination.R` | Supplementary S18 (CHARLS discrimination) | AUC/DeLong contrasts and weight-construction diagnostics | `CHARLS_DATA` (`cohort_w.rds`) |
| `code/s18_hrs.R` | Supplementary S18 (HRS backward) | HRS AUC/DeLong contrasts | `HRS_DATA` |
| `code/s18_hrs_forward.R` | Supplementary S18 (HRS forward) | HRS 2014→2018 forward AUC contrasts | `HRS_DATA` |
| `code/s9_bounded_correction.R` | Supplementary S8, S13; Tables 2–3 | Implied true prevalence under assumed sensitivity/specificity; E-value inputs | Published aggregates only |
| `code/table4_auc.R` | Table 4 | Weighted and unweighted AUC contrasts with DeLong p-values | `CHARLS_DATA` (`final_frames.rds`) |
| `code/generate_synthetic.R` | All scripts (verification input) | Deterministic synthetic frames with matching structure and missingness | Fixed seed; no restricted input |

## Notes

- Figure scripts are not deposited: figures and tables accompany the manuscript and its Supporting Information and are deliberately excluded here (see README, *Confidentiality and exclusions*).
- The manuscript's headline numbers (Table 3 confirmed HR 1.71, 1.18–2.47 weighted; reproduction 40.1% CHARLS / 66.8% HRS) are re-derived by `m4_reproduce_table3.R` and the HRS replication scripts respectively, from the restricted frames.
