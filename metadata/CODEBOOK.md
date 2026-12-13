# Codebook — Low Handgrip Strength Case Definition at Two Occasions

This codebook documents the variables used by the analysis scripts in `code/`. Definitions were read directly from those scripts and from the analysis frames they consume. No individual-level records are distributed in this repository.

## Source data (not redistributed)

| Label | Cohort | Access |
| --- | --- | --- |
| `data/charls` | China Health and Retirement Longitudinal Study (CHARLS) | Restricted; data-use agreement prohibits redistribution |
| `data/hrs` | Health and Retirement Study (HRS) | Restricted; HRS Conditions of Use |
| `data/charls_tmp` | Locally built two-column extract of the CHARLS blood file (ID + `newhba1c`) | Derived locally from the restricted blood release; not redistributed |

The scripts read these through environment variables (`CHARLS_DATA`, `HRS_DATA`, `CHARLS_TMP`), each defaulting to a relative directory placeholder. Point them at your own authorised copies.

## Analysis frames (derived, not redistributed)

These are intermediate data frames built from the restricted source data by the analysis pipeline. Column names and types below are the actual ones the scripts expect; row counts are those of the analysed frames.

| Frame | Rows | Role |
| --- | --- | --- |
| `agreement.rds` | 9,102 | Two-reading agreement sample |
| `cohort.rds` | 9,102 | Analysis cohort with outcome indicators |
| `cohort2.rds` | 9,102 | Cohort with follow-up time |
| `cohort_w.rds` | 9,102 | Cohort with survey weights (`w_ind`, `w_bio`) |
| `final_frames.rds` | list `A` (9,102) and `L` (4,573) | Agreement frame and backward landmark frame |
| `master.rds` | 26,021 | Master pull before restriction |
| `step_grip.rds`, `step_grip2.rds` | 27,637 | Grip derivation steps |
| `imp20.rds` | 4,573 | Multiple-imputation object (mice) |

## Core variable definitions

| Variable | Type | Definition |
| --- | --- | --- |
| `key` | character | Participant identifier. In analysed frames this is a recoded key; no original identifier is distributed. |
| `birthy` | numeric | Year of birth. |
| `sex` | numeric | 1 = men, 2 = women. |
| `bmi` | numeric | Body mass index, kg/m². |
| `grip_11`, `grip_13`, `grip_15` | numeric | Grip strength (kg) at the 2011, 2013 and 2015 CHARLS waves. |
| `ntrial_11`, `ntrial_13`, `ntrial_15` | numeric | Number of valid dynamometer trials at that wave (1–4). |
| `low11`, `low13` | integer | Low grip indicator: 1 if `grip < 28` kg for men or `grip < 18` kg for women, else 0. |
| `grp` | factor | Two-reading change group: `never`, `remitted`, `incident`, `persistent`. |
| `def` | factor | Case definition on the landmark frame: `confirmed` (low at both occasions), `unconfirmed` (low at the landmark only), `remitted` (low at the earlier occasion only), `never` (low at neither). |
| `single` | integer | Single-occasion indicator: low grip at the landmark occasion alone (the comparator definition). |
| `dead18`, `dead20`, `dead23` | integer | All-cause mortality indicators by follow-up wave. |
| `dis18`, `dis20`, `disW6` | integer | Activities-of-daily-living (ADL) disability indicators. |
| `w_ind`, `w_bio` | numeric | Individual and biomarker survey weights; `w_bio` takes precedence, median-filled when both missing. |
| `w`, `wn` | numeric | Composite survey weight and its normalised form (mean one). |
| `com` | character | County (cluster) identifier used for cluster-robust standard errors. |

## Derived-rule implementation (as coded in `code/`)

```r
low11 <- as.integer(ifelse(sex == 1, grip_11 < 28, grip_11 < 18))
low13 <- as.integer(ifelse(sex == 1, grip_13 < 28, grip_13 < 18))

def <- factor(
  ifelse(low13 == 1 & low11 == 1, "confirmed",
  ifelse(low13 == 1,               "unconfirmed",
  ifelse(low11 == 1,               "remitted", "never"))),
  levels = c("never", "remitted", "unconfirmed", "confirmed"))

single <- low13
```

HRS uses the same thresholds on its 2010→2014 four-year design, with grip read from fixed-width physical-measures modules (`H10I_R`, `H14I_R`, `H14G_R`) and sex/age from the 2022 tracker.

## Script-to-manuscript map

See [`RESULTS_CROSSWALK.md`](RESULTS_CROSSWALK.md).
