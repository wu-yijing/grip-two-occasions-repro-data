# Data Repository — Low Handgrip Strength Case Definition at Two Occasions

> Companion to the manuscript *One reading or two? The number of occasions in a grip-strength definition fixes the case load, the case-group risk and the reference against which the effect is reported* (r25, 14 December 2026).
> Table and supplementary-table numbers used below follow that version; earlier drafts used different numbering.

## Purpose and Rationale

### 1. Why this repository exists

This repository is the reproducibility data companion to the manuscript under review. Its sole purpose is to make the statistical evidence behind the manuscript **reproducible, traceable, and directly checkable by reviewers and editors**.

Specifically, the repository provides a single, citable location that documents:

- **where the data came from** (data sources and access conditions),
- **how the data were processed** (the analysis pipeline and its stages),
- **what statistical outputs were produced** (derived data and result objects), and
- **how each output corresponds to a specific result reported in the manuscript**.

By linking each reported number to a concrete, inspectable artifact, the repository removes ambiguity about data provenance and analysis conduct, so that questions about "where did this number come from and how was it computed?" can be answered by inspection rather than by correspondence.

### 2. Why it is scoped as a *data* repository

The individual-level source data cannot be deposited here: the CHARLS and HRS datasets are distributed under data-use agreements that prohibit redistribution. Depositing a repository that cannot lawfully contain its primary inputs would be misleading.

This repository is therefore deliberately **data-and-provenance scoped**. It contains the artifacts that *can* be shared without violating those agreements — derived and synthetic data, metadata, a codebook, deterministic generation/verification scripts, checksums, and an explicit results crosswalk — and it states clearly where restricted source data must be obtained by the reviewer independently.

### 3. Confidentiality boundary

The repository is **not** a place for submission materials. It excludes the manuscript, supplementary materials, figures, tables, cover letters, reviewer correspondence, and any other document related to the submission. This boundary is intentional and protective: it enables scientific verification while preventing disclosure of confidential, not-yet-published material. Only aggregate/derived data products, synthetic data, and technical metadata are shared.

---

## Overview

This repository accompanies the manuscript on the case definition of low handgrip strength at two measurement occasions, analyzed in two cohorts (CHARLS and HRS). It is a **data-provenance repository**: it documents the datasets used, the processing steps applied, the statistical outputs generated, and the correspondence between those outputs and the results reported in the manuscript.

The goal is reproducibility and auditability. A reviewer should be able to trace any reported quantity back to its source data and processing step, and to verify the analysis pipeline without access to restricted individual-level data.

> **Scope note.** This repository contains data products and provenance metadata only. It does **not** contain the manuscript, supplementary materials, figures, or tables (see *Confidentiality and exclusions*).

## Contents at a glance

| Category | What is deposited | Purpose |
| --- | --- | --- |
| Source-data manifest | Dataset names, versions/waves, variable lists, access conditions, checksums of locally held extracts | Record exactly which source data were used |
| Derived data | Analysis-ready variables and case-definition indicators derived from the source data | Allow reconstruction of the analysis inputs |
| Synthetic data | Deterministically generated cohort with identical structure and missingness | Allow the pipeline to be exercised without restricted data |
| Pipeline metadata | Stage definitions, parameter values, software versions, random seeds | Record how outputs were produced |
| Statistical outputs | Result objects from each analysis stage (see *Statistical outputs*) | Support direct comparison with the manuscript |
| Codebook | `metadata/CODEBOOK.md`: variables, derivations, frame structure | Make every variable interpretable |
| Results crosswalk | `metadata/RESULTS_CROSSWALK.md`: script → manuscript item | Enable result-level verification |
| Verification script | `code/generate_synthetic.R`: deterministic synthetic cohort | Support independent checking |

## Data sources and access

- **CHARLS** (China Health and Retirement Longitudinal Study). Access is restricted to registered users under a data-use agreement that prohibits redistribution.
- **HRS** (Health and Retirement Study). Access is governed by the HRS Conditions of Use.

Because both agreements prohibit redistribution, **individual-level source files are not deposited in this repository**. The repository instead provides a manifest of the exact datasets, waves, and variables used, together with a deterministic script that generates a synthetic cohort of identical structure and missingness. Reviewers wishing to reproduce results on real data should obtain the source data directly from CHARLS and HRS under their respective agreements.

One script requires a locally constructed extract of the CHARLS blood file; the required variables and construction steps are documented in the repository README and codebook.

## Processing pipeline

The analysis is organized into the following stages. Each stage has a corresponding directory and metadata record, so that intermediate data products are preserved rather than overwritten.

1. **Agreement and case-load pipeline** — derivation of the low-handgrip-strength case definition and computation of case loads and concordance across the two occasions.
2. **Four analytic designs** — the four pre-specified designs, each with its own analysis variables, inclusion rules, and derived dataset.
3. **Outcome models** — model specifications, fitted results, and associated derived quantities.
4. **Discrimination analysis** — discrimination metrics for the case definition under each design.
5. **Bootstrap routines** — resampling outputs and uncertainty estimates (including seeds and replicate counts).

## Statistical outputs

For every stage, the repository stores the concrete output objects: derived datasets, case-definition and case-load tables, concordance/agreement results, model result objects, discrimination metrics, bootstrap replicates and confidence-interval summaries. Naming conventions and file formats are documented in the codebook so that each artifact can be unambiguously identified.

## Mapping to manuscript results

Each script is indexed in [`metadata/RESULTS_CROSSWALK.md`](metadata/RESULTS_CROSSWALK.md), which links it to the manuscript item whose number it re-derives. A reviewer can move from a reported number to the exact script and processing step that produced it.

| Manuscript result | Script | Processing stage | Verification route |
| --- | --- | --- | --- |
| Agreement / reproduction (CHARLS, HRS) | `code/HRS_replication_v2.R`, `code/hrs_agreement_addendum.R` | Stage 1 — agreement & case-load | Synthetic cohort + script |
| Case load at two occasions; sex-specific case load (Table 2, S16) | `code/a2_sex_case_load.R` | Stage 1 — agreement & case-load | Synthetic cohort + script |
| Glycaemic strata (Table 4) | `code/b5_stratum_intervals.R` | Stage 1 — case-load | Synthetic cohort + script |
| Outcome models (Table 3) | `code/m4_reproduce_table3.R` | Stage 3 — outcome models | Synthetic cohort + script |
| Age-standardised reproduction | `code/m5_age_standardisation.R` | Stage 3 — outcome models | Synthetic cohort + script |
| Discrimination (S11, S18) | `code/table4_auc.R`, `code/s18_*.R` | Stage 4 — discrimination | Synthetic cohort + script |
| Bootstrap uncertainty | `code/e1_stratum_bootstrap.R` | Stage 5 — bootstrap | Synthetic cohort + script |
| Age specification, weight diagnostics, disability reweighting (S19) | `code/s19_*.R` | Stage 3 — outcome models | Synthetic cohort + script |
| Bounded correction (S8, S13) | `code/s9_bounded_correction.R` | Post-analysis sensitivity | Published aggregates only |

## Reproducibility and traceability

- **Deterministic generation.** A script regenerates a synthetic cohort with the same structure and missingness pattern as the analyzed data, so the pipeline can be run end to end without restricted inputs.
- **Recorded provenance.** Software versions, parameter settings, and random seeds are recorded for every stage.
- **Integrity checks.** Checksums are provided for deposited artifacts so that reviewers can confirm file integrity.
- **Stage-level preservation.** Intermediate data products are retained, enabling verification of any individual step rather than only the final result.
- **Codebook.** Every variable and derivation rule is defined, so that each output is interpretable and auditable.

## Guidance for reviewers

1. Read the codebook and the source-data manifest to identify the datasets, variables, and access conditions.
2. Run the deterministic script to generate the synthetic cohort.
3. Execute the pipeline on the synthetic cohort and compare the structure of the outputs with the deposited result objects.
4. Use the results crosswalk to locate the artifact corresponding to any reported number.
5. For verification on real data, obtain CHARLS and HRS data independently under their agreements; one step additionally requires a locally constructed CHARLS blood-file extract, documented in the README.

## Confidentiality and exclusions

To prevent disclosure of unpublished material, the following are **explicitly excluded** from this repository and must not be added:

- the manuscript (any version, including drafts),
- supplementary materials,
- figures and images,
- tables prepared for submission,
- cover letters, reviewer reports, response-to-reviewers documents, and other submission correspondence,
- any individually identifiable or redistributable-restricted source data.

Only derived/synthetic data products, technical metadata, and verification scripts are appropriate for this repository.

## Citation and licensing

When referencing this repository, cite it as a data repository associated with the manuscript, including the repository name, version/release identifier, and the manuscript DOI once available. Licensing terms for the deposited artifacts and for any code are stated in the license file at the repository root; the underlying CHARLS and HRS data remain subject to their own data-use agreements and are not relicensed here.
