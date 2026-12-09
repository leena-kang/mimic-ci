# The obesity paradox and effect heterogeneity in MIMIC-IV
## STATS 420 (Causal Inference, Fall 2026)
We compare in-hospital mortality for patients with BMI >25 versus 18.5 < BMI ≤25 using their last recorded BMI in the year before admission.
We estimate the overall total effect (TE) and baseline subgroup effects (z-TEs) by age, sex and recorded prior Charlson score.

Among 13,744 patients, the overall adjusted mortality difference was -3.10 percentage points (95% bootstrap interval -4.36 to -1.98).
The three direct subgroup comparisons were inconclusive after Holm adjustment.
The overall E-value was 2.05 for the adjusted lower-versus-higher BMI mortality risk ratio of 1.35.

## Prerequisites

1. **Credentialed access to MIMIC-IV on PhysioNet.**
   The data are not in this repository and cannot be redistributed.
   You need a PhysioNet account that has completed the CITI "Data or Specimens Only Research" training, been credentialed, and signed the MIMIC-IV data use agreement.
   Request access at https://physionet.org/content/mimiciv/2.2/ before running anything; approval can take several days.
2. **R 4.6** (developed on R 4.6.1, macOS arm64) with a C/C++ toolchain (Xcode command-line tools on macOS, `build-essential` on Debian/Ubuntu).
3. **System libraries** for `curl`, `openssl` and ICU if they are not already present.
4. **Disk and time.** About 2 GB for the raw tables and ricu imports, roughly 6 minutes to compile the pinned packages, and about 10 minutes for the first download and import.

## Data

The data are MIMIC-IV 2.2 (Johnson et al., PhysioNet).
Only five tables are used:

| Table | File | Used for |
|---|---|---|
| admissions | `hosp/admissions.csv.gz` | index hospitalization, in-hospital death, admission type |
| patients | `hosp/patients.csv.gz` | age, recorded sex |
| icustays | `icu/icustays.csv.gz` | first adult ICU stay |
| omr | `hosp/omr.csv.gz` | outpatient BMI measurements before admission |
| diagnoses_icd | `hosp/diagnoses_icd.csv.gz` | Charlson comorbidity from prior hospitalizations |

`R/setup.R` downloads these files into `data/miiv/` through the `ricu` package.
Downloads need your PhysioNet credentials in two environment variables:

```bash
read -r -p 'PhysioNet username: ' RICU_PHYSIONET_USER
read -r -s -p 'PhysioNet password: ' RICU_PHYSIONET_PASS; printf '\n'
export RICU_PHYSIONET_USER RICU_PHYSIONET_PASS
```

If the five files are already present and verified, setup runs without credentials.

## Run order

```bash
Rscript --vanilla R/setup.R      # packages (~6 min compile), data download/verification, ricu import (once)
Rscript --vanilla R/ett.R        # binary BMI (> 25): overall and baseline subgroup effects (~60 s)
Rscript --vanilla R/dag.R        # two-panel DAG figure
unset RICU_PHYSIONET_USER RICU_PHYSIONET_PASS
```

The number of bootstrap replicates defaults to 500 and can be raised, for example with `CI_BOOTSTRAPS=1000 Rscript --vanilla R/ett.R`.
Each script prints its progress to the console; redirect it if you want a log, for example `Rscript --vanilla R/ett.R > ett.log 2>&1`.

## Layout

```
R/setup.R          packages, data download, checksum verification, ricu import, provenance
R/cohort.R         cohort construction (sourced by ett.R)
R/ett.R            binary-BMI analysis: TV, TE, ETT, AIPW, bootstrap, subgroup differences, E-value, forest
R/dag.R            DAG figure
R/packages.csv     manifest of pinned package versions and MD5 sums
results/           aggregate CSV tables, data-provenance.csv, session-info.txt (committed)
figures/           PNG figures used in the report (committed)
data/, .R-library/ created locally by R/setup.R, ignored by git
```

## Outputs

Tables (`results/`):

- `cohort_flow.csv`, `cohort_summary.csv`, `missingness.csv`, `bmi_selection.csv`, `admission_counts.csv`, `table_counts.csv`: cohort construction and selection.
- `binary_cohort.csv`: the binary-BMI cohort by exposure group.
- `ett_subgroups.csv`: unadjusted (TV), regression and AIPW estimates of the TE, ETT and (regression only) effect on the untreated by subgroup, with bootstrap intervals; `ett_minus_ate.csv`, `ett_subgroup_differences.csv`: direct differences.
- `evalue.csv`: overall lower-versus-higher BMI mortality risk ratio and its E-value.
- `forest_binary_populations.csv`, `forest_binary_subgroups.csv`, `forest_binary_heterogeneity.csv`: causal-forest results for binary BMI.
- `data-provenance.csv`: SHA-256 of every raw file used (written by `R/setup.R`).
- `session-info.txt`: R and package versions from the last `R/ett.R` run, without machine-specific paths.

