# Perceived Social Frailty Scale (PSF-14)

This repository contains the data and R scripts for Study 2 and the exploratory online module. Run [`code/run_all.R`](code/run_all.R) to reproduce participant screening, scoring, and the statistical analyses.

- [`code/`](code/) contains the R scripts and package versions.
- [`data/`](data/) contains the study data, data dictionary, and scoring instructions.

## Software requirements

The workflow was tested with R 4.4.1 and the packages listed in [PACKAGE_VERSIONS.txt](code/PACKAGE_VERSIONS.txt).

## Running the analyses

Download and extract the repository, keeping the folder structure intact. Start a fresh R session. In RStudio, choose **Session → Set Working Directory → Choose Directory** and select the folder containing `README.md`, `code/`, and `data/`.

Install any missing packages from the R console.

```r
packages <- c("dplyr", "tidyr", "purrr", "tibble", "psych",
              "GPArotation", "nFactors", "lavaan", "ordinal")
missing_pkgs <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) install.packages(missing_pkgs)
```

Run the full workflow.

```r
source("code/run_all.R")
```

## Analysis workflow

The scripts run in the order below. Output paths are relative to `results/`.

| Script | Task | Output folder |
| --- | --- | --- |
| [`00a_Data_check.R`](code/00a_Data_check.R) | Apply the eligibility and response quality checks. | `preparation/` |
| [`00b_Comparator_scoring.R`](code/00b_Comparator_scoring.R) | Recompute the Makizako score and Shah Social Frailty Index. | `preparation/` |
| [`00c_Split_samples.R`](code/00c_Split_samples.R) | Recreate the split with seed `20260705` and verify the analysis inputs. | `preparation/` |
| [`01_EFA.R`](code/01_EFA.R) | Run exploratory factor analysis (EFA) on the 23 candidate items. | `01_EFA/` |
| [`02_CFA.R`](code/02_CFA.R) | Run confirmatory factor analysis (CFA) and estimate PSF-14 reliability. | `02_CFA/` |
| [`03_Validity.R`](code/03_Validity.R) | Assess external associations and incremental concurrent validity. | `03_Validity/` |
| [`04_Online.R`](code/04_Online.R) | Analyze the eight online items and their matched general items. | `04_Online/` |

## Expected outputs

The workflow creates `results/` at the repository root and saves tables and fitted models there. Check these files after the run.

| File | Expected result |
| --- | --- |
| `results/preparation/sample_flow.csv` | 1,000 → 855 → 852 → 850 → 842 → 806 records |
| `results/preparation/split_assignment.csv` | 403 participants in each of the CFA and EFA samples, with no overlap |
| `results/sessionInfo.txt` | R and package versions for your session |

## Data and scoring documentation

- [Data dictionary](data/DATA_DICTIONARY.md) describes the RDS contents, response codes, and measures.
- [Sample preparation and scoring](data/SCORING_AND_SPLIT.md) covers screening, the sample split, and comparator scoring.

The RDS and some generated files contain participant-level records. Keep the `results/` folder local to protect participant privacy.
