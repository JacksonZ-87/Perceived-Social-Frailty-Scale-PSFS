# Sample preparation and comparator scoring

The input file [`data/PSF_study_data.rds`](PSF_study_data.rds) contains selected fields for 1,000 survey records, including incomplete responses. The preparation scripts screen the records, compute the comparator scores, and recreate the sample split. They check the reconstructed inputs against the stored reference data.

## Quality checks

| Step | Retained | Excluded at this step |
|---|---:|---:|
| Survey starters | 1,000 | 0 |
| Completed response status | 855 | 145 |
| More than 300 seconds | 852 | 3 |
| Country code US | 850 | 2 |
| Age difference at most two years, retaining missing age pairs | 842 | 8 |
| Exclude straightlining across the 32 screening items (original columns 21–52) | 806 | 36 |

The age check excludes a record only when both ages are available and differ by more than two years. The straightlining check counts distinct nonmissing responses across the 32 fields in `preparation$straight_columns`. It excludes records with exactly one distinct response.

The preparation scripts use `preparation$raw` in the RDS. This table retains completion status, duration in seconds, and country code for screening. It omits IP addresses, timestamps, original platform IDs, unrelated questionnaire blocks, and diagnostic free text. The 1,000 source records are assigned record IDs R0001–R1000 for the exclusion log. After the quality checks, the 806 retained participants are assigned de-identified study IDs P0001–P0806.

## Fixed random split

[`00c_Split_samples.R`](../code/00c_Split_samples.R) preserves the order of the 806 retained records, sets `RNGkind("Mersenne-Twister", "Inversion", "Rejection")` and `set.seed(20260705)`, and samples 403 row indices without replacement. It sorts the selected indices to preserve row order in `split_1` and assigns the remaining rows to `split_2`.

- `split_1` contains the CFA sample (n = 403).
- `split_2` contains the EFA sample (n = 403).
- The online module uses the same split membership as Study 2.

The two samples share no study IDs. In `results/preparation/split_assignment.csv`, `original_row` refers to the row in the retained sample of 806. The other columns identify the participant, split, and analysis role.

## Makizako five-item score

| Original item | One risk point |
|---|---|
| Do you go out less frequently compared with last year? | Yes |
| Do you sometimes visit your friends? | No |
| Do you feel you are helpful to friends or family? | No |
| Do you live alone? | Yes |
| Do you talk with someone every day? | No |

Raw responses are 1 = Yes, 2 = No, and 3 = Prefer not to answer. Code 3 becomes missing. Sum the five risk points only when all five are available. Total 0 is robust/nonfrail, 1 is socially prefrail, and 2–5 is socially frail. The original five responses and the five risk indicators are retained in the workflow. Recomputed totals match the stored analysis scores.

## Shah Social Frailty Index

The SFI combines age, gender, and eight social predictors. The table maps the survey response codes to the values used in [`00b_Comparator_scoring.R`](../code/00b_Comparator_scoring.R).

| Predictor | Survey codes and SFI values |
|---|---|
| age | Use the main age question, otherwise eligibility age, otherwise 75. |
| gender | Code 1 (Male) scores 0. Code 2 (Female), Other, Prefer not to answer, and missing responses score 1. The [data dictionary](DATA_DICTIONARY.md#demographics) describes gender coding in the adjusted regressions. |
| meetup_child | Score 1 if the respondent has living children and reports meeting them less than once a year or never (frequency code 1). Score 0 in all other cases, including missing responses. |
| activity1 | Frequency of activities with grandchildren, nieces/nephews or neighborhood children. Codes 1–7 = Daily, Several times a week, Once a week, Several times a month, At least once a month, Not in the last month, Never/not relevant. Missing becomes 5. |
| activity2 | Volunteer or charity work, with the same 1–7 frequency responses. Code 7 becomes 1, other observed codes become 0, and missing becomes 1. |
| isolate | Raw 1 = Often becomes 0, raw 2 = Some of the time becomes 1, raw 3 = Hardly ever or never becomes 2. Other/missing becomes 2. This is the SFI item, separate from the adapted PROMIS block. |
| area | Original 1–7 neighborhood-cleanliness grid. Values at least 4 or missing become 1, values below 4 become 0. Exactly one selected grid cell is required to reconstruct the raw value. |
| finance | Original financial-control grid from 0 to 10. Values at least 4 or missing become 1, values below 4 become 0. Exactly one selected grid cell is required. |
| treat | For less courteous or respectful treatment, score 1 for code 1 (Never/not relevant) or 2 (Less than once a year). Score 0 for codes 3–6 and missing responses. |
| work | Employment codes 2 = Employed for wages and 3 = Self-employed become 1. Other/missing becomes 0. These employment categories operationalize working for pay in this survey. |

For the area and finance grids, a response with no selection or multiple selections counts as missing. Apply the default for that predictor.

```r
shah_sfi_logit = -9.210517 +
  0.112097 * age - 0.553411 * gender +
  0.497577 * meetup_child + 0.107782 * activity1 +
  0.484190 * activity2 - 0.255202 * isolate +
  0.351463 * area - 0.438733 * finance -
  0.291638 * treat - 0.553316 * work
```

The PSF analyses use `shah_sfi_logit` as the SFI score. To express the predicted probability as a percentage, use `plogis(shah_sfi_logit) * 100`.

The scoring reference is Sachin J. Shah’s *Detailed instructions to calculate the Social Frailty Index with user input* (March 28, 2023, pp. 2–4), associated with [doi:10.1073/pnas.2209414120](https://doi.org/10.1073/pnas.2209414120).
