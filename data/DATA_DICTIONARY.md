# PSF data dictionary

[`data/PSF_study_data.rds`](PSF_study_data.rds) is an R list containing the Study 2 survey data and the exploratory online module. From the repository root, run `study <- readRDS("data/PSF_study_data.rds")` followed by `names(study)`.

| Component | Contents |
| --- | --- |
| `study$preparation` | Selected fields for 1,000 survey records in `raw`, item mappings, screening variables, expected sample counts, and the split seed. |
| `study$efa` | Responses to 23 core items in the EFA sample and the item key. |
| `study$cfa` | The CFA sample, the selected 14 items for the full sample, and the item key. |
| `study$validity` | Full-sample variables and the item key for validity analyses. |
| `study$online` | General and online item data for the two subsamples and variables for the full-sample analyses. |
| `study$core_full` | Study IDs and the original 23 core response codes for the 806 retained participants. |
| `study$split_assignment` | Study ID, row number in the retained sample, split, and analysis role. |

The preparation scripts rebuild the analysis inputs from `study$preparation$raw` and check them against the stored reference data. The analysis scripts then use the reconstructed inputs.

## Identifiers and sample structure

`response_id` identifies each of the 806 retained participants (P0001–P0806). The input file omits the original survey platform IDs. Study 2 and the online module use the same [sample split](SCORING_AND_SPLIT.md#fixed-random-split). The file `results/preparation/split_assignment.csv` records each participant’s assignment.

## Demographics

| Field | Coding and use |
|---|---|
| Gender (`how_do_you_identify_by_gender`) | 1 = Male (373), 2 = Female (426), 3 = Other (3), 4 = Prefer not to answer (3), missing (1). Table S2 groups codes 3, 4, and missing as Other/not reported (7/806, 0.87%). Adjusted regressions use codes 1 and 2 and treat all other values as missing. See [SFI scoring](SCORING_AND_SPLIT.md#shah-social-frailty-index) for the index coding. |
| Education (`what_is_the_highest_level_of_education_you_have_completed`) | 1 = Less than high school (5), 2 = High school or equivalent (143), 3 = Some college or associate degree (300), 4 = Bachelor's degree (216), 5 = Graduate or professional degree (142). Models use the numeric 1–5 coding. |
| Income (variable name contains `personal_income_for_the_past_12_months`) | 1 = Less than $10,000, 2 = $10,000–$19,999, 3 = $20,000–$34,999, 4 = $35,000–$49,999, 5 = $50,000–$74,999, 6 = $75,000–$99,999, 7 = $100,000–$249,999, 8 = $250,000 or more. Code 9 occurs for 21 participants and is treated as missing by `valid_values(..., 1:8)`. |
| Main age (`how_old_are_you_specify_the_number_of_full_years_such_as_65`) | Age in whole years. Table S2 uses this field alone (n = 803, M = 69.50, SD = 6.26). |
| Eligibility age (`to_confirm_eligibility_for_this_study_could_you_please_tell_us_your_age_in_full_years_e_g_65`) | Regressions use the main age when available and the eligibility age for the three participants missing the main age. The sample includes 13 participants whose two reported ages differed by one or two years. |

Demographic counts refer to the 806 retained participants. The data file omits the race and ethnicity variables reported in Table S2.

## PSF items

The 23 core items (PSF1–PSF23) use a scale from 1 (I disagree completely) to 5 (I agree completely). Both `study$core_full` and `results/preparation/PSF_core23_full_sample.csv` preserve the original codes for all 806 participants, including 6 (“Hard to say”). Before scoring or fitting models, the scripts treat values outside 1–5 as missing.

| Score | Items | Scoring |
| --- | --- | --- |
| PSF-14 total | PSF4–7, PSF10–14, PSF16–20 | Subtract the mean of all 14 items from 6. Higher scores indicate greater perceived social frailty. |
| Domain scores | The items in each of the five domains in `study$cfa$item_key` | Take the mean of all items in each domain. Higher scores indicate greater perceived adequacy. |
| Online total | ON1–ON8 | Subtract the mean of all eight items from 6. Higher scores indicate greater perceived social frailty online. |

Each score requires valid responses to all of its items. The online items follow the same 1–5 coding and missing-value rule. Their general counterparts are PSF2–4 and PSF9–13, in that order. General items allow respondents to consider online interactions.

ON8 appears in the code and output labels as administered, “I feel that I take in a sufficient number of online social activities (e.g., online communities, interest groups, virtual events).”

## Internet access and use

| Measure and original variable/item | Coding and score |
|---|---|
| Broadband (`does_your_residence_have_broadband_internet_connection`) | 1 = Yes, 2 = No. `no_broadband` is 0 for Yes and 1 for No. Other values are missing. |
| Stability (`how_would_you_rate_the_stability_of_your_internet_connection_at_home`) | 1 = Unstable Internet, 2 = Somewhat stable Internet, 3 = Stable Internet. Higher is more stable. Other values are missing. |
| Perceived digital literacy | Four items, Fixing problems with my internet connectivity, Using the internet to find information, Communicating online with others (e.g., Facebook, email), Using an online service or app. Responses 1 = very little confidence to 5 = very much confidence. Complete four-item mean. |
| Internet-use frequency | Three items, Sending and receiving e-mail or for any other purpose such as making purchases/searching for information/making travel reservations, Instant messaging, Social networking sites (e.g., Facebook). Responses 1 = Rarely/never to 5 = Often. Complete three-item mean. |
| Social-media interaction | Three items, Stay in touch with friends and family, Meet new people who share interests, Contact people you wouldn't meet otherwise. Responses 1 = Rarely/never to 5 = Often. Complete three-item mean. |
| Online contact range | "During the last month, about how many different people would you say you have talked to via the Internet, including e-mail, chat rooms, social networking sites, and micro-blogging sites?" Codes 1 = 0 people, 2 = 1–2, 3 = 3–5, 4 = 6–10, 5 = 11–20, 6 = More than 20. This is an ordered category score. |

Scale means require complete responses. Values outside the listed ranges count as missing. See `online_use_variables` in [`04_Online.R`](../code/04_Online.R) for the original variable names.

## External measures

| Measure | Scoring |
| --- | --- |
| UCLA-3 loneliness | Sum all three items, each scored 1–3. |
| Adapted PROMIS social isolation | Average all four items, each scored 1–3. Two items also appear in UCLA-3 (feeling left out and feeling isolated from others). The sensitivity score `promis_nonoverlap_2item` averages the other two items. |
| PHQ-2 depressive symptoms | Recode both items from 1–4 to 0–3 and sum them. |
| BPNS relatedness | Reverse the distance item as `6 - response` and average all three items, each scored 1–5. |
| Self-rated health | 1 = poor through 5 = excellent. |
| FRAIL physical frailty | Sum all five components. The illness component scores 1 for five or more of the ten listed diagnoses and 0 for fewer, provided the question was answered. |

Each multi-item score requires complete responses. The FRAIL illness component is missing if the participant declined to answer or selected no listed diagnoses and provided no other diagnosis. The flag `other_diagnosis_provided` records whether the participant supplied a written response. It adds no diagnoses to the count. The RDS omits the free text.

[`00b_Comparator_scoring.R`](../code/00b_Comparator_scoring.R) recomputes the Makizako and Shah SFI scores from the original items and checks them against `makizako_total` and `shah_sfi_logit` with a tolerance of `1e-12`. See [sample preparation and scoring](SCORING_AND_SPLIT.md) for the item codes, coefficients, and missing-value rules.

## Online factor analysis outputs

[`04_Online.R`](../code/04_Online.R) fits one-, two-, and three-factor solutions for the eight online items, the eight matched general items, and the combined set. The following files are in `results/04_Online/`.

- `Online_Exploratory_Analysis_efa_parallel.csv` gives the observed eigenvalues and simulated thresholds.
- `Online_Exploratory_Analysis_efa_model_fit.csv` reports fit statistics for each solution.
- `Online_Exploratory_Analysis_efa_loadings.csv` gives the item loadings by solution.
