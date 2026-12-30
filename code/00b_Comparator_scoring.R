# ============================================================
# PSF study data preparation
# Run from the repository root. See README.md for the script order.
# ============================================================

library(dplyr)

# ----------------------------
# 1. Load study inputs
# ----------------------------
study_inputs <- readRDS("data/PSF_study_data.rds")
preparation <- study_inputs$preparation
output_dir <- "results/preparation"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

df <- read.csv(file.path(output_dir, "PSF_clean_806.csv"), check.names = FALSE)

# ----------------------------
# 2. Score the five Makizako items
# ----------------------------
# 1 = Yes, 2 = No, 3 = Prefer not to answer.
# Risk points follow Yes, No, No, Yes, No in the item order below.
# Require all five responses. Total 0 = robust, 1 = prefrail, 2-5 = frail.
makizako_items <- c(
  "do_you_go_out_less_frequently_compared_with_last_year",
  "do_you_sometimes_visit_your_friends",
  "do_you_feel_you_are_helpful_to_friends_or_family",
  "do_you_live_alone",
  "do_you_talk_with_someone_every_day"
)
df <- df %>% mutate(across(all_of(makizako_items), ~ na_if(as.numeric(.), 3)))
makizako_scored_items <- c(
  "makizako_q1",
  "makizako_q2",
  "makizako_q3",
  "makizako_q4",
  "makizako_q5"
)

df <- df %>%
  mutate(
    makizako_q1 = if_else(.data[[makizako_items[1]]] == 1, 1, 0, missing = NA_real_),
    makizako_q2 = if_else(.data[[makizako_items[2]]] == 2, 1, 0, missing = NA_real_),
    makizako_q3 = if_else(.data[[makizako_items[3]]] == 2, 1, 0, missing = NA_real_),
    makizako_q4 = if_else(.data[[makizako_items[4]]] == 1, 1, 0, missing = NA_real_),
    makizako_q5 = if_else(.data[[makizako_items[5]]] == 2, 1, 0, missing = NA_real_)
  )

df <- df %>%
  mutate(
    makizako_total = rowSums(
      select(., all_of(makizako_scored_items)),
      na.rm = FALSE
    ),
    makizako_group = case_when(
      makizako_total == 0 ~ "robust",
      makizako_total == 1 ~ "social_prefrail",
      makizako_total >= 2 ~ "social_frail",
      TRUE ~ NA_character_
    )
  )

# ----------------------------
# 3. Restore SFI area and financial-control grid responses
# ----------------------------
# Zero or multiple selected cells gives missing. Then apply the documented
# predictor-specific missing defaults in the next step.
restore_grid_score <- function(data, cols, values) {
  grid_data <- data[cols]
  n_selected <- rowSums(!is.na(grid_data))
  selected_position <- apply(grid_data, 1, function(x) {
    idx <- which(!is.na(x))
    if (length(idx) == 1) idx[1] else NA_integer_
  })
  score <- ifelse(is.na(selected_position), NA_real_, values[selected_position])
  tibble(
    score = score,
    n_selected = n_selected,
    invalid_grid = n_selected > 1
  )
}
local_area_grid <- restore_grid_score(df, preparation$area_columns, 1:7)
financial_control_grid <- restore_grid_score(df, preparation$finance_columns, 0:10)
df$local_area_1_7 <- local_area_grid$score
df$financial_control_0_10 <- financial_control_grid$score
df$local_area_invalid_grid <- local_area_grid$invalid_grid
df$financial_control_invalid_grid <- financial_control_grid$invalid_grid

# ----------------------------
# 4. Score the ten SFI predictors and apply the published coefficients
# ----------------------------
# Child-meeting and respect response orders follow the actual export.
# See SCORING_AND_SPLIT.md for wording, codes, defaults and coefficients.
df <- df %>%
  mutate(
    sfi_age = case_when(
      !is.na(how_old_are_you_specify_the_number_of_full_years_such_as_65) ~
        how_old_are_you_specify_the_number_of_full_years_such_as_65,
      !is.na(to_confirm_eligibility_for_this_study_could_you_please_tell_us_your_age_in_full_years_e_g_65) ~
        to_confirm_eligibility_for_this_study_could_you_please_tell_us_your_age_in_full_years_e_g_65,
      TRUE ~ 75
    ),
    sfi_gender = case_when(
      how_do_you_identify_by_gender == 1 ~ 0,
      how_do_you_identify_by_gender == 2 ~ 1,
      TRUE ~ 1
    ),
    sfi_meetup_child = case_when(
      do_you_have_any_living_children == 1 &
        thinking_about_all_of_your_living_children_how_often_do_you_meet_up_include_both_arranged_and_chance_meetings == 1 ~ 1,
      TRUE ~ 0
    ),
    sfi_activity1 = case_when(
      is.na(do_activities_with_grandchildren_nieces_nephews_or_neighborhood_children) ~ 5,
      TRUE ~ do_activities_with_grandchildren_nieces_nephews_or_neighborhood_children
    ),
    sfi_activity2 = case_when(
      is.na(do_any_other_volunteer_or_charity_work) ~ 1,
      do_any_other_volunteer_or_charity_work == 7 ~ 1,
      TRUE ~ 0
    ),
    sfi_isolate = case_when(
      how_much_of_the_time_do_you_feel_isolated_from_others == 1 ~ 0,
      how_much_of_the_time_do_you_feel_isolated_from_others == 2 ~ 1,
      how_much_of_the_time_do_you_feel_isolated_from_others == 3 ~ 2,
      TRUE ~ 2
    ),
    sfi_area = case_when(
      is.na(local_area_1_7) ~ 1,
      local_area_1_7 >= 4 ~ 1,
      local_area_1_7 < 4 ~ 0
    ),
    sfi_finance = case_when(
      is.na(financial_control_0_10) ~ 1,
      financial_control_0_10 >= 4 ~ 1,
      financial_control_0_10 < 4 ~ 0
    ),
    sfi_treat = case_when(
      in_your_day_to_day_life_how_often_have_you_been_treated_with_less_courtesy_or_respect_than_other_people %in% c(1, 2) ~ 1,
      in_your_day_to_day_life_how_often_have_you_been_treated_with_less_courtesy_or_respect_than_other_people %in% c(3, 4, 5, 6) ~ 0,
      TRUE ~ 0
    ),
    sfi_work = case_when(
      what_is_your_employment_status %in% c(2, 3) ~ 1,
      TRUE ~ 0
    ),
    shah_sfi_logit =
      -9.210517 +
        0.112097 * sfi_age -
        0.553411 * sfi_gender +
        0.497577 * sfi_meetup_child +
        0.107782 * sfi_activity1 +
        0.484190 * sfi_activity2 -
        0.255202 * sfi_isolate +
        0.351463 * sfi_area -
        0.438733 * sfi_finance -
        0.291638 * sfi_treat -
        0.553316 * sfi_work,
    shah_sfi_probability = plogis(shah_sfi_logit) * 100
  )

# ----------------------------
# 5. Check and save comparator scores
# ----------------------------
reference <- study_inputs$validity$full
index <- match(reference$response_id, df$response_id)
stopifnot(
  !anyNA(index),
  isTRUE(all.equal(df$makizako_total[index], reference$makizako_total, tolerance = 1e-12)),
  isTRUE(all.equal(df$shah_sfi_logit[index], reference$shah_sfi_logit, tolerance = 1e-12))
)
score_columns <- c(
  "response_id", makizako_scored_items, "makizako_total", "makizako_group",
  "sfi_age", "sfi_gender", "sfi_meetup_child", "sfi_activity1", "sfi_activity2",
  "sfi_isolate", "sfi_area", "sfi_finance", "sfi_treat", "sfi_work",
  "shah_sfi_logit", "shah_sfi_probability"
)
write.csv(df[score_columns], file.path(output_dir, "comparator_scores.csv"), row.names = FALSE, na = "")
write.csv(df, file.path(output_dir, "PSF_scored_806.csv"), row.names = FALSE, na = "")
cat("Makizako and SFI scores match the stored analysis scores.\n")
