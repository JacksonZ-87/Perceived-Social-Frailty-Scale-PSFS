# Run from the repository root containing code/ and data/. See README.md.
# PSF Study 2: Validity Analyses for the Fixed PSF-14

# ----------------------------
# 1. Packages
# ----------------------------
required <- c("dplyr", "tidyr", "purrr", "tibble")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
})
options(width = 100)
if (!exists("validity_inputs", inherits = FALSE)) validity_inputs <- readRDS("data/PSF_study_data.rds")$validity
if (!exists("validity_output_dir", inherits = FALSE)) validity_output_dir <- file.path(getwd(), "results", "03_Validity")
dir.create(validity_output_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# 2. Definitions
# ----------------------------
psf_items <- c(
  PSF4 = "i_feel_that_people_in_my_social_circle_take_my_opinions_seriously",
  PSF5 = "i_feel_that_i_am_treated_fairly_and_equally_in_my_social_interactions",
  PSF6 = "i_feel_that_my_abilities_and_contributions_are_recognized_by_others",
  PSF7 = "i_feel_that_there_is_at_least_one_family_member_e_g_parents_siblings_or_children_i_can_turn_to_when_i_need_help",
  PSF10 = "i_feel_that_i_have_at_least_one_person_i_maintain_ongoing_contact_with",
  PSF11 = "i_feel_that_i_have_someone_with_whom_i_can_openly_share_my_personal_thoughts_and_feelings",
  PSF12 = "i_feel_that_i_am_able_to_maintain_close_and_meaningful_relationships_in_my_life_e_g_chatting_meeting_up_sharing_daily_matters",
  PSF13 = "i_feel_that_i_take_part_in_a_sufficient_number_of_social_activities_in_my_life_e_g_community_events_volunteering_interest_groups_job_related_social_activities_religious_or_cultural_activities",
  PSF14 = "i_feel_that_my_financial_resources_allow_me_to_participate_in_social_activities_and_maintain_social_relationships_without_difficulty",
  PSF16 = "i_feel_that_i_have_the_ability_to_help_others_when_they_need_it",
  PSF17 = "i_feel_that_my_physical_and_cognitive_abilities_are_sufficient_for_me_to_participate_in_social_activities",
  PSF18 = "i_feel_confident_in_my_ability_to_manage_my_social_life",
  PSF19 = "i_feel_i_can_stay_positive_and_constructive_when_facing_social_difficulties",
  PSF20 = "i_feel_i_can_take_the_initiative_when_my_social_situation_needs_improvement"
)

psf_domains <- list(
  psf_needs_fulfillment = unname(psf_items[c("PSF4", "PSF5", "PSF6")]),
  psf_social_resources = unname(psf_items[c("PSF7", "PSF10", "PSF11")]),
  psf_social_behaviors = unname(psf_items[c("PSF12", "PSF13")]),
  psf_general_resources = unname(psf_items[c("PSF14", "PSF16", "PSF17")]),
  psf_self_management = unname(psf_items[c("PSF18", "PSF19", "PSF20")])
)

ucla_items <- c(
  "how_often_do_you_feel_that_you_lack_companionship",
  "how_often_do_you_feel_left_out",
  "how_often_do_you_feel_isolated_from_others"
)

promis_items <- c(
  "how_often_do_you_feel_left_out",
  "how_often_do_you_feel_isolated_from_others",
  "how_often_do_you_feel_that_people_barely_know_you",
  "how_often_do_you_feel_that_people_are_around_you_but_not_with_you"
)

phq2_items <- c(
  "little_interest_or_pleasure_in_doing_things",
  "feeling_down_depressed_or_hopeless"
)

bpns_items <- c(
  loved = "when_i_am_in_my_social_relationships_i_feel_loved_and_cared_about",
  distance = "when_i_am_in_my_social_relationships_i_often_feel_a_lot_of_distance_with_others",
  closeness = "when_i_am_in_my_social_relationships_i_feel_a_lot_of_closeness_and_intimacy"
)

frail_items <- list(
  fatigue = "how_much_of_the_time_during_the_past_4_weeks_did_you_feel_tired",
  resistance = "by_yourself_and_not_using_aids_do_you_have_any_difficulty_walking_up_10_steps_without_resting",
  ambulation = "by_yourself_and_not_using_aids_do_you_have_any_difficulty_walking_several_hundred_yards_or_one_block",
  illnesses = c(
    "did_a_doctor_ever_tell_you_that_you_have_the_following_diagnosis_check_all_that_apply",
    paste0("x", 150:158)
  ),
  illness_other_text = "other_diagnosis_provided",
  illness_prefer_not = "x160",
  weight_loss = "have_you_had_weight_loss_of_5_percent_from_your_weight_1_year_ago"
)

demographic_items <- c(
  age = "how_old_are_you_specify_the_number_of_full_years_such_as_65",
  eligibility_age = "to_confirm_eligibility_for_this_study_could_you_please_tell_us_your_age_in_full_years_e_g_65",
  gender = "how_do_you_identify_by_gender",
  education = "what_is_the_highest_level_of_education_you_have_completed",
  income = "which_of_these_categories_best_describe_your_personal_income_for_the_past_12_months_this_should_include_income_before_taxes_from_all_sources_wages_pension_investments_government_support_veterans_benefits_help_from_relatives_rent_from_properties_and_so_on_check_one"
)

as_number <- function(x) suppressWarnings(as.numeric(x))

valid_values <- function(x, allowed) {
  x <- as_number(x)
  ifelse(x %in% allowed, x, NA_real_)
}

complete_mean <- function(data, items) {
  x <- as.data.frame(data[items])
  ifelse(complete.cases(x), rowMeans(x), NA_real_)
}

complete_sum <- function(data, items) {
  x <- as.data.frame(data[items])
  ifelse(complete.cases(x), rowSums(x), NA_real_)
}

cronbach_alpha <- function(data, items) {
  x <- as.data.frame(data[items])
  x <- x[complete.cases(x), , drop = FALSE]
  k <- ncol(x)
  if (nrow(x) < 3 || k < 2) {
    return(NA_real_)
  }
  k / (k - 1) * (1 - sum(vapply(x, var, numeric(1))) / var(rowSums(x)))
}

z_score <- function(x) as.numeric(scale(x))

# HC3 standard errors keep the focal regression inference robust to
# heteroskedasticity without adding another package dependency.
hc3_coefficients <- function(model) {
  x <- model.matrix(model)
  residual <- residuals(model)
  leverage <- hatvalues(model)
  omega <- residual^2 / (1 - leverage)^2
  bread <- solve(crossprod(x))
  vcov_hc3 <- bread %*% crossprod(x, x * omega) %*% bread
  se <- sqrt(diag(vcov_hc3))
  estimate <- coef(model)
  statistic <- estimate / se
  df_residual <- df.residual(model)

  tibble(
    term = names(estimate),
    estimate = unname(estimate),
    robust_se = unname(se),
    conf_low = estimate - qt(.975, df_residual) * se,
    conf_high = estimate + qt(.975, df_residual) * se,
    statistic = unname(statistic),
    p_value = 2 * pt(abs(statistic), df_residual, lower.tail = FALSE)
  )
}

# ----------------------------
# 3. Score Data
# ----------------------------
raw <- validity_inputs$full
key <- validity_inputs$item_key
stopifnot(
  identical(names(psf_items), as.character(key$item)),
  identical(unname(psf_items), as.character(key$item_variable))
)

required_columns <- unique(c(
  "response_id", unname(psf_items), ucla_items, promis_items, phq2_items,
  unname(bpns_items), unlist(frail_items),
  unname(demographic_items), "makizako_total",
  "shah_sfi_logit", "in_general_would_you_say_your_health_is"
))
missing_columns <- setdiff(required_columns, names(raw))
if (length(missing_columns) > 0) {
  stop("Required columns missing from input: ", paste(missing_columns, collapse = ", "))
}

analysis <- raw

# Valid PSF responses are 1-5. The PSF-14 total score is reversed so that
# higher values indicate greater social frailty. Domain scores retain the
# original positive item direction. No total or domain score is prorated.
analysis[unname(psf_items)] <- lapply(
  analysis[unname(psf_items)], valid_values,
  allowed = 1:5
)
analysis$psf14_n_complete <- rowSums(!is.na(analysis[unname(psf_items)]))
analysis$psf14_frailty <- ifelse(
  analysis$psf14_n_complete == 14,
  6 - rowMeans(analysis[unname(psf_items)]),
  NA_real_
)

for (domain_name in names(psf_domains)) {
  analysis[[domain_name]] <- complete_mean(analysis, psf_domains[[domain_name]])
}

# UCLA-3 loneliness (complete 3-item sum).
analysis[ucla_items] <- lapply(analysis[ucla_items], valid_values, allowed = 1:3)
analysis$ucla_loneliness <- complete_sum(analysis, ucla_items)

# PROMIS adapted social isolation (complete 4-item mean). The two non-overlap
# items are retained for the planned overlap sensitivity analysis.
analysis[promis_items] <- lapply(
  analysis[promis_items], valid_values,
  allowed = 1:3
)
analysis$promis_social_isolation <- complete_mean(analysis, promis_items)
analysis$promis_nonoverlap_2item <- complete_mean(analysis, promis_items[3:4])

# PHQ-2: original 1-4 responses become the standard 0-3 item scores.
analysis[phq2_items] <- lapply(analysis[phq2_items], valid_values, allowed = 1:4)
analysis$phq2_item1 <- analysis[[phq2_items[1]]] - 1
analysis$phq2_item2 <- analysis[[phq2_items[2]]] - 1
analysis$phq2 <- complete_sum(analysis, c("phq2_item1", "phq2_item2"))

# BPNS relatedness (complete-item mean).
analysis[unname(bpns_items)] <- lapply(
  analysis[unname(bpns_items)], valid_values,
  allowed = 1:5
)
analysis$bpns_distance_reversed <- 6 - analysis[[bpns_items[["distance"]]]]
analysis$bpns_relatedness <- complete_mean(
  analysis,
  c(bpns_items[["loved"]], "bpns_distance_reversed", bpns_items[["closeness"]])
)

# FRAIL: five components, with all five required for the total score.
fatigue_raw <- valid_values(analysis[[frail_items$fatigue]], 1:5)
resistance_raw <- valid_values(analysis[[frail_items$resistance]], 1:2)
ambulation_raw <- valid_values(analysis[[frail_items$ambulation]], 1:2)
weight_loss_raw <- valid_values(analysis[[frail_items$weight_loss]], 1:2)

analysis$frail_fatigue <- ifelse(is.na(fatigue_raw), NA_real_, fatigue_raw >= 4)
analysis$frail_resistance <- ifelse(is.na(resistance_raw), NA_real_, resistance_raw == 1)
analysis$frail_ambulation <- ifelse(is.na(ambulation_raw), NA_real_, ambulation_raw == 1)
analysis$frail_weight_loss <- ifelse(is.na(weight_loss_raw), NA_real_, weight_loss_raw == 1)

illness_binary <- as.data.frame(lapply(
  analysis[frail_items$illnesses],
  function(x) as.numeric(valid_values(x, 1) == 1)
))
illness_binary[is.na(illness_binary)] <- 0
illness_count <- rowSums(illness_binary)
other_reported <- analysis[[frail_items$illness_other_text]] %in% TRUE
prefer_not <- valid_values(analysis[[frail_items$illness_prefer_not]], 1)
illness_answered <- illness_count > 0 | other_reported | !is.na(prefer_not)
analysis$frail_illness <- ifelse(
  !illness_answered | !is.na(prefer_not),
  NA_real_,
  as.numeric(illness_count >= 5)
)
analysis$frail_physical_frailty <- complete_sum(
  analysis,
  c(
    "frail_fatigue", "frail_resistance", "frail_ambulation",
    "frail_illness", "frail_weight_loss"
  )
)

# Existing validated scoring routines in the project produced these two scores.
# Makizako is retained only when all five component items were answered.
analysis$makizako_social_frailty <- valid_values(analysis$makizako_total, 0:5)
analysis$shah_sfi <- as_number(analysis$shah_sfi_logit)
analysis$overall_health <- valid_values(
  analysis$in_general_would_you_say_your_health_is,
  1:5
)

# Demographic covariates. Sparse gender categories 3/4 are not combined with
# either male or female; they are missing in adjusted models.
analysis$age <- coalesce(
  as_number(analysis[[demographic_items[["age"]]]]),
  as_number(analysis[[demographic_items[["eligibility_age"]]]])
)
analysis$gender <- factor(
  case_when(
    as_number(analysis[[demographic_items[["gender"]]]]) == 1 ~ "Male",
    as_number(analysis[[demographic_items[["gender"]]]]) == 2 ~ "Female",
    TRUE ~ NA_character_
  ),
  levels = c("Male", "Female")
)
analysis$education <- valid_values(
  analysis[[demographic_items[["education"]]]], 1:5
)
analysis$income <- valid_values(
  analysis[[demographic_items[["income"]]]], 1:8
)

print(data.frame(Full_Study2_N = nrow(raw), Complete_PSF14_N = sum(!is.na(analysis$psf14_frailty))), row.names = FALSE)

# ----------------------------
# 4. Descriptives and Reliability
# ----------------------------
score_labels <- c(
  psf14_frailty = "PSF-14 total",
  psf_needs_fulfillment = "Social needs fulfillment",
  psf_social_resources = "Social resources",
  psf_social_behaviors = "Social behaviors and activities",
  psf_general_resources = "General resources",
  psf_self_management = "Self-management abilities",
  makizako_social_frailty = "Makizako social frailty",
  shah_sfi = "Shah Social Frailty Index",
  ucla_loneliness = "UCLA-3 loneliness",
  promis_social_isolation = "PROMIS adapted social isolation",
  frail_physical_frailty = "FRAIL physical frailty",
  bpns_relatedness = "BPNS relatedness satisfaction",
  phq2 = "PHQ-2 depressive symptoms",
  overall_health = "Self-rated health"
)

descriptives <- imap_dfr(score_labels, function(label, variable) {
  x <- analysis[[variable]]
  tibble(
    variable = variable,
    label = label,
    n = sum(!is.na(x)),
    missing = sum(is.na(x)),
    mean = mean(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE),
    minimum = min(x, na.rm = TRUE),
    maximum = max(x, na.rm = TRUE)
  )
})

reliability_sets <- c(
  list(psf14_frailty = unname(psf_items)),
  psf_domains,
  list(
    ucla_loneliness = ucla_items,
    promis_social_isolation = promis_items,
    bpns_relatedness = c(
      bpns_items[["loved"]], "bpns_distance_reversed", bpns_items[["closeness"]]
    ),
    phq2 = c("phq2_item1", "phq2_item2")
  )
)

reliability <- imap_dfr(reliability_sets, function(item_names, scale_name) {
  complete_n_value <- sum(complete.cases(analysis[item_names]))
  alpha_value <- cronbach_alpha(analysis, item_names)
  tibble(
    variable = scale_name,
    label = score_labels[[scale_name]],
    items = length(item_names),
    complete_n = complete_n_value,
    cronbach_alpha = alpha_value
  )
})

print(as.data.frame(descriptives), row.names = FALSE, digits = 5)

# ----------------------------
# 5. Bivariate Associations
# ----------------------------
psf_scores <- c(
  "psf14_frailty", "psf_needs_fulfillment", "psf_social_resources",
  "psf_social_behaviors", "psf_general_resources",
  "psf_self_management"
)
external_scores <- c(
  "makizako_social_frailty", "shah_sfi", "ucla_loneliness",
  "promis_social_isolation", "frail_physical_frailty",
  "bpns_relatedness", "phq2", "overall_health"
)

correlation_row <- function(data, x_name, y_name, method = "pearson") {
  pair <- data[c(x_name, y_name)] %>% drop_na()
  test <- cor.test(pair[[x_name]], pair[[y_name]], method = method, exact = FALSE)
  ci <- if (method == "pearson") test$conf.int else c(NA_real_, NA_real_)

  tibble(
    psf_score = x_name,
    psf_label = if (x_name %in% names(score_labels)) score_labels[[x_name]] else x_name,
    external_measure = y_name,
    external_label = if (y_name %in% names(score_labels)) score_labels[[y_name]] else y_name,
    n = nrow(pair),
    estimate = unname(test$estimate),
    conf_low = unname(ci[1]),
    conf_high = unname(ci[2]),
    p_value = test$p.value,
    method = method
  )
}

bivariate_pearson <- crossing(
  psf_score = psf_scores,
  external_measure = external_scores
) %>%
  pmap_dfr(~ correlation_row(analysis, ..1, ..2, "pearson")) %>%
  mutate(p_bh = p.adjust(p_value, method = "BH"))

bivariate_spearman <- map_dfr(
  external_scores,
  ~ correlation_row(analysis, "psf14_frailty", .x, "spearman")
) %>%
  mutate(p_bh = p.adjust(p_value, method = "BH"))

promis_overlap_sensitivity <- bind_rows(
  correlation_row(
    analysis, "psf14_frailty", "promis_social_isolation", "pearson"
  ),
  correlation_row(
    analysis, "psf14_frailty", "promis_nonoverlap_2item", "pearson"
  ) %>%
    mutate(
      external_label = "PROMIS non-overlap two-item sensitivity",
      external_measure = "promis_nonoverlap_2item"
    )
)

print(as.data.frame(subset(bivariate_pearson, psf_score == "psf14_frailty")), row.names = FALSE, digits = 5)

# ----------------------------
# 6. Known-Groups Validity
# ----------------------------
known_data <- analysis[
  complete.cases(analysis[c("psf14_frailty", "makizako_social_frailty")]),
  c("psf14_frailty", "makizako_social_frailty")
]
known_data$group <- factor(
  ifelse(known_data$makizako_social_frailty == 0, "Nonfrail",
    ifelse(known_data$makizako_social_frailty == 1, "Social prefrail", "Social frail")
  ),
  levels = c("Nonfrail", "Social prefrail", "Social frail")
)
known_group_summary <- do.call(rbind, lapply(levels(known_data$group), function(g) {
  x <- known_data$psf14_frailty[known_data$group == g]
  data.frame(Group = g, n = length(x), Mean = mean(x), SD = sd(x))
}))
known_fit <- aov(psf14_frailty ~ group, data = known_data)
known_anova <- summary(known_fit)[[1]]
known_eta_squared <- known_anova$`Sum Sq`[1] / sum(known_anova$`Sum Sq`)
known_tukey <- TukeyHSD(known_fit)
print(known_group_summary, row.names = FALSE, digits = 5)
print(summary(known_fit))
cat("Eta squared:", known_eta_squared, "\n")
print(known_tukey)

# ----------------------------
# 7. Model Definitions
# ----------------------------
model_outcomes <- c(
  ucla_loneliness = "UCLA-3 loneliness",
  phq2 = "PHQ-2 depressive symptoms",
  overall_health = "Self-rated health"
)

prepare_model_data <- function(data, outcome, extra_predictors = character()) {
  variables <- c(
    outcome, "psf14_frailty", "age", "gender", "education", "income",
    extra_predictors
  )

  model_data <- data[unique(variables)] %>% drop_na()
  model_data$y_z <- z_score(model_data[[outcome]])
  model_data$psf14_z <- z_score(model_data$psf14_frailty)
  model_data$age_z <- z_score(model_data$age)
  model_data$education_z <- z_score(model_data$education)
  model_data$income_z <- z_score(model_data$income)
  if ("makizako_social_frailty" %in% extra_predictors) {
    model_data$makizako_z <- z_score(model_data$makizako_social_frailty)
  }
  if ("shah_sfi" %in% extra_predictors) {
    model_data$shah_z <- z_score(model_data$shah_sfi)
  }
  model_data
}

model_record <- function(model, outcome, model_name, focal_term) {
  focal <- hc3_coefficients(model) %>% filter(term == focal_term)
  model_n <- stats::nobs(model)
  model_summary <- summary(model)
  model_r2 <- model_summary$r.squared
  model_adjusted_r2 <- model_summary$adj.r.squared
  tibble(
    outcome = outcome,
    outcome_label = model_outcomes[[outcome]],
    model = model_name,
    focal_term = focal_term,
    n = model_n,
    standardized_beta = focal$estimate,
    robust_se = focal$robust_se,
    conf_low = focal$conf_low,
    conf_high = focal$conf_high,
    p_value = focal$p_value,
    r_squared = model_r2,
    adjusted_r_squared = model_adjusted_r2
  )
}

full_coefficient_record <- function(model, outcome, model_name) {
  model_n <- stats::nobs(model)
  outcome_name <- outcome
  outcome_label_value <- model_outcomes[[outcome]]
  hc3_coefficients(model) %>%
    mutate(
      outcome = outcome_name,
      outcome_label = outcome_label_value,
      model = model_name,
      n = model_n,
      .before = 1
    )
}

# ----------------------------
# 8. Regression Estimation
# ----------------------------
adjusted_fits <- list()
incremental_fits <- list()
sensitivity_fits <- list()
adjusted_results <- list()
incremental_results <- list()
sensitivity_results <- list()
all_model_coefficients <- list()

for (outcome in names(model_outcomes)) {
  # Demographics + PSF-14.
  adjusted_data <- prepare_model_data(analysis, outcome)
  adjusted_model <- lm(
    y_z ~ age_z + gender + education_z + income_z + psf14_z,
    data = adjusted_data
  )
  adjusted_fits[[outcome]] <- adjusted_model
  adjusted_results[[outcome]] <- model_record(
    adjusted_model, outcome, "Demographics + PSF-14", "psf14_z"
  )
  all_model_coefficients[[paste0(outcome, "_adjusted")]] <-
    full_coefficient_record(adjusted_model, outcome, "Demographics + PSF-14")

  # Primary incremental validity: demographics -> Makizako -> PSF-14.
  incremental_data <- prepare_model_data(
    analysis, outcome, "makizako_social_frailty"
  )
  model_0 <- lm(
    y_z ~ age_z + gender + education_z + income_z,
    data = incremental_data
  )
  model_1 <- update(model_0, . ~ . + makizako_z)
  model_2 <- update(model_1, . ~ . + psf14_z)
  change_test <- anova(model_1, model_2)
  incremental_fits[[outcome]] <- list(
    demographics = model_0,
    plus_makizako = model_1, plus_psf14 = model_2
  )

  incremental_results[[outcome]] <- model_record(
    model_2, outcome, "Demographics + Makizako + PSF-14", "psf14_z"
  ) %>%
    mutate(
      r2_demographics = summary(model_0)$r.squared,
      r2_after_makizako = summary(model_1)$r.squared,
      delta_r2_psf14 = summary(model_2)$r.squared - summary(model_1)$r.squared,
      delta_r2_p_value = change_test$`Pr(>F)`[2]
    )
  all_model_coefficients[[paste0(outcome, "_incremental")]] <-
    full_coefficient_record(
      model_2, outcome, "Demographics + Makizako + PSF-14"
    )

  # Sensitivity A: substitute Shah SFI for Makizako.
  shah_data <- prepare_model_data(analysis, outcome, "shah_sfi")
  shah_0 <- lm(
    y_z ~ age_z + gender + education_z + income_z,
    data = shah_data
  )
  shah_1 <- update(shah_0, . ~ . + shah_z)
  shah_2 <- update(shah_1, . ~ . + psf14_z)
  shah_change <- anova(shah_1, shah_2)

  shah_result <- model_record(
    shah_2, outcome, "Demographics + Shah SFI + PSF-14", "psf14_z"
  ) %>%
    mutate(
      sensitivity = "Shah SFI comparator",
      delta_r2 = summary(shah_2)$r.squared - summary(shah_1)$r.squared,
      delta_r2_p_value = shah_change$`Pr(>F)`[2]
    )

  # Sensitivity B: reverse the Makizako/PSF entry order.
  reverse_1 <- update(model_0, . ~ . + psf14_z)
  reverse_2 <- update(reverse_1, . ~ . + makizako_z)
  reverse_change <- anova(reverse_1, reverse_2)
  reverse_result <- model_record(
    reverse_2, outcome, "Demographics + PSF-14 + Makizako", "makizako_z"
  ) %>%
    mutate(
      sensitivity = "Reverse entry order",
      delta_r2 = summary(reverse_2)$r.squared - summary(reverse_1)$r.squared,
      delta_r2_p_value = reverse_change$`Pr(>F)`[2]
    )

  sensitivity_results[[outcome]] <- bind_rows(shah_result, reverse_result)
  sensitivity_fits[[outcome]] <- list(
    shah_baseline = shah_1, shah_final = shah_2,
    reverse_baseline = reverse_1, reverse_final = reverse_2
  )
}

adjusted_models <- bind_rows(adjusted_results)
incremental_makizako <- bind_rows(incremental_results)
incremental_sensitivities <- bind_rows(sensitivity_results)
model_coefficients <- bind_rows(all_model_coefficients)

# ----------------------------
# 9. Adjusted Output
# ----------------------------
print(as.data.frame(adjusted_models), row.names = FALSE, digits = 5)
for (n in names(adjusted_fits)) {
  cat("\nAdjusted outcome:", n, "\n")
  print(as.data.frame(hc3_coefficients(adjusted_fits[[n]])), row.names = FALSE, digits = 5)
}

# ----------------------------
# 10. Incremental Output
# ----------------------------
print(as.data.frame(incremental_makizako), row.names = FALSE, digits = 5)
for (n in names(incremental_fits)) {
  m <- incremental_fits[[n]]
  cat("\nIncremental outcome:", n, "\n")
  print(anova(m$demographics, m$plus_makizako, m$plus_psf14))
  print(as.data.frame(hc3_coefficients(m$plus_psf14)), row.names = FALSE, digits = 5)
}

# ----------------------------
# 11. Sensitivity Output
# ----------------------------
print(as.data.frame(incremental_sensitivities), row.names = FALSE, digits = 5)
print(as.data.frame(promis_overlap_sensitivity), row.names = FALSE, digits = 5)

# ----------------------------
# 12. Missingness
# ----------------------------
key_variables <- analysis %>%
  transmute(
    response_id,
    age,
    gender,
    education,
    income,
    psf14_n_complete,
    psf14_frailty,
    psf_needs_fulfillment,
    psf_social_resources,
    psf_social_behaviors,
    psf_general_resources,
    psf_self_management,
    makizako_social_frailty,
    shah_sfi,
    ucla_loneliness,
    promis_social_isolation,
    promis_nonoverlap_2item,
    frail_physical_frailty,
    bpns_relatedness,
    phq2,
    overall_health
  )

missingness <- tibble(
  variable = names(key_variables),
  n_available = map_int(key_variables, ~ sum(!is.na(.x))),
  n_missing = map_int(key_variables, ~ sum(is.na(.x))),
  percent_missing = 100 * n_missing / nrow(key_variables)
)

# ----------------------------
# 13. Save Results
# ----------------------------
known_tukey_table <- data.frame(
  Comparison = rownames(known_tukey$group), known_tukey$group,
  row.names = NULL, check.names = FALSE
)
known_anova_table <- data.frame(Term = rownames(known_anova), known_anova, row.names = NULL, check.names = FALSE)
study2_validity_results <- list(
  descriptives = descriptives, reliability = reliability,
  bivariate_pearson = bivariate_pearson, bivariate_spearman = bivariate_spearman,
  promis_overlap_sensitivity = promis_overlap_sensitivity,
  known_group_summary = known_group_summary, known_anova = known_anova_table,
  known_eta_squared = known_eta_squared, known_tukey = known_tukey_table,
  adjusted_models = adjusted_models, incremental_makizako = incremental_makizako,
  incremental_sensitivities = incremental_sensitivities, model_coefficients = model_coefficients,
  missingness = missingness, analysis_data = key_variables,
  models = list(
    known_groups = known_fit, adjusted = adjusted_fits,
    incremental = incremental_fits, sensitivity = sensitivity_fits
  ),
  session_info = capture.output(sessionInfo())
)
saveRDS(study2_validity_results, file.path(validity_output_dir, "Study2_Validity_results.rds"))
for (n in names(study2_validity_results)) {
  if (is.data.frame(study2_validity_results[[n]])) {
    write.csv(study2_validity_results[[n]], file.path(validity_output_dir, paste0("Study2_Validity_", n, ".csv")),
      row.names = FALSE, na = ""
    )
  }
}
writeLines(study2_validity_results$session_info, file.path(validity_output_dir, "Study2_Validity_sessionInfo.txt"))

# ----------------------------
# 14. Session Information
# ----------------------------
sessionInfo()
