# Run from the repository root containing code/ and data/. See README.md.
# Exploratory Analysis: An Online Parallel Module

# ----------------------------
# 1. Packages
# ----------------------------
required <- c("psych", "GPArotation", "lavaan", "ordinal")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
options(width = 100, mc.cores = 1)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
if (!exists("online_exploratory_inputs", inherits = FALSE)) {
  online_exploratory_inputs <- readRDS("data/PSF_study_data.rds")$online
}
if (!exists("online_exploratory_output_dir", inherits = FALSE)) {
  online_exploratory_output_dir <- file.path(getwd(), "results", "04_Online")
}
dir.create(online_exploratory_output_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# 2. EFA Definitions
# ----------------------------
analysis_seed <- 20261012L
set.seed(analysis_seed)

general_variables <- c(
  "i_feel_that_i_have_people_i_can_talk_to_and_rely_on_when_i_need_support",
  "the_emotional_support_e_g_comfort_care_i_currently_receive_from_others_makes_me_feel_warm_and_loved",
  "i_feel_that_people_in_my_social_circle_take_my_opinions_seriously",
  "i_feel_that_my_social_relationships_are_sufficient_to_meet_my_daily_social_needs",
  "i_feel_that_i_have_at_least_one_person_i_maintain_ongoing_contact_with",
  "i_feel_that_i_have_someone_with_whom_i_can_openly_share_my_personal_thoughts_and_feelings",
  "i_feel_that_i_am_able_to_maintain_close_and_meaningful_relationships_in_my_life_e_g_chatting_meeting_up_sharing_daily_matters",
  "i_feel_that_i_take_part_in_a_sufficient_number_of_social_activities_in_my_life_e_g_community_events_volunteering_interest_groups_job_related_social_activities_religious_or_cultural_activities"
)

online_variables <- c(
  "i_feel_that_i_have_people_online_i_can_talk_to_and_rely_on_when_i_need_support",
  "the_emotional_support_e_g_comfort_care_i_currently_receive_from_others_online_makes_me_feel_warm_and_loved",
  "i_feel_that_people_in_my_online_social_circle_take_my_opinions_seriously",
  "i_feel_that_my_online_social_relationships_are_sufficient_to_meet_my_daily_social_needs",
  "i_feel_that_i_have_at_least_one_person_online_i_maintain_ongoing_contact_with",
  "i_feel_that_i_have_someone_online_with_whom_i_can_openly_share_my_personal_thoughts_and_feelings",
  "i_feel_that_i_am_able_to_maintain_close_and_meaningful_relationships_online_e_g_chatting_sharing_daily_matters_in_online_spaces",
  "i_feel_that_i_take_in_a_sufficient_number_of_online_social_activities_e_g_online_communities_interest_groups_virtual_events"
)

pair_number <- seq_len(8)
general_items <- c("PSF2", "PSF3", "PSF4", "PSF9", "PSF10", "PSF11", "PSF12", "PSF13")
online_items <- paste0("ON", pair_number)
domains <- c(
  rep("social_needs_fulfillment", 3),
  rep("social_resources", 3),
  rep("social_behaviors_and_activities", 2)
)
short_labels <- c(
  "People to talk to and rely on",
  "Emotional support feels warm and loved",
  "Opinions taken seriously",
  "Relationships meet daily social needs",
  "At least one ongoing contact",
  "Someone to share thoughts and feelings with",
  "Maintain close meaningful relationships",
  "Sufficient social activities"
)

item_key <- rbind(
  data.frame(
    item = general_items,
    context = "general_context_unspecified",
    matched_pair = paste0("P", pair_number),
    domain = domains,
    short_label = short_labels,
    variable = general_variables,
    stringsAsFactors = FALSE
  ),
  data.frame(
    item = online_items,
    context = "online_specific",
    matched_pair = paste0("P", pair_number),
    domain = domains,
    short_label = paste0(short_labels, " (online)"),
    variable = online_variables,
    stringsAsFactors = FALSE
  )
)

# Verbatim administered wording from the questionnaire.
on8_administered_wording <- "I feel that I take in a sufficient number of online social activities (e.g., online communities, interest groups, virtual events)."
item_key$administered_wording <- NA_character_
item_key$administered_wording[item_key$item == "ON8"] <- on8_administered_wording

round_numeric <- function(x, digits = 3) {
  numeric_columns <- vapply(x, is.numeric, logical(1))
  x[numeric_columns] <- lapply(x[numeric_columns], round, digits)
  x
}

scalar_or_na <- function(x, index = 1L) {
  if (is.null(x) || length(x) < index) {
    return(NA_real_)
  }
  as.numeric(x[index])
}

clean_ordinal <- function(x) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  x[!x %in% 1:5] <- NA_real_
  x
}

make_item_data <- function(raw_data, variables, item_names) {
  out <- data.frame(
    lapply(raw_data[variables], clean_ordinal),
    check.names = FALSE
  )
  names(out) <- item_names
  out
}

run_parallel_analysis <- function(poly_cor, n_complete, n_iter, seed) {
  n_items <- ncol(poly_cor)
  observed <- psych::fa(
    poly_cor,
    nfactors = 1,
    fm = "pa",
    rotate = "none",
    SMC = FALSE,
    warnings = FALSE
  )$values

  set.seed(seed)
  simulated <- replicate(n_iter, {
    simulated_data <- matrix(
      stats::rnorm(n_complete * n_items),
      nrow = n_complete,
      ncol = n_items
    )
    simulated_cor <- stats::cor(simulated_data)
    psych::fa(
      simulated_cor,
      nfactors = 1,
      fm = "pa",
      rotate = "none",
      SMC = FALSE,
      warnings = FALSE
    )$values
  })
  random_95 <- apply(simulated, 1, stats::quantile, probs = 0.95, na.rm = TRUE)
  first_not_retained <- which(!(observed > random_95))[1]
  suggested_factors <- if (is.na(first_not_retained)) {
    n_items
  } else {
    first_not_retained - 1L
  }

  list(
    observed = observed,
    random_95 = random_95,
    suggested_factors = suggested_factors
  )
}

extract_loadings <- function(fit, analysis_name, n_factors, analysis_key) {
  pattern <- as.data.frame(unclass(fit$loadings), check.names = FALSE)
  names(pattern) <- paste0("F", seq_len(ncol(pattern)))
  pattern$item <- rownames(pattern)
  pattern <- merge(analysis_key, pattern, by = "item", sort = FALSE)
  pattern <- pattern[match(analysis_key$item, pattern$item), , drop = FALSE]

  loading_columns <- paste0("F", seq_len(n_factors))
  loading_matrix <- as.matrix(pattern[loading_columns])
  absolute_loadings <- abs(loading_matrix)
  primary_number <- apply(absolute_loadings, 1, which.max)
  primary_loading <- loading_matrix[cbind(seq_len(nrow(pattern)), primary_number)]
  secondary_loading <- apply(absolute_loadings, 1, function(values) {
    if (length(values) == 1) {
      return(NA_real_)
    }
    sort(values, decreasing = TRUE)[2]
  })

  for (factor_name in paste0("F", 1:3)) {
    if (!factor_name %in% names(pattern)) pattern[[factor_name]] <- NA_real_
  }

  pattern$analysis <- analysis_name
  pattern$n_factors <- n_factors
  pattern$primary_factor <- paste0("F", primary_number)
  pattern$primary_loading <- primary_loading
  pattern$secondary_abs_loading <- secondary_loading
  pattern$loading_gap <- abs(primary_loading) - secondary_loading
  pattern$communality_h2 <- as.numeric(fit$communality[pattern$item])
  pattern$uniqueness_u2 <- as.numeric(fit$uniquenesses[pattern$item])
  pattern$complexity <- as.numeric(fit$complexity[pattern$item])

  pattern[c(
    "analysis", "n_factors", "item", "context", "matched_pair", "domain",
    "short_label", "F1", "F2", "F3", "primary_factor", "primary_loading",
    "secondary_abs_loading", "loading_gap", "communality_h2",
    "uniqueness_u2", "complexity"
  )]
}

run_efa <- function(analysis_name, item_data, analysis_key) {
  complete_data <- item_data[stats::complete.cases(item_data), , drop = FALSE]
  n_complete <- nrow(complete_data)

  poly_result <- psych::polychoric(complete_data, global = TRUE, correct = 0.5)
  poly_cor <- poly_result$rho
  raw_minimum_eigenvalue <- min(eigen(poly_cor, symmetric = TRUE)$values)
  matrix_smoothed <- raw_minimum_eigenvalue <= 1e-06
  if (matrix_smoothed) poly_cor <- psych::cor.smooth(poly_cor)

  kmo <- psych::KMO(poly_cor)
  bartlett <- psych::cortest.bartlett(poly_cor, n = n_complete)

  parallel <- run_parallel_analysis(
    poly_cor = poly_cor,
    n_complete = n_complete,
    n_iter = 100,
    seed = analysis_seed + match(analysis_name, names(analysis_sets))
  )

  parallel_length <- min(length(parallel$observed), length(parallel$random_95))
  suggested_factors <- parallel$suggested_factors
  parallel_table <- data.frame(
    analysis = analysis_name,
    factor_number = seq_len(parallel_length),
    observed_eigenvalue = as.numeric(parallel$observed[seq_len(parallel_length)]),
    random_95th_percentile = as.numeric(parallel$random_95[seq_len(parallel_length)]),
    retained_by_parallel_analysis = seq_len(parallel_length) <= suggested_factors,
    stringsAsFactors = FALSE
  )

  factor_counts <- 1:3
  fits <- lapply(factor_counts, function(n_factors) {
    psych::fa(
      r = poly_cor,
      nfactors = n_factors,
      n.obs = n_complete,
      fm = "pa",
      rotate = if (n_factors == 1) "none" else "oblimin",
      residuals = TRUE,
      SMC = TRUE
    )
  })
  names(fits) <- as.character(factor_counts)

  loading_tables <- lapply(factor_counts, function(n_factors) {
    extract_loadings(fits[[as.character(n_factors)]], analysis_name, n_factors, analysis_key)
  })

  model_fit <- do.call(rbind, lapply(factor_counts, function(n_factors) {
    fit <- fits[[as.character(n_factors)]]
    loading_table <- loading_tables[[n_factors]]
    residual_values <- abs(fit$residual[upper.tri(fit$residual)])
    factor_correlations <- if (is.null(fit$Phi)) {
      numeric(0)
    } else {
      abs(fit$Phi[upper.tri(fit$Phi)])
    }
    data.frame(
      analysis = analysis_name,
      n_complete = n_complete,
      n_factors = n_factors,
      df = scalar_or_na(fit$dof),
      rmsr = scalar_or_na(fit$rms),
      tli = scalar_or_na(fit$TLI),
      rmsea = scalar_or_na(fit$RMSEA, 1),
      rmsea_lower = scalar_or_na(fit$RMSEA, 2),
      rmsea_upper = scalar_or_na(fit$RMSEA, 3),
      bic = scalar_or_na(fit$BIC),
      total_variance_explained = sum(fit$Vaccounted["Proportion Var", ], na.rm = TRUE),
      maximum_abs_residual = max(residual_values, na.rm = TRUE),
      maximum_abs_factor_correlation = if (length(factor_correlations) == 0) {
        NA_real_
      } else {
        max(factor_correlations, na.rm = TRUE)
      },
      n_heywood_h2_gt_1 = sum(loading_table$communality_h2 > 1, na.rm = TRUE),
      n_negative_uniqueness = sum(loading_table$uniqueness_u2 < 0, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))

  factor_correlations <- do.call(rbind, lapply(2:3, function(n_factors) {
    phi <- fits[[as.character(n_factors)]]$Phi
    if (is.null(phi)) {
      return(NULL)
    }
    indices <- which(upper.tri(phi), arr.ind = TRUE)
    data.frame(
      analysis = analysis_name,
      n_factors = n_factors,
      factor_1 = rownames(phi)[indices[, 1]],
      factor_2 = colnames(phi)[indices[, 2]],
      correlation = phi[indices],
      stringsAsFactors = FALSE
    )
  }))

  summary <- data.frame(
    analysis = analysis_name,
    n_total_split2 = nrow(item_data),
    n_complete = n_complete,
    n_items = ncol(complete_data),
    kmo_overall = as.numeric(kmo$MSA),
    bartlett_chisq = as.numeric(bartlett$chisq),
    bartlett_df = as.numeric(bartlett$df),
    bartlett_p = as.numeric(bartlett$p.value),
    parallel_suggested_factors = suggested_factors,
    minimum_polychoric_eigenvalue_raw = raw_minimum_eigenvalue,
    polychoric_matrix_smoothed = matrix_smoothed,
    stringsAsFactors = FALSE
  )

  list(
    summary = summary,
    parallel = parallel_table,
    model_fit = model_fit,
    loadings = do.call(rbind, loading_tables),
    factor_correlations = factor_correlations,
    fits = fits, poly_cor = poly_cor
  )
}

# ----------------------------
# 3. EFA Data
# ----------------------------
raw_data <- online_exploratory_inputs$split2
stopifnot(all(item_key$variable %in% names(raw_data)))
general_data <- make_item_data(raw_data, general_variables, general_items)
online_data <- make_item_data(raw_data, online_variables, online_items)
joint_items <- as.vector(rbind(general_items, online_items))
joint_data <- cbind(general_data, online_data)[joint_items]
analysis_sets <- list(`1_online8` = online_data, `2_general8` = general_data, `3_joint16` = joint_data)
analysis_keys <- list(
  `1_online8` = item_key[item_key$context == "online_specific", ],
  `2_general8` = item_key[item_key$context == "general_context_unspecified", ],
  `3_joint16` = item_key[match(joint_items, item_key$item), ]
)
efa_item_key <- item_key
print(data.frame(
  Set = names(analysis_sets), Split_N = vapply(analysis_sets, nrow, integer(1)),
  Complete_N = vapply(analysis_sets, function(x) sum(complete.cases(x)), integer(1))
), row.names = FALSE)

# ----------------------------
# 4. EFA Estimation
# ----------------------------
efa_runs <- lapply(names(analysis_sets), function(n) run_efa(n, analysis_sets[[n]], analysis_keys[[n]]))
names(efa_runs) <- names(analysis_sets)
combine_efa <- function(n) do.call(rbind, lapply(efa_runs, `[[`, n))
efa_results <- list(
  summary = combine_efa("summary"), parallel = combine_efa("parallel"),
  model_fit = combine_efa("model_fit"), loadings = combine_efa("loadings"),
  factor_correlations = combine_efa("factor_correlations"), runs = efa_runs
)
print(efa_results$summary, row.names = FALSE, digits = 5)

# ----------------------------
# 5. Online EFA Output
# ----------------------------
print(efa_runs$`1_online8`$fits$`1`, digits = 4, cut = 0)

# ----------------------------
# 6. Online Two-Factor Output
# ----------------------------
print(efa_runs$`1_online8`$fits$`2`, digits = 4, cut = 0)

# ----------------------------
# 7. General EFA Output
# ----------------------------
print(efa_runs$`2_general8`$fits$`3`, digits = 4, cut = 0)

# ----------------------------
# 8. Joint EFA Output
# ----------------------------
print(efa_runs$`3_joint16`$fits$`2`, digits = 4, cut = 0)

# ----------------------------
# 9. Joint Loadings
# ----------------------------
joint_loadings <- subset(efa_results$loadings, analysis == "3_joint16" & n_factors == 2)
print(joint_loadings[c("item", "F1", "F2", "communality_h2")], row.names = FALSE, digits = 5)

# ----------------------------
# 10. CFA Definitions
# ----------------------------
general_variables <- c(
  "i_feel_that_i_have_people_i_can_talk_to_and_rely_on_when_i_need_support",
  "the_emotional_support_e_g_comfort_care_i_currently_receive_from_others_makes_me_feel_warm_and_loved",
  "i_feel_that_people_in_my_social_circle_take_my_opinions_seriously",
  "i_feel_that_my_social_relationships_are_sufficient_to_meet_my_daily_social_needs",
  "i_feel_that_i_have_at_least_one_person_i_maintain_ongoing_contact_with",
  "i_feel_that_i_have_someone_with_whom_i_can_openly_share_my_personal_thoughts_and_feelings",
  "i_feel_that_i_am_able_to_maintain_close_and_meaningful_relationships_in_my_life_e_g_chatting_meeting_up_sharing_daily_matters",
  "i_feel_that_i_take_part_in_a_sufficient_number_of_social_activities_in_my_life_e_g_community_events_volunteering_interest_groups_job_related_social_activities_religious_or_cultural_activities"
)
online_variables <- c(
  "i_feel_that_i_have_people_online_i_can_talk_to_and_rely_on_when_i_need_support",
  "the_emotional_support_e_g_comfort_care_i_currently_receive_from_others_online_makes_me_feel_warm_and_loved",
  "i_feel_that_people_in_my_online_social_circle_take_my_opinions_seriously",
  "i_feel_that_my_online_social_relationships_are_sufficient_to_meet_my_daily_social_needs",
  "i_feel_that_i_have_at_least_one_person_online_i_maintain_ongoing_contact_with",
  "i_feel_that_i_have_someone_online_with_whom_i_can_openly_share_my_personal_thoughts_and_feelings",
  "i_feel_that_i_am_able_to_maintain_close_and_meaningful_relationships_online_e_g_chatting_sharing_daily_matters_in_online_spaces",
  "i_feel_that_i_take_in_a_sufficient_number_of_online_social_activities_e_g_online_communities_interest_groups_virtual_events"
)

general_items <- c("PSF2", "PSF3", "PSF4", "PSF9", "PSF10", "PSF11", "PSF12", "PSF13")
online_items <- paste0("ON", 1:8)
joint_items <- c(general_items, online_items)
paired_residuals <- paste(general_items, "~~", online_items, collapse = "\n")

models <- list(
  A1_online_1factor = paste(
    "online =~", paste(online_items, collapse = " + ")
  ),
  A2_online_3content = paste(
    "online_needs =~ ON1 + ON2 + ON3",
    "online_resources =~ ON4 + ON5 + ON6",
    "online_behaviors =~ ON7 + ON8",
    sep = "\n"
  ),
  B1_joint_1factor = paste(
    "common =~", paste(joint_items, collapse = " + ")
  ),
  B2_joint_3content = paste(
    "content_needs =~ PSF2 + PSF3 + PSF4 + ON1 + ON2 + ON3",
    "content_resources =~ PSF9 + PSF10 + PSF11 + ON4 + ON5 + ON6",
    "content_behaviors =~ PSF12 + PSF13 + ON7 + ON8",
    sep = "\n"
  ),
  B3_joint_2context = paste(
    "context_general =~", paste(general_items, collapse = " + "),
    "\ncontext_online =~", paste(online_items, collapse = " + ")
  ),
  B4_joint_2context_paired_residuals = paste(
    "context_general =~", paste(general_items, collapse = " + "),
    "\ncontext_online =~", paste(online_items, collapse = " + "),
    "\n", paired_residuals
  ),
  B5_joint_1factor_paired_residuals = paste(
    "common =~", paste(joint_items, collapse = " + "),
    "\n", paired_residuals
  )
)

models <- models[1:5]
clean_ordinal <- function(x) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  x[!x %in% 1:5] <- NA_real_
  x
}

raw <- online_exploratory_inputs$split1
expected_variables <- c(general_variables, online_variables)
missing_variables <- setdiff(expected_variables, names(raw))
if (length(missing_variables) > 0) {
  stop("Missing expected variables: ", paste(missing_variables, collapse = ", "))
}

general_data <- data.frame(
  lapply(raw[general_variables], clean_ordinal),
  check.names = FALSE
)
online_data <- data.frame(
  lapply(raw[online_variables], clean_ordinal),
  check.names = FALSE
)
names(general_data) <- general_items
names(online_data) <- online_items

online_complete <- online_data[complete.cases(online_data), , drop = FALSE]
joint_data <- cbind(general_data, online_data)
joint_complete <- joint_data[complete.cases(joint_data), , drop = FALSE]

fit_model <- function(model_syntax, data) {
  captured_warnings <- character(0)
  fit <- withCallingHandlers(
    lavaan::cfa(
      model = model_syntax,
      data = data,
      ordered = names(data),
      estimator = "WLSMV",
      missing = "listwise",
      std.lv = TRUE,
      parameterization = "theta"
    ),
    warning = function(warning_condition) {
      captured_warnings <<- c(captured_warnings, conditionMessage(warning_condition))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, warnings = unique(captured_warnings))
}

fit_names <- c(
  "chisq.scaled", "df.scaled", "pvalue.scaled",
  "cfi.scaled", "tli.scaled",
  "rmsea.scaled", "rmsea.ci.lower.scaled", "rmsea.ci.upper.scaled",
  "srmr"
)

# Verbatim administered wording from the questionnaire.
on8_administered_wording <- "I feel that I take in a sufficient number of online social activities (e.g., online communities, interest groups, virtual events)."
item_key$administered_wording <- NA_character_
item_key$administered_wording[item_key$item == "ON8"] <- on8_administered_wording

round_numeric <- function(x, digits = 3) {
  numeric_columns <- vapply(x, is.numeric, logical(1))
  x[numeric_columns] <- lapply(x[numeric_columns], round, digits)
  x
}

get_residual_table <- function(fit, model_name, top_n = Inf) {
  residual_object <- tryCatch(
    lavaan::lavResiduals(fit, type = "cor"),
    error = function(e) NULL
  )
  if (is.null(residual_object) || is.null(residual_object$cov)) {
    return(NULL)
  }
  residual_matrix <- as.matrix(residual_object$cov)
  indices <- which(upper.tri(residual_matrix), arr.ind = TRUE)
  out <- data.frame(
    model = model_name,
    item_1 = rownames(residual_matrix)[indices[, 1]],
    item_2 = colnames(residual_matrix)[indices[, 2]],
    residual_correlation = residual_matrix[indices],
    stringsAsFactors = FALSE
  )
  out <- out[order(abs(out$residual_correlation), decreasing = TRUE), , drop = FALSE]
  head(out, top_n)
}

extract_fit <- function(fit_result, model_name, analysis_group) {
  fit <- fit_result$fit
  values <- lavaan::fitMeasures(fit, fit_names)
  standardized <- lavaan::standardizedSolution(fit, type = "std.all", ci = TRUE)
  loadings <- standardized[standardized$op == "=~", , drop = FALSE]
  latent_cor <- tryCatch(lavaan::lavInspect(fit, "cor.lv"), error = function(e) NULL)
  theta <- tryCatch(lavaan::lavInspect(fit, "theta"), error = function(e) NULL)
  residuals <- get_residual_table(fit, model_name)

  max_latent_correlation <- NA_real_
  minimum_latent_eigenvalue <- NA_real_
  if (!is.null(latent_cor)) {
    minimum_latent_eigenvalue <- min(eigen(latent_cor, symmetric = TRUE)$values)
    if (nrow(latent_cor) > 1) {
      max_latent_correlation <- max(abs(latent_cor[upper.tri(latent_cor)]))
    }
  }

  minimum_theta_eigenvalue <- NA_real_
  maximum_abs_theta_offdiagonal <- NA_real_
  if (!is.null(theta)) {
    minimum_theta_eigenvalue <- min(eigen(theta, symmetric = TRUE)$values)
    if (nrow(theta) > 1) {
      maximum_abs_theta_offdiagonal <- max(abs(theta[upper.tri(theta)]))
    }
  }

  converged <- isTRUE(lavaan::lavInspect(fit, "converged"))
  post_check <- isTRUE(lavaan::lavInspect(fit, "post.check"))
  n_loadings_gt_1 <- sum(abs(loadings$est.std) > 1, na.rm = TRUE)
  theta_positive_definite <- !is.na(minimum_theta_eigenvalue) &&
    minimum_theta_eigenvalue > 1e-08
  latent_correlation_positive_definite <- !is.na(minimum_latent_eigenvalue) &&
    minimum_latent_eigenvalue > 1e-08

  data.frame(
    analysis = analysis_group,
    model = model_name,
    n = as.numeric(lavaan::lavInspect(fit, "nobs")),
    chisq_scaled = unname(values["chisq.scaled"]),
    df_scaled = unname(values["df.scaled"]),
    p_scaled = unname(values["pvalue.scaled"]),
    cfi_scaled = unname(values["cfi.scaled"]),
    tli_scaled = unname(values["tli.scaled"]),
    rmsea_scaled = unname(values["rmsea.scaled"]),
    rmsea_90ci_lower = unname(values["rmsea.ci.lower.scaled"]),
    rmsea_90ci_upper = unname(values["rmsea.ci.upper.scaled"]),
    srmr = unname(values["srmr"]),
    converged = converged,
    post_check = post_check,
    admissible = converged && post_check && theta_positive_definite &&
      latent_correlation_positive_definite && n_loadings_gt_1 == 0,
    minimum_std_loading = min(abs(loadings$est.std), na.rm = TRUE),
    maximum_std_loading = max(abs(loadings$est.std), na.rm = TRUE),
    n_abs_std_loadings_gt_1 = n_loadings_gt_1,
    maximum_abs_latent_correlation = max_latent_correlation,
    minimum_latent_correlation_eigenvalue = minimum_latent_eigenvalue,
    minimum_theta_eigenvalue = minimum_theta_eigenvalue,
    theta_positive_definite = theta_positive_definite,
    maximum_abs_theta_offdiagonal = maximum_abs_theta_offdiagonal,
    maximum_abs_residual_correlation = if (is.null(residuals)) {
      NA_real_
    } else {
      max(abs(residuals$residual_correlation), na.rm = TRUE)
    },
    warnings = if (length(fit_result$warnings) == 0) {
      ""
    } else {
      paste(fit_result$warnings, collapse = " | ")
    },
    stringsAsFactors = FALSE
  )
}

safe_lrt <- function(restricted, unrestricted, comparison, boundary_test) {
  captured_warnings <- character(0)
  result <- tryCatch(
    withCallingHandlers(
      lavaan::lavTestLRT(
        restricted,
        unrestricted,
        method = "satorra.2000",
        A.method = "delta",
        scaled.shifted = TRUE
      ),
      warning = function(warning_condition) {
        captured_warnings <<- c(captured_warnings, conditionMessage(warning_condition))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error_condition) error_condition
  )

  if (inherits(result, "error")) {
    return(data.frame(
      comparison = comparison,
      comparison_type = "scaled nested model comparison",
      chisq_difference = NA_real_,
      df_difference = NA_real_,
      p_value = NA_real_,
      boundary_test = boundary_test,
      note = paste("Test failed:", conditionMessage(result)),
      stringsAsFactors = FALSE
    ))
  }

  result_frame <- as.data.frame(result)
  result_row <- result_frame[nrow(result_frame), , drop = FALSE]
  find_value <- function(pattern) {
    column <- grep(pattern, names(result_row), value = TRUE)
    if (length(column) == 0) {
      return(NA_real_)
    }
    as.numeric(result_row[[column[1]]])
  }
  notes <- captured_warnings
  if (boundary_test) {
    notes <- c(
      notes,
      "Perfect latent correlation is a boundary hypothesis; interpret this test as supportive."
    )
  }
  data.frame(
    comparison = comparison,
    comparison_type = "scaled nested model comparison",
    chisq_difference = find_value("Chisq diff"),
    df_difference = find_value("Df diff"),
    p_value = find_value("Pr\\(>Chisq\\)"),
    boundary_test = boundary_test,
    note = paste(unique(notes), collapse = " | "),
    stringsAsFactors = FALSE
  )
}

# ----------------------------
# 11. CFA Estimation
# ----------------------------
fit_results <- list()
for (model_name in names(models)) {
  model_data <- if (startsWith(model_name, "A")) online_complete else joint_complete
  message("Fitting ", model_name, " ...")
  fit_results[[model_name]] <- fit_model(models[[model_name]], model_data)
}

fits <- lapply(fit_results, `[[`, "fit")
model_fit <- do.call(rbind, lapply(names(fit_results), function(model_name) {
  extract_fit(
    fit_results[[model_name]],
    model_name,
    if (startsWith(model_name, "A")) "A_online8" else "B_joint16"
  )
}))

standardized_loadings <- do.call(rbind, lapply(names(fits), function(model_name) {
  solution <- lavaan::standardizedSolution(fits[[model_name]], type = "std.all", ci = TRUE)
  solution <- solution[solution$op == "=~", , drop = FALSE]
  data.frame(
    model = model_name,
    factor = solution$lhs,
    item = solution$rhs,
    standardized_loading = solution$est.std,
    se = solution$se,
    z = solution$z,
    p_value = solution$pvalue,
    ci_95_lower = solution$ci.lower,
    ci_95_upper = solution$ci.upper,
    stringsAsFactors = FALSE
  )
}))

factor_correlations <- do.call(rbind, lapply(names(fits), function(model_name) {
  solution <- lavaan::standardizedSolution(fits[[model_name]], type = "std.all", ci = TRUE)
  latent_names <- lavaan::lavNames(fits[[model_name]], type = "lv")
  keep <- solution$op == "~~" & solution$lhs != solution$rhs &
    solution$lhs %in% latent_names & solution$rhs %in% latent_names
  solution <- solution[keep, , drop = FALSE]
  if (nrow(solution) == 0) {
    return(NULL)
  }
  data.frame(
    model = model_name,
    factor_1 = solution$lhs,
    factor_2 = solution$rhs,
    correlation = solution$est.std,
    se = solution$se,
    z = solution$z,
    p_value = solution$pvalue,
    ci_95_lower = solution$ci.lower,
    ci_95_upper = solution$ci.upper,
    stringsAsFactors = FALSE
  )
}))

cfa_results <- list(
  fit_table = model_fit, standardized_loadings = standardized_loadings,
  factor_correlations = factor_correlations, models = fits,
  sample_counts = data.frame(Split_N = nrow(raw), Online8_complete_N = nrow(online_complete), Joint16_complete_N = nrow(joint_complete))
)
print(model_fit[c("model", "n", "chisq_scaled", "df_scaled", "cfi_scaled", "tli_scaled", "rmsea_scaled", "srmr")], row.names = FALSE, digits = 5)

# ----------------------------
# 12. CFA Online-Native Results
# ----------------------------
print(lavaan::summary(cfa_results$models$A1_online_1factor, fit.measures = TRUE, standardized = TRUE))

# ----------------------------
# 13. CFA Context-Native Results
# ----------------------------
print(lavaan::summary(cfa_results$models$B3_joint_2context, fit.measures = TRUE, standardized = TRUE))

# ----------------------------
# 14. Alternative CFA Results
# ----------------------------
for (n in c("A2_online_3content", "B1_joint_1factor", "B2_joint_3content")) {
  cat("\nMODEL:", n, "\n")
  print(lavaan::summary(cfa_results$models[[n]], fit.measures = TRUE, standardized = TRUE))
}

# ----------------------------
# 15. CFA Context Correlation
# ----------------------------
print(subset(cfa_results$factor_correlations, model == "B3_joint_2context"), row.names = FALSE, digits = 5)

# ----------------------------
# 16. External Definitions
# ----------------------------
analysis_seed <- 20261012L
bootstrap_repetitions <- 2000L
online_items <- c(
  ON01 = "i_feel_that_i_have_people_online_i_can_talk_to_and_rely_on_when_i_need_support",
  ON02 = "the_emotional_support_e_g_comfort_care_i_currently_receive_from_others_online_makes_me_feel_warm_and_loved",
  ON03 = "i_feel_that_people_in_my_online_social_circle_take_my_opinions_seriously",
  ON04 = "i_feel_that_my_online_social_relationships_are_sufficient_to_meet_my_daily_social_needs",
  ON05 = "i_feel_that_i_have_at_least_one_person_online_i_maintain_ongoing_contact_with",
  ON06 = "i_feel_that_i_have_someone_online_with_whom_i_can_openly_share_my_personal_thoughts_and_feelings",
  ON07 = "i_feel_that_i_am_able_to_maintain_close_and_meaningful_relationships_online_e_g_chatting_sharing_daily_matters_in_online_spaces",
  ON08 = "i_feel_that_i_take_in_a_sufficient_number_of_online_social_activities_e_g_online_communities_interest_groups_virtual_events"
)

online_item_labels <- c(
  ON01 = "People online to talk to and rely on",
  ON02 = "Online emotional support",
  ON03 = "Online opinions taken seriously",
  ON04 = "Online relationships meet social needs",
  ON05 = "At least one ongoing online contact",
  ON06 = "Someone online to share thoughts and feelings with",
  ON07 = "Maintain close meaningful relationships online",
  ON08 = "I feel that I take in a sufficient number of online social activities (e.g., online communities, interest groups, virtual events)."
)

psf14_items <- c(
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

demographic_variables <- c(
  age = "how_old_are_you_specify_the_number_of_full_years_such_as_65",
  eligibility_age = "to_confirm_eligibility_for_this_study_could_you_please_tell_us_your_age_in_full_years_e_g_65",
  gender = "how_do_you_identify_by_gender",
  education = "what_is_the_highest_level_of_education_you_have_completed",
  income = "which_of_these_categories_best_describe_your_personal_income_for_the_past_12_months_this_should_include_income_before_taxes_from_all_sources_wages_pension_investments_government_support_veterans_benefits_help_from_relatives_rent_from_properties_and_so_on_check_one"
)

online_use_variables <- c(
  broadband = "does_your_residence_have_broadband_internet_connection",
  stability = "how_would_you_rate_the_stability_of_your_internet_connection_at_home",
  digital_literacy_1 = "fixing_problems_with_my_internet_connectivity",
  digital_literacy_2 = "using_the_internet_to_find_information",
  digital_literacy_3 = "communicating_online_with_others_e_g_facebook_email",
  digital_literacy_4 = "using_an_online_service_or_app",
  contact_range = "during_the_last_month_about_how_many_different_people_would_you_say_you_have_talked_to_via_the_internet_including_e_mail_chat_rooms_social_networking_sites_and_micro_blogging_sites",
  general_internet = "sending_and_receiving_e_mail_or_for_any_other_purpose_such_as_making_purchases_searching_for_information_or_making_travel_reservations",
  instant_messaging = "instant_messaging",
  social_networking = "social_networking_sites_e_g_facebook",
  stay_in_touch = "stay_in_touch_with_friends_and_family",
  meet_new_people = "meet_new_people_who_share_interests",
  contact_otherwise = "contact_people_you_wouldn_t_meet_otherwise"
)

overall_health_variable <- "in_general_would_you_say_your_health_is"

as_number <- function(x) suppressWarnings(as.numeric(as.character(x)))

valid_values <- function(x, allowed) {
  x <- as_number(x)
  x[!x %in% allowed] <- NA_real_
  x
}

clean_items <- function(data, items, allowed) {
  result <- data.frame(
    lapply(data[unname(items)], valid_values, allowed = allowed),
    check.names = FALSE
  )
  names(result) <- names(items)
  result
}

complete_mean <- function(data) {
  ifelse(complete.cases(data), rowMeans(data), NA_real_)
}

complete_sum <- function(data) {
  ifelse(complete.cases(data), rowSums(data), NA_real_)
}

z_score <- function(x) as.numeric(scale(x))

round_numeric <- function(data, digits = 4) {
  numeric_columns <- vapply(data, is.numeric, logical(1))
  data[numeric_columns] <- lapply(data[numeric_columns], round, digits = digits)
  data
}

format_p <- function(p) {
  ifelse(
    is.na(p), "NA",
    ifelse(p < .001, "< .001", paste0("= ", sprintf("%.3f", p)))
  )
}

bootstrap_correlation <- function(x, y, method, repetitions, seed) {
  keep <- complete.cases(x, y)
  x <- x[keep]
  y <- y[keep]
  n <- length(x)
  if (n < 10 || stats::sd(x) == 0 || stats::sd(y) == 0) {
    return(c(NA_real_, NA_real_))
  }
  set.seed(seed)
  estimates <- replicate(repetitions, {
    index <- sample.int(n, n, replace = TRUE)
    suppressWarnings(stats::cor(x[index], y[index], method = method))
  })
  as.numeric(stats::quantile(estimates, c(.025, .975), na.rm = TRUE))
}

correlation_record <- function(
    data, predictor, outcome, predictor_label, outcome_label,
    method = "spearman", repetitions = bootstrap_repetitions, seed = analysis_seed) {
  pair <- data[complete.cases(data[c(predictor, outcome)]), c(predictor, outcome)]
  x <- pair[[predictor]]
  y <- pair[[outcome]]
  if (nrow(pair) < 10 || stats::sd(x) == 0 || stats::sd(y) == 0) {
    return(data.frame(
      predictor = predictor, predictor_label = predictor_label,
      outcome = outcome, outcome_label = outcome_label,
      method = method, n = nrow(pair), estimate = NA_real_,
      conf_low = NA_real_, conf_high = NA_real_, p_value = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  test <- suppressWarnings(stats::cor.test(x, y, method = method, exact = FALSE))
  interval <- bootstrap_correlation(x, y, method, repetitions, seed)
  data.frame(
    predictor = predictor,
    predictor_label = predictor_label,
    outcome = outcome,
    outcome_label = outcome_label,
    method = method,
    n = nrow(pair),
    estimate = unname(test$estimate),
    conf_low = interval[1],
    conf_high = interval[2],
    p_value = test$p.value,
    stringsAsFactors = FALSE
  )
}

hc3_coefficients <- function(model) {
  x <- stats::model.matrix(model)
  residual <- stats::residuals(model)
  leverage <- stats::hatvalues(model)
  omega <- residual^2 / (1 - leverage)^2
  bread <- solve(crossprod(x))
  covariance <- bread %*% crossprod(x, x * omega) %*% bread
  standard_error <- sqrt(diag(covariance))
  estimate <- stats::coef(model)
  statistic <- estimate / standard_error
  degrees_freedom <- stats::df.residual(model)
  data.frame(
    term = names(estimate),
    estimate = unname(estimate),
    robust_se = unname(standard_error),
    conf_low = estimate - stats::qt(.975, degrees_freedom) * standard_error,
    conf_high = estimate + stats::qt(.975, degrees_freedom) * standard_error,
    statistic = unname(statistic),
    p_value = 2 * stats::pt(abs(statistic), degrees_freedom, lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
}

bootstrap_delta_r2 <- function(data, repetitions, seed) {
  set.seed(seed)
  estimates <- replicate(repetitions, {
    sampled <- data[sample.int(nrow(data), replace = TRUE), , drop = FALSE]
    sampled$gender <- factor(sampled$gender, levels = levels(data$gender))
    result <- tryCatch(
      {
        model_1 <- stats::lm(
          outcome_z ~ age_z + gender + education_z + income_z + psf14_z,
          data = sampled
        )
        model_2 <- stats::update(model_1, . ~ . + online_z)
        summary(model_2)$r.squared - summary(model_1)$r.squared
      },
      error = function(e) NA_real_
    )
    result
  })
  as.numeric(stats::quantile(estimates, c(.025, .975), na.rm = TRUE))
}

nagelkerke_r2 <- function(model, null_model, n) {
  model_loglik <- as.numeric(stats::logLik(model))
  null_loglik <- as.numeric(stats::logLik(null_model))
  numerator <- 1 - exp((2 / n) * (null_loglik - model_loglik))
  denominator <- 1 - exp((2 / n) * null_loglik)
  numerator / denominator
}

safe_lrt_row <- function(restricted_model, full_model) {
  result <- as.data.frame(stats::anova(restricted_model, full_model))
  statistic_column <- grep("LR.stat|Chisq", names(result), value = TRUE)
  p_column <- grep("Pr\\(>Chisq\\)", names(result), value = TRUE)
  data.frame(
    statistic = if (length(statistic_column)) {
      as.numeric(result[nrow(result), statistic_column[1]])
    } else {
      NA_real_
    },
    df = if ("df" %in% names(result)) as.numeric(result[nrow(result), "df"]) else 1,
    p_value = if (length(p_column)) {
      as.numeric(result[nrow(result), p_column[1]])
    } else {
      NA_real_
    }
  )
}

# ----------------------------
# 17. Score Data
# ----------------------------
raw <- online_exploratory_inputs$full

required_columns <- unique(c(
  "response_id", unname(online_items), unname(psf14_items), ucla_items,
  promis_items, phq2_items, unname(demographic_variables),
  unname(online_use_variables), overall_health_variable
))
missing_columns <- setdiff(required_columns, names(raw))
if (length(missing_columns) > 0) {
  stop(
    "Required columns missing from full-sample data: ",
    paste(missing_columns, collapse = ", ")
  )
}

online_clean <- clean_items(raw, online_items, 1:5)
psf14_clean <- clean_items(raw, psf14_items, 1:5)

analysis <- data.frame(
  response_id = raw$response_id,
  online8_positive = complete_mean(online_clean),
  psf14_positive = complete_mean(psf14_clean),
  stringsAsFactors = FALSE
)
analysis$online8_frailty <- 6 - analysis$online8_positive
analysis$psf14_frailty <- 6 - analysis$psf14_positive

ucla_clean <- data.frame(
  lapply(raw[ucla_items], valid_values, allowed = 1:3),
  check.names = FALSE
)
analysis$ucla_loneliness <- complete_sum(ucla_clean)

promis_clean <- data.frame(
  lapply(raw[promis_items], valid_values, allowed = 1:3),
  check.names = FALSE
)
analysis$promis_social_isolation <- complete_mean(promis_clean)

phq2_clean <- data.frame(
  lapply(raw[phq2_items], valid_values, allowed = 1:4),
  check.names = FALSE
)
phq2_scored <- phq2_clean - 1
analysis$phq2_depression <- complete_sum(phq2_scored)

analysis$self_rated_health <- valid_values(raw[[overall_health_variable]], 1:5)

analysis$age <- ifelse(
  !is.na(as_number(raw[[demographic_variables[["age"]]]])),
  as_number(raw[[demographic_variables[["age"]]]]),
  as_number(raw[[demographic_variables[["eligibility_age"]]]])
)
analysis$gender <- factor(
  ifelse(
    as_number(raw[[demographic_variables[["gender"]]]]) == 1, "Male",
    ifelse(as_number(raw[[demographic_variables[["gender"]]]]) == 2, "Female", NA)
  ),
  levels = c("Male", "Female")
)
analysis$education <- valid_values(
  raw[[demographic_variables[["education"]]]], 1:5
)
analysis$income <- valid_values(raw[[demographic_variables[["income"]]]], 1:8)

analysis$no_broadband <- ifelse(
  as_number(raw[[online_use_variables[["broadband"]]]]) %in% 1:2,
  as.numeric(as_number(raw[[online_use_variables[["broadband"]]]]) == 2),
  NA_real_
)
analysis$internet_stability <- valid_values(
  raw[[online_use_variables[["stability"]]]], 1:3
)
analysis$online_contact_range <- valid_values(
  raw[[online_use_variables[["contact_range"]]]], 1:6
)

digital_literacy_items <- c(
  online_use_variables[["digital_literacy_1"]],
  online_use_variables[["digital_literacy_2"]],
  online_use_variables[["digital_literacy_3"]],
  online_use_variables[["digital_literacy_4"]]
)
digital_literacy_clean <- data.frame(
  lapply(raw[digital_literacy_items], valid_values, allowed = 1:5),
  check.names = FALSE
)
analysis$perceived_digital_literacy <- complete_mean(digital_literacy_clean)

internet_use_items <- c(
  online_use_variables[["general_internet"]],
  online_use_variables[["instant_messaging"]],
  online_use_variables[["social_networking"]]
)
internet_use_clean <- data.frame(
  lapply(raw[internet_use_items], valid_values, allowed = 1:5),
  check.names = FALSE
)
analysis$internet_use <- complete_mean(internet_use_clean)

sm_social_items <- c(
  online_use_variables[["stay_in_touch"]],
  online_use_variables[["meet_new_people"]],
  online_use_variables[["contact_otherwise"]]
)
sm_social_clean <- data.frame(
  lapply(raw[sm_social_items], valid_values, allowed = 1:5),
  check.names = FALSE
)
analysis$sm_social <- complete_mean(sm_social_clean)

# ----------------------------
# 18. Online Reliability
# ----------------------------
online_complete <- online_clean[complete.cases(online_clean), , drop = FALSE]
raw_alpha <- suppressWarnings(
  psych::alpha(online_complete, check.keys = FALSE, warnings = FALSE)$total$raw_alpha
)
polychoric_result <- suppressWarnings(
  psych::polychoric(online_complete, global = TRUE, correct = 0.5)
)
ordinal_alpha <- suppressWarnings(
  psych::alpha(
    polychoric_result$rho,
    n.obs = nrow(online_complete),
    check.keys = FALSE,
    warnings = FALSE
  )$total$std.alpha
)

# Reproduce the original CSV precision used for CR and AVE.
cfa_loadings <- round_numeric(cfa_results$standardized_loadings, digits = 3)
cfa_fit_table <- round_numeric(cfa_results$fit_table, digits = 3)
cfa_loadings <- cfa_loadings[
  cfa_loadings$model == "A1_online_1factor", ,
  drop = FALSE
]
cfa_fit_row <- cfa_fit_table[
  cfa_fit_table$model == "A1_online_1factor", ,
  drop = FALSE
]
if (nrow(cfa_loadings) != 8 || nrow(cfa_fit_row) != 1) {
  stop("Expected eight A1 loadings and one A1 fit row in the existing CFA outputs.")
}
lambda <- cfa_loadings$standardized_loading
theta <- 1 - lambda^2
composite_reliability <- sum(lambda)^2 / (sum(lambda)^2 + sum(theta))
average_variance_extracted <- mean(lambda^2)

reliability <- data.frame(
  score = "Online8 frailty",
  scoring = "6 - mean of all eight valid 1-5 responses; no prorating",
  full_sample_n = nrow(raw),
  full_sample_complete_n = nrow(online_complete),
  cronbach_alpha = raw_alpha,
  ordinal_alpha = ordinal_alpha,
  cfa_sample = "Split_1 complete cases",
  cfa_n = cfa_fit_row$n,
  composite_reliability = composite_reliability,
  ave = average_variance_extracted,
  standardized_loading_min = min(lambda),
  standardized_loading_max = max(lambda),
  cfi = cfa_fit_row$cfi_scaled,
  tli = cfa_fit_row$tli_scaled,
  rmsea = cfa_fit_row$rmsea_scaled,
  rmsea_ci_lower = cfa_fit_row$rmsea_90ci_lower,
  rmsea_ci_upper = cfa_fit_row$rmsea_90ci_upper,
  srmr = cfa_fit_row$srmr,
  stringsAsFactors = FALSE
)

print(reliability, row.names = FALSE, digits = 5)

# ----------------------------
# 19. Descriptives
# ----------------------------
item_descriptives <- do.call(rbind, lapply(seq_along(online_items), function(i) {
  item_id <- names(online_items)[i]
  variable <- unname(online_items[i])
  raw_value <- as_number(raw[[variable]])
  valid_value <- valid_values(raw_value, 1:5)
  description <- psych::describe(valid_value)
  data.frame(
    item = item_id,
    label = unname(online_item_labels[item_id]),
    full_sample_n = nrow(raw),
    valid_n = sum(!is.na(valid_value)),
    mean = mean(valid_value, na.rm = TRUE),
    sd = stats::sd(valid_value, na.rm = TRUE),
    skewness = description$skew,
    hard_to_say_n = sum(raw_value == 6, na.rm = TRUE),
    hard_to_say_percent_full_sample = 100 * sum(raw_value == 6, na.rm = TRUE) / nrow(raw),
    other_missing_n = sum(is.na(raw_value) | !raw_value %in% 1:6),
    stringsAsFactors = FALSE
  )
}))

score_description <- psych::describe(analysis$online8_frailty)
score_descriptives <- data.frame(
  item = "Online8 score",
  label = "Online8 frailty score (6 - mean)",
  full_sample_n = nrow(raw),
  valid_n = sum(!is.na(analysis$online8_frailty)),
  mean = mean(analysis$online8_frailty, na.rm = TRUE),
  sd = stats::sd(analysis$online8_frailty, na.rm = TRUE),
  skewness = score_description$skew,
  hard_to_say_n = NA_real_,
  hard_to_say_percent_full_sample = NA_real_,
  other_missing_n = sum(is.na(analysis$online8_frailty)),
  stringsAsFactors = FALSE
)
item_descriptives <- rbind(item_descriptives, score_descriptives)

distribution_specs <- list(
  broadband = list(
    label = "Broadband Internet at residence",
    variable = online_use_variables[["broadband"]],
    codes = 1:3,
    categories = c("Yes", "No", "Prefer not to answer")
  ),
  stability = list(
    label = "Home Internet connection stability",
    variable = online_use_variables[["stability"]],
    codes = 1:4,
    categories = c(
      "Unstable Internet", "Somewhat stable Internet",
      "Stable Internet", "Prefer not to answer"
    )
  ),
  contact_range = list(
    label = "People contacted online in the last month",
    variable = online_use_variables[["contact_range"]],
    codes = 1:7,
    categories = c("0", "1-2", "3-5", "6-10", "11-20", ">20", "Prefer not to answer")
  )
)

confidence_labels <- c(
  "1 Very little confidence", "2", "3", "4", "5 Very much confidence",
  "Prefer not to answer"
)
frequency_labels <- c(
  "1 Rarely/never", "2", "3", "4", "5 Often", "Prefer not to answer"
)

for (key in c(
  "digital_literacy_1", "digital_literacy_2",
  "digital_literacy_3", "digital_literacy_4"
)) {
  distribution_specs[[key]] <- list(
    label = switch(key,
      digital_literacy_1 = "Digital literacy: fixing Internet connectivity",
      digital_literacy_2 = "Digital literacy: finding information online",
      digital_literacy_3 = "Digital literacy: communicating online",
      digital_literacy_4 = "Digital literacy: using an online service or app"
    ),
    variable = online_use_variables[[key]],
    codes = 1:6,
    categories = confidence_labels
  )
}

for (key in c(
  "general_internet", "instant_messaging", "social_networking",
  "stay_in_touch", "meet_new_people", "contact_otherwise"
)) {
  distribution_specs[[key]] <- list(
    label = switch(key,
      general_internet = "Internet use: general purposes",
      instant_messaging = "Internet use: instant messaging",
      social_networking = "Internet use: social networking sites",
      stay_in_touch = "Social interaction: stay in touch",
      meet_new_people = "Social interaction: meet people with shared interests",
      contact_otherwise = "Social interaction: contact people not otherwise met"
    ),
    variable = online_use_variables[[key]],
    codes = 1:6,
    categories = frequency_labels
  )
}

online_use_distributions <- do.call(rbind, lapply(names(distribution_specs), function(key) {
  specification <- distribution_specs[[key]]
  x <- as_number(raw[[specification$variable]])
  valid_denominator <- sum(x %in% specification$codes[specification$codes < max(specification$codes)])
  rows <- lapply(seq_along(specification$codes), function(i) {
    code <- specification$codes[i]
    count <- sum(x == code, na.rm = TRUE)
    data.frame(
      variable = key,
      label = specification$label,
      code = code,
      category = specification$categories[i],
      n = count,
      percent_full_sample = 100 * count / nrow(raw),
      percent_valid_substantive = if (code < max(specification$codes)) {
        100 * count / valid_denominator
      } else {
        NA_real_
      },
      stringsAsFactors = FALSE
    )
  })
  missing_count <- sum(is.na(x) | !x %in% specification$codes)
  rows[[length(rows) + 1]] <- data.frame(
    variable = key,
    label = specification$label,
    code = NA_real_,
    category = "Missing/other",
    n = missing_count,
    percent_full_sample = 100 * missing_count / nrow(raw),
    percent_valid_substantive = NA_real_,
    stringsAsFactors = FALSE
  )
  do.call(rbind, rows)
}))

print(item_descriptives[c("item", "valid_n", "mean", "sd", "skewness", "hard_to_say_percent_full_sample")], row.names = FALSE, digits = 4)

# ----------------------------
# 20. External Correlations
# ----------------------------
online_use_diagnostics <- c(
  no_broadband = "No broadband at residence",
  internet_stability = "Internet connection stability",
  perceived_digital_literacy = "Perceived digital literacy",
  internet_use = "Internet and social-media use frequency",
  sm_social = "Social media use for social interaction",
  online_contact_range = "Online contact range"
)

access_use_correlations <- do.call(rbind, lapply(seq_along(online_use_diagnostics), function(i) {
  variable <- names(online_use_diagnostics)[i]
  label <- unname(online_use_diagnostics[i])
  rbind(
    correlation_record(
      analysis, "online8_frailty", variable,
      "Online8 frailty", label, "pearson",
      seed = analysis_seed + 100L + i
    ),
    correlation_record(
      analysis, "online8_frailty", variable,
      "Online8 frailty", label, "spearman",
      seed = analysis_seed + 200L + i
    )
  )
}))
access_use_correlations$analysis_role <- ifelse(
  access_use_correlations$method == "pearson", "primary", "sensitivity"
)
access_use_correlations$p_bh <- NA_real_
primary_access_rows <- access_use_correlations$method == "pearson"
access_use_correlations$p_bh[primary_access_rows] <- stats::p.adjust(
  access_use_correlations$p_value[primary_access_rows],
  method = "BH"
)

external_outcomes <- c(
  online_contact_range = "Online contact range",
  ucla_loneliness = "UCLA-3 loneliness",
  promis_social_isolation = "PROMIS social isolation",
  phq2_depression = "PHQ-2 depressive symptoms",
  self_rated_health = "Self-rated health"
)

external_correlations <- do.call(rbind, lapply(seq_along(external_outcomes), function(i) {
  outcome <- names(external_outcomes)[i]
  label <- unname(external_outcomes[i])
  seed_offset <- c(
    online_contact_range = 1L, ucla_loneliness = 2L,
    promis_social_isolation = 3L, phq2_depression = 4L, self_rated_health = 6L
  )[[outcome]]
  rbind(
    correlation_record(
      analysis, "online8_frailty", outcome,
      "Online8 frailty", label, "pearson",
      seed = analysis_seed + 300L + seed_offset
    ),
    correlation_record(
      analysis, "online8_frailty", outcome,
      "Online8 frailty", label, "spearman",
      seed = analysis_seed + 200L + seed_offset
    )
  )
}))
external_correlations$analysis_role <- ifelse(
  external_correlations$method == "pearson", "primary", "sensitivity"
)
external_correlations$p_bh <- NA_real_
primary_rows <- external_correlations$method == "pearson"
external_correlations$p_bh[primary_rows] <- stats::p.adjust(
  external_correlations$p_value[primary_rows],
  method = "BH"
)

print(subset(access_use_correlations, method == "pearson"), row.names = FALSE, digits = 5)
print(subset(external_correlations, method == "pearson"), row.names = FALSE, digits = 5)

# ----------------------------
# 21. Incremental OLS
# ----------------------------
continuous_outcomes <- c(
  ucla_loneliness = "UCLA-3 loneliness",
  promis_social_isolation = "PROMIS social isolation",
  phq2_depression = "PHQ-2 depressive symptoms",
  self_rated_health = "Self-rated health"
)

incremental_results <- list()
coefficient_results <- list()

for (i in seq_along(continuous_outcomes)) {
  outcome <- names(continuous_outcomes)[i]
  outcome_label <- unname(continuous_outcomes[i])
  seed_offset <- c(
    ucla_loneliness = 1L, promis_social_isolation = 2L,
    phq2_depression = 3L, self_rated_health = 5L
  )[[outcome]]
  variables <- c(
    outcome, "age", "gender", "education", "income",
    "psf14_frailty", "online8_frailty"
  )
  model_data <- analysis[complete.cases(analysis[variables]), variables]
  model_data$gender <- droplevels(model_data$gender)
  names(model_data)[1] <- "outcome"
  model_data$outcome_z <- z_score(model_data$outcome)
  model_data$age_z <- z_score(model_data$age)
  model_data$education_z <- z_score(model_data$education)
  model_data$income_z <- z_score(model_data$income)
  model_data$psf14_z <- z_score(model_data$psf14_frailty)
  model_data$online_z <- z_score(model_data$online8_frailty)

  model_0 <- stats::lm(
    outcome_z ~ age_z + gender + education_z + income_z,
    data = model_data
  )
  model_1 <- stats::update(model_0, . ~ . + psf14_z)
  model_2 <- stats::update(model_1, . ~ . + online_z)
  comparison_1 <- stats::anova(model_0, model_1)
  comparison_2 <- stats::anova(model_1, model_2)
  robust <- hc3_coefficients(model_2)
  online_row <- robust[robust$term == "online_z", , drop = FALSE]
  psf14_row <- robust[robust$term == "psf14_z", , drop = FALSE]
  delta_interval <- bootstrap_delta_r2(
    model_data, bootstrap_repetitions, analysis_seed + 400L + seed_offset
  )

  online_vif_model <- stats::lm(
    online_z ~ age_z + gender + education_z + income_z + psf14_z,
    data = model_data
  )
  psf14_vif_model <- stats::lm(
    psf14_z ~ age_z + gender + education_z + income_z + online_z,
    data = model_data
  )

  incremental_results[[outcome]] <- data.frame(
    outcome = outcome,
    outcome_label = outcome_label,
    model_family = "OLS with HC3 inference",
    n = nrow(model_data),
    r2_demographics = summary(model_0)$r.squared,
    r2_plus_psf14 = summary(model_1)$r.squared,
    r2_plus_online = summary(model_2)$r.squared,
    delta_r2_psf14 = summary(model_1)$r.squared - summary(model_0)$r.squared,
    psf14_change_f = comparison_1$F[2],
    psf14_change_p = comparison_1$`Pr(>F)`[2],
    delta_r2_online = summary(model_2)$r.squared - summary(model_1)$r.squared,
    delta_r2_online_ci_lower = delta_interval[1],
    delta_r2_online_ci_upper = delta_interval[2],
    online_change_f = comparison_2$F[2],
    online_change_df1 = comparison_2$Df[2],
    online_change_df2 = comparison_2$Res.Df[2],
    online_change_p = comparison_2$`Pr(>F)`[2],
    online_standardized_beta = online_row$estimate,
    online_beta_hc3_se = online_row$robust_se,
    online_beta_ci_lower = online_row$conf_low,
    online_beta_ci_upper = online_row$conf_high,
    online_beta_hc3_p = online_row$p_value,
    psf14_standardized_beta = psf14_row$estimate,
    psf14_beta_ci_lower = psf14_row$conf_low,
    psf14_beta_ci_upper = psf14_row$conf_high,
    online_vif = 1 / (1 - summary(online_vif_model)$r.squared),
    psf14_vif = 1 / (1 - summary(psf14_vif_model)$r.squared),
    online_odds_ratio = NA_real_,
    online_or_ci_lower = NA_real_,
    online_or_ci_upper = NA_real_,
    proportional_odds_online_p = NA_real_,
    stringsAsFactors = FALSE
  )

  coefficients <- robust
  coefficients$outcome <- outcome
  coefficients$outcome_label <- outcome_label
  coefficients$model <- "Demographics + PSF-14 + Online8"
  coefficients$n <- nrow(model_data)
  coefficient_results[[outcome]] <- coefficients[
    c("outcome", "outcome_label", "model", "n", names(robust))
  ]
}

# ----------------------------
# 22. Ordinal Model and BH Adjustment
# ----------------------------
ordinal_variables <- c(
  "online_contact_range", "age", "gender", "education", "income",
  "psf14_frailty", "online8_frailty"
)
ordinal_data <- analysis[complete.cases(analysis[ordinal_variables]), ordinal_variables]
ordinal_data$gender <- droplevels(ordinal_data$gender)
ordinal_data$contact <- ordered(ordinal_data$online_contact_range, levels = 1:6)
ordinal_data$age_z <- z_score(ordinal_data$age)
ordinal_data$education_z <- z_score(ordinal_data$education)
ordinal_data$income_z <- z_score(ordinal_data$income)
ordinal_data$psf14_z <- z_score(ordinal_data$psf14_frailty)
ordinal_data$online_z <- z_score(ordinal_data$online8_frailty)

ordinal_null <- ordinal::clm(contact ~ 1, data = ordinal_data, link = "logit", Hess = TRUE)
ordinal_0 <- ordinal::clm(
  contact ~ age_z + gender + education_z + income_z,
  data = ordinal_data, link = "logit", Hess = TRUE
)
ordinal_1 <- ordinal::clm(
  contact ~ age_z + gender + education_z + income_z + psf14_z,
  data = ordinal_data, link = "logit", Hess = TRUE
)
ordinal_2 <- ordinal::clm(
  contact ~ age_z + gender + education_z + income_z + psf14_z + online_z,
  data = ordinal_data, link = "logit", Hess = TRUE
)

ordinal_change_psf <- safe_lrt_row(ordinal_0, ordinal_1)
ordinal_change_online <- safe_lrt_row(ordinal_1, ordinal_2)
ordinal_coef <- summary(ordinal_2)$coefficients
online_estimate <- ordinal_coef["online_z", "Estimate"]
online_standard_error <- ordinal_coef["online_z", "Std. Error"]
online_p <- ordinal_coef["online_z", "Pr(>|z|)"]
psf_estimate <- ordinal_coef["psf14_z", "Estimate"]
psf_standard_error <- ordinal_coef["psf14_z", "Std. Error"]

# Keep update() inside nominal_test() independent of the caller environment.
ordinal_2$call$data <- ordinal_data

nominal_test_result <- tryCatch(
  as.data.frame(ordinal::nominal_test(ordinal_2)),
  error = function(e) NULL
)
proportional_odds_online_p <- NA_real_
if (!is.null(nominal_test_result)) {
  nominal_test_result$term <- row.names(nominal_test_result)
  p_column <- grep("Pr\\(>Chi", names(nominal_test_result), value = TRUE)
  online_nominal_row <- nominal_test_result$term == "online_z"
  if (length(p_column) > 0 && any(online_nominal_row)) {
    proportional_odds_online_p <- as.numeric(
      nominal_test_result[online_nominal_row, p_column[1]]
    )
  }
}

# The nominal test indicates whether the Online8 effect is constant across all
# contact-range thresholds. A partial proportional-odds model is retained as a
# sensitivity analysis when this assumption is doubtful.
ordinal_2_partial <- ordinal::clm(
  contact ~ age_z + gender + education_z + income_z + psf14_z + online_z,
  nominal = ~online_z,
  data = ordinal_data,
  link = "logit",
  Hess = TRUE
)
partial_change_online <- safe_lrt_row(ordinal_1, ordinal_2_partial)
po_vs_partial <- safe_lrt_row(ordinal_2, ordinal_2_partial)
partial_coefficients <- summary(ordinal_2_partial)$coefficients
partial_rows <- grepl("\\.online_z$", row.names(partial_coefficients))
partial_po_effects <- data.frame(
  threshold = sub("\\.online_z$", "", row.names(partial_coefficients)[partial_rows]),
  nominal_coefficient = partial_coefficients[partial_rows, "Estimate"],
  standard_error = partial_coefficients[partial_rows, "Std. Error"],
  higher_category_odds_ratio = exp(-partial_coefficients[partial_rows, "Estimate"]),
  or_ci_lower = exp(-(
    partial_coefficients[partial_rows, "Estimate"] +
      1.96 * partial_coefficients[partial_rows, "Std. Error"]
  )),
  or_ci_upper = exp(-(
    partial_coefficients[partial_rows, "Estimate"] -
      1.96 * partial_coefficients[partial_rows, "Std. Error"]
  )),
  n = nrow(ordinal_data),
  stringsAsFactors = FALSE
)

ordinal_n <- nrow(ordinal_data)
ordinal_r2_0 <- nagelkerke_r2(ordinal_0, ordinal_null, ordinal_n)
ordinal_r2_1 <- nagelkerke_r2(ordinal_1, ordinal_null, ordinal_n)
ordinal_r2_2 <- nagelkerke_r2(ordinal_2, ordinal_null, ordinal_n)

incremental_results[["online_contact_range"]] <- data.frame(
  outcome = "online_contact_range",
  outcome_label = "Online contact range",
  model_family = "Ordinal logistic regression",
  n = ordinal_n,
  r2_demographics = ordinal_r2_0,
  r2_plus_psf14 = ordinal_r2_1,
  r2_plus_online = ordinal_r2_2,
  delta_r2_psf14 = ordinal_r2_1 - ordinal_r2_0,
  psf14_change_f = ordinal_change_psf$statistic,
  psf14_change_p = ordinal_change_psf$p_value,
  delta_r2_online = ordinal_r2_2 - ordinal_r2_1,
  delta_r2_online_ci_lower = NA_real_,
  delta_r2_online_ci_upper = NA_real_,
  online_change_f = ordinal_change_online$statistic,
  online_change_df1 = ordinal_change_online$df,
  online_change_df2 = NA_real_,
  online_change_p = ordinal_change_online$p_value,
  online_standardized_beta = online_estimate,
  online_beta_hc3_se = online_standard_error,
  online_beta_ci_lower = online_estimate - 1.96 * online_standard_error,
  online_beta_ci_upper = online_estimate + 1.96 * online_standard_error,
  online_beta_hc3_p = online_p,
  psf14_standardized_beta = psf_estimate,
  psf14_beta_ci_lower = psf_estimate - 1.96 * psf_standard_error,
  psf14_beta_ci_upper = psf_estimate + 1.96 * psf_standard_error,
  online_vif = NA_real_,
  psf14_vif = NA_real_,
  stringsAsFactors = FALSE
)
incremental_results[["online_contact_range"]]$online_odds_ratio <- exp(online_estimate)
incremental_results[["online_contact_range"]]$online_or_ci_lower <- exp(
  online_estimate - 1.96 * online_standard_error
)
incremental_results[["online_contact_range"]]$online_or_ci_upper <- exp(
  online_estimate + 1.96 * online_standard_error
)
incremental_results[["online_contact_range"]]$proportional_odds_online_p <- proportional_odds_online_p

ordinal_coefficients <- data.frame(
  outcome = "online_contact_range",
  outcome_label = "Online contact range",
  model = "Demographics + PSF-14 + Online8",
  n = ordinal_n,
  term = row.names(ordinal_coef),
  estimate = ordinal_coef[, "Estimate"],
  robust_se = ordinal_coef[, "Std. Error"],
  conf_low = ordinal_coef[, "Estimate"] - 1.96 * ordinal_coef[, "Std. Error"],
  conf_high = ordinal_coef[, "Estimate"] + 1.96 * ordinal_coef[, "Std. Error"],
  statistic = ordinal_coef[, "z value"],
  p_value = ordinal_coef[, "Pr(>|z|)"],
  stringsAsFactors = FALSE
)
coefficient_results[["online_contact_range"]] <- ordinal_coefficients

incremental_validity <- do.call(rbind, incremental_results)
# Apply BH adjustment to the four F-change tests reported in Table S12.
table4_outcomes <- c(
  "ucla_loneliness", "promis_social_isolation",
  "phq2_depression", "self_rated_health"
)
table4_rows <- incremental_validity$outcome %in% table4_outcomes
stopifnot(sum(table4_rows) == 4L)
incremental_validity$online_change_p_bh <- NA_real_
incremental_validity$online_change_p_bh[table4_rows] <- stats::p.adjust(
  incremental_validity$online_change_p[table4_rows],
  method = "BH"
)
incremental_validity$partial_po_change_chisq <- NA_real_
incremental_validity$partial_po_change_df <- NA_real_
incremental_validity$partial_po_change_p <- NA_real_
incremental_validity$po_vs_partial_chisq <- NA_real_
incremental_validity$po_vs_partial_df <- NA_real_
incremental_validity$po_vs_partial_p <- NA_real_
ordinal_result_row <- incremental_validity$outcome == "online_contact_range"
incremental_validity$partial_po_change_chisq[ordinal_result_row] <-
  partial_change_online$statistic
incremental_validity$partial_po_change_df[ordinal_result_row] <-
  partial_change_online$df
incremental_validity$partial_po_change_p[ordinal_result_row] <-
  partial_change_online$p_value
incremental_validity$po_vs_partial_chisq[ordinal_result_row] <-
  po_vs_partial$statistic
incremental_validity$po_vs_partial_df[ordinal_result_row] <-
  po_vs_partial$df
incremental_validity$po_vs_partial_p[ordinal_result_row] <-
  po_vs_partial$p_value
model_coefficients <- do.call(rbind, coefficient_results)

# ----------------------------
# 23. Incremental Results
# ----------------------------
ols_incremental <- subset(incremental_validity, model_family == "OLS with HC3 inference")
print(ols_incremental[c("outcome", "n", "delta_r2_online", "online_change_p_bh", "online_standardized_beta", "online_beta_ci_lower", "online_beta_ci_upper", "psf14_standardized_beta")], row.names = FALSE, digits = 5)

# ----------------------------
# 24. OLS Results
# ----------------------------
for (n in names(continuous_outcomes)) {
  vars <- c(n, "age", "gender", "education", "income", "psf14_frailty", "online8_frailty")
  d <- analysis[complete.cases(analysis[vars]), vars]
  d$gender <- droplevels(d$gender)
  names(d)[1] <- "outcome"
  for (v in c("outcome", "age", "education", "income", "psf14_frailty", "online8_frailty")) d[[paste0(v, "_z")]] <- z_score(d[[v]])
  m0 <- lm(outcome_z ~ age_z + gender + education_z + income_z, data = d)
  m1 <- update(m0, . ~ . + psf14_frailty_z)
  m2 <- update(m1, . ~ . + online8_frailty_z)
  cat("\nOUTCOME:", n, "\n")
  print(anova(m0, m1, m2))
  print(hc3_coefficients(m2))
}

# ----------------------------
# 25. Save Results
# ----------------------------
external_results <- list(
  reliability = reliability, item_descriptives = item_descriptives,
  distributions = online_use_distributions, access_use_correlations = access_use_correlations,
  correlations = external_correlations, incremental = ols_incremental,
  supplementary_contact_range_incremental = incremental_validity[ordinal_result_row, , drop = FALSE],
  coefficients = model_coefficients, partial_po_effects = partial_po_effects
)
online_exploratory_results <- list(
  efa = efa_results, cfa = cfa_results, external = external_results,
  item_key = efa_item_key, session_info = capture.output(sessionInfo())
)
saveRDS(
  online_exploratory_results,
  file.path(online_exploratory_output_dir, "Online_Exploratory_Analysis_results.rds")
)
for (phase in c("efa", "cfa", "external")) {
  for (n in names(online_exploratory_results[[phase]])) {
    if (is.data.frame(online_exploratory_results[[phase]][[n]])) {
      write.csv(online_exploratory_results[[phase]][[n]],
        file.path(
          online_exploratory_output_dir,
          paste0("Online_Exploratory_Analysis_", phase, "_", n, ".csv")
        ),
        row.names = FALSE, na = ""
      )
    }
  }
}
writeLines(
  online_exploratory_results$session_info,
  file.path(online_exploratory_output_dir, "Online_Exploratory_Analysis_sessionInfo.txt")
)

# ----------------------------
# 26. Session Information
# ----------------------------
sessionInfo()
