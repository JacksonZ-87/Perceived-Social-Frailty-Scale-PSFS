# Run from the repository root containing code/ and data/. See README.md.
# PSF Study 2: Confirmatory Factor Analysis of the PSF-14

# ----------------------------
# 1. Packages
# ----------------------------
if (!requireNamespace("lavaan", quietly = TRUE)) {
  stop('Install the required package first: install.packages("lavaan")')
}
options(width = 100, mc.cores = 1)
if (!exists("psf_output_dir", inherits = FALSE)) {
  psf_output_dir <- file.path(getwd(), "results", "02_CFA")
}
dir.create(psf_output_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# 2. Helpers
# ----------------------------
fit_names <- c(
  "chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.scaled",
  "tli.scaled", "rmsea.scaled", "rmsea.ci.lower.scaled",
  "rmsea.ci.upper.scaled", "srmr"
)
extract_fit <- function(fit, label) {
  x <- lavaan::fitMeasures(fit, fit_names)
  data.frame(
    Model = label, N = sum(lavaan::lavInspect(fit, "nobs")),
    Chi_square = unname(x["chisq.scaled"]), df = unname(x["df.scaled"]),
    p = unname(x["pvalue.scaled"]), CFI = unname(x["cfi.scaled"]),
    TLI = unname(x["tli.scaled"]), RMSEA = unname(x["rmsea.scaled"]),
    RMSEA_90CI_lower = unname(x["rmsea.ci.lower.scaled"]),
    RMSEA_90CI_upper = unname(x["rmsea.ci.upper.scaled"]),
    SRMR = unname(x["srmr"]), row.names = NULL
  )
}

# ----------------------------
# 3. Data
# ----------------------------
if (!exists("psf_inputs", inherits = FALSE)) {
  psf_inputs <- readRDS("data/PSF_study_data.rds")$cfa
}
factor_items <- list(
  social_needs_fulfill = c("PSF4", "PSF5", "PSF6"),
  social_resources = c("PSF7", "PSF10", "PSF11"),
  social_behaviors = c("PSF12", "PSF13"),
  general_resources = c("PSF14", "PSF16", "PSF17"),
  self_management = c("PSF18", "PSF19", "PSF20")
)
items <- unlist(factor_items, use.names = FALSE)
key <- psf_inputs$item_key[match(items, psf_inputs$item_key$item), ]
expected_domain <- rep(names(factor_items), lengths(factor_items))
mapping_ok <- !anyNA(key$item) && identical(key$item, items) &&
  identical(as.character(key$domain), expected_domain)
stopifnot(mapping_ok, all(key$item_variable %in% names(psf_inputs$split1)))
prepare_items <- function(raw) {
  x <- data.frame(lapply(raw[key$item_variable], function(v) {
    v <- suppressWarnings(as.numeric(as.character(v)))
    v[!(v %in% 1:5)] <- NA_real_
    v
  }), check.names = FALSE)
  names(x) <- items
  x
}
psf_data <- prepare_items(psf_inputs$split1)
complete_data <- psf_data[complete.cases(psf_data), , drop = FALSE]
sample_counts <- data.frame(
  Split_1_N = nrow(psf_data), Complete_14_items = nrow(complete_data),
  At_least_one_valid_item = sum(rowSums(!is.na(psf_data)) > 0),
  Canonical_item_matches = sum(key$item == items)
)
print(sample_counts, row.names = FALSE)

# ----------------------------
# 4. Model Syntax
# ----------------------------
model_five <- paste(vapply(names(factor_items), function(f) {
  paste0(f, " =~ ", paste(factor_items[[f]], collapse = " + "))
}, character(1)), collapse = "\n")
model_one <- paste("general_psf =~", paste(items, collapse = " + "))
model_second <- paste(model_five,
  paste("general_psf =~", paste(names(factor_items), collapse = " + ")),
  sep = "\n"
)
cat("Correlated five-factor model:\n", model_five,
  "\n\nOne-factor model:\n", model_one,
  "\n\nSecond-order model:\n", model_second, "\n",
  sep = ""
)

# ----------------------------
# 5. Five-Factor Model
# ----------------------------
fit_five <- lavaan::cfa(model_five,
  data = complete_data,
  ordered = items, estimator = "WLSMV", missing = "listwise",
  std.lv = TRUE, parameterization = "theta", parallel = "no", ncpus = 1
)
print(lavaan::summary(fit_five, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE))

# ----------------------------
# 6. Loadings
# ----------------------------
parameters <- lavaan::parameterEstimates(fit_five, standardized = TRUE)
loadings <- parameters[parameters$op == "=~", c("lhs", "rhs", "std.all", "pvalue")]
names(loadings) <- c("Factor", "Item", "Standardized_loading", "p")
loadings <- loadings[match(items, loadings$Item), ]
loadings$Item_wording <- key$wording[match(loadings$Item, key$item)]
rownames(loadings) <- NULL
print(loadings[c("Factor", "Item", "Standardized_loading", "p")],
  row.names = FALSE, digits = 5
)

# ----------------------------
# 7. Factor Correlations
# ----------------------------
factor_correlations <- parameters[
  parameters$op == "~~" & parameters$lhs != parameters$rhs &
    parameters$lhs %in% names(factor_items) & parameters$rhs %in% names(factor_items),
  c("lhs", "rhs", "std.all", "pvalue")
]
names(factor_correlations) <- c("Factor_1", "Factor_2", "r", "p")
factor_correlation_matrix <- lavaan::lavInspect(fit_five, "cor.lv")
print(factor_correlation_matrix, digits = 5)

# ----------------------------
# 8. CR and AVE
# ----------------------------
reliability <- do.call(rbind, lapply(names(factor_items), function(f) {
  lambda <- loadings$Standardized_loading[loadings$Factor == f]
  theta <- 1 - lambda^2
  data.frame(
    Factor = f, Items = length(lambda),
    CR = sum(lambda)^2 / (sum(lambda)^2 + sum(theta)),
    AVE = mean(lambda^2)
  )
}))
print(reliability, row.names = FALSE, digits = 5)

# ----------------------------
# 9. Alternative Models
# ----------------------------
fit_complete <- function(model) {
  lavaan::cfa(model,
    data = complete_data, ordered = items,
    estimator = "WLSMV", missing = "listwise", std.lv = TRUE,
    parameterization = "theta", parallel = "no", ncpus = 1
  )
}
fit_one <- fit_complete(model_one)
fit_second <- fit_complete(model_second)
fits <- list(
  one_factor = fit_one, correlated_five_factor = fit_five,
  second_order = fit_second
)

# ----------------------------
# 10. One-Factor Output
# ----------------------------
print(lavaan::summary(fit_one, fit.measures = TRUE, standardized = TRUE))

# ----------------------------
# 11. Second-Order Output
# ----------------------------
print(lavaan::summary(fit_second, fit.measures = TRUE, standardized = TRUE))

# ----------------------------
# 12. Model Comparison
# ----------------------------
fit_table <- rbind(
  extract_fit(fit_one, "One-factor"),
  extract_fit(fit_five, "Correlated five-factor"),
  extract_fit(fit_second, "Second-order")
)
print(fit_table, row.names = FALSE, digits = 5)

# ----------------------------
# 13. Difference Test
# ----------------------------
# WLSMV chi-square differences require the scaled nested-model procedure.
difference_test <- suppressWarnings(lavaan::lavTestLRT(
  fit_five, fit_second,
  method = "satorra.2000"
))
print(difference_test)
difference_summary <- data.frame(
  Comparison = "Correlated five-factor vs Second-order",
  Delta_chi_square = as.numeric(difference_test[2, "Chisq diff"]),
  Delta_df = as.numeric(difference_test[2, "Df diff"]),
  p = as.numeric(difference_test[2, "Pr(>Chisq)"])
)
delta_table <- data.frame(
  Model = "Second-order vs Correlated five-factor",
  Delta_CFI = fit_table$CFI[3] - fit_table$CFI[2],
  Delta_TLI = fit_table$TLI[3] - fit_table$TLI[2],
  Delta_RMSEA = fit_table$RMSEA[3] - fit_table$RMSEA[2],
  Delta_SRMR = fit_table$SRMR[3] - fit_table$SRMR[2]
)
print(delta_table, row.names = FALSE, digits = 5)

# ----------------------------
# 14. Higher-Order Loadings
# ----------------------------
second_parameters <- lavaan::parameterEstimates(fit_second, standardized = TRUE)
higher_order_loadings <- second_parameters[
  second_parameters$op == "=~" & second_parameters$lhs == "general_psf",
  c("rhs", "std.all", "pvalue")
]
names(higher_order_loadings) <- c("First_order_dimension", "Loading", "p")
higher_order_loadings$R_squared <- higher_order_loadings$Loading^2
print(higher_order_loadings, row.names = FALSE, digits = 5)

# ----------------------------
# 15. Pairwise Sensitivity
# ----------------------------
fit_pairwise <- lavaan::cfa(model_five,
  data = psf_data,
  ordered = items, estimator = "WLSMV", missing = "pairwise",
  std.lv = TRUE, parameterization = "theta", parallel = "no", ncpus = 1
)
sensitivity_table <- rbind(
  extract_fit(fit_five, "Listwise primary"),
  extract_fit(fit_pairwise, "Pairwise sensitivity")
)
print(sensitivity_table, row.names = FALSE, digits = 5)

# ----------------------------
# 16. Pairwise Output
# ----------------------------
print(lavaan::summary(fit_pairwise, fit.measures = TRUE, standardized = TRUE))

# ----------------------------
# 17. Total Alpha
# ----------------------------
# The manuscript's total-score alpha uses the full Study 2 sample,
# retaining only respondents with valid responses to all 14 items.
full_psf14 <- prepare_items(psf_inputs$full_psf14)
alpha_data <- full_psf14[complete.cases(full_psf14), , drop = FALSE]
k <- ncol(alpha_data)
alpha_total <- k / (k - 1) *
  (1 - sum(vapply(alpha_data, var, numeric(1))) / var(rowSums(alpha_data)))
total_reliability <- data.frame(
  Sample = "Full Study 2 complete cases",
  Total_N = nrow(full_psf14), Complete_N = nrow(alpha_data),
  Items = k, Cronbach_alpha = alpha_total
)
print(total_reliability, row.names = FALSE, digits = 7)

# ----------------------------
# 18. Diagnostics
# ----------------------------
all_fits <- c(fits, list(pairwise_five_factor = fit_pairwise))
diagnostics <- do.call(rbind, lapply(names(all_fits), function(n) {
  f <- all_fits[[n]]
  pe <- lavaan::parameterEstimates(f, standardized = TRUE)
  residuals <- pe$std.all[pe$op == "~~" & pe$lhs == pe$rhs & pe$lhs %in% items]
  lambda <- pe$std.all[pe$op == "=~"]
  lv_cor <- lavaan::lavInspect(f, "cor.lv")
  data.frame(
    Model = n,
    Converged = isTRUE(lavaan::lavInspect(f, "converged")),
    Post_check_passed = isTRUE(lavaan::lavInspect(f, "post.check")),
    No_negative_item_residual = all(residuals >= 0),
    No_absolute_loading_above_1 = all(abs(lambda) <= 1),
    No_absolute_factor_correlation_at_least_1 = all(abs(lv_cor[lower.tri(lv_cor)]) < 1)
  )
}))
print(diagnostics, row.names = FALSE)

# ----------------------------
# 19. Save Results
# ----------------------------
analysis_results <- list(
  sample_counts = sample_counts, item_key = key,
  fit_table = fit_table, loadings = loadings,
  factor_correlations = factor_correlations,
  factor_correlation_matrix = factor_correlation_matrix,
  reliability = reliability, higher_order_loadings = higher_order_loadings,
  difference_summary = difference_summary, difference_test = difference_test,
  delta_table = delta_table, sensitivity_table = sensitivity_table,
  total_reliability = total_reliability, diagnostics = diagnostics,
  models = all_fits, session_info = capture.output(sessionInfo())
)
for (n in names(analysis_results)) {
  if (is.data.frame(analysis_results[[n]])) {
    write.csv(analysis_results[[n]], file.path(psf_output_dir, paste0(n, ".csv")),
      row.names = FALSE, na = ""
    )
  }
}
saveRDS(analysis_results, file.path(psf_output_dir, "cfa_results.rds"))
writeLines(analysis_results$session_info, file.path(psf_output_dir, "sessionInfo.txt"))

# ----------------------------
# 20. Session Information
# ----------------------------
sessionInfo()
