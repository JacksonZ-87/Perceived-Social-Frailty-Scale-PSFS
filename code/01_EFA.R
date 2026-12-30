# Run from the repository root containing code/ and data/. See README.md.
# PSF Study 2: 23-Item EFA
# To run this script separately, use source("code/01_EFA.R", local = new.env()).
# New results are written to results/01_EFA/.
# Includes supplementary numerical scree diagnostics.

# ----------------------------
# 1. Packages
# ----------------------------
required <- c("psych", "GPArotation", "nFactors")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install packages first: ", paste(missing, collapse = ", "))
options(width = 100, mc.cores = 1)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
dir.create("results/01_EFA", recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# 2. Helpers
# ----------------------------
save_table <- function(x, name, row.names = FALSE) {
  write.csv(x, file.path("results/01_EFA", name), row.names = row.names, na = "")
}
extract_loadings <- function(fit) {
  L <- unclass(fit$loadings)
  colnames(L) <- paste0("F", seq_len(ncol(L)))
  primary <- max.col(abs(L), ties.method = "first")
  secondary <- apply(abs(L), 1, function(v) {
    if (length(v) == 1L) NA_real_ else sort(v, decreasing = TRUE)[2]
  })
  out <- data.frame(
    item = rownames(L), domain = key$domain,
    variable = key$original_variable, L, check.names = FALSE
  )
  out$primary_factor <- paste0("F", primary)
  out$primary_loading <- L[cbind(seq_len(nrow(L)), primary)]
  out$primary_abs_loading <- abs(out$primary_loading)
  out$secondary_abs_loading <- secondary
  out$loading_gap <- out$primary_abs_loading - secondary
  out$communality_h2 <- fit$communality[out$item]
  out$uniqueness_u2 <- fit$uniquenesses[out$item]
  out
}

# ----------------------------
# 3. Data
# ----------------------------
if (exists("rebuilt_efa_inputs", inherits = FALSE)) {
  key <- rebuilt_efa_inputs$item_key
  x <- rebuilt_efa_inputs$responses
} else {
  study_inputs <- readRDS("data/PSF_study_data.rds")
  key <- study_inputs$efa$item_key
  x <- study_inputs$efa$responses
}
stopifnot(
  identical(names(x), paste0("PSF", 1:23)),
  identical(key$item, names(x)), nrow(x) == 403L,
  identical(key$domain, rep(c(
    "social_needs_fulfill", "social_resources",
    "social_behaviors", "general_resources", "self_management"
  ), c(6, 5, 2, 4, 6))),
  all(is.na(as.matrix(x)) | as.matrix(x) %in% 1:6)
)
x[x == 6] <- NA_real_
n_participants <- nrow(x)
n_complete <- sum(complete.cases(x))
print(c(N = n_participants, complete_23_items = n_complete))

# ----------------------------
# 4. Descriptives
# ----------------------------
n_valid <- rowSums(!is.na(x))
item_total_r <- vapply(seq_len(ncol(x)), function(i) {
  other_mean <- rowMeans(x[-i], na.rm = TRUE)
  other_n <- n_valid - !is.na(x[[i]])
  other_mean[other_n < 18] <- NA_real_
  cor(x[[i]], other_mean, use = "pairwise.complete.obs")
}, numeric(1))
descriptives <- data.frame(
  item = names(x), domain = key$domain,
  n_valid = colSums(!is.na(x)), mean = colMeans(x, na.rm = TRUE),
  sd = vapply(x, sd, numeric(1), na.rm = TRUE),
  floor_pct_1 = colMeans(x == 1, na.rm = TRUE) * 100,
  ceiling_pct_5 = colMeans(x == 5, na.rm = TRUE) * 100,
  corrected_item_total_r = item_total_r
)
print(descriptives, row.names = FALSE, digits = 3)
save_table(descriptives, "efa_item_descriptives.csv")

# ----------------------------
# 5. Factorability
# ----------------------------
poly_cor <- psych::polychoric(x, global = TRUE, correct = 0.5)$rho
kmo <- psych::KMO(poly_cor)
bartlett <- psych::cortest.bartlett(poly_cor, n = n_participants)
factorability <- data.frame(
  N = n_participants, complete_N = n_complete,
  KMO = kmo$MSA, Bartlett_chisq = bartlett$chisq,
  df = bartlett$df, p = bartlett$p.value
)
print(kmo)
print(bartlett)
print(factorability, row.names = FALSE, digits = 7)
save_table(factorability, "efa_factorability_kmo_bartlett.csv")
save_table(poly_cor, "efa_polychoric_correlation_matrix.csv", row.names = TRUE)
save_table(data.frame(item = names(kmo$MSAi), MSA = kmo$MSAi), "efa_kmo_item_msa.csv")
scree_values <- data.frame(
  factor_number = seq_len(ncol(x)),
  eigenvalue = eigen(poly_cor, symmetric = TRUE)$values
)
save_table(scree_values, "efa_scree_eigenvalues.csv")

# ----------------------------
# 6. Numeric Scree
# ----------------------------
# Compute numerical scree criteria from the correlation matrix eigenvalues.
# A fixed threshold of 1 is used here. Section 7 runs the parallel analysis.
scree_numeric <- nFactors::nScree(
  x = scree_values$eigenvalue, model = "components",
  aparallel = rep(1, nrow(scree_values)), criteria = 1
)
scree_numeric_summary <- data.frame(
  method_code = c("AF", "OC"),
  method = c("Acceleration factor", "Optimal coordinates"),
  suggested_n_factors = c(scree_numeric$Components$naf, scree_numeric$Components$noc),
  nFactors_version = as.character(packageVersion("nFactors"))
)
print(scree_numeric$Components[c("naf", "noc")])
print(scree_numeric_summary, row.names = FALSE)
save_table(scree_numeric_summary, "efa_scree_numeric_summary.csv")
scree_numeric_diagnostics <- data.frame(
  factor_number = scree_values$factor_number,
  eigenvalue = scree_numeric$Analysis$Eigenvalues,
  eligibility_threshold = scree_numeric$Analysis$Par.Analysis,
  predicted_eigenvalue = scree_numeric$Analysis$Pred.eig,
  acceleration = scree_numeric$Analysis$Acc.factor,
  AF_marker = scree_numeric$Analysis$AF,
  OC_marker = scree_numeric$Analysis$OC
)
save_table(scree_numeric_diagnostics, "efa_scree_numeric_diagnostics.csv")

# ----------------------------
# 7. Parallel Analysis
# ----------------------------
set.seed(202607052)
parallel_result <- psych::fa.parallel(
  poly_cor,
  n.obs = n_participants, fm = "pa", fa = "fa",
  n.iter = 100, quant = .95, plot = FALSE
)
print(parallel_result$nfact)
parallel_summary <- data.frame(
  sample = "PSF_random_split_2",
  n_participants = n_participants, suggested_n_factors = parallel_result$nfact
)
save_table(parallel_summary, "efa_parallel_analysis_summary.csv")
parallel_values <- data.frame(
  factor_number = seq_along(parallel_result$fa.values),
  observed_fa_eigenvalue = parallel_result$fa.values,
  simulated_fa_eigenvalue = parallel_result$fa.sim
)
print(head(parallel_values, 6), row.names = FALSE, digits = 3)
save_table(parallel_values, "efa_parallel_analysis_values.csv")

# ----------------------------
# 8. EFA Models
# ----------------------------
factor_counts <- c(1, 3, 4, 5)
fits <- lapply(factor_counts, function(k) {
  psych::fa(
    r = poly_cor, nfactors = k, n.obs = n_participants,
    fm = "pa", rotate = if (k == 1) "none" else "oblimin"
  )
})
names(fits) <- paste0(factor_counts, "factor")
fit_summary <- do.call(rbind, lapply(seq_along(fits), function(i) {
  f <- fits[[i]]
  data.frame(
    n_factors = factor_counts[i], rmsr = f$rms, tli = f$TLI,
    rmsea = unname(f$RMSEA[1]), rmsea_lower = unname(f$RMSEA[2]),
    rmsea_upper = unname(f$RMSEA[3]), bic = f$BIC,
    total_variance_explained = sum(f$Vaccounted["Proportion Var", ])
  )
}))
print(fit_summary, row.names = FALSE, digits = 3)
save_table(fit_summary, "efa_model_fit_summary.csv")
for (i in seq_along(fits)) {
  save_table(
    extract_loadings(fits[[i]]),
    paste0("efa_", factor_counts[i], "factor_loadings.csv")
  )
}

# ----------------------------
# 9. Five-Factor Solution
# ----------------------------
fit5 <- fits[["5factor"]]
print(fit5, digits = 3, cut = 0, sort = FALSE)
loadings5 <- extract_loadings(fit5)
Phi <- fit5$Phi
dimnames(Phi) <- list(paste0("F", 1:5), paste0("F", 1:5))
save_table(Phi, "efa_5factor_correlations.csv", row.names = TRUE)
saveRDS(fits, "results/01_EFA/efa_models.rds")

# ----------------------------
# 10. Session Information
# ----------------------------
writeLines(capture.output(sessionInfo()), "results/01_EFA/sessionInfo.txt")
sessionInfo()
