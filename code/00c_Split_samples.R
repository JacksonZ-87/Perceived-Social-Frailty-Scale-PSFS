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

df <- read.csv(file.path(output_dir, "PSF_scored_806.csv"), check.names = FALSE)

# ----------------------------
# 2. Reproduce the fixed random split
# ----------------------------
# Keep the original row order and seed. split_1 = CFA, split_2 = EFA.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20260705)
n_total <- nrow(df)
split_1_rows <- sort(sample(seq_len(n_total), floor(n_total / 2), replace = FALSE))
split_2_rows <- setdiff(seq_len(n_total), split_1_rows)
stopifnot(
  length(split_1_rows) == 403L, length(split_2_rows) == 403L,
  length(intersect(split_1_rows, split_2_rows)) == 0L
)
split_assignment <- data.frame(
  response_id = df$response_id,
  original_row = seq_len(n_total),
  split_sample = ifelse(seq_len(n_total) %in% split_1_rows, "split_1", "split_2"),
  analysis_role = ifelse(seq_len(n_total) %in% split_1_rows, "CFA", "EFA")
)

# ----------------------------
# 3. Rebuild the four analysis inputs
# ----------------------------
inputs <- study_inputs
key <- preparation$core_key
full_core <- df[key$original_variable]
names(full_core) <- key$item
inputs$efa$responses <- full_core[split_2_rows, , drop = FALSE]
inputs$cfa$split1 <- df[split_1_rows, names(inputs$cfa$split1), drop = FALSE]
inputs$cfa$full_psf14 <- df[names(inputs$cfa$full_psf14)]
inputs$validity$full <- df[names(inputs$validity$full)]
inputs$online$split1 <- df[split_1_rows, names(inputs$online$split1), drop = FALSE]
inputs$online$split2 <- df[split_2_rows, names(inputs$online$split2), drop = FALSE]
inputs$online$full <- df[names(inputs$online$full)]
inputs$core_full <- data.frame(response_id = df$response_id, full_core, check.names = FALSE)
inputs$split_assignment <- split_assignment
# Match the historical input representation before the analysis scripts
# apply their own valid-response rules. Raw codes remain in the selected raw input.
inputs$cfa$full_psf14[] <- lapply(inputs$cfa$full_psf14, function(x) {
  x[!x %in% 1:5] <- NA_real_
  x
})
ucla_items <- c(
  "how_often_do_you_feel_that_you_lack_companionship",
  "how_often_do_you_feel_left_out", "how_often_do_you_feel_isolated_from_others"
)
phq_items <- c("little_interest_or_pleasure_in_doing_things", "feeling_down_depressed_or_hopeless")
for (part in c("validity", "online")) {
  psf_columns <- inputs$cfa$item_key$item_variable
  inputs[[part]]$full[psf_columns] <- lapply(inputs[[part]]$full[psf_columns], function(x) {
    x[x == 6 & !is.na(x)] <- NA_real_
    x
  })
  inputs[[part]]$full[ucla_items] <- lapply(inputs[[part]]$full[ucla_items], function(x) {
    x[x == 4 & !is.na(x)] <- NA_real_
    x
  })
  inputs[[part]]$full[phq_items] <- lapply(inputs[[part]]$full[phq_items], function(x) {
    x[x == 5 & !is.na(x)] <- NA_real_
    x
  })
}

for (part in c("efa", "cfa", "validity", "online")) {
  for (name in names(study_inputs[[part]])) {
    if (is.data.frame(study_inputs[[part]][[name]])) {
      old <- study_inputs[[part]][[name]]
      new <- inputs[[part]][[name]]
      rownames(old) <- NULL
      rownames(new) <- NULL
      comparison <- all.equal(old, new, tolerance = 1e-12, check.attributes = FALSE)
      if (!isTRUE(comparison)) stop(part, "/", name, ": ", paste(comparison, collapse = " | "))
    }
  }
}

# ----------------------------
# 4. Save shared labels and reconstructed inputs
# ----------------------------
write.csv(split_assignment, file.path(output_dir, "split_assignment.csv"), row.names = FALSE)
write.csv(inputs$core_full, file.path(output_dir, "PSF_core23_full_sample.csv"), row.names = FALSE, na = "")
saveRDS(inputs, file.path(output_dir, "PSF_rebuilt_inputs.rds"), compress = "xz")
print(table(split_assignment$split_sample, split_assignment$analysis_role))
cat("The two analysis samples match the stored assignment and do not overlap.\n")
