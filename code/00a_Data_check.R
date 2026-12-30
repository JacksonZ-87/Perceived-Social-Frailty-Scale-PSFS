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

df_raw <- preparation$raw
stopifnot(nrow(df_raw) == 1000L)
flow <- data.frame(step = "Survey starters", retained = nrow(df_raw))
exclusion_log <- data.frame(record_id = df_raw$record_id, reason = NA_character_)

# ----------------------------
# 2. Keep completed responses
# ----------------------------
removed <- df_raw$record_id[is.na(df_raw$response_status) | df_raw$response_status != "Completed"]
exclusion_log$reason[match(removed, exclusion_log$record_id)] <- "Not completed"
df <- df_raw %>% filter(response_status == "Completed")
flow <- rbind(flow, data.frame(step = "Completed", retained = nrow(df)))

# ----------------------------
# 3. Keep responses taking more than five minutes
# ----------------------------
removed <- df$record_id[is.na(df$time_taken_to_complete_seconds) | df$time_taken_to_complete_seconds <= 300]
exclusion_log$reason[match(removed, exclusion_log$record_id)] <- "Five minutes or less"
df <- df %>% filter(time_taken_to_complete_seconds > 300)
flow <- rbind(flow, data.frame(step = "More than five minutes", retained = nrow(df)))

# ----------------------------
# 4. Keep respondents in the United States
# ----------------------------
removed <- df$record_id[is.na(df$country_code) | df$country_code != "US"]
exclusion_log$reason[match(removed, exclusion_log$record_id)] <- "Outside United States"
df <- df %>% filter(country_code == "US")
flow <- rbind(flow, data.frame(step = "United States", retained = nrow(df)))

# ----------------------------
# 5. Check the two age responses
# ----------------------------
# Retain respondents when the two reported ages differ by no more than two years.
# Records with one missing age response remain eligible for the subsequent checks.
age_first <- df[[preparation$eligibility_age]]
age_last <- df$how_old_are_you_specify_the_number_of_full_years_such_as_65
age_difference <- abs(age_first - age_last)
df$pass_attention <- age_difference <= 2
removed <- df$record_id[!is.na(df$pass_attention) & !df$pass_attention]
exclusion_log$reason[match(removed, exclusion_log$record_id)] <- "Age difference greater than two years"
df <- df[is.na(df$pass_attention) | df$pass_attention, ]
flow <- rbind(flow, data.frame(step = "Age check", retained = nrow(df)))

# ----------------------------
# 6. Remove straightliners
# ----------------------------
# These 32 fields form the questionnaire block used for the straightlining check.
# Exclude only records with one unique nonmissing response across the full block.
straight_items <- df[preparation$straight_columns]
df$n_unique_quality_items <- apply(straight_items, 1, function(x) {
  length(unique(na.omit(x)))
})
df$straight_liner <- df$n_unique_quality_items == 1
removed <- df$record_id[df$straight_liner]
exclusion_log$reason[match(removed, exclusion_log$record_id)] <- "Straightlining"
df_final <- df[!df$straight_liner, ]
# The excluded count on this row is the number removed by the straightlining check.
flow <- rbind(flow, data.frame(step = "After straightlining check", retained = nrow(df_final)))
flow$excluded_at_step <- c(0L, -diff(flow$retained))
stopifnot(identical(as.integer(flow$retained), preparation$expected_flow))

# ----------------------------
# 7. Save the selected study data and exclusion record
# ----------------------------
# IP addresses, platform IDs, unrelated fields and diagnostic text are omitted.
df_final$response_id <- sprintf("P%04d", seq_len(nrow(df_final)))
exclusion_log$reason[is.na(exclusion_log$reason)] <- "Included"
write.csv(df_final, file.path(output_dir, "PSF_clean_806.csv"), row.names = FALSE, na = "")
write.csv(flow, file.path(output_dir, "sample_flow.csv"), row.names = FALSE)
write.csv(exclusion_log, file.path(output_dir, "exclusion_log.csv"), row.names = FALSE)
print(flow, row.names = FALSE)
