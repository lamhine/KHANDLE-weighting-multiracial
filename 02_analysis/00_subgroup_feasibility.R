#------------------------------------------------------------------
# Script: 00_subgroup_feasibility.R
# Purpose: Report whether Multiracial subgroup generalization is doable
#   under the <11 small-cell rule. Reads harmonized data and cross-tabs
#   Multiracial subgroup counts in KHANDLE and BRFSS. Writes a CSV with
#   reportability flags per subgroup so a decision can be made before
#   investing in subgroup-stratified IOSW.
# Repo: github.com/lamhine/KHANDLE-weighting-multiracial
#
# Inputs:
#   processed_data_dir/02_khandle_brfss_harmonized.rds
#     (must include multiracial_subgroup_h, set in 02_harmonization.R)
#
# Outputs (per analysis_tag):
#   results_dir/supplement/subgroup_feasibility_<tag>.xlsx
#   results_dir/supplement/subgroup_feasibility_<tag>.rds
#------------------------------------------------------------------

source("config/config.R")

message("00_subgroup_feasibility.R using analysis_tag = ", analysis_tag)

harm_path <- file.path(processed_data_dir, "02_khandle_brfss_harmonized.rds")
if (!file.exists(harm_path)) {
  stop("Harmonized data not found at ", harm_path,
       "; run 02_harmonization.R first.")
}
dat <- readRDS(harm_path)

if (!("multiracial_subgroup_h" %in% names(dat))) {
  stop("multiracial_subgroup_h missing from harmonized data. Re-run ",
       "00_pre-cleaning_BRFSS.R, 01_clean_BRFSS.R, 02_clean_KHANDLE_race.R, ",
       "03_clean_KHANDLE_othervars.R, 01_multiple_imputation.R, and ",
       "02_harmonization.R to attach race-domain flags end to end.")
}

# imp_h == 1 deduplicates the 20-imputation long stack.
slice1 <- dat %>%
  dplyr::filter(imp_h == 1, race_summary_h == 5)

n_mr_khandle_total <- slice1 %>% dplyr::filter(brfss_h == 0) %>% nrow()
n_mr_brfss_total   <- slice1 %>% dplyr::filter(brfss_h == 1) %>% nrow()

message("Multiracial rows (imp_h == 1): KHANDLE = ", n_mr_khandle_total,
        ", BRFSS = ", n_mr_brfss_total)

# Count rows with usable (non-NA) subgroup labels.
usable <- slice1 %>% dplyr::filter(!is.na(multiracial_subgroup_h))
n_usable_khandle <- usable %>% dplyr::filter(brfss_h == 0) %>% nrow()
n_usable_brfss   <- usable %>% dplyr::filter(brfss_h == 1) %>% nrow()

message("Rows with usable domain flags: KHANDLE = ", n_usable_khandle,
        ", BRFSS = ", n_usable_brfss)

if (n_usable_khandle == 0) {
  stop("No KHANDLE Multiracial rows have usable domain flags. Rerun the ",
       "KHANDLE pipeline so has_white/has_black/has_asian/has_aian survive ",
       "01_multiple_imputation.R.")
}
if (n_usable_brfss == 0) {
  warning(
    "No BRFSS Multiracial rows have usable domain flags. The BRFSS ",
    "MRACE array (or MRACASC1) was not available in the raw files for ",
    "any year. Subgroup generalization is NOT feasible as a result; the ",
    "feasibility table will still include KHANDLE-side counts.",
    immediate. = TRUE
  )
}

# Cross-tab counts and BRFSS-weighted shares. Weighted share tells us the
# expected target-population size for each subgroup; the KHANDLE count tells
# us how much cohort evidence we have to carry weights for that subgroup.
subgroup_counts <- usable %>%
  dplyr::group_by(brfss_h, multiracial_subgroup_h) %>%
  dplyr::summarise(
    n = dplyr::n(),
    wtd_n = sum(brfss_sampwt_h, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(
    names_from = brfss_h, values_from = c(n, wtd_n),
    values_fill = 0
  ) %>%
  dplyr::rename(
    n_khandle = n_0, n_brfss = n_1,
    wtd_khandle = wtd_n_0, wtd_brfss = wtd_n_1
  ) %>%
  dplyr::arrange(multiracial_subgroup_h) %>%
  dplyr::mutate(
    share_brfss_wtd = wtd_brfss / sum(wtd_brfss, na.rm = TRUE)
  )

# Reportability under the <11 rule: a subgroup can plausibly be reported
# only if BOTH source cells clear the threshold. Apply suppression to the
# estimate columns so the written file cannot leak a small cell.
feasibility <- subgroup_counts %>%
  dplyr::mutate(
    reportable = n_khandle >= MIN_CELL_N & n_brfss >= MIN_CELL_N,
    blocked_by = dplyr::case_when(
      n_khandle <  MIN_CELL_N & n_brfss <  MIN_CELL_N ~ "both",
      n_khandle <  MIN_CELL_N                         ~ "KHANDLE",
      n_brfss   <  MIN_CELL_N                         ~ "BRFSS",
      TRUE                                            ~ ""
    )
  ) %>%
  dplyr::select(subgroup = multiracial_subgroup_h,
                n_khandle, n_brfss, wtd_khandle, wtd_brfss,
                share_brfss_wtd, reportable, blocked_by)

# Mask KHANDLE and BRFSS counts individually (also blanks weighted share).
# We apply suppression twice (once per n column) so either small cell wipes
# the row's estimates.
feasibility_masked <- feasibility %>%
  dplyr::mutate(
    n_khandle_num = n_khandle,
    n_brfss_num   = n_brfss
  ) %>%
  suppress_small_cells(
    n_col = "n_khandle_num",
    estimate_cols = c("wtd_khandle")
  ) %>%
  suppress_small_cells(
    n_col = "n_brfss_num",
    estimate_cols = c("wtd_brfss", "share_brfss_wtd")
  ) %>%
  dplyr::mutate(
    n_khandle = n_khandle_num,
    n_brfss   = n_brfss_num
  ) %>%
  dplyr::select(-n_khandle_num, -n_brfss_num)

cat("\n=== Multiracial subgroup feasibility (", analysis_tag, ") ===\n", sep = "")
print(feasibility_masked, n = Inf)

reportable_subgroups <- feasibility %>%
  dplyr::filter(reportable) %>%
  dplyr::pull(subgroup) %>%
  as.character()

if (length(reportable_subgroups) == 0) {
  cat("\nResult: NO Multiracial subgroup clears the <", MIN_CELL_N,
      " threshold in both sources. Subgroup generalization is not ",
      "defensible under the standing data-disclosure rule.\n", sep = "")
} else {
  cat("\nResult: ", length(reportable_subgroups),
      " subgroup(s) reportable: ", paste(reportable_subgroups, collapse = ", "),
      ".\n", sep = "")
  cat("Next step: a subgroup-stratified IOSW analysis would still fit the ",
      "existing framework, but the smaller strata will need more aggressive ",
      "weight trimming and will produce wider CIs. Expect PR CIs that span ",
      "the null for everyone except the largest subgroup.\n", sep = "")
}

#------------------------------------------------------------------
# Save artifacts
#------------------------------------------------------------------

supp_dir <- file.path(results_dir, "supplement")
dir.create(supp_dir, showWarnings = FALSE, recursive = TRUE)

csv_path <- file.path(supp_dir, paste0("subgroup_feasibility_", analysis_tag, ".xlsx"))
write_xlsx(feasibility_masked, csv_path)
message("Saved masked feasibility table to: ", csv_path)

rds_path <- file.path(supp_dir, paste0("subgroup_feasibility_", analysis_tag, ".rds"))
saveRDS(
  list(
    unmasked = feasibility,          # unmasked copy stays local (not committed)
    masked = feasibility_masked,
    reportable_subgroups = reportable_subgroups,
    n_mr_khandle_total = n_mr_khandle_total,
    n_mr_brfss_total   = n_mr_brfss_total,
    n_usable_khandle   = n_usable_khandle,
    n_usable_brfss     = n_usable_brfss,
    analysis_tag       = analysis_tag,
    generated_at       = Sys.time()
  ),
  rds_path
)
message("Saved full feasibility object (local-only) to: ", rds_path)

message("00_subgroup_feasibility.R completed.")
