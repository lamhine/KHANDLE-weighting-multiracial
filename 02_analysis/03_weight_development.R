#------------------------------------------------------------------
# Script: 03_weight_development.R
# Purpose: Develop subgroup-stratified IOSW for KHANDLE -> CA BRFSS
#          generalization using GBM via `twang::ps()`.
# Repo: github.com/lamhine/KHANDLE-weighting-multiracial
# Original author: Eleanor Hayes-Larson (parametric design, 4-category race)
# Adapted: Tracy Lam-Hine (GBM, 16-stratum race factor incl. subgroups)
#
# Methodological notes (departures from Hayes-Larson et al. 2022):
#   - Weight model is logistic regression with race and covariate main
#     effects only (no race x covariate interactions). Hayes-Larson 2022
#     used race x covariate interactions, but that fully-interacted
#     specification is not estimable with the 15-stratum race factor
#     because small Multiracial subgroups (n=6-16) produce quasi-separation.
#     Main-effects achieves mean |SMD| around 0.08 across covariates after
#     weighting, substantially better than a non-parametric GBM alternative
#     tested on these data (mean |SMD| around 0.19).
#   - 1st/99th percentile weight trimming on KHANDLE side (kept from
#     prior Lam-Hine iteration; Hayes-Larson did not trim). Sensitivity
#     analysis with no trimming is run separately.
#   - Weights fit within each of m=40 imputations.
#   - Balance diagnostics computed by race_combined_f (16 strata).
#
# Helpers:
#   R/race_constants.R : add_race_combined_factor, RACE_COMBINED_LEVELS
#   R/analysis_helpers.R : fit_iosw_parametric, weight_distribution_by_stratum
#   R/balance_helpers.R  : compute_covbal_by_race, compute_covbal_overall
#   R/utils.R            : print_table_safe, suppress_small_cells
#------------------------------------------------------------------

source("config/config.R")

#------------------------------------------------------------------
# Load harmonized data
#------------------------------------------------------------------

dat <- readRDS(file.path(processed_data_dir, "02_khandle_brfss_harmonized.rds"))

if (!("imp_h" %in% names(dat)))   stop("Missing imp_h in harmonized dataset.")
if (!("brfss_h" %in% names(dat))) stop("Missing brfss_h in harmonized dataset.")

analysis_setup <- detect_analysis_setup(dat)
message("03_weight_development.R detected analysis_setup = ", analysis_setup)

#------------------------------------------------------------------
# Race factor checks
#------------------------------------------------------------------

if (!("race_summary_h" %in% names(dat))) {
  stop("Missing race_summary_h in harmonized dataset.")
}
bad_codes <- setdiff(sort(unique(dat$race_summary_h)), c(1, 2, 3, 4, 5, NA))
bad_codes <- bad_codes[!is.na(bad_codes)]
if (length(bad_codes) > 0) {
  stop("race_summary_h has unexpected codes: ", paste(bad_codes, collapse = ", "))
}

# 5-level race factor (kept for backward compatibility and baseline balance).
dat <- add_race_factor(dat)
assert_allowed_values(dat$race_summary_f, ALLOWED_RACE5, "race_summary_f")

# 16-stratum combined race factor (the one actually used for the IOSW model).
if (!("race_combined_f" %in% names(dat))) {
  dat <- add_race_combined_factor(dat)
}

# Race variable used in the weight model.
#   - "race_combined_f" (default): 16-stratum subgroup factor
#   - "race_summary_f" : 5-category Hayes-Larson race (A/B/H/W/MR)
# Settable via env var IOSW_RACE_VAR so the primary (5-cat) and
# secondary (16-cat) analyses are produced by the same script.
iosw_race_var <- Sys.getenv("IOSW_RACE_VAR", unset = "race_combined_f")
if (!(iosw_race_var %in% c("race_summary_f", "race_combined_f"))) {
  stop("IOSW_RACE_VAR must be 'race_summary_f' or 'race_combined_f', got: ",
       iosw_race_var)
}
race_suffix <- if (iosw_race_var == "race_summary_f") "5cat" else "16cat"
message("Weight model race variable: ", iosw_race_var,
        " (suffix: ", race_suffix, ")")

print_table_safe(dat[[iosw_race_var]], dat$brfss_h,
                 label = paste0(iosw_race_var, " x brfss_h (small cells masked):"))

na_combined <- sum(is.na(dat[[iosw_race_var]]))
if (na_combined > 0) {
  message("NOTE: ", na_combined, " rows have NA ", iosw_race_var,
          " and will be excluded from the weight model fit.")
}

#------------------------------------------------------------------
# Covariate set for the weight model + balance diagnostics
#------------------------------------------------------------------

covars_balance <- c(
  "age_h", "male_h",
  "education3_h",
  "income_gtmed_pp_h",
  "adl_walking_h", "adl_dressing_h",
  "english_interview_h",
  "goodhealth_h",
  "blind_h",
  "exercise_h",
  "marital_h",
  "military_h",
  "smoke_status_h"
)
if (analysis_setup == "t16") {
  covars_balance <- setdiff(covars_balance, "english_interview_h")
}
missing_covs <- setdiff(covars_balance, names(dat))
if (length(missing_covs) > 0) {
  stop("Missing expected covariates: ", paste(missing_covs, collapse = ", "))
}

# Covariates in the parametric main-effects weight model (matching
# Hayes-Larson 2022's p3 covariate list after removing english_interview
# for t16, but without race x covariate interactions since those are
# not estimable at 15 strata).
if (analysis_setup == "t10") {
  weight_covariates <- c(iosw_race_var,
                         "male_h", "age_h", "education3_h",
                         "income_gtmed_pp_h", "adl_walking_h",
                         "english_interview_h", "goodhealth_h")
} else {
  weight_covariates <- c(iosw_race_var,
                         "male_h", "age_h", "education3_h",
                         "income_gtmed_pp_h", "adl_walking_h", "goodhealth_h")
}

#------------------------------------------------------------------
# Coercions
#------------------------------------------------------------------

dat <- dat %>%
  mutate(
    male_h              = as01_num(male_h),
    english_interview_h = as01_num(english_interview_h),
    military_h          = as01_num(military_h),
    blind_h             = as01_num(blind_h),
    adl_walking_h       = as01_num(adl_walking_h),
    adl_dressing_h      = as01_num(adl_dressing_h),
    exercise_h          = as01_num(exercise_h),
    goodhealth_h        = as01_num(goodhealth_h),
    marital_h           = as01_num(marital_h),
    khandle_h           = 1 - brfss_h
  )
if ("smoke_status_h" %in% names(dat)) {
  dat$smoke_status_h <- to_num(dat$smoke_status_h)
}

#------------------------------------------------------------------
# Fit the parametric main-effects weight model within each imputation
#------------------------------------------------------------------

m <- sort(unique(dat$imp_h))
m <- m[!is.na(m)]
if (length(m) == 0) stop("No imp_h found.")
m_chr <- as.character(m)

weights_list       <- setNames(vector("list", length(m_chr)), m_chr)
diag_list          <- setNames(vector("list", length(m_chr)), m_chr)
covbal_unw         <- setNames(vector("list", length(m_chr)), m_chr)
covbal_wt          <- setNames(vector("list", length(m_chr)), m_chr)
covbal_unw_overall <- setNames(vector("list", length(m_chr)), m_chr)
covbal_wt_overall  <- setNames(vector("list", length(m_chr)), m_chr)

t0 <- Sys.time()
for (j in m) {

  key <- as.character(j)
  message("Fitting IOSW for imputation ", j, "/", max(m), "...")

  d <- dat %>% filter(imp_h == j, !is.na(.data[[iosw_race_var]]))

  # Unweighted balance diagnostics (iosw_race_var strata).
  covbal_unw[[key]] <- compute_covbal_by_race(
    d %>% mutate(w_all = 1),
    vars = covars_balance,
    weightvar = "w_all",
    race_var = iosw_race_var
  )
  covbal_unw_overall[[key]] <- compute_covbal_overall(
    d %>% mutate(w_all = 1),
    vars = covars_balance,
    weightvar = "w_all"
  )

  wt_fit <- fit_iosw_parametric(
    dat        = d,
    covariates = weight_covariates,
    trim_q     = c(0.01, 0.99)
  )

  d$p_hat    <- wt_fit$p_hat
  d$sw_final <- wt_fit$sw

  # Weighted balance diagnostics.
  covbal_wt[[key]] <- compute_covbal_by_race(
    d %>% mutate(w_all = sw_final),
    vars = covars_balance,
    weightvar = "w_all",
    race_var = iosw_race_var
  )
  covbal_wt_overall[[key]] <- compute_covbal_overall(
    d %>% mutate(w_all = sw_final),
    vars = covars_balance,
    weightvar = "w_all"
  )

  # Per-stratum weight distribution (KHANDLE only).
  kh <- d %>% filter(brfss_h == 0)
  wt_by_stratum <- weight_distribution_by_stratum(kh$sw_final, kh$race_combined_f)

  diag_list[[key]] <- list(
    imp              = j,
    p_khandle        = wt_fit$p_khandle_marginal,
    weight_by_stratum = wt_by_stratum
  )

  weights_list[[key]] <- d
}
message("Weight fits complete; elapsed: ",
        round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")

#------------------------------------------------------------------
# Save overall balance figure (averaged across imputations)
#------------------------------------------------------------------

fig_dir <- file.path(results_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Average SMDs across imputations for the overall balance plot
unw_overall_mean <- dplyr::bind_rows(covbal_unw_overall, .id = "imp") %>%
  dplyr::group_by(var) %>%
  dplyr::summarise(std.eff.sz = mean(std.eff.sz, na.rm = TRUE), .groups = "drop")
wt_overall_mean <- dplyr::bind_rows(covbal_wt_overall, .id = "imp") %>%
  dplyr::group_by(var) %>%
  dplyr::summarise(std.eff.sz = mean(std.eff.sz, na.rm = TRUE), .groups = "drop")

p_cov_overall <- plot_covbal_overall_paper(
  before_df = unw_overall_mean,
  after_df  = wt_overall_mean,
  title = paste0("Overall covariate balance, ", race_suffix,
                 " IOSW (", analysis_tag, ")"),
  y_lim = c(-1, 1)
)
if (!is.null(p_cov_overall)) {
  save_fig(p_cov_overall,
           paste0("03_covbal_overall_", analysis_tag, "_", race_suffix),
           width = 12, height = 6, fig_dir = fig_dir)
}

overall_balance_summary <- summarize_balance_improvement(
  before_df = unw_overall_mean,
  after_df  = wt_overall_mean
)
print(overall_balance_summary$metrics)

#------------------------------------------------------------------
# Combine imputations and save
#------------------------------------------------------------------

weights_all <- bind_rows(weights_list)

# File paths include the race-mode suffix so 5-cat and 16-cat outputs
# live side by side.
suf <- paste0("_", race_suffix)
saveRDS(weights_all, file.path(processed_data_dir,
    paste0("03_khandle_brfss_harmonized_weights", suf, ".rds")))
saveRDS(diag_list,   file.path(processed_data_dir,
    paste0("03_weight_model_diagnostics", suf, ".rds")))
saveRDS(covbal_unw,  file.path(processed_data_dir,
    paste0("03_covbal_unweighted_by_imp", suf, ".rds")))
saveRDS(covbal_wt,   file.path(processed_data_dir,
    paste0("03_covbal_weighted_by_imp", suf, ".rds")))
saveRDS(covbal_unw_overall, file.path(processed_data_dir,
    paste0("03_covbal_unweighted_overall_by_imp", suf, ".rds")))
saveRDS(covbal_wt_overall,  file.path(processed_data_dir,
    paste0("03_covbal_weighted_overall_by_imp", suf, ".rds")))

message("Saved weighted stack + diagnostics to: ", processed_data_dir)
message("03_weight_development.R completed successfully.")
