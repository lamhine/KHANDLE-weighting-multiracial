#------------------------------------------------------------------
# Script: 04_iosw_analysis.R
# Purpose: Subgroup-stratified IOSW prevalence, PR, PD with stratified
#          bootstrap SEs (per Hayes-Larson et al. 2022 but adapted for
#          16-stratum race factor + GBM weight model).
# Repo: github.com/lamhine/KHANDLE-weighting-multiracial
#
# Point estimates computed:
#   (1) Unweighted KHANDLE prevalence (overall + 15 reportable strata)
#   (2) Weighted (generalized) prevalence (overall + 15 strata)
#   (3) Age/sex-standardized to KHANDLE (unweighted) and BRFSS (weighted)
#   (4) PR and PD vs White (standardized to BRFSS)
#
# Inference:
#   - Within each of m=40 imputations, run B=1000 stratified bootstrap
#     replicates (strata = brfss_h). In each replicate the entire GBM
#     weight model is refit on the resample. All estimands recomputed.
#   - Point = mean of 40 x B draws per estimand. 95% CI = empirical
#     2.5%/97.5% percentiles of the stacked draws.
#   - Checkpoints saved per-imputation so a crash can resume.
#   - Parallelized across cores via `parallel::mclapply`.
#
# Helpers (via config):
#   R/analysis_helpers.R : fit_iosw_gbm, compute_iosw_estimands,
#                          bootstrap_iosw, summarise_bootstrap
#   R/race_constants.R   : RACE_COMBINED_LEVELS, RACE_COMBINED_REPORTABLE,
#                          REF_RACE
#   R/utils.R            : suppress_small_cells
#------------------------------------------------------------------

source("config/config.R")

message("04_iosw_analysis.R using analysis_tag = ", analysis_tag)

#------------------------------------------------------------------
# Inputs
#------------------------------------------------------------------

# Race variable (must match 03_weight_development.R run that produced
# the weights RDS). Default to 16-stratum subgroup; override via env var.
iosw_race_var <- Sys.getenv("IOSW_RACE_VAR", unset = "race_combined_f")
if (!(iosw_race_var %in% c("race_summary_f", "race_combined_f"))) {
  stop("IOSW_RACE_VAR must be 'race_summary_f' or 'race_combined_f'")
}
race_suffix <- if (iosw_race_var == "race_summary_f") "5cat" else "16cat"
message("IOSW race variable: ", iosw_race_var, " (suffix ", race_suffix, ")")

harm_path <- file.path(processed_data_dir, "02_khandle_brfss_harmonized.rds")
wts_path  <- file.path(processed_data_dir,
                       paste0("03_khandle_brfss_harmonized_weights_",
                              race_suffix, ".rds"))

dat_harm <- readRDS(harm_path)
dat_wts  <- readRDS(wts_path)

# Ensure both race factors are present on harmonized data.
if (!("race_combined_f" %in% names(dat_harm))) {
  dat_harm <- add_race_combined_factor(dat_harm)
}
if (!("race_summary_f" %in% names(dat_harm))) {
  dat_harm <- add_race_factor(dat_harm)
}

req_vars_wts <- c("brfss_h", "khandle_h", "imp_h", "age_h", "male_h",
                  iosw_race_var, "sw_final", "brfss_sampwt_h")
assert_has_vars(dat_wts, req_vars_wts, "weighted stack")

analysis_setup <- detect_analysis_setup(dat_wts)
message("Detected analysis_setup = ", analysis_setup)

outcome_var <- "cogimp_prob_fin_dx"
if (!(outcome_var %in% names(dat_wts))) {
  stop("Missing outcome in dat_wts: ", outcome_var)
}

# Covariates for the bootstrap-refit weight model (match 03_weight_development.R).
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
# Point estimates from the dat_wts weights (no bootstrap)
# These are the "primary" numbers; bootstrap CIs attach to them.
#------------------------------------------------------------------

message("Computing per-imputation point estimates...")

per_imp_pts <- dat_wts %>%
  dplyr::group_split(imp_h) %>%
  purrr::map_df(function(d) {
    j <- d$imp_h[1]
    e <- compute_iosw_estimands(d, outcome_var = outcome_var,
                                 race_var = iosw_race_var)
    e$imp_h <- j
    e
  })

# Across-imputation mean (Rubin's "point" step)
point_est <- per_imp_pts %>%
  dplyr::group_by(estimand, stratum) %>%
  dplyr::summarise(est = mean(value, na.rm = TRUE), .groups = "drop")

pt_path <- file.path(processed_data_dir,
                     paste0("04_iosw_pointest_", analysis_tag, "_",
                            race_suffix, ".rds"))
saveRDS(point_est, pt_path)
message("Saved point estimates: ", pt_path)

#------------------------------------------------------------------
# Stratified bootstrap, parallelized, with per-imputation checkpoints
#------------------------------------------------------------------

# Bootstrap replicates per imputation. Hayes-Larson 2022 used B=1000.
# Env var can override for development runs.
B <- as.integer(Sys.getenv("IOSW_BOOTSTRAP_B", unset = "1000"))
if (!is.finite(B) || B < 10) B <- 1000L
message("Bootstrap replicates per imputation (B) = ", B)

ncores <- as.integer(Sys.getenv("IOSW_BOOTSTRAP_NCORES",
                                unset = as.character(
                                  max(1L, parallel::detectCores() - 1L))))
if (!is.finite(ncores) || ncores < 1) ncores <- 1L
message("Parallel workers (ncores) = ", ncores)

checkpoint_dir <- file.path(processed_data_dir,
                            paste0("04_bootstrap_", analysis_tag, "_",
                                   race_suffix))

# Need the FULL harmonized data (with brfss_sampwt_h, outcome, etc.) per
# imputation for the bootstrap. dat_wts has outcome + weights but weights
# will be refit from scratch inside the bootstrap; what we need is a
# per-imputation data frame with brfss_h, age_h, male_h, race_combined_f,
# all GBM covariates, brfss_sampwt_h, and the outcome.
boot_input <- dat_wts %>%
  dplyr::select(dplyr::all_of(c(
    "imp_h", "brfss_h", "age_h", "male_h", "brfss_sampwt_h",
    iosw_race_var, weight_covariates, outcome_var
  )), dplyr::any_of("khandle_h")) %>%
  dplyr::mutate(khandle_h = 1 - brfss_h) %>%
  dplyr::filter(!is.na(.data[[iosw_race_var]]))

t_boot <- Sys.time()
draws <- bootstrap_iosw(
  dat_harm       = boot_input,
  covariates     = weight_covariates,
  outcome_var    = outcome_var,
  B              = B,
  checkpoint_dir = checkpoint_dir,
  ncores         = ncores,
  seed           = 20261020,
  fit_fun        = fit_iosw_parametric,
  weight_params  = list(trim_q = c(0.01, 0.99)),
  race_var       = iosw_race_var
)
message("Bootstrap complete; total elapsed: ",
        round(as.numeric(Sys.time() - t_boot, units = "hours"), 2), " h")

saveRDS(draws,
        file.path(processed_data_dir,
                  paste0("04_iosw_bootstrap_draws_", analysis_tag, "_",
                         race_suffix, ".rds")))

#------------------------------------------------------------------
# Summarise draws -> point + 95% CI
#------------------------------------------------------------------

summary_tbl <- summarise_bootstrap(draws)

# Report the bootstrap mean as the point estimate (matching Hayes-Larson
# 2022's inference convention) so point and CI come from the same
# distribution. Keep the per-imputation mean alongside as `est_impmean`
# for comparison but publish the bootstrap mean.
res <- summary_tbl %>%
  dplyr::rename(est = point) %>%
  dplyr::left_join(
    point_est %>% dplyr::rename(est_impmean = est),
    by = c("estimand", "stratum")
  ) %>%
  dplyr::mutate(
    # Only the PR estimand is naturally unitless; prevalence estimands and
    # PD (difference of proportions) are all scaled 100x for display.
    pct_lo    = ifelse(estimand == "pr_std_vs_ref", lo, 100 * lo),
    pct_hi    = ifelse(estimand == "pr_std_vs_ref", hi, 100 * hi),
    pct_point = ifelse(estimand == "pr_std_vs_ref", est, 100 * est)
  )

res_path <- file.path(processed_data_dir,
                      paste0("04_iosw_results_", analysis_tag, "_",
                             race_suffix, ".rds"))
saveRDS(res, res_path)
message("Saved IOSW results (point + 95% CI): ", res_path)

#------------------------------------------------------------------
# Masked preview to log (small cells blanked)
#------------------------------------------------------------------

# KHANDLE unimputed n per combined-race stratum, for the <11 rule.
n_by_stratum <- dat_harm %>%
  dplyr::filter(brfss_h == 0, imp_h == 1, !is.na(.data[[iosw_race_var]])) %>%
  dplyr::group_by(.data[[iosw_race_var]]) %>%
  dplyr::summarise(n_khandle = dplyr::n(), .groups = "drop") %>%
  dplyr::transmute(stratum = as.character(.data[[iosw_race_var]]), n_khandle)

preview <- res %>%
  dplyr::filter(estimand %in% c("std_brfss_by_race",
                                "pr_std_vs_ref", "pd_std_vs_ref")) %>%
  dplyr::left_join(n_by_stratum, by = "stratum") %>%
  suppress_small_cells(
    n_col = "n_khandle",
    estimate_cols = c("est", "lo", "hi", "pct_point", "pct_lo", "pct_hi")
  )

cat("\nIOSW results (small cells masked):\n")
print(preview, n = Inf)

message("04_iosw_analysis.R completed successfully.")
