#------------------------------------------------------------------
# R/analysis_helpers.R
# Purpose: Shared analysis/estimation functions for the pipeline
#------------------------------------------------------------------

#------------------------------------------------------------------
# GBM-based IOSW estimation (McCaffrey, Ridgeway, Morral 2004;
# Griffin, Ridgeway, Burgette 2017). Used in place of parametric
# logistic for the 15-stratum race factor because fully-interacted
# parametric specifications are not estimable when some strata have
# fewer than ~15 KHANDLE participants.
#------------------------------------------------------------------

#' Fit a propensity-score IOSW model with GBM via `twang::ps()`.
#'
#' Fits P(BRFSS | X) with GBM, using `estimand = "ATT"` so twang's internal
#' balance diagnostics (and the stop.method iteration search) reweight
#' KHANDLE (the "controls" in this parameterization) to resemble BRFSS
#' (the "treated"). This is the IOSW direction: generalize cohort to
#' target population. The returned KHANDLE weight is twang's p/(1-p)
#' where p = P(BRFSS | X), stabilized by the marginal KHANDLE share and
#' trimmed at the 1st/99th percentile on the KHANDLE side.
#'
#' twang 2.6+ only accepts estimand "ATT" or "ATE"; this inversion of the
#' outcome is the standard trick for getting the ATC direction.
#'
#' @param dat Data frame containing khandle_h (0/1), brfss_sampwt_h,
#'   and all predictors.
#' @param covariates Character vector of predictor variable names.
#' @param n.trees Max GBM iterations. Default 2000; the balance-based
#'   stop rule usually picks ~25-130 trees under the parameters below.
#'   Twang's default of 10000 overfits for this problem.
#' @param interaction.depth Tree depth. Default 2 (pairwise race x covariate
#'   interactions). Depth 3+ overfits for small strata.
#' @param shrinkage Learning rate. Default 0.05 (larger than twang's 0.01)
#'   so convergence happens in fewer trees and stop.method triggers early.
#' @param stop.method twang stopping rule. Default "es.mean" optimizes
#'   mean standardized-effect-size balance; "ks.max" is a stricter
#'   alternative. Valid values in twang >= 2.6: "es.mean", "es.max",
#'   "ks.mean", "ks.max".
#' @param trim_q Two-element vector of quantiles for weight trimming
#'   on the KHANDLE side. NULL to skip trimming.
#' @return List with $sw (stabilized trimmed weight), $sw_raw (pre-trim),
#'   $p_hat, $p_khandle_marginal, $ps_obj (full twang object).
fit_iosw_gbm <- function(dat,
                         covariates,
                         n.trees = 2000,
                         interaction.depth = 2,
                         shrinkage = 0.05,
                         stop.method = "es.mean",
                         trim_q = c(0.01, 0.99)) {
  if (!requireNamespace("twang", quietly = TRUE)) {
    stop("Package 'twang' is required. install.packages('twang').")
  }
  need <- c("khandle_h", "brfss_sampwt_h", covariates)
  miss <- setdiff(need, names(dat))
  if (length(miss) > 0) {
    stop("fit_iosw_gbm: missing columns: ", paste(miss, collapse = ", "))
  }
  if (any(is.na(dat$khandle_h))) {
    stop("fit_iosw_gbm: khandle_h must be fully observed (0/1).")
  }

  rhs <- paste(covariates, collapse = " + ")
  f <- stats::as.formula(paste("brfss_h ~", rhs))

  # twang 2.6 only accepts estimand "ATT" or "ATE". With treat = brfss_h,
  # ATT reweights the "controls" (KHANDLE) to match the "treated" (BRFSS),
  # which is the IOSW direction (generalize cohort to target population).
  # Under this parameterization twang's internal balance diagnostics and
  # the stop.method iteration search evaluate how well weighted KHANDLE
  # resembles BRFSS -- the right objective.
  dat_fit <- as.data.frame(dat)
  ps_obj <- twang::ps(
    f, data = dat_fit,
    estimand = "ATT",
    n.trees = n.trees,
    interaction.depth = interaction.depth,
    shrinkage = shrinkage,
    stop.method = stop.method,
    sampw = dat_fit$brfss_sampwt_h,
    verbose = FALSE
  )

  # p_hat = P(brfss_h = 1 | X). Under ATT with treat = brfss_h, twang's
  # get.weights returns:
  #   BRFSS (treated, brfss_h == 1) -> weight = sampw * 1
  #   KHANDLE (control, brfss_h == 0) -> weight = sampw * p/(1-p)
  # which with KHANDLE sampw == 1 gives the raw IOSW ratio directly.
  w_twang <- twang::get.weights(ps_obj, stop.method = stop.method)

  stop_col <- paste0("ps.", stop.method)
  if (!(stop_col %in% names(ps_obj$ps))) stop_col <- names(ps_obj$ps)[1]
  p_hat <- ps_obj$ps[[stop_col]]

  # Marginal weighted KHANDLE probability. KHANDLE rows contribute weight
  # 1 each; BRFSS rows contribute cdc_finalwt-based brfss_sampwt_h.
  p_khandle <- sum(dat$khandle_h * dat$brfss_sampwt_h, na.rm = TRUE) /
    sum(dat$brfss_sampwt_h, na.rm = TRUE)
  stab <- p_khandle / (1 - p_khandle)

  # Stabilize KHANDLE weights by the marginal odds; keep BRFSS rows at
  # their twang-returned value (which equals sampw for them).
  sw_raw <- w_twang
  kh_rows <- dat$brfss_h == 0
  sw_raw[kh_rows] <- w_twang[kh_rows] * stab

  sw <- sw_raw
  if (!is.null(trim_q) && length(trim_q) == 2) {
    kh_idx <- which(dat$brfss_h == 0 & !is.na(sw))
    if (length(kh_idx) > 1) {
      q <- stats::quantile(sw[kh_idx], probs = trim_q, na.rm = TRUE,
                           names = FALSE)
      sw[kh_idx] <- pmin(pmax(sw[kh_idx], q[1]), q[2])
    }
  }

  list(
    sw = sw,
    sw_raw = sw_raw,
    p_hat = p_hat,
    p_khandle_marginal = p_khandle,
    ps_obj = ps_obj,
    stop_method = stop_col
  )
}

#------------------------------------------------------------------
# Subgroup-stratified estimand builder + bootstrap infrastructure.
# Used by 04_iosw_analysis.R for Rubin-free SE via stratified bootstrap
# (Hayes-Larson et al. 2022; see R/analysis_helpers.R history).
#------------------------------------------------------------------

#' Compute the full vector of IOSW estimands within a single imputation's
#' data frame. Returns a long tibble with one row per (estimand, stratum).
#'
#' Estimands:
#'   - "unweighted_overall"       : unweighted KHANDLE mean of outcome
#'   - "weighted_overall"         : weighted KHANDLE mean of outcome
#'   - "unweighted_by_race"       : unweighted KHANDLE mean by stratum
#'   - "weighted_by_race"         : weighted KHANDLE mean by stratum
#'   - "std_khandle_by_race"      : age/sex-standardized to KHANDLE
#'                                   population (unweighted path)
#'   - "std_brfss_by_race"        : age/sex-standardized to BRFSS
#'                                   population (weighted path)
#'   - "pr_std_vs_ref"            : standardized prevalence ratio vs
#'                                   REF_RACE (reference = White)
#'   - "pd_std_vs_ref"            : standardized prevalence difference
#'                                   vs REF_RACE
#'
#' @param dat_wts Data frame for one imputation. Must have brfss_h,
#'   age_h, male_h, brfss_sampwt_h, sw_final, race_combined_f,
#'   plus the outcome column `outcome_var`.
#' @param outcome_var Name of the 0/1 outcome column in KHANDLE.
#' @param race_var Name of the race factor (default "race_combined_f").
#' @param ref_race Reference level for PR/PD (default REF_RACE = "White").
compute_iosw_estimands <- function(dat_wts, outcome_var,
                                   race_var = "race_combined_f",
                                   ref_race = REF_RACE) {
  need <- c("brfss_h", "age_h", "male_h", "brfss_sampwt_h", "sw_final",
            race_var, outcome_var)
  miss <- setdiff(need, names(dat_wts))
  if (length(miss) > 0) {
    stop("compute_iosw_estimands: missing columns: ",
         paste(miss, collapse = ", "))
  }

  # Age-sex cell helper
  dat_wts <- dat_wts %>%
    dplyr::mutate(agecat_h = make_agecat(age_h))

  kh <- dat_wts %>%
    dplyr::filter(brfss_h == 0, !is.na(.data[[race_var]]),
                  !is.na(.data[[outcome_var]]))
  br <- dat_wts %>%
    dplyr::filter(brfss_h == 1, !is.na(agecat_h), !is.na(male_h))

  if (nrow(kh) == 0) return(tibble::tibble())

  # ---- Standard populations ----
  khandle_std <- kh %>%
    dplyr::filter(!is.na(agecat_h), !is.na(male_h)) %>%
    dplyr::group_by(agecat_h, male_h) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(prop_agesex = n / sum(n))

  brfss_std <- br %>%
    dplyr::group_by(agecat_h, male_h) %>%
    dplyr::summarise(n = sum(brfss_sampwt_h, na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::mutate(prop_agesex = n / sum(n))

  y <- kh[[outcome_var]]
  w <- kh$sw_final
  stratum <- kh[[race_var]]

  # ---- Overall unweighted and weighted ----
  unw_overall <- mean(y, na.rm = TRUE)
  wtd_overall <- stats::weighted.mean(y, w, na.rm = TRUE)

  # ---- By-race unweighted and weighted ----
  by_race <- kh %>%
    dplyr::group_by(.data[[race_var]]) %>%
    dplyr::summarise(
      unw = mean(.data[[outcome_var]], na.rm = TRUE),
      wtd = stats::weighted.mean(.data[[outcome_var]], sw_final, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::rename(stratum = 1)

  # ---- Standardized (age x sex direct standardization) ----
  cells_unw <- kh %>%
    dplyr::filter(!is.na(agecat_h), !is.na(male_h)) %>%
    dplyr::group_by(.data[[race_var]], agecat_h, male_h) %>%
    dplyr::summarise(est = mean(.data[[outcome_var]], na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::rename(stratum = 1)
  cells_wt <- kh %>%
    dplyr::filter(!is.na(agecat_h), !is.na(male_h)) %>%
    dplyr::group_by(.data[[race_var]], agecat_h, male_h) %>%
    dplyr::summarise(
      est = stats::weighted.mean(.data[[outcome_var]], sw_final, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::rename(stratum = 1)

  std_khandle <- cells_unw %>%
    dplyr::left_join(khandle_std, by = c("agecat_h", "male_h")) %>%
    dplyr::group_by(stratum) %>%
    dplyr::summarise(est_std = sum(est * prop_agesex, na.rm = TRUE),
                     .groups = "drop")
  std_brfss <- cells_wt %>%
    dplyr::left_join(brfss_std, by = c("agecat_h", "male_h")) %>%
    dplyr::group_by(stratum) %>%
    dplyr::summarise(est_std = sum(est * prop_agesex, na.rm = TRUE),
                     .groups = "drop")

  # ---- PR / PD vs reference (standardized to BRFSS) ----
  ref_row <- std_brfss %>%
    dplyr::filter(as.character(stratum) == ref_race)
  if (nrow(ref_row) == 0) {
    pr_pd <- tibble::tibble()
  } else {
    p_ref <- ref_row$est_std[1]
    pr_pd <- std_brfss %>%
      dplyr::mutate(
        PR = est_std / p_ref,
        PD = est_std - p_ref
      ) %>%
      dplyr::filter(as.character(stratum) != ref_race) %>%
      dplyr::select(stratum, PR, PD)
  }

  dplyr::bind_rows(
    tibble::tibble(estimand = "unweighted_overall",
                   stratum = "Overall",
                   value = unw_overall),
    tibble::tibble(estimand = "weighted_overall",
                   stratum = "Overall",
                   value = wtd_overall),
    by_race %>% dplyr::mutate(estimand = "unweighted_by_race",
                              value = unw) %>%
      dplyr::transmute(estimand, stratum = as.character(stratum), value),
    by_race %>% dplyr::mutate(estimand = "weighted_by_race",
                              value = wtd) %>%
      dplyr::transmute(estimand, stratum = as.character(stratum), value),
    std_khandle %>% dplyr::transmute(estimand = "std_khandle_by_race",
                                     stratum = as.character(stratum),
                                     value = est_std),
    std_brfss   %>% dplyr::transmute(estimand = "std_brfss_by_race",
                                     stratum = as.character(stratum),
                                     value = est_std),
    pr_pd %>% dplyr::transmute(estimand = "pr_std_vs_ref",
                               stratum = as.character(stratum),
                               value = PR),
    pr_pd %>% dplyr::transmute(estimand = "pd_std_vs_ref",
                               stratum = as.character(stratum),
                               value = PD)
  )
}

#' One bootstrap replicate: resample within imputation j, refit GBM
#' weight model on resample, compute all estimands.
#'
#' Matches Hayes-Larson et al. 2022's design (bootstrap INSIDE each
#' imputation, with the weight model refit per replicate), but swaps
#' the parametric logistic for GBM.
#'
#' @param dat_j Full data for one imputation (KHANDLE + BRFSS stacked).
#' @param covariates Character vector of GBM predictors.
#' @param outcome_var Name of outcome column.
#' @param fit_fun Weight-model fitting function (default: parametric
#'   main-effects via `fit_iosw_parametric`). Can also be `fit_iosw_gbm`
#'   for a sensitivity analysis.
#' @param ... Passed to `fit_fun`.
#' @return Tibble with columns `estimand`, `stratum`, `value`.
bootstrap_iosw_once <- function(dat_j, covariates, outcome_var,
                                fit_fun = fit_iosw_parametric,
                                race_var = "race_combined_f", ...) {
  # Stratified resample: separately for KHANDLE and BRFSS, with replacement.
  idx_k <- which(dat_j$brfss_h == 0)
  idx_b <- which(dat_j$brfss_h == 1)
  samp_k <- sample(idx_k, size = length(idx_k), replace = TRUE)
  samp_b <- sample(idx_b, size = length(idx_b), replace = TRUE)
  boot_dat <- dat_j[c(samp_k, samp_b), , drop = FALSE]

  wt_fit <- tryCatch(
    fit_fun(boot_dat, covariates = covariates, ...),
    error = function(e) NULL
  )
  if (is.null(wt_fit)) return(tibble::tibble())

  boot_dat$sw_final <- wt_fit$sw
  compute_iosw_estimands(boot_dat, outcome_var = outcome_var,
                         race_var = race_var)
}

#' Full bootstrap IOSW across imputations with parallel execution.
#'
#' Writes per-imputation RDS checkpoints as it goes so a crash or stop
#' can resume where it left off. Point estimates are the mean of all
#' 40 x B draws per estimand; 95% CIs are 2.5/97.5 empirical percentiles.
#'
#' @param dat_harm Harmonized data (one row per person per imputation).
#' @param covariates Character vector of GBM predictors.
#' @param outcome_var Outcome column name.
#' @param B Bootstrap replicates per imputation.
#' @param checkpoint_dir Directory for per-imp .rds checkpoints.
#' @param ncores Parallel workers (default = parallel::detectCores() - 1).
#' @param seed Base seed; per-imp seeds derived via seed + imp index.
#' @param weight_params Named list passed through to the weight-model
#'   fitter (default parametric). For `fit_iosw_gbm` this would include
#'   n.trees/interaction.depth/shrinkage/stop.method.
#' @param fit_fun Weight-model fitter (default `fit_iosw_parametric`).
#' @param race_var Race factor used by `compute_iosw_estimands` to
#'   stratify prevalence (default "race_combined_f").
#' @return Long tibble of all bootstrap draws across all imputations.
bootstrap_iosw <- function(dat_harm, covariates, outcome_var,
                           B = 1000,
                           checkpoint_dir,
                           ncores = NULL,
                           seed = 2026,
                           fit_fun = fit_iosw_parametric,
                           weight_params = list(trim_q = c(0.01, 0.99)),
                           race_var = "race_combined_f") {
  if (!requireNamespace("parallel", quietly = TRUE)) {
    stop("Package 'parallel' is required.")
  }
  if (!("imp_h" %in% names(dat_harm))) {
    stop("bootstrap_iosw: imp_h not in data.")
  }
  dir.create(checkpoint_dir, showWarnings = FALSE, recursive = TRUE)

  if (is.null(ncores)) {
    ncores <- max(1L, parallel::detectCores() - 1L)
  }

  imps <- sort(unique(dat_harm$imp_h))
  imps <- imps[!is.na(imps)]
  message("bootstrap_iosw: ", length(imps), " imputations x ", B,
          " reps, ncores = ", ncores)

  draws_all <- vector("list", length(imps))
  names(draws_all) <- as.character(imps)

  for (j in imps) {
    ckpt <- file.path(checkpoint_dir, sprintf("boot_imp_%02d.rds", j))
    if (file.exists(ckpt)) {
      message("  imp ", j, ": checkpoint found, loading")
      draws_all[[as.character(j)]] <- readRDS(ckpt)
      next
    }

    t0 <- Sys.time()
    message("  imp ", j, ": fitting ", B, " bootstrap replicates...")

    dat_j <- dat_harm[dat_harm$imp_h == j, , drop = FALSE]

    # Parallelize bootstrap replicates for this imputation across cores.
    seed_j <- seed + 1000L * j

    worker <- function(b) {
      set.seed(seed_j + b)
      draw <- do.call(bootstrap_iosw_once,
                      c(list(dat_j = dat_j,
                             covariates = covariates,
                             outcome_var = outcome_var,
                             fit_fun = fit_fun,
                             race_var = race_var),
                        weight_params))
      if (nrow(draw) == 0) return(NULL)
      draw$imp_h <- j
      draw$boot <- b
      draw
    }

    draws_list <- parallel::mclapply(
      seq_len(B), worker, mc.cores = ncores,
      mc.preschedule = FALSE
    )

    draws_j <- do.call(rbind, draws_list)
    saveRDS(draws_j, ckpt)
    draws_all[[as.character(j)]] <- draws_j
    message("    imp ", j, " complete; elapsed: ",
            round(as.numeric(Sys.time() - t0, units = "mins"), 1),
            " min; n_nonnull: ", length(draws_list[!vapply(draws_list, is.null, logical(1))]))
  }

  dplyr::bind_rows(draws_all)
}

# Null-coalescing operator used in bootstrap worker for parameter defaults.
`%||%` <- function(a, b) if (is.null(a)) b else a

#' Summarise bootstrap draws across imputations into point + percentile CI.
summarise_bootstrap <- function(draws, probs = c(0.025, 0.975)) {
  draws %>%
    dplyr::group_by(estimand, stratum) %>%
    dplyr::summarise(
      point   = mean(value, na.rm = TRUE),
      lo      = stats::quantile(value, probs[1], na.rm = TRUE),
      hi      = stats::quantile(value, probs[2], na.rm = TRUE),
      n_draws = sum(!is.na(value)),
      .groups = "drop"
    )
}

#' Fit a propensity-score IOSW model with parametric logistic (main
#' effects only). The 15-stratum race factor renders the Hayes-Larson
#' 2022 fully-interacted specification non-estimable (quasi-separation
#' in small Multiracial subgroups); main effects only sidesteps that.
#'
#' @param dat Data frame containing khandle_h (0/1), brfss_sampwt_h,
#'   and all predictors.
#' @param covariates Character vector of predictor variable names.
#' @param trim_q Two-element vector of quantiles for weight trimming
#'   on the KHANDLE side. NULL to skip trimming.
#' @return List with $sw, $sw_raw, $p_hat, $p_khandle_marginal, $glm_fit.
fit_iosw_parametric <- function(dat,
                                covariates,
                                trim_q = c(0.01, 0.99)) {
  need <- c("khandle_h", "brfss_sampwt_h", covariates)
  miss <- setdiff(need, names(dat))
  if (length(miss) > 0) {
    stop("fit_iosw_parametric: missing columns: ",
         paste(miss, collapse = ", "))
  }

  rhs <- paste(covariates, collapse = " + ")
  f <- stats::as.formula(paste("khandle_h ~", rhs))

  glm_fit <- stats::glm(
    f, data = dat,
    family = stats::binomial(link = "logit"),
    weights = dat$brfss_sampwt_h
  )
  p_hat <- stats::predict(glm_fit, newdata = dat, type = "response")

  p_khandle <- sum(dat$khandle_h * dat$brfss_sampwt_h, na.rm = TRUE) /
    sum(dat$brfss_sampwt_h, na.rm = TRUE)
  stab <- p_khandle / (1 - p_khandle)

  sw_raw <- rep(NA_real_, nrow(dat))
  ok_pred <- !is.na(p_hat) & p_hat > 0 & p_hat < 1
  sw_raw[ok_pred] <- ((1 - p_hat[ok_pred]) / p_hat[ok_pred]) * stab
  sw_raw[dat$brfss_h == 1] <- 1

  sw <- sw_raw
  if (!is.null(trim_q) && length(trim_q) == 2) {
    kh_idx <- which(dat$brfss_h == 0 & !is.na(sw))
    if (length(kh_idx) > 1) {
      q <- stats::quantile(sw[kh_idx], probs = trim_q, na.rm = TRUE,
                           names = FALSE)
      sw[kh_idx] <- pmin(pmax(sw[kh_idx], q[1]), q[2])
    }
  }

  list(
    sw = sw,
    sw_raw = sw_raw,
    p_hat = p_hat,
    p_khandle_marginal = p_khandle,
    glm_fit = glm_fit
  )
}

#' Per-stratum weight distribution summary used in IOSW diagnostics.
#' @param w Numeric vector of final weights (KHANDLE rows only).
#' @param strata Factor of race strata aligned with w.
weight_distribution_by_stratum <- function(w, strata) {
  tibble::tibble(
    stratum = strata,
    w = w
  ) %>%
    dplyr::filter(is.finite(w), w > 0) %>%
    dplyr::group_by(stratum) %>%
    dplyr::summarise(
      n        = dplyr::n(),
      w_mean   = mean(w),
      w_median = stats::median(w),
      w_sd     = stats::sd(w),
      w_cv     = stats::sd(w) / mean(w),
      w_min    = min(w),
      w_p95    = stats::quantile(w, 0.95),
      w_p99    = stats::quantile(w, 0.99),
      w_max    = max(w),
      ess      = (sum(w)^2) / sum(w^2),
      ess_frac = ((sum(w)^2) / sum(w^2)) / dplyr::n(),
      .groups  = "drop"
    )
}


#' Detect analysis setup (t10 vs t16) from BRFSS years in a data frame
#' @param df Data frame with brfss_h and year columns
#' @return Character string "t10" or "t16"
detect_analysis_setup <- function(df) {
  if (!("brfss_h" %in% names(df))) {
    # If no brfss_h column, try to detect from year alone
    if (!("year" %in% names(df))) {
      message("detect_analysis_setup: no brfss_h or year found; defaulting to t16")
      return("t16")
    }
    yr_min <- suppressWarnings(min(to_num(df$year), na.rm = TRUE))
  } else {
    if (!("year" %in% names(df))) {
      message("detect_analysis_setup: year not found; defaulting to t16")
      return("t16")
    }
    yr_min <- suppressWarnings(min(to_num(df$year[df$brfss_h == 1]), na.rm = TRUE))
  }
  ifelse(is.finite(yr_min) && yr_min <= 2018, "t10", "t16")
}

#' Weighted mean + SE (Horvitz-Thompson-style approximation)
#'
#' This treats rows as approximately iid, which is appropriate for KHANDLE
#' IOSW estimates since KHANDLE is a cohort study (not a complex survey).
#' The BRFSS survey design affects weight estimation, but that uncertainty
#' is captured by Rubin's rules across multiple imputations (weights are
#' re-estimated per imputation). Within-imputation SEs here approximate
#' the sampling variability of the weighted KHANDLE mean.
wmean_se <- function(y, w) {
  ok <- is.finite(y) & is.finite(w) & w > 0
  y <- y[ok]
  w <- w[ok]
  if (length(y) < 2) return(c(est = NA_real_, se = NA_real_))
  est <- sum(w * y) / sum(w)
  se  <- sqrt(sum((w^2) * (y - est)^2) / (sum(w)^2))
  c(est = est, se = se)
}

#' Unweighted mean + SE
umean_se <- function(y) {
  y <- y[is.finite(y)]
  if (length(y) < 2) return(c(est = NA_real_, se = NA_real_))
  est <- mean(y)
  se  <- stats::sd(y) / sqrt(length(y))
  c(est = est, se = se)
}

#' Combine estimates across imputations using Rubin's rules
rubin_combine <- function(est, se) {
  ok <- is.finite(est) & is.finite(se)
  est <- est[ok]
  se  <- se[ok]
  m <- length(est)
  if (m == 0) return(tibble::tibble(m = 0, est = NA_real_, se = NA_real_))

  qbar <- mean(est)
  ubar <- mean(se^2)
  b    <- stats::var(est)
  if (!is.finite(b)) b <- 0
  tvar <- ubar + (1 + 1/m) * b
  tibble::tibble(m = m, est = qbar, se = sqrt(tvar))
}

#' Compute standard age/sex populations from harmonized data (imp=1)
#' @return List with $brfss_std and $khandle_std data frames
compute_std_populations <- function(dat_harm) {
  assert_has_vars(dat_harm, c("brfss_h", "imp_h", "age_h", "male_h", "brfss_sampwt_h"), "dat_harm")

  dat_harm <- dat_harm %>%
    dplyr::mutate(agecat_h = make_agecat(age_h))

  brfss_std <- dat_harm %>%
    dplyr::filter(brfss_h == 1, imp_h == 1) %>%
    dplyr::filter(!is.na(agecat_h), !is.na(male_h)) %>%
    dplyr::group_by(agecat_h, male_h) %>%
    dplyr::summarise(n = sum(brfss_sampwt_h, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(prop_agesex = n / sum(n))

  khandle_std <- dat_harm %>%
    dplyr::filter(brfss_h == 0, imp_h == 1) %>%
    dplyr::filter(!is.na(agecat_h), !is.na(male_h)) %>%
    dplyr::group_by(agecat_h, male_h) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(prop_agesex = n / sum(n))

  if (nrow(brfss_std) == 0) stop("BRFSS standard population is empty (check imp_h==1 BRFSS rows).")
  if (nrow(khandle_std) == 0) stop("KHANDLE standard population is empty (check imp_h==1 KHANDLE rows).")

  list(brfss_std = brfss_std, khandle_std = khandle_std)
}

#' Standardize cell-level estimates to a standard population
standardize_from_cells <- function(cell_df, std_df) {
  cell_df %>%
    dplyr::left_join(std_df, by = c("agecat_h", "male_h")) %>%
    dplyr::group_by(race_summary_f) %>%
    dplyr::summarise(
      est_std = sum(est * prop_agesex, na.rm = TRUE),
      .groups = "drop"
    )
}

#' Standardize cell-level estimates with SE propagation
standardize_from_cells_with_se <- function(cells_df, std_df) {
  cells_df %>%
    dplyr::left_join(std_df, by = c("agecat_h", "male_h")) %>%
    dplyr::group_by(race_summary_f) %>%
    dplyr::summarise(
      est_std = sum(est * prop_agesex, na.rm = TRUE),
      var_std = sum((prop_agesex^2) * (se^2), na.rm = TRUE),
      se_std  = sqrt(var_std),
      .groups = "drop"
    ) %>%
    dplyr::select(race_summary_f, est_std, se_std)
}

#------------------------------------------------------------------
# Results-stage helpers
# Shared between 06_results_summary.R, 03_results/abstract_results.Rmd,
# and 04_manuscript/manuscript.qmd so that CIs, IOSW output loading, and
# per-imputation PR/PD construction cannot drift between endpoints.
#------------------------------------------------------------------

#' Build normal-approximation 95% CI columns
ci95 <- function(est, se, z = 1.96) {
  tibble::tibble(ci_lo = est - z * se, ci_hi = est + z * se)
}

#' Write a data frame as a single-sheet .xlsx (overwrite ok)
write_xlsx <- function(x, path) {
  openxlsx::write.xlsx(x, file = path, overwrite = TRUE)
}

#' Return the first existing path (or NA/stop if none)
first_existing <- function(paths, required = TRUE, label = NULL) {
  ok <- paths[file.exists(paths)]
  if (length(ok) > 0) return(ok[1])
  if (required) {
    if (is.null(label)) label <- "file"
    stop("Could not find required ", label, " among:\n", paste(paths, collapse = "\n"))
  }
  NA_character_
}

#' First file in `dir` matching a regex (or NA/stop if none)
find_by_pattern <- function(dir, pattern, required = TRUE, label = NULL) {
  hits <- list.files(dir, pattern = pattern, full.names = TRUE)
  if (length(hits) > 0) return(hits[1])
  if (required) {
    if (is.null(label)) label <- "file"
    stop("Could not find required ", label, " in ", dir, " with pattern: ", pattern)
  }
  NA_character_
}

#' Load the four IOSW result RDS files for a given analysis tag
read_iosw_outputs <- function(tag, processed_parent_dir) {
  p <- file.path(processed_parent_dir, tag)
  files <- c(
    overall = paste0("04_iosw_results_overall_", tag, ".rds"),
    byrace  = paste0("04_iosw_results_by_race_", tag, ".rds"),
    std     = paste0("04_iosw_results_standardized_", tag, ".rds"),
    prpd    = paste0("04_iosw_results_pr_pd_", tag, ".rds")
  )
  paths <- setNames(file.path(p, files), names(files))
  if (!all(file.exists(paths))) {
    missing <- names(paths)[!file.exists(paths)]
    stop(
      "Missing IOSW output(s) in ", p, ":\n",
      paste0("  - ", missing, ": ", paths[missing], collapse = "\n")
    )
  }
  list(
    overall = readRDS(paths["overall"]),
    byrace  = readRDS(paths["byrace"]),
    std     = readRDS(paths["std"]),
    prpd    = readRDS(paths["prpd"]),
    dir     = p
  )
}

#' Load overall covariate-balance RDS stacks (unweighted + weighted) for a tag,
#' preferring true overall SMD files and falling back to by-race files.
read_covbal_overall_list <- function(tag_dir, prefix_candidates = c("03", "04")) {
  candidates_unw_overall <- file.path(tag_dir, paste0(prefix_candidates, "_covbal_unweighted_overall_by_imp.rds"))
  candidates_wt_overall  <- file.path(tag_dir, paste0(prefix_candidates, "_covbal_weighted_overall_by_imp.rds"))

  unw_path <- first_existing(candidates_unw_overall, required = FALSE)
  wt_path  <- first_existing(candidates_wt_overall,  required = FALSE)

  if (!is.na(unw_path) && !is.na(wt_path)) {
    return(list(unw = readRDS(unw_path), wt = readRDS(wt_path), type = "overall"))
  }

  candidates_unw <- file.path(tag_dir, paste0(prefix_candidates, "_covbal_unweighted_by_imp.rds"))
  candidates_wt  <- file.path(tag_dir, paste0(prefix_candidates, "_covbal_weighted_by_imp.rds"))

  unw_path <- first_existing(candidates_unw, required = FALSE)
  wt_path  <- first_existing(candidates_wt,  required = FALSE)

  if (is.na(unw_path) || is.na(wt_path)) return(NULL)

  message("NOTE: Using by-race covbal files (overall files not found). ",
          "Re-run 03_weight_development.R to generate true overall SMDs.")
  list(unw = readRDS(unw_path), wt = readRDS(wt_path), type = "by_race")
}

#' Per-imputation PR/PD (unweighted + weighted) with delta-method SEs.
#'
#' Standardizes cell-level means to the KHANDLE (unweighted) and BRFSS
#' (weighted) age x sex distributions, computes PR = p_r / p_White and
#' PD = p_r - p_White per race within each imputation, and attaches
#' delta-method SEs. Not Rubin-combined; see `summarise_prpd()`.
#'
#' @param dat_wts Weights stack (long, by imputation) with `race_summary_h`,
#'   `imp_h`, `brfss_h`, `age_h`, `male_h`, `sw_final`, outcome.
#' @param dat_harm Harmonized data (for computing the standard populations).
#' @param outcome_var Column name of the 0/1 outcome in `dat_wts`.
#' @return Long tibble: imp_h, race_summary_f, series, PR, PD, se_PR, se_PD.
compute_prpd_by_imp <- function(dat_wts, dat_harm, outcome_var) {
  dat_wts <- dat_wts %>%
    dplyr::mutate(
      race_summary_f = factor(race_summary_h, levels = 1:5, labels = ALLOWED_RACE5),
      agecat_h = make_agecat(age_h)
    )
  dat_harm <- dat_harm %>% dplyr::mutate(agecat_h = make_agecat(age_h))

  std_pops    <- compute_std_populations(dat_harm)
  brfss_std   <- std_pops$brfss_std
  khandle_std <- std_pops$khandle_std

  imps <- sort(unique(dat_wts$imp_h))
  imps <- imps[!is.na(imps)]

  make_prpd <- function(std_df, ref_row, series_label, j) {
    p_ref  <- ref_row$est_std[1]
    se_ref <- ref_row$se_std[1]
    std_df %>%
      dplyr::mutate(
        imp_h  = j,
        series = series_label,
        PR = est_std / p_ref,
        PD = est_std - p_ref,
        se_PD = sqrt(se_std^2 + se_ref^2),
        se_PR = sqrt((se_std^2) / (p_ref^2) + ((est_std^2) * (se_ref^2)) / (p_ref^4))
      ) %>%
      dplyr::select(imp_h, race_summary_f, series, PR, PD, se_PR, se_PD)
  }

  out <- lapply(imps, function(j) {
    d <- dat_wts %>% dplyr::filter(imp_h == j, brfss_h == 0)
    if (nrow(d) == 0) return(NULL)

    cells_unw <- d %>%
      dplyr::filter(!is.na(agecat_h), !is.na(male_h)) %>%
      dplyr::group_by(race_summary_f, agecat_h, male_h) %>%
      dplyr::summarise(
        est = umean_se(.data[[outcome_var]])["est"],
        se  = umean_se(.data[[outcome_var]])["se"],
        .groups = "drop"
      )
    std_unw <- standardize_from_cells_with_se(cells_unw, khandle_std)

    cells_wt <- d %>%
      dplyr::filter(!is.na(agecat_h), !is.na(male_h)) %>%
      dplyr::group_by(race_summary_f, agecat_h, male_h) %>%
      dplyr::summarise(
        est = wmean_se(.data[[outcome_var]], sw_final)["est"],
        se  = wmean_se(.data[[outcome_var]], sw_final)["se"],
        .groups = "drop"
      )
    std_wt <- standardize_from_cells_with_se(cells_wt, brfss_std)

    ref_unw <- std_unw %>% dplyr::filter(race_summary_f == REF_RACE)
    ref_wt  <- std_wt  %>% dplyr::filter(race_summary_f == REF_RACE)
    if (nrow(ref_unw) == 0 || nrow(ref_wt) == 0) return(NULL)

    dplyr::bind_rows(
      make_prpd(std_unw, ref_unw, "Unweighted KHANDLE", j),
      make_prpd(std_wt,  ref_wt,  "Generalized to BRFSS (weighted)", j)
    )
  })
  dplyr::bind_rows(out)
}

#' KHANDLE unimputed n per race (imp_h == 1 deduplicates the long stack).
#' Returned columns: `race` (character) and `n_khandle`.
khandle_n_by_race <- function(dat_harm) {
  dat_harm %>%
    dplyr::filter(brfss_h == 0, imp_h == 1) %>%
    dplyr::mutate(race = factor(race_summary_h, levels = 1:5, labels = ALLOWED_RACE5)) %>%
    dplyr::group_by(race) %>%
    dplyr::summarise(n_khandle = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(race = as.character(race))
}

#' Rubin-combine per-imputation PR/PD into analysis-ready estimates with CIs.
summarise_prpd <- function(prpd_long, tag = NA_character_) {
  prpd_long %>%
    dplyr::mutate(
      analysis_tag = tag,
      race = as.character(race_summary_f),
      comparison = paste0(race, " vs ", REF_RACE),
      series = factor(series, levels = c("Unweighted KHANDLE", "Generalized to BRFSS (weighted)"))
    ) %>%
    dplyr::filter(race != REF_RACE) %>%
    tidyr::pivot_longer(cols = c(PR, PD, se_PR, se_PD),
                        names_to = "name", values_to = "value") %>%
    dplyr::mutate(
      measure = dplyr::case_when(
        name %in% c("PR", "se_PR") ~ "PR",
        name %in% c("PD", "se_PD") ~ "PD",
        TRUE ~ NA_character_
      ),
      field = dplyr::case_when(
        name %in% c("PR", "PD")       ~ "est",
        name %in% c("se_PR", "se_PD") ~ "se",
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::filter(!is.na(measure), !is.na(field)) %>%
    dplyr::select(-name) %>%
    tidyr::pivot_wider(names_from = field, values_from = value) %>%
    dplyr::group_by(analysis_tag, series, race, comparison, measure) %>%
    dplyr::summarise(rubin_combine(est = est, se = se), .groups = "drop") %>%
    dplyr::bind_cols(ci95(.$est, .$se)) %>%
    dplyr::mutate(
      est_plot = dplyr::if_else(measure == "PD", 100 * est, est),
      lo_plot  = dplyr::if_else(measure == "PD", 100 * ci_lo, ci_lo),
      hi_plot  = dplyr::if_else(measure == "PD", 100 * ci_hi, ci_hi)
    )
}
