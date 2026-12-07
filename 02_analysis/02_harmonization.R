#------------------------------------------------------------------
# Script: 02_harmonize_KHANDLE_BRFSS.R
# Purpose: Harmonize imputed KHANDLE + BRFSS into one combined dataset
# Original author: Eleanor Hayes-Larson (modified by Tracy Lam-Hine)
# Repo: github.com/lamhine/KHANDLE-weighting-multiracial
# Last updated: 2026-01-13
# Notes:
#   - Compatible with both t10_replication and t16_update tracks
#   - Assumes 01_multiple_imputation.R outputs:
#       processed_data_dir/khandle_pmm.rds
#       processed_data_dir/brfss_pmm.rds
#------------------------------------------------------------------

source("config/config.R")

# Helpers: to_num(), assert_has_vars(), race_to_code() provided by R/utils.R and R/race_constants.R via config

#------------------------------------------------------------------
# Load imputed long datasets (created by 01_multiple_imputation.R)
#------------------------------------------------------------------

khandle_pmm <- readRDS(file.path(processed_data_dir, "khandle_pmm.rds"))
brfss_pmm   <- readRDS(file.path(processed_data_dir, "brfss_pmm.rds"))

#------------------------------------------------------------------
# Detect analysis setup from BRFSS years (align harmonization to actual data)
#------------------------------------------------------------------

analysis_setup <- detect_analysis_setup(brfss_pmm)
message("02_harmonize_KHANDLE_BRFSS.R detected analysis_setup = ", analysis_setup)

#------------------------------------------------------------------
# KHANDLE: required columns from khandle_pmm (new naming)
#------------------------------------------------------------------

k_req <- c(
  "studyid", "imp",
  "w1_interview_age", "male", "race_cat",
  "marital_status", "education", "income_range", "military",
  "health", "smoke_status",
  # Optional in some tracks, but you’ve been carrying them in full:
  "sensimp_vision", "adl1", "adl2", "adl9", "pa_lt_ex", "pa_vig_ex",
  "w1_cogimp_prob_fin_dx"
)
assert_has_vars(khandle_pmm, intersect(k_req, names(khandle_pmm)), "KHANDLE PMM")

# Multiracial / Hispanic / Asian subgroup indicators (optional; set in
# 02_clean_KHANDLE_race.R and carried through MI). If any are missing,
# the corresponding subgroup column drops to NA.
khandle_subgroup_flags <- intersect(
  c("has_hisp", "has_black", "has_asian", "has_white", "has_aian", "has_other",
    "kh_hisp_mexican", "kh_hisp_csamer", "kh_hisp_prican",
    "kh_hisp_cuban",   "kh_hisp_otherlatino",
    "kh_asian_south",  "kh_asian_chinese", "kh_asian_japanese",
    "kh_asian_filipino", "kh_asian_othersea"),
  names(khandle_pmm)
)

khandle_harm <- khandle_pmm %>%
  transmute(
    id_h   = as.character(studyid),
    imp_h  = to_num(imp),
    brfss_h = 0,
    
    age_h  = to_num(w1_interview_age),
    male_h = to_num(male),
    
    # race_cat is a label in PMM
    race_summary_h = race_to_code(as.character(race_cat)),
    
    # KHANDLE english_interview is not part of your current minimal MI input;
    # keep as NA (so the combined dataset has the field consistently)
    english_interview_h = NA_real_,
    
    marital_h = dplyr::case_when(
      to_num(marital_status) %in% 1:2 ~ 1,
      to_num(marital_status) %in% 3:6 ~ 0,
      TRUE ~ NA_real_
    ),
    
    education_h = factor(
      dplyr::case_when(
        to_num(education) %in% c(0, 1) ~ 1,
        to_num(education) == 2         ~ 2,
        to_num(education) == 7         ~ 3,
        to_num(education) %in% 3:4     ~ 4,
        to_num(education) %in% 5:6     ~ 5,
        TRUE ~ NA_real_
      ),
      levels = 1:5
    ),
    
    military_h = to_num(military),
    
    goodhealth_h = dplyr::case_when(
      to_num(health) %in% 1:3 ~ 1,
      to_num(health) %in% 4:5 ~ 0,
      TRUE ~ NA_real_
    ),
    
    blind_h = dplyr::case_when(
      to_num(sensimp_vision) %in% 1:4 ~ 0,
      to_num(sensimp_vision) %in% c(5, 6) ~ 1,
      TRUE ~ NA_real_
    ),
    
    smoke_status_h = dplyr::case_when(
      is.na(to_num(smoke_status)) ~ NA_real_,
      to_num(smoke_status) == 2 ~ 1,
      to_num(smoke_status) %in% c(0, 1) ~ 0,
      TRUE ~ NA_real_
    ),
    
    adl_walking_h  = dplyr::case_when(
      is.na(to_num(adl1)) & is.na(to_num(adl2)) ~ NA_real_,
      (to_num(adl1) %in% 3:5) | (to_num(adl2) %in% 3:5) ~ 1,
      TRUE ~ 0
    ),
    
    adl_dressing_h = dplyr::case_when(
      is.na(to_num(adl9)) ~ NA_real_,
      to_num(adl9) %in% 3:5 ~ 1,
      TRUE ~ 0
    ),
    
    exercise_h = dplyr::case_when(
      is.na(to_num(pa_lt_ex)) & is.na(to_num(pa_vig_ex)) ~ NA_real_,
      (to_num(pa_lt_ex) %in% 1:3) | (to_num(pa_vig_ex) %in% 1:3) ~ 1,
      TRUE ~ 0
    ),
    
    # KHANDLE income per-person (marital status approximates household size).
    # Explicit NA propagation: NA marital status must not be silently treated
    # as single-person.
    income_pp_h = dplyr::case_when(
      to_num(income_range) == 1  ~ 10000,
      to_num(income_range) == 2  ~ 15000,
      to_num(income_range) == 3  ~ 20000,
      to_num(income_range) == 4  ~ 25000,
      to_num(income_range) == 5  ~ 35000,
      to_num(income_range) == 6  ~ 45000,
      to_num(income_range) == 7  ~ 55000,
      to_num(income_range) == 8  ~ 65000,
      to_num(income_range) == 9  ~ 75000,
      to_num(income_range) == 10 ~ 100000,
      to_num(income_range) == 11 ~ 125000,
      to_num(income_range) == 12 ~ 150000,
      to_num(income_range) == 13 ~ 175000,
      TRUE ~ NA_real_
    ) / sqrt(dplyr::case_when(
      is.na(to_num(marital_status))        ~ NA_real_,
      to_num(marital_status) %in% 1:2      ~ 2,
      to_num(marital_status) %in% 3:6      ~ 1,
      TRUE                                 ~ NA_real_
    )),
    
    brfss_sampwt_h = 1,
    county_code = NA,

    cogimp_prob_fin_dx = to_num(w1_cogimp_prob_fin_dx)
  )

# Attach KHANDLE race-domain flags (needed for Multiracial subgroups).
if (length(khandle_subgroup_flags) > 0) {
  khandle_harm <- khandle_harm %>%
    dplyr::bind_cols(khandle_pmm[, khandle_subgroup_flags, drop = FALSE])
}

#------------------------------------------------------------------
# BRFSS harmonization
#------------------------------------------------------------------

# Living-wage lookup is optional, but a missing file silently changes the
# computed income_pp_h, so log a visible WARNING at the top rather than
# proceeding quietly.
lw_path <- file.path(raw_data_dir, "livingwage_MIT.csv")
livingwage <- NULL
if (file.exists(lw_path)) {
  livingwage <- read.csv(lw_path) %>%
    transmute(
      county_code = as.character(FIPS.code),
      Living.wage = suppressWarnings(as.numeric(Living.wage))
    )
  # Guard against duplicated county rows: a duplicate would double-count
  # BRFSS rows on the left_join below.
  dup <- livingwage$county_code[duplicated(livingwage$county_code)]
  if (length(dup) > 0) {
    stop("livingwage_MIT.csv has duplicate county_code rows: ",
         paste(unique(dup), collapse = ", "))
  }
} else {
  warning("livingwage_MIT.csv not found at ", lw_path,
          "; income_pp_h will skip the MIT living-wage correction. ",
          "Results will differ from runs where the file is present.",
          immediate. = TRUE)
}

# Required BRFSS PMM fields (based on your new MI script)
b_req <- c(
  ".id", "imp",
  "year", "age", "male", "race_cat",
  "marital_status", "education", "income", "military",
  "vision_impair", "english_interview", "health", "smoke_status",
  "diff_walk", "diff_dress", "phys_activity",
  "hhsize_v2", "county_code", "cdc_finalwt"
)
assert_has_vars(brfss_pmm, b_req, "BRFSS PMM")

# BRFSS race-domain flags + Hispanic origin (optional; set in
# 00_pre-cleaning_BRFSS.R and 01_clean_BRFSS.R and carried through MI).
# If missing, the subgroup column drops to NA.
brfss_subgroup_flags <- intersect(
  c("has_white_b", "has_black_b", "has_aian_b",
    "has_asian_b", "has_nhpi_b", "has_other_b",
    "hisp_origin", "asian_subgroup_b"),
  names(brfss_pmm)
)

brfss_imp2 <- brfss_pmm %>%
  mutate(
    age = dplyr::if_else(to_num(age) <= 90, to_num(age), 90),
    county_code = as.character(county_code)
  )

if (!is.null(livingwage)) {
  brfss_imp2 <- brfss_imp2 %>% left_join(livingwage, by = "county_code")
} else {
  brfss_imp2 <- brfss_imp2 %>% mutate(Living.wage = NA_real_)
}

# BRFSS income midpoints. t10 and t16 share the same bins in our cleaned
# files; branch here if a later codebook diverges.
income_to_cont <- function(income) {
  dplyr::case_when(
    income == 1  ~ 10000,
    income == 2  ~ 15000,
    income == 3  ~ 20000,
    income == 4  ~ 25000,
    income == 5  ~ 35000,
    income == 6  ~ 50000,
    income == 7  ~ 75000,
    income == 8  ~ 100000,
    income == 9  ~ 125000,
    income == 10 ~ 175000,
    TRUE ~ NA_real_
  )
}

brfss_imp2 <- brfss_imp2 %>%
  mutate(
    income_num = to_num(income),
    income_cont = income_to_cont(income_num),
    
    # MIT living wage correction only if Living.wage present
    income_corrected = dplyr::case_when(
      is.na(income_cont) ~ NA_real_,
      is.na(Living.wage) ~ income_cont,
      TRUE ~ income_cont / (Living.wage / 16.5310111)
    ),
    
    income_pp_h = dplyr::case_when(
      is.na(income_corrected) ~ NA_real_,
      is.na(to_num(hhsize_v2)) ~ NA_real_,
      to_num(hhsize_v2) <= 0 ~ NA_real_,
      TRUE ~ income_corrected / sqrt(to_num(hhsize_v2))
    )
  )

brfss_harm <- brfss_imp2 %>%
  transmute(
    id_h  = as.character(.id),
    imp_h = to_num(imp),
    brfss_h = 1,
    
    age_h  = to_num(age),
    male_h = to_num(male),
    
    race_summary_h = race_to_code(as.character(race_cat)),
    
    english_interview_h = to_num(english_interview),
    
    marital_h = dplyr::case_when(
      to_num(marital_status) %in% c(1, 6) ~ 1,
      to_num(marital_status) %in% 2:5 ~ 0,
      TRUE ~ NA_real_
    ),
    
    education_h = factor(
      dplyr::case_when(
        to_num(education) %in% c(1, 2) ~ 1,
        to_num(education) == 3 ~ 2,
        to_num(education) == 4 ~ 3,
        to_num(education) == 5 ~ 4,
        to_num(education) == 6 ~ 5,
        TRUE ~ NA_real_
      ),
      levels = 1:5
    ),
    
    military_h = to_num(military),
    
    goodhealth_h = dplyr::case_when(
      to_num(health) %in% 1:3 ~ 1,
      to_num(health) %in% 4:5 ~ 0,
      TRUE ~ NA_real_
    ),
    
    blind_h = to_num(vision_impair),
    
    smoke_status_h = dplyr::case_when(
      is.na(to_num(smoke_status)) ~ NA_real_,
      to_num(smoke_status) == 2 ~ 1,
      to_num(smoke_status) %in% c(0, 1) ~ 0,
      TRUE ~ NA_real_
    ),
    
    adl_walking_h  = to_num(diff_walk),
    adl_dressing_h = to_num(diff_dress),
    exercise_h     = to_num(phys_activity),
    
    income_pp_h = income_pp_h,
    
    brfss_sampwt_h = to_num(cdc_finalwt),
    county_code = county_code,

    cogimp_prob_fin_dx = NA_real_
  )

# Attach BRFSS race-domain flags (needed for Multiracial subgroups).
if (length(brfss_subgroup_flags) > 0) {
  brfss_harm <- brfss_harm %>%
    dplyr::bind_cols(brfss_imp2[, brfss_subgroup_flags, drop = FALSE])
}

#------------------------------------------------------------------
# Combine + derived SES variables
#------------------------------------------------------------------

khandle_brfss_harmonized <- bind_rows(khandle_harm, brfss_harm)

# Multiracial subgroup (identical rule in both sources). KHANDLE has_* and
# BRFSS has_*_b come from source-specific columns that are mutually
# exclusive by row (KHANDLE rows have NA for *_b, BRFSS rows have NA for
# the unprefixed names), so coalesce picks whichever is set. Rows where
# the relevant flags are missing drop to NA.
pick_flag <- function(df, a, b) {
  va <- if (a %in% names(df)) df[[a]] else rep(NA, nrow(df))
  vb <- if (b %in% names(df)) df[[b]] else rep(NA, nrow(df))
  dplyr::coalesce(as.logical(va), as.logical(vb))
}
khandle_brfss_harmonized$multiracial_subgroup_h <- make_multiracial_subgroup(
  has_white = pick_flag(khandle_brfss_harmonized, "has_white", "has_white_b"),
  has_black = pick_flag(khandle_brfss_harmonized, "has_black", "has_black_b"),
  has_asian = pick_flag(khandle_brfss_harmonized, "has_asian", "has_asian_b"),
  has_aian  = pick_flag(khandle_brfss_harmonized, "has_aian",  "has_aian_b"),
  has_nhpi  = if ("has_nhpi_b" %in% names(khandle_brfss_harmonized))
                khandle_brfss_harmonized$has_nhpi_b else NULL,
  has_other = pick_flag(khandle_brfss_harmonized, "has_other", "has_other_b")
)
rm(pick_flag)

# Hispanic subgroup (from HISPANC3 for BRFSS, from W1_ETHNICITY_4-8 for
# KHANDLE). KHANDLE's Central/South American is collapsed into Other
# Hispanic to match the BRFSS HISPANC3 encoding.
khandle_brfss_harmonized$hispanic_subgroup_h <- make_hispanic_subgroup(
  hisp_origin_num = if ("hisp_origin" %in% names(khandle_brfss_harmonized))
                      khandle_brfss_harmonized$hisp_origin else NULL,
  kh_mexican      = khandle_brfss_harmonized$kh_hisp_mexican,
  kh_prican       = khandle_brfss_harmonized$kh_hisp_prican,
  kh_cuban        = khandle_brfss_harmonized$kh_hisp_cuban,
  kh_csamer       = khandle_brfss_harmonized$kh_hisp_csamer,
  kh_otherlatino  = khandle_brfss_harmonized$kh_hisp_otherlatino
)

# Asian subgroup. KHANDLE indicator columns (kh_asian_*) come from
# W1_ETHNICITY_9-13; BRFSS subgroup label (asian_subgroup_b) was set in
# 00_pre-cleaning_BRFSS.R by parsing MRACASC1/2 and carried through MI.
# make_asian_subgroup coalesces the KHANDLE indicators with the BRFSS
# label into a single factor level per row.
khandle_asian_subgroup_f <- make_asian_subgroup(
  ascii_codes_list = NULL,
  kh_chinese  = khandle_brfss_harmonized$kh_asian_chinese,
  kh_filipino = khandle_brfss_harmonized$kh_asian_filipino,
  kh_japanese = khandle_brfss_harmonized$kh_asian_japanese,
  kh_south    = khandle_brfss_harmonized$kh_asian_south,
  kh_othersea = khandle_brfss_harmonized$kh_asian_othersea
)
brfss_asian_label <- if ("asian_subgroup_b" %in% names(khandle_brfss_harmonized)) {
  factor(khandle_brfss_harmonized$asian_subgroup_b, levels = ASIAN_SUBGROUPS)
} else {
  factor(rep(NA_character_, nrow(khandle_brfss_harmonized)),
         levels = ASIAN_SUBGROUPS)
}
# Coalesce factor outputs by converting to character, picking non-NA,
# then back to factor over the canonical level order.
asian_combined <- dplyr::coalesce(
  as.character(khandle_asian_subgroup_f),
  as.character(brfss_asian_label)
)
khandle_brfss_harmonized$asian_subgroup_h <- factor(
  asian_combined, levels = ASIAN_SUBGROUPS
)
rm(khandle_asian_subgroup_f, brfss_asian_label, asian_combined)

# 16-stratum combined race factor used by the subgroup-stratified IOSW.
khandle_brfss_harmonized <- add_race_combined_factor(khandle_brfss_harmonized)

# Weighted BRFSS income quantiles. Compute within a single imputation
# (imp_h == 1) so that the stacked 20-imputation long format does not
# inflate effective N 20x and bias quantiles toward imputed-copy modes.
brfss_imp1 <- brfss_harm %>% dplyr::filter(imp_h == 1)
wtd_quarts <- Hmisc::wtd.quantile(
  brfss_imp1$income_pp_h,
  weights = brfss_imp1$brfss_sampwt_h,
  probs = c(0.25, 0.5, 0.75),
  na.rm = TRUE
)

khandle_brfss_harmonized <- khandle_brfss_harmonized %>%
  mutate(
    income_gt50k_pp_h = dplyr::case_when(
      is.na(income_pp_h) ~ NA_real_,
      income_pp_h > 50000 ~ 1,
      TRUE ~ 0
    ),
    income_gt65k_pp_h = dplyr::case_when(
      is.na(income_pp_h) ~ NA_real_,
      income_pp_h > 65000 ~ 1,
      TRUE ~ 0
    ),
    income_gtmed_pp_h = dplyr::case_when(
      is.na(income_pp_h) ~ NA_real_,
      income_pp_h > wtd_quarts[2] ~ 1,
      TRUE ~ 0
    ),
    
    income_quartile = factor(
      dplyr::case_when(
        is.na(income_pp_h) ~ NA_real_,
        income_pp_h <= wtd_quarts[1] ~ 1,
        income_pp_h <= wtd_quarts[2] ~ 2,
        income_pp_h <= wtd_quarts[3] ~ 3,
        TRUE ~ 4
      ),
      levels = 1:4
    ),

    education2_h = factor(
      dplyr::case_when(
        education_h %in% c(1, 2, 3) ~ 1,
        education_h == 4 ~ 2,
        education_h == 5 ~ 3,
        TRUE ~ NA_real_
      ),
      levels = 1:3
    ),

    education3_h = factor(
      dplyr::case_when(
        education_h %in% c(1, 2) ~ 1,
        education_h == 3 ~ 2,
        education_h == 4 ~ 3,
        education_h == 5 ~ 4,
        TRUE ~ NA_real_
      ),
      levels = 1:4
    )
  )

#------------------------------------------------------------------
# Quick checks
#------------------------------------------------------------------

cat("\nRace by source (rows), small cells masked:\n")
print_table_safe(khandle_brfss_harmonized$race_summary_h,
                 khandle_brfss_harmonized$brfss_h)

# Subgroup breakdowns by source. Use imp_h == 1 to deduplicate the long
# stack; print_table_safe masks cells < MIN_CELL_N so the log cannot
# leak small subgroup counts.
if ("race_combined_f" %in% names(khandle_brfss_harmonized)) {
  slice1 <- khandle_brfss_harmonized %>% dplyr::filter(imp_h == 1)

  cat("\nCombined 16-stratum race factor by source (imp_h == 1, small cells masked):\n")
  print_table_safe(as.character(slice1$race_combined_f), slice1$brfss_h)

  cat("\nMultiracial subgroup by source (small cells masked):\n")
  mr_slice <- slice1 %>% dplyr::filter(!is.na(multiracial_subgroup_h))
  if (nrow(mr_slice) > 0) {
    print_table_safe(as.character(mr_slice$multiracial_subgroup_h),
                     mr_slice$brfss_h)
  }

  cat("\nHispanic subgroup by source (small cells masked):\n")
  h_slice <- slice1 %>% dplyr::filter(!is.na(hispanic_subgroup_h))
  if (nrow(h_slice) > 0) {
    print_table_safe(as.character(h_slice$hispanic_subgroup_h), h_slice$brfss_h)
  }

  cat("\nAsian subgroup by source (small cells masked):\n")
  a_slice <- slice1 %>% dplyr::filter(!is.na(asian_subgroup_h))
  if (nrow(a_slice) > 0) {
    print_table_safe(as.character(a_slice$asian_subgroup_h), a_slice$brfss_h)
  }
}

cat("\nBRFSS county missingness (imp 1):\n")
print(
  khandle_brfss_harmonized %>%
    filter(brfss_h == 1, imp_h == 1) %>%
    summarise(
      n = n(),
      n_missing_county = sum(is.na(county_code)),
      pct_missing_county = mean(is.na(county_code))
    )
)

cat("\nIncome_pp_h missingness by source (imp 1):\n")
print(
  khandle_brfss_harmonized %>%
    filter(imp_h == 1) %>%
    group_by(brfss_h) %>%
    summarise(
      n = n(),
      pct_missing_income_pp = mean(is.na(income_pp_h)),
      .groups = "drop"
    )
)

#------------------------------------------------------------------
# Save final dataset
#------------------------------------------------------------------

saveRDS(khandle_brfss_harmonized, file.path(processed_data_dir, "02_khandle_brfss_harmonized.rds"))
message("Saved: ", file.path(processed_data_dir, "02_khandle_brfss_harmonized.rds"))
message("02_harmonize_KHANDLE_BRFSS.R completed successfully.")
