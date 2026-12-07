#------------------------------------------------------------------
# R/race_constants.R
# Purpose: Race/ethnicity coding constants and helpers
#------------------------------------------------------------------

# Canonical 5-category race/ethnicity labels used throughout the pipeline
ALLOWED_RACE5 <- c("Asian", "Black", "Hispanic", "White", "Multiracial")

# Reference group for PR/PD comparisons
REF_RACE <- "White"

#' Map race/ethnicity labels to numeric codes
#' 1=Asian, 2=Black, 3=Hispanic, 4=White, 5=Multiracial
race_to_code <- function(x_chr) {
  dplyr::case_when(
    is.na(x_chr) ~ NA_real_,
    x_chr == "Asian" ~ 1,
    x_chr == "Black" ~ 2,
    x_chr == "Hispanic" ~ 3,
    x_chr == "White" ~ 4,
    x_chr == "Multiracial" ~ 5,
    TRUE ~ NA_real_
  )
}

#' Add race_summary_f factor column from race_summary_h numeric codes
add_race_factor <- function(df) {
  if (!("race_summary_h" %in% names(df))) stop("Missing race_summary_h.")
  df %>%
    dplyr::mutate(
      race_summary_f = factor(
        race_summary_h,
        levels = 1:5,
        labels = ALLOWED_RACE5
      )
    )
}

#' Create age categories for standardization: 65-<75, 75-<85, 85+
make_agecat <- function(age) {
  dplyr::case_when(
    !is.finite(age) ~ NA_integer_,
    age >= 65 & age < 75 ~ 1L,
    age >= 75 & age < 85 ~ 2L,
    age >= 85 ~ 3L,
    TRUE ~ NA_integer_
  )
}

# Factor levels for the Multiracial subgroup classification. Order kept
# deliberately (two-domain pairs with White first, since those are the
# three most common US combinations in the 65+ Multiracial population;
# then non-White pairs; "Other Multiracial" absorbs 3+ domain and the
# rare pairs that don't warrant their own cell).
MULTIRACIAL_SUBGROUPS <- c(
  "Black-White",
  "Asian-White",
  "AIAN-White",
  "Black-Asian",
  "Black-AIAN",
  "Asian-AIAN",
  "Other Multiracial"
)

#' Classify Multiracial respondents into a subgroup based on domain flags.
#'
#' Returns an ordered factor over `MULTIRACIAL_SUBGROUPS`:
#'  - Two-domain combinations map to their named label.
#'  - Any 3+ domain combination (or a two-domain pair not listed above)
#'    maps to "Other Multiracial".
#'  - Rows with any required flag missing return NA (so subgroup analyses
#'    exclude ambiguous rows rather than binning them with the Other group).
#'
#' KHANDLE and BRFSS feed identical arguments, so classification is apples
#' to apples. The "nhpi" / "other" flags are read when present; if a dataset
#' doesn't track them (KHANDLE historically does not for NHPI), pass NULL
#' or a vector of FALSE and they contribute zero domains.
#'
#' @param has_white,has_black,has_asian,has_aian Logical/0-1 numeric vectors.
#' @param has_nhpi,has_other Optional logical/numeric; defaults to all FALSE.
#' @return An ordered factor over MULTIRACIAL_SUBGROUPS (NA where undefined).
make_multiracial_subgroup <- function(has_white, has_black, has_asian, has_aian,
                                      has_nhpi = NULL, has_other = NULL) {
  n <- length(has_white)
  as_lgl <- function(x) {
    if (is.null(x)) return(rep(FALSE, n))
    out <- suppressWarnings(as.logical(x))
    out[is.na(out)] <- FALSE
    out
  }
  w <- as_lgl(has_white); b <- as_lgl(has_black)
  a <- as_lgl(has_asian); i <- as_lgl(has_aian)
  p <- as_lgl(has_nhpi);  o <- as_lgl(has_other)

  # Rows with no non-Hispanic domains at all can't be Multiracial, so they
  # return NA (caller will filter them out of subgroup analyses).
  any_known <- w | b | a | i | p | o

  # A row is "defined" when the 4 primary non-Hispanic domain flags
  # are non-NA. NHPI and Other are optional: a NA on those is treated as
  # "not endorsed" (via as_lgl above). This matters because KHANDLE
  # historically lumps NHPI into has_asian and does not maintain a
  # separate has_nhpi column, so a BRFSS-populated has_nhpi_b surfaces
  # here with NA on every KHANDLE row.
  defined <- !is.na(has_white) & !is.na(has_black) &
             !is.na(has_asian) & !is.na(has_aian)

  n_domains <- as.integer(w) + as.integer(b) + as.integer(a) +
               as.integer(i) + as.integer(p) + as.integer(o)

  label <- dplyr::case_when(
    !defined | !any_known            ~ NA_character_,
    n_domains < 2                    ~ NA_character_,
    n_domains >= 3                   ~ "Other Multiracial",
    b & w & n_domains == 2           ~ "Black-White",
    a & w & n_domains == 2           ~ "Asian-White",
    i & w & n_domains == 2           ~ "AIAN-White",
    b & a & n_domains == 2           ~ "Black-Asian",
    b & i & n_domains == 2           ~ "Black-AIAN",
    a & i & n_domains == 2           ~ "Asian-AIAN",
    TRUE                             ~ "Other Multiracial"
  )
  factor(label, levels = MULTIRACIAL_SUBGROUPS, ordered = FALSE)
}

# Factor levels for the Hispanic origin subgroup classification.
# BRFSS HISPANC3 has 4 categories (Mexican, Puerto Rican, Cuban, Other
# Hispanic); KHANDLE additionally identifies Central/South American as its
# own category, which we collapse into Other Hispanic to match BRFSS.
HISPANIC_SUBGROUPS <- c(
  "Mexican",
  "Puerto Rican",
  "Cuban",
  "Other Hispanic"
)

#' Classify Hispanic respondents into an origin subgroup.
#'
#' @param hisp_origin_num Numeric 1-4 from BRFSS HISPANC3 (1 Mexican,
#'   2 Puerto Rican, 3 Cuban, 4 Other Hispanic). Pass NA for non-BRFSS rows.
#' @param kh_mexican,kh_prican,kh_cuban,kh_csamer,kh_otherlatino 0/1
#'   KHANDLE indicators from W1_ETHNICITY_4 (Mexican), 6 (Puerto Rican),
#'   7 (Cuban), 5 (Central/South American), 8 (Other Latino/Hispanic).
#'   Pass NA for non-KHANDLE rows.
#'
#' BRFSS respondents pick a single Hispanic origin via HISPANC3, so each
#' maps unambiguously. KHANDLE respondents can check multiple
#' W1_ETHNICITY boxes; we resolve ties with "specific-first" precedence
#' (Cuban > Puerto Rican > Mexican > Central/South American > Other
#' Latino). Smaller-subgroup labels dominate so Cuban and Puerto Rican
#' get first claim on multi-box respondents, preserving reportability.
#' Central/South American is collapsed into "Other Hispanic" to match
#' BRFSS's 4-level HISPANC3 encoding.
make_hispanic_subgroup <- function(hisp_origin_num = NULL,
                                   kh_mexican = NULL, kh_prican = NULL,
                                   kh_cuban = NULL,  kh_csamer = NULL,
                                   kh_otherlatino = NULL) {
  n <- max(length(hisp_origin_num), length(kh_mexican), length(kh_prican),
           length(kh_cuban), length(kh_csamer), length(kh_otherlatino))
  if (n == 0) return(factor(character(0), levels = HISPANIC_SUBGROUPS))

  recycle <- function(x) if (is.null(x)) rep(NA_real_, n) else {
    y <- suppressWarnings(as.numeric(x))
    if (length(y) == 1) rep(y, n) else y
  }
  ho <- recycle(hisp_origin_num)
  km <- recycle(kh_mexican); kp <- recycle(kh_prican)
  kc <- recycle(kh_cuban);   ks <- recycle(kh_csamer); ko <- recycle(kh_otherlatino)

  label <- dplyr::case_when(
    # BRFSS HISPANC3 (single-choice): map 1:1
    !is.na(ho) & ho == 1                              ~ "Mexican",
    !is.na(ho) & ho == 2                              ~ "Puerto Rican",
    !is.na(ho) & ho == 3                              ~ "Cuban",
    !is.na(ho) & ho == 4                              ~ "Other Hispanic",
    # KHANDLE multi-select: specific-first precedence
    !is.na(kc) & kc == 1                              ~ "Cuban",
    !is.na(kp) & kp == 1                              ~ "Puerto Rican",
    !is.na(km) & km == 1                              ~ "Mexican",
    !is.na(ks) & ks == 1                              ~ "Other Hispanic",
    !is.na(ko) & ko == 1                              ~ "Other Hispanic",
    TRUE                                              ~ NA_character_
  )
  factor(label, levels = HISPANIC_SUBGROUPS)
}

# Factor levels for the Asian subgroup classification. "Asian NEC" (not
# elsewhere classified) is the apples-to-apples catchall: KHANDLE codes
# ETHNICITY_13 (Other Southeast Asian: Cambodian, Laotian, etc.); BRFSS
# codes 40 Asian unspecified / 45 Korean / 46 Vietnamese / 47 Other Asian.
ASIAN_SUBGROUPS <- c(
  "Chinese",
  "Filipino",
  "Japanese",
  "South Asian",
  "Asian NEC"
)

#' Classify Asian respondents into a subgroup.
#'
#' @param ascii_codes Optional character vector of 2-digit BRFSS codes
#'   from MRACASC1/MRACASC2 (already split into substrings). Pass NA or
#'   empty character for non-BRFSS rows.
#' @param kh_chinese,kh_filipino,kh_japanese,kh_south,kh_othersea Optional
#'   0/1 KHANDLE indicators from W1_ETHNICITY_10 (Chinese), _12 (Filipino),
#'   _11 (Japanese), _9 (South Asian), _13 (Other Southeast Asian).
make_asian_subgroup <- function(ascii_codes_list = NULL,
                                kh_chinese = NULL, kh_filipino = NULL,
                                kh_japanese = NULL, kh_south = NULL,
                                kh_othersea = NULL) {
  n <- max(length(ascii_codes_list),
           length(kh_chinese), length(kh_filipino),
           length(kh_japanese), length(kh_south), length(kh_othersea))
  if (n == 0) return(factor(character(0), levels = ASIAN_SUBGROUPS))

  recycle <- function(x) if (is.null(x)) rep(NA_real_, n) else {
    y <- suppressWarnings(as.numeric(x))
    if (length(y) == 1) rep(y, n) else y
  }
  kc <- recycle(kh_chinese);  kf <- recycle(kh_filipino)
  kj <- recycle(kh_japanese); ks <- recycle(kh_south); ko <- recycle(kh_othersea)

  brfss_label <- if (is.null(ascii_codes_list)) rep(NA_character_, n) else {
    vapply(ascii_codes_list, function(cs) {
      if (is.null(cs) || length(cs) == 0) return(NA_character_)
      if (!any(c("40","41","42","43","44","45","46","47") %in% cs))
        return(NA_character_)
      if ("42" %in% cs) return("Chinese")
      if ("43" %in% cs) return("Filipino")
      if ("44" %in% cs) return("Japanese")
      if ("41" %in% cs) return("South Asian")
      "Asian NEC"
    }, character(1))
  }

  khandle_label <- dplyr::case_when(
    !is.na(kc) & kc == 1 ~ "Chinese",
    !is.na(kf) & kf == 1 ~ "Filipino",
    !is.na(kj) & kj == 1 ~ "Japanese",
    !is.na(ks) & ks == 1 ~ "South Asian",
    !is.na(ko) & ko == 1 ~ "Asian NEC",
    TRUE ~ NA_character_
  )

  label <- dplyr::coalesce(brfss_label, khandle_label)
  factor(label, levels = ASIAN_SUBGROUPS)
}

# The combined 16-stratum race factor used by the subgroup-stratified IOSW.
# Reference level is White (same as current pipeline and Hayes-Larson 2022).
# AIAN-White is kept IN the factor so that KHANDLE AIAN-White participants
# contribute to the weight model; their estimate is suppressed at report
# time because KHANDLE n < MIN_CELL_N (standing data-disclosure rule).
RACE_COMBINED_LEVELS <- c(
  "White",
  "Black",
  "MR Black-White",
  "MR Asian-White",
  "MR AIAN-White",
  "MR Black-AIAN",
  "MR Other",
  "H Mexican",
  "H Puerto Rican",
  "H Cuban",
  "H Other",
  "A Chinese",
  "A Filipino",
  "A Japanese",
  "A South Asian",
  "A NEC"
)

# Subset of the 16 strata that are reportable in the paper. AIAN-White is
# in the model but suppressed at output. Keep in sync with the small-cell
# rule applied by `suppress_small_cells()`.
RACE_COMBINED_REPORTABLE <- setdiff(RACE_COMBINED_LEVELS, "MR AIAN-White")

#' Map internal race_combined_f values to publication display labels.
#' Multiracial subgroups use " + " notation; subgroup prefixes dropped
#' (aggregated group communicated via `aggregated_group()` instead).
RACE_DISPLAY_LABEL <- c(
  "White"           = "White",
  "Black"           = "Black",
  "MR Black-White"  = "Black + White",
  "MR Asian-White"  = "Asian + White",
  "MR AIAN-White"   = "AIAN + White",
  "MR Black-AIAN"   = "AIAN + Black",
  "MR Other"        = "Other Multiracial",
  "H Mexican"       = "Mexican",
  "H Puerto Rican"  = "Puerto Rican",
  "H Cuban"         = "Cuban",
  "H Other"         = "Other Hispanic",
  "A Chinese"       = "Chinese",
  "A Filipino"      = "Filipino",
  "A Japanese"      = "Japanese",
  "A South Asian"   = "South Asian",
  "A NEC"           = "Other Asian"
)

#' Return the publication display label for a race_combined_f level.
pretty_race_label <- function(x) {
  out <- RACE_DISPLAY_LABEL[as.character(x)]
  ifelse(is.na(out), as.character(x), out)
}

#' Aggregated racial or ethnic group for each 16-stratum level. The
#' manuscript refers to Asian, Black, Hispanic, Multiracial, White as
#' "aggregated groups" and the 16-stratum breakdown as "disaggregated
#' subgroups".
AGGREGATED_GROUP <- c(
  "White"           = "White",
  "Black"           = "Black",
  "MR Black-White"  = "Multiracial",
  "MR Asian-White"  = "Multiracial",
  "MR AIAN-White"   = "Multiracial",
  "MR Black-AIAN"   = "Multiracial",
  "MR Other"        = "Multiracial",
  "H Mexican"       = "Hispanic",
  "H Puerto Rican"  = "Hispanic",
  "H Cuban"         = "Hispanic",
  "H Other"         = "Hispanic",
  "A Chinese"       = "Asian",
  "A Filipino"      = "Asian",
  "A Japanese"      = "Asian",
  "A South Asian"   = "Asian",
  "A NEC"           = "Asian"
)
aggregated_group <- function(x) {
  out <- AGGREGATED_GROUP[as.character(x)]
  ifelse(is.na(out), as.character(x), out)
}

#' Build the 16-stratum combined race factor from a 5-category race code
#' and the subgroup factors.
#'
#' @param race_summary_h Numeric 1-5 (race_to_code).
#' @param multiracial_sg,hisp_sg,asian_sg Factor outputs from
#'   `make_multiracial_subgroup()`, `make_hispanic_subgroup()`,
#'   `make_asian_subgroup()`. Non-matching rows must be NA.
make_race_combined <- function(race_summary_h,
                               multiracial_sg,
                               hisp_sg,
                               asian_sg) {
  r <- as.integer(race_summary_h)
  mr <- as.character(multiracial_sg)
  hs <- as.character(hisp_sg)
  as_ <- as.character(asian_sg)

  label <- dplyr::case_when(
    is.na(r)      ~ NA_character_,
    r == 4        ~ "White",
    r == 2        ~ "Black",
    r == 5 & mr == "Black-White"        ~ "MR Black-White",
    r == 5 & mr == "Asian-White"        ~ "MR Asian-White",
    r == 5 & mr == "AIAN-White"         ~ "MR AIAN-White",
    r == 5 & mr == "Black-AIAN"         ~ "MR Black-AIAN",
    r == 5                              ~ "MR Other",
    r == 3 & hs == "Mexican"            ~ "H Mexican",
    r == 3 & hs == "Puerto Rican"       ~ "H Puerto Rican",
    r == 3 & hs == "Cuban"              ~ "H Cuban",
    r == 3                              ~ "H Other",
    r == 1 & as_ == "Chinese"           ~ "A Chinese",
    r == 1 & as_ == "Filipino"          ~ "A Filipino",
    r == 1 & as_ == "Japanese"          ~ "A Japanese",
    r == 1 & as_ == "South Asian"       ~ "A South Asian",
    r == 1                              ~ "A NEC",
    TRUE                                ~ NA_character_
  )
  factor(label, levels = RACE_COMBINED_LEVELS)
}

#' Add race_combined_f factor column to a harmonized data frame.
add_race_combined_factor <- function(df) {
  need <- c("race_summary_h", "multiracial_subgroup_h",
            "hispanic_subgroup_h", "asian_subgroup_h")
  miss <- setdiff(need, names(df))
  if (length(miss) > 0) {
    stop("add_race_combined_factor: missing columns: ",
         paste(miss, collapse = ", "))
  }
  df %>% dplyr::mutate(
    race_combined_f = make_race_combined(
      race_summary_h,
      multiracial_subgroup_h,
      hispanic_subgroup_h,
      asian_subgroup_h
    )
  )
}
