#------------------------------------------------------------------
# R/utils.R
# Purpose: General-purpose utility functions shared across the pipeline
#------------------------------------------------------------------

#' Convert to numeric, suppressing warnings (handles factors/labelled)
to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

#' Safe column getter: returns vector of NAs if column is missing
get_col <- function(df, v) {
  if (v %in% names(df)) df[[v]] else rep(NA, nrow(df))
}

#' Replace specific codes with NA (vectorized)
na_if_in <- function(x, codes) {
  x <- to_num(x)
  x[x %in% codes] <- NA_real_
  x
}

#' Assert that required variables exist in a data frame
assert_has_vars <- function(dat, vars, dat_name) {
  miss <- setdiff(vars, names(dat))
  if (length(miss) > 0) {
    stop(dat_name, " is missing required variable(s): ", paste(miss, collapse = ", "))
  }
  invisible(TRUE)
}

#' Recode BRFSS yes/no-style vars to 1/0
#' BRFSS convention: 1 = Yes, 2 = No. Values in na_codes become NA.
recode_binary01_brfss <- function(x, na_codes = numeric()) {
  x <- to_num(x)
  x[x %in% na_codes] <- NA_real_
  dplyr::case_when(
    x == 1 ~ 1,
    x == 2 ~ 0,
    TRUE ~ NA_real_
  )
}

#' Recode binary variables with flexible value mapping (KHANDLE convention)
recode_binary01_khandle <- function(x, yes = 1, no = 0, no_alt = 2, na_codes = c(88, 99)) {
  x <- to_num(x)
  x[x %in% na_codes] <- NA_real_
  dplyr::case_when(
    x == yes ~ 1,
    x == no  ~ 0,
    x == no_alt ~ 0,
    TRUE ~ NA_real_
  )
}

# Minimum unsuppressed cell size (Lam-Hine lab standing rule: never publish
# counts under 11, including 0). Secondary suppression applied when a single
# small cell can be recovered from a published total.
MIN_CELL_N <- 11L

#' Suppress small cells in a counts/estimates data frame.
#'
#' Masks any row whose count (`n_col`) is strictly below `min_n`, including 0.
#' Count becomes "<11" (or `suppressed_label` for secondary suppression) and
#' every numeric column named in `estimate_cols` is set to NA so no estimate,
#' percentage, or SE derived from that cell is published.
#'
#' When only one cell in a grouping variable (`group_col`) is primary-suppressed
#' but the group total is identifiable, the next-smallest cell in that group is
#' also masked (secondary suppression) so the primary count cannot be recovered
#' by subtraction. Supply `group_col` when applicable; omit for a flat table.
#'
#' @param df Data frame to mask
#' @param n_col Name of the count column (character). Must be numeric.
#' @param estimate_cols Numeric columns to blank when a row is suppressed.
#' @param min_n Threshold; cells with count < min_n are suppressed. Default 11.
#' @param group_col Optional grouping variable for secondary suppression.
#' @param suppressed_label String written to n_col for secondary-suppressed rows.
suppress_small_cells <- function(df,
                                 n_col = "n",
                                 estimate_cols = character(),
                                 min_n = MIN_CELL_N,
                                 group_col = NULL,
                                 suppressed_label = "suppressed") {
  if (!(n_col %in% names(df))) {
    stop("suppress_small_cells: column '", n_col, "' not in df.")
  }
  n_num <- suppressWarnings(as.numeric(df[[n_col]]))
  primary <- !is.na(n_num) & n_num < min_n

  # Secondary suppression within each group where exactly one row is primary-
  # suppressed (count can otherwise be recovered from the group total).
  secondary <- rep(FALSE, nrow(df))
  if (!is.null(group_col) && group_col %in% names(df) && any(primary)) {
    gidx <- split(seq_len(nrow(df)), df[[group_col]])
    for (rows in gidx) {
      if (sum(primary[rows]) == 1) {
        unsupp <- rows[!primary[rows]]
        if (length(unsupp) >= 1) {
          # mask the next-smallest unsuppressed cell in this group
          smallest <- unsupp[which.min(n_num[unsupp])]
          secondary[smallest] <- TRUE
        }
      }
    }
  }

  masked <- primary | secondary

  out <- df
  n_display <- as.character(df[[n_col]])
  n_display[primary]   <- paste0("<", min_n)
  n_display[secondary] <- suppressed_label
  out[[n_col]] <- n_display

  for (ec in estimate_cols) {
    if (ec %in% names(out) && is.numeric(out[[ec]])) {
      out[[ec]][masked] <- NA_real_
    }
  }

  attr(out, "suppressed") <- list(
    n_primary = sum(primary),
    n_secondary = sum(secondary),
    min_n = min_n
  )
  out
}

#' Print a cross-tab with cells below `min_n` masked.
#'
#' Convenience wrapper around `base::table()` for diagnostic prints so that
#' race x subgroup cross-tabs don't leak small counts to logs.
print_table_safe <- function(..., min_n = MIN_CELL_N, label = NULL) {
  tab <- table(..., useNA = "ifany")
  if (!is.null(label)) cat(label, "\n", sep = "")
  disp <- ifelse(tab < min_n & tab > 0, paste0("<", min_n), as.character(tab))
  disp[tab == 0] <- paste0("<", min_n)
  disp <- array(disp, dim = dim(tab), dimnames = dimnames(tab))
  print(noquote(disp))
  invisible(tab)
}
