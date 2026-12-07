#------------------------------------------------------------------
# Script: 06_results_summary.R
# Purpose: Build publication-ready tables and figures.
#          Primary analysis: 5-category race (Asian/Black/Hispanic/
#          White/Multiracial), all age/sex-standardized to BRFSS.
#          Secondary analysis: 16-stratum subgroup factor with
#          mixed reporting -- standardized where cell occupancy is
#          sufficient (>=5 of 6 age-sex cells with n>=3), crude
#          weighted otherwise.
#
# Reads:
#   04_iosw_results_<tag>_5cat.rds   (primary)
#   04_iosw_results_<tag>_16cat.rds  (supplementary)
#   02_khandle_brfss_harmonized.rds  (cell occupancy)
#   03_covbal_*_overall_by_imp_<suf>.rds (balance figures)
#
# Writes:
#   figures/Figure1_covariate_balance_<tag>.png (primary 5-cat)
#   figures/Figure2_prevalence_<tag>.png        (primary 5-cat)
#   figures/Figure3_pr_pd_vs_white_<tag>.png    (primary 5-cat)
#   tables/Table1_characteristics_<tag>.xlsx
#   tables/TableA_prevalence_primary_<tag>.xlsx
#   tables/TableC_pr_pd_vs_white_primary_<tag>.xlsx
#   tables/TableD_subgroup_<tag>.xlsx           (secondary, mixed)
#   figures/FigureS1_subgroup_prevalence_<tag>.png (supplementary)
#------------------------------------------------------------------

source("config/config.R")

suppressPackageStartupMessages({
  library(tidyr)
})

if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("Package 'openxlsx' is required.")
}

message("06_results_summary.R using analysis_tag = ", analysis_tag)

results_parent_dir <- results_dir
fig_dir  <- file.path(results_parent_dir, "figures")
tab_dir  <- file.path(results_parent_dir, "tables")
supp_dir <- file.path(results_parent_dir, "supplement")
dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

#------------------------------------------------------------------
# Ordering conventions
#
# Tables (alphabetical by aggregated group then subgroup):
#   Primary 5-cat: Asian, Black, Hispanic, Multiracial, White
#   Secondary 16-cat: within each aggregated group, subgroups alphabetical.
#
# Plots: ordered lowest-to-highest by the plotted statistic.
#------------------------------------------------------------------

TABLE_ORDER_5CAT <- c("Asian", "Black", "Hispanic", "Multiracial", "White")

TABLE_ORDER_16CAT <- c(
  # Asian parent, then subgroups alphabetical:
  "A Chinese", "A Filipino", "A Japanese", "A NEC", "A South Asian",
  # Black parent:
  "Black",
  # Hispanic parent, subgroups alphabetical:
  "H Cuban", "H Mexican", "H Other", "H Puerto Rican",
  # Multiracial parent, subgroups alphabetical:
  "MR AIAN-White", "MR Asian-White", "MR Black-AIAN",
  "MR Black-White", "MR Other",
  # White parent:
  "White"
)

#------------------------------------------------------------------
# Load primary (5-cat) + secondary (16-cat) results
#------------------------------------------------------------------

harm_path <- file.path(processed_data_dir, "02_khandle_brfss_harmonized.rds")
dat_harm  <- readRDS(harm_path)

res5_path  <- file.path(processed_data_dir,
                        paste0("04_iosw_results_", analysis_tag, "_5cat.rds"))
res16_path <- file.path(processed_data_dir,
                        paste0("04_iosw_results_", analysis_tag, "_16cat.rds"))

if (!file.exists(res5_path))  stop("5-cat results missing. Run 04 with IOSW_RACE_VAR=race_summary_f.")
if (!file.exists(res16_path)) stop("16-cat results missing. Run 04 with IOSW_RACE_VAR=race_combined_f.")

res_5cat  <- readRDS(res5_path)
res_16cat <- readRDS(res16_path)

if (!("race_summary_f"  %in% names(dat_harm))) dat_harm <- add_race_factor(dat_harm)
if (!("race_combined_f" %in% names(dat_harm))) dat_harm <- add_race_combined_factor(dat_harm)

# KHANDLE n per stratum for each race factor
n_by_5cat <- dat_harm %>%
  dplyr::filter(brfss_h == 0, imp_h == 1, !is.na(race_summary_f)) %>%
  dplyr::group_by(race_summary_f) %>%
  dplyr::summarise(n_khandle = dplyr::n(), .groups = "drop") %>%
  dplyr::transmute(stratum = as.character(race_summary_f), n_khandle)

n_by_16cat <- dat_harm %>%
  dplyr::filter(brfss_h == 0, imp_h == 1, !is.na(race_combined_f)) %>%
  dplyr::group_by(race_combined_f) %>%
  dplyr::summarise(n_khandle = dplyr::n(), .groups = "drop") %>%
  dplyr::transmute(stratum = as.character(race_combined_f), n_khandle)

n_overall <- dat_harm %>%
  dplyr::filter(brfss_h == 0, imp_h == 1) %>% nrow()

#------------------------------------------------------------------
# PRIMARY (5-cat): standardized prevalence table + PR/PD table
#------------------------------------------------------------------

# Table A primary: standardized prevalence by 5 race groups.
# Alphabetical: Asian, Black, Hispanic, Multiracial, White.
tabA_primary <- res_5cat %>%
  dplyr::filter(estimand %in% c("unweighted_overall", "weighted_overall",
                                "unweighted_by_race", "weighted_by_race",
                                "std_brfss_by_race")) %>%
  dplyr::left_join(
    dplyr::bind_rows(
      tibble::tibble(stratum = "Overall", n_khandle = n_overall),
      n_by_5cat
    ),
    by = "stratum"
  ) %>%
  dplyr::mutate(
    series = dplyr::case_when(
      estimand %in% c("unweighted_overall", "unweighted_by_race") ~ "Unweighted KHANDLE",
      estimand %in% c("weighted_overall",   "weighted_by_race")   ~ "Generalized to BRFSS (crude)",
      estimand == "std_brfss_by_race"                             ~ "Generalized to BRFSS (age-sex standardized)",
      TRUE ~ NA_character_
    ),
    stratum = factor(stratum, levels = c("Overall", TABLE_ORDER_5CAT))
  ) %>%
  dplyr::arrange(stratum, series) %>%
  dplyr::select(stratum, series, est, pct_point, pct_lo, pct_hi, n_khandle) %>%
  dplyr::mutate(across(c(pct_point, pct_lo, pct_hi), ~round(.x, 1))) %>%
  suppress_small_cells(
    n_col = "n_khandle",
    estimate_cols = c("est", "pct_point", "pct_lo", "pct_hi")
  )
tabA_primary_path <- file.path(tab_dir,
    paste0("TableA_prevalence_primary_", analysis_tag, ".xlsx"))
openxlsx::write.xlsx(tabA_primary, tabA_primary_path, overwrite = TRUE)
message("Saved primary Table A: ", tabA_primary_path)

# Table C primary: standardized PR/PD vs White, alphabetical.
tabC_primary <- res_5cat %>%
  dplyr::filter(estimand %in% c("pr_std_vs_ref", "pd_std_vs_ref")) %>%
  dplyr::left_join(n_by_5cat, by = "stratum") %>%
  dplyr::mutate(
    measure = ifelse(estimand == "pr_std_vs_ref", "PR", "PD"),
    stratum = factor(stratum, levels = TABLE_ORDER_5CAT)
  ) %>%
  dplyr::arrange(stratum, measure) %>%
  dplyr::select(stratum, measure, est, pct_point, pct_lo, pct_hi, n_khandle) %>%
  dplyr::mutate(across(c(est, pct_point, pct_lo, pct_hi), ~round(.x, 3))) %>%
  suppress_small_cells(
    n_col = "n_khandle",
    estimate_cols = c("est", "pct_point", "pct_lo", "pct_hi")
  )
tabC_primary_path <- file.path(tab_dir,
    paste0("TableC_pr_pd_vs_white_primary_", analysis_tag, ".xlsx"))
openxlsx::write.xlsx(tabC_primary, tabC_primary_path, overwrite = TRUE)
message("Saved primary Table C: ", tabC_primary_path)

#------------------------------------------------------------------
# FIGURE 1: Covariate balance (primary 5-cat IOSW)
#------------------------------------------------------------------

covbal_unw <- readRDS(file.path(processed_data_dir,
    "03_covbal_unweighted_overall_by_imp_5cat.rds"))
covbal_wt  <- readRDS(file.path(processed_data_dir,
    "03_covbal_weighted_overall_by_imp_5cat.rds"))

plotdat_bal <- dplyr::bind_rows(
  dplyr::bind_rows(covbal_unw, .id = "imp") %>% dplyr::mutate(wtd = "Unweighted"),
  dplyr::bind_rows(covbal_wt,  .id = "imp") %>% dplyr::mutate(wtd = "Weighted")
) %>%
  dplyr::filter(!is.na(std.eff.sz)) %>%
  dplyr::group_by(var, wtd) %>%
  dplyr::summarise(mean_smd = mean(std.eff.sz, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(
    wtd = factor(wtd, levels = c("Unweighted", "Weighted")),
    var_label = pretty_covar_factor(var)
  )

fig1 <- ggplot(plotdat_bal, aes(x = mean_smd, y = var_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "gray50") +
  geom_point(size = 2.4) +
  facet_wrap(~wtd, nrow = 1) +
  theme_bw() +
  labs(x = "Standardized mean difference (KHANDLE - BRFSS) / SD[BRFSS]",
       y = NULL) +
  theme(strip.text = element_text(face = "bold")) +
  coord_cartesian(xlim = c(-1, 1.25))
fig1_path <- file.path(fig_dir,
                       paste0("Figure1_covariate_balance_", analysis_tag, ".png"))
ggsave(fig1_path, plot = fig1, width = 9, height = 6.5, dpi = 300)
message("Saved Figure 1: ", fig1_path)

#------------------------------------------------------------------
# FIGURE 2: Two-panel prevalence plot. Left = 5 aggregated groups
# (standardized). Right = Multiracial subgroups, differentiating
# standardized vs. crude estimates and marking AIAN+White as suppressed.
#------------------------------------------------------------------

# Panel A: aggregated, standardized (as before)
fig2a_dat <- res_5cat %>%
  dplyr::filter(estimand == "std_brfss_by_race") %>%
  dplyr::left_join(n_by_5cat, by = "stratum") %>%
  dplyr::filter(n_khandle >= MIN_CELL_N) %>%
  dplyr::arrange(pct_point) %>%
  dplyr::mutate(label = pretty_race_label(stratum),
                label = factor(label, levels = label),
                mode  = "Standardized",
                panel = "A. Aggregated racial or ethnic groups")

# Panel B: Multiracial subgroups (standardized if cell-sufficient,
# else crude), plus AIAN+White marked as suppressed.
mr_strata <- c("MR Black-AIAN","MR AIAN-White","MR Asian-White",
               "MR Black-White","MR Other")

cells_mr <- dat_harm %>%
  dplyr::filter(brfss_h == 0, imp_h == 1,
                as.character(race_combined_f) %in% mr_strata,
                !is.na(male_h), !is.na(age_h)) %>%
  dplyr::mutate(agecat = make_agecat(age_h)) %>% dplyr::filter(!is.na(agecat)) %>%
  dplyr::group_by(race_combined_f, agecat, male_h) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(race_combined_f) %>%
  dplyr::summarise(cells = dplyr::n(), nlt3 = sum(n < 3), .groups = "drop") %>%
  dplyr::mutate(
    stratum = as.character(race_combined_f),
    use_std = cells == 6 & nlt3 == 0
  )
n_mr_khandle <- dat_harm %>%
  dplyr::filter(brfss_h == 0, imp_h == 1,
                as.character(race_combined_f) %in% mr_strata) %>%
  dplyr::count(race_combined_f) %>%
  dplyr::transmute(stratum = as.character(race_combined_f), n_khandle = n)

fig2b_sources <- function(s) {
  n_k <- n_mr_khandle$n_khandle[n_mr_khandle$stratum == s]
  if (length(n_k) == 0 || n_k < MIN_CELL_N) {
    # Suppressed: emit a row with NA values flagged
    return(tibble::tibble(
      stratum = s, pct_point = NA_real_, pct_lo = NA_real_, pct_hi = NA_real_,
      mode = "Suppressed (n < 11)"
    ))
  }
  use_std <- cells_mr$use_std[cells_mr$stratum == s]
  est_name <- if (length(use_std) > 0 && use_std) "std_brfss_by_race" else "weighted_by_race"
  r <- res_16cat %>% dplyr::filter(estimand == est_name, stratum == s)
  if (nrow(r) == 0) return(NULL)
  tibble::tibble(
    stratum = s, pct_point = r$pct_point[1], pct_lo = r$pct_lo[1], pct_hi = r$pct_hi[1],
    mode = if (length(use_std) > 0 && use_std) "Standardized" else "Crude"
  )
}
fig2b_dat <- purrr::map_df(mr_strata, fig2b_sources) %>%
  dplyr::mutate(label = pretty_race_label(stratum),
                is_suppressed = mode == "Suppressed (n < 11)") %>%
  # Order: suppressed subgroups pinned to far left; reportable
  # subgroups ordered ascending by prevalence point estimate.
  dplyr::arrange(dplyr::desc(is_suppressed), pct_point) %>%
  dplyr::mutate(label = factor(label, levels = label),
                panel = "B. Multiracial subgroups") %>%
  dplyr::select(-is_suppressed)

fig2_dat <- dplyr::bind_rows(
  dplyr::select(fig2a_dat, panel, label, pct_point, pct_lo, pct_hi, mode),
  fig2b_dat %>% dplyr::select(panel, label, pct_point, pct_lo, pct_hi, mode)
) %>%
  dplyr::mutate(mode = factor(mode, levels = c("Standardized", "Crude", "Suppressed (n < 11)")))

# Build the plot
fig2 <- ggplot(fig2_dat, aes(x = label, y = pct_point, shape = mode)) +
  geom_pointrange(aes(ymin = pct_lo, ymax = pct_hi),
                  size = 0.4, linewidth = 0.7, na.rm = TRUE) +
  # Mark suppressed rows: text annotation at y=0 where estimate would be
  geom_text(data = dplyr::filter(fig2_dat, mode == "Suppressed (n < 11)"),
            aes(x = label, y = 0, label = "suppressed"),
            inherit.aes = FALSE, size = 3, vjust = -0.5) +
  facet_wrap(~ panel, scales = "free_x", nrow = 1) +
  scale_shape_manual(values = c("Standardized" = 16, "Crude" = 1,
                                "Suppressed (n < 11)" = 4),
                     name = NULL) +
  theme_bw() +
  labs(x = NULL, y = "Generalized prevalence of cognitive impairment (%)") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1),
        legend.position = "bottom",
        strip.text = element_text(face = "bold"))
fig2_path <- file.path(fig_dir,
                       paste0("Figure2_prevalence_", analysis_tag, ".png"))
ggsave(fig2_path, plot = fig2, width = 11, height = 5.5, dpi = 300)
message("Saved Figure 2 (two-panel): ", fig2_path)

#------------------------------------------------------------------
# FIGURE 3: Primary PR + PD vs White (standardized)
#------------------------------------------------------------------

# Order strata ascending by PR for the figure (keeps PR and PD on the
# same ordering so the two panels line up).
pr_order <- res_5cat %>%
  dplyr::filter(estimand == "pr_std_vs_ref", stratum != "White") %>%
  dplyr::left_join(n_by_5cat, by = "stratum") %>%
  dplyr::filter(n_khandle >= MIN_CELL_N) %>%
  dplyr::arrange(est) %>%
  dplyr::pull(stratum)

fig3_dat <- res_5cat %>%
  dplyr::filter(estimand %in% c("pr_std_vs_ref", "pd_std_vs_ref"),
                stratum != "White") %>%
  dplyr::left_join(n_by_5cat, by = "stratum") %>%
  dplyr::filter(n_khandle >= MIN_CELL_N) %>%
  dplyr::mutate(
    measure = factor(ifelse(estimand == "pr_std_vs_ref", "PR", "PD"),
                     levels = c("PR", "PD")),
    stratum = factor(stratum, levels = pr_order)
  )
ref_lines <- tibble::tibble(
  measure = factor(c("PR", "PD"), levels = c("PR", "PD")),
  y0 = c(1, 0)
)
fig3 <- ggplot(fig3_dat, aes(x = stratum, y = pct_point)) +
  geom_hline(data = ref_lines, aes(yintercept = y0), inherit.aes = FALSE) +
  geom_pointrange(aes(ymin = pct_lo, ymax = pct_hi),
                  size = 0.3, linewidth = 0.6) +
  facet_wrap(~ measure, scales = "free_y", nrow = 1) +
  theme_bw() +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
fig3_path <- file.path(fig_dir,
                       paste0("Figure3_pr_pd_vs_white_", analysis_tag, ".png"))
ggsave(fig3_path, plot = fig3, width = 9, height = 5, dpi = 300)
message("Saved Figure 3: ", fig3_path)

#------------------------------------------------------------------
# SECONDARY (16-cat): subgroup table with mixed reporting
# A stratum is "cell-sufficient" (standardized OK) if it has >= 5 of 6
# age-sex cells filled AND every filled cell has n >= 3. Otherwise we
# report the crude weighted prevalence (direct IOSW mean).
#------------------------------------------------------------------

d1 <- dat_harm %>%
  dplyr::filter(brfss_h == 0, imp_h == 1, !is.na(race_combined_f), !is.na(male_h), !is.na(age_h)) %>%
  dplyr::mutate(agecat = make_agecat(age_h)) %>%
  dplyr::filter(!is.na(agecat))

# Strict rule: standardized iff 6 of 6 age-sex cells filled AND every
# cell has n >= 3. Otherwise report crude weighted mean.
cell_summary <- d1 %>%
  dplyr::group_by(race_combined_f, agecat, male_h) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(race_combined_f) %>%
  dplyr::summarise(
    cells_filled    = dplyr::n(),
    cells_with_n_lt_3 = sum(n < 3),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    reporting_mode = dplyr::if_else(
      cells_filled == 6 & cells_with_n_lt_3 == 0,
      "standardized", "crude"
    ),
    stratum = as.character(race_combined_f)
  ) %>%
  dplyr::select(stratum, cells_filled, cells_with_n_lt_3, reporting_mode)

# Pull the right estimate per stratum
subgroup_prev <- res_16cat %>%
  dplyr::filter(estimand %in% c("weighted_by_race", "std_brfss_by_race")) %>%
  tidyr::pivot_wider(id_cols = stratum,
                     names_from = estimand,
                     values_from = c(pct_point, pct_lo, pct_hi, est),
                     names_sep = "__") %>%
  dplyr::left_join(cell_summary, by = "stratum") %>%
  dplyr::left_join(n_by_16cat,   by = "stratum") %>%
  dplyr::mutate(
    primary_pt    = dplyr::if_else(reporting_mode == "standardized",
                                   pct_point__std_brfss_by_race,
                                   pct_point__weighted_by_race),
    primary_lo    = dplyr::if_else(reporting_mode == "standardized",
                                   pct_lo__std_brfss_by_race,
                                   pct_lo__weighted_by_race),
    primary_hi    = dplyr::if_else(reporting_mode == "standardized",
                                   pct_hi__std_brfss_by_race,
                                   pct_hi__weighted_by_race),
    aggregated_group = aggregated_group(stratum),
    display_label    = pretty_race_label(stratum),
    stratum          = factor(stratum, levels = TABLE_ORDER_16CAT)
  ) %>%
  dplyr::arrange(stratum) %>%
  dplyr::select(aggregated_group, stratum, display_label,
                n_khandle, reporting_mode,
                cells_filled, cells_with_n_lt_3,
                primary_pt, primary_lo, primary_hi,
                crude_pt = pct_point__weighted_by_race,
                crude_lo = pct_lo__weighted_by_race,
                crude_hi = pct_hi__weighted_by_race,
                std_pt   = pct_point__std_brfss_by_race,
                std_lo   = pct_lo__std_brfss_by_race,
                std_hi   = pct_hi__std_brfss_by_race) %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~round(.x, 1)))

tabD <- subgroup_prev %>%
  dplyr::mutate(stratum = as.character(stratum)) %>%
  suppress_small_cells(
    n_col = "n_khandle",
    estimate_cols = c("primary_pt","primary_lo","primary_hi",
                      "crude_pt","crude_lo","crude_hi",
                      "std_pt","std_lo","std_hi")
  )

tabD_path <- file.path(tab_dir,
    paste0("TableD_subgroup_prevalence_", analysis_tag, ".xlsx"))
openxlsx::write.xlsx(tabD, tabD_path, overwrite = TRUE)
message("Saved supplementary Table D: ", tabD_path)

# Supplementary Figure S1: disaggregated-subgroup prevalence, faceted
# by aggregated racial or ethnic group (Asian / Hispanic / Multiracial,
# alphabetical). Black and White are singletons at the subgroup level
# and appear in the primary 5-category figure, so they are omitted
# here. Within each facet, subgroups are ordered ascending by estimate.
# Shared y-axis so magnitudes are directly comparable across facets.
figS1_dat <- subgroup_prev %>%
  dplyr::filter(!is.na(n_khandle), n_khandle >= MIN_CELL_N,
                aggregated_group %in% c("Asian", "Hispanic", "Multiracial")) %>%
  dplyr::arrange(aggregated_group, primary_pt) %>%
  dplyr::mutate(
    aggregated_group = factor(aggregated_group,
                              levels = c("Asian", "Hispanic", "Multiracial")),
    display_label = factor(display_label, levels = display_label)
  )

figS1 <- ggplot(figS1_dat,
                aes(x = display_label, y = primary_pt, colour = reporting_mode)) +
  geom_pointrange(aes(ymin = primary_lo, ymax = primary_hi),
                  size = 0.35, linewidth = 0.6) +
  facet_wrap(~ aggregated_group, scales = "free_x", nrow = 1) +
  theme_bw() +
  labs(x = NULL, y = "Generalized prevalence (%)",
       colour = "Reporting mode") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        legend.position = "bottom",
        strip.text = element_text(face = "bold"))
figS1_path <- file.path(fig_dir,
    paste0("FigureS1_subgroup_prevalence_", analysis_tag, ".png"))
ggsave(figS1_path, plot = figS1, width = 11, height = 5.5, dpi = 300)
message("Saved Figure S1: ", figS1_path)

#------------------------------------------------------------------
# Done
#------------------------------------------------------------------

message("06_results_summary.R completed successfully.")
message("Primary figures/tables (5-cat, standardized) in: ", fig_dir, " / ", tab_dir)
message("Secondary subgroup Table D in: ", tab_dir)
