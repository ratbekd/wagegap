# =============================================================================
# DATA AVAILABILITY
# Raw data: HILDA Survey (Waves 15–24), accessed via the Australian Data Archive
# (ADA). Researchers must apply via: https://dataverse.ada.edu.au/dataverse/hilda
# This script requires hilda_panel_data.rds, constructed by LOADING_HILDA15_24.R
# (also in this repository). The RDS file itself cannot be shared.
# =============================================================================




# =============================================================================
# within_couples_MASTER_ANALYSIS.R  —  REVISED FOR PAPER CONSISTENCY
# Unified household-specialisation analysis
#
# REVISION NOTES (see consistency_report.md for full audit):
#   1. A5 pooled interaction: removed state FE + weights to match baseline (Eq.4)
#   2. FE formulas: removed educ_years (absorbed by person FE, per §4.1)
#   2b. Restored educ_years in OLS formulas incorrectly stripped by initial fix
#   2c. Made breadwinner lock-in if-conditions NA-safe (b_educ can be NA)
#   3. Added Heckman two-step selection correction (Table 3, §4.3)
#   4. Added levels-based P1 test in B4 (couple FE, paper §6)
#   5. Descriptive stats: use ln_hourly_wage_real (not nominal)
#   6. Hardcoded summary values: added validation note
#   7. Orphaned theme() calls: commented out
#
# PART A  Main couple analysis & breadwinner lock-in
# PART B  Housework mediation & time-budget test
# PART C  Panel IV + CR test
# PART D  Couple-level DML + causal forest
# PART E  Robustness battery (Parts 1–10) + all publication figures
# PART F  Oster (2019) selection bounds for β₂
# =============================================================================

# Set working directory 
outdir <- file.path(getwd(), "output", "figures")
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(fixest)
  library(ivcrtest)
  library(lmtest)
  library(sandwich)
  library(patchwork)
  library(ggplot2)
})

# Run PACKAGES.R first to install and version-check all dependencies.
for (pkg in c("DoubleML", "mlr3", "mlr3learners", "ranger", "glmnet", "grf")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf("Package '%s' not found. Run PACKAGES.R first.", pkg))
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

set.seed(42)

# ── WPI deflators (base: Wave 24 = 2024) ─────────────────────────────────────
wpi_data <- data.frame(
  wave     = 15:24,
  deflator = 149.6 / c(120.4, 123.0, 125.4, 127.9, 130.9,
                       133.7, 135.7, 138.9, 143.7, 149.6)
)

# ── Shared helpers & aesthetics ───────────────────────────────────────────────
stars_fn <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                                         ifelse(p < 0.05, "*", ifelse(p < 0.10, "\u2020", "")))))
}

label_group <- function(g) {
  case_when(
    g == "childless_men_ever" ~ "Childless men",
    g == "fathers_ever"       ~ "Fathers",
    g == "never_mothers"      ~ "Never-mothers",
    g == "mothers_ever"       ~ "Mothers (ever)",
    TRUE ~ g
  )
}

pal4       <- c("Childless men"="#2166AC","Fathers"="#92C5DE",
                "Never-mothers"="#B2182B","Mothers (ever)"="#F4A582")
pal3w      <- c("Never-mothers"="#B2182B","Active mothers"="#D6604D","Post-mothers"="#FDDBC7")
pal_gender <- c("Men"="#2166AC","Women"="#B2182B")
pal_est    <- c("OLS"="#4393C3","FE"="#D6604D")

theme_paper <- theme_minimal(base_size = 7) +
  theme(
    panel.grid.minor     = element_blank(),
    panel.grid.major.x   = element_blank(),
    legend.position      = "bottom",
    legend.title         = element_blank(),
    plot.title           = element_text(size = 7.5, face = "bold", hjust = 0),
    plot.subtitle        = element_text(size = 6,   colour = "grey40", hjust = 0),
    plot.caption         = element_text(size = 6,   colour = "grey50", hjust = 0),
    strip.text           = element_text(size = 6.5, face = "bold"),
    axis.title           = element_text(size = 6.5)
  )


save_fig <- function(p, name, w = 13/2.54, h = 8/2.54) {
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  ggsave(paste0(name, ".pdf"), p, width = w, height = h, units = "in")
  ggsave(paste0(name, ".png"), p, width = w, height = h, dpi = 500, units = "in")
  for (ext in c(".pdf", ".png")) {
    ff <- paste0(name, ext)
    if (file.exists(ff)) file.copy(ff, file.path(outdir, ff), overwrite = TRUE)
  }
  cat(sprintf("  \u2713 %s\n", name))
}

# ── Namespace protection (avoid MASS/stats masking dplyr verbs) ───────────────
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
slice  <- dplyr::slice

# ── SAMPLE: Full panel ──────────────────────────────────────────────────────
# Paper §3 (Data): "91,279 person-wave observations across 16,276 individuals"
# Appendix Table: Full panel → expected ~88,725 obs / 15,888 persons after
#   age_exp_diff filter (ages 30–49, experience plausibility check).
# ── LOAD DATA (single read) ───────────────────────────────────────────────────
panel <- readRDS("hilda_panel_data.rds")
num_rows    <- format(nrow(panel), big.mark = ",")
num_persons <- format(n_distinct(panel$person_id), big.mark = ",")
cat(paste("Loaded:", num_rows, "obs |", num_persons, "individuals\n"))

panel <- panel %>%
  mutate(
    married_num       = as.numeric(married),
    fulltime_num      = as.numeric(fulltime),
    public_sector_num = as.numeric(public_sector),
    wave_num          = as.numeric(wave),
    year              = 2000 + wave,
    age_exp_diff      = age - experience_years
  ) %>%
  filter(between(age_exp_diff, 10, 35))

# Resolve housework column — check which name exists in the data
.hw_candidates <- c("care_intensity", "hsjob", "jomfh", "hw_hours")
.hw_col <- .hw_candidates[.hw_candidates %in% names(panel)][1]
if (!is.na(.hw_col)) {
  panel$hw <- panel[[.hw_col]]
  cat(sprintf("  hw resolved from: '%s'  (non-NA: %d%%)\n",
              .hw_col, round(100 * mean(!is.na(panel$hw)))))
} else {
  panel$hw <- NA_real_
  cat("  WARNING: no housework column found — hw is NA throughout\n")
  cat(sprintf("  Available columns: %s\n", paste(names(panel)[1:20], collapse = ", ")))
}
panel$total_hours <- ifelse(
  is.na(panel$hours_worked_clean) | is.na(panel$hw), NA_real_,
  panel$hours_worked_clean + panel$hw
)

# partner_id_clean: clean HILDA partner ID, available globally for all couple sections.
# Two-step: check existence outside mutate, then run the clean mutate unconditionally.
if (!"partner_id" %in% names(panel)) panel$partner_id <- NA_character_
panel <- panel %>%
  mutate(
    partner_id_clean = dplyr::case_when(
      is.na(partner_id)       ~ NA_character_,
      partner_id == ""        ~ NA_character_,
      nchar(partner_id) < 5  ~ NA_character_,
      grepl("^-", partner_id) ~ NA_character_,
      TRUE                    ~ partner_id
    )
  )

# ── SAMPLE: Wage sample (main analysis) ────────────────────────────────────
# Paper §3: "wage sample (employed individuals with valid hourly wages),
#   comprising 66,863 observations across 13,649 individuals"
# Filter: in_wage_sample == 1 (employed, valid hourly wage, trimmed)
wage <- panel %>% filter(in_wage_sample == 1)

num_rows    <- format(nrow(wage), big.mark = ",")
num_persons <- format(n_distinct(wage$person_id), big.mark = ",")
cat(paste("Wage sample:", num_rows, "obs |", num_persons, "individuals\n"))

# ── SAMPLE MAP VERIFICATION ─────────────────────────────────────────────────
# Prints actual sample sizes vs the expected counts in Appendix Table
# "Sample Definitions by Analysis" (Table \ref{tab:sample_map}).
# This output is used to populate that table; differences indicate
# data-version or filter changes.

cat("\n")
cat(strrep("=", 80), "\n")
cat("  SAMPLE MAP VERIFICATION (Appendix Table: Sample Definitions)\n")
cat(strrep("=", 80), "\n\n")

cat(sprintf("  %-45s  %10s  %10s\n", "Sample", "Obs", "Persons"))
cat("  ", strrep("-", 70), "\n")

cat(sprintf("  %-45s  %10s  %10s\n",
            "Full panel (after age_exp_diff filter)",
            format(nrow(panel), big.mark = ","),
            format(n_distinct(panel$person_id), big.mark = ",")))

cat(sprintf("  %-45s  %10s  %10s\n",
            "Wage sample (in_wage_sample == 1)",
            format(nrow(wage), big.mark = ","),
            format(n_distinct(wage$person_id), big.mark = ",")))

# Couple panel count (computed here, used later)
n_with_partner <- sum(!is.na(panel$partner_id_clean) &
                        panel$partner_id_clean %in% panel$person_id)
cat(sprintf("  %-45s  %10s  %10s\n",
            "Obs with valid partner in panel",
            format(n_with_partner, big.mark = ","),
            "(see Part B)"))

# Wage sample by group
for (g in c("childless_men_ever", "fathers_ever", "never_mothers", "mothers_ever")) {
  d <- wage %>% filter(group_ever == g)
  cat(sprintf("  %-45s  %10s  %10s\n",
              paste0("  Wage: ", label_group(g)),
              format(nrow(d), big.mark = ","),
              format(n_distinct(d$person_id), big.mark = ",")))
}

# Three-way women split
for (g in c("never_mothers", "active_mothers", "post_mothers")) {
  d <- wage %>% filter(group_3way_women == g)
  if (nrow(d) > 0)
    cat(sprintf("  %-45s  %10s  %10s\n",
                paste0("  Wage 3-way: ", g),
                format(nrow(d), big.mark = ","),
                format(n_distinct(d$person_id), big.mark = ",")))
}

# Transition counts
men_trans_n <- panel %>%
  filter(female == 0) %>%
  group_by(person_id) %>%
  summarise(trans = any(diff(ever_parent) > 0), .groups = "drop") %>%
  filter(trans) %>% nrow()
women_trans_n <- panel %>%
  filter(female == 1) %>%
  group_by(person_id) %>%
  summarise(trans = any(diff(ever_parent) > 0), .groups = "drop") %>%
  filter(trans) %>% nrow()
cat(sprintf("  %-45s  %10s  %10s\n",
            "Fatherhood transitions",
            "—", format(men_trans_n, big.mark = ",")))
cat(sprintf("  %-45s  %10s  %10s\n",
            "Motherhood transitions",
            "—", format(women_trans_n, big.mark = ",")))

# IV sample (if parental education available)
if ("father_educ_years" %in% names(panel) || "mother_educ_years" %in% names(panel)) {
  iv_samp <- wage %>%
    mutate(parent_educ_avg = case_when(
      !is.na(father_educ_years) & !is.na(mother_educ_years) ~
        (father_educ_years + mother_educ_years) / 2,
      !is.na(father_educ_years) ~ father_educ_years,
      !is.na(mother_educ_years) ~ mother_educ_years,
      TRUE ~ NA_real_
    )) %>%
    filter(!is.na(parent_educ_avg))
  cat(sprintf("  %-45s  %10s  %10s\n",
              "IV sample (parental educ available)",
              format(nrow(iv_samp), big.mark = ","),
              format(n_distinct(iv_samp$person_id), big.mark = ",")))
}

# Robustness samples
cat(sprintf("  %-45s  %10s\n", "Robustness: age 25–54",
            format(nrow(panel %>% filter(age >= 25, age <= 54)), big.mark = ",")))
cat(sprintf("  %-45s  %10s\n", "Robustness: full-time only",
            format(nrow(panel %>% filter(fulltime == 1)), big.mark = ",")))
cat(sprintf("  %-45s  %10s\n", "Robustness: part-time only",
            format(nrow(panel %>% filter(fulltime == 0, employed == 1)), big.mark = ",")))

if ("longitudinal_weight" %in% names(panel)) {
  lw <- panel %>% filter(!is.na(longitudinal_weight), longitudinal_weight > 0)
  cat(sprintf("  %-45s  %10s  %10s\n",
              "Robustness: longitudinal weights",
              format(nrow(lw), big.mark = ","),
              format(n_distinct(lw$person_id), big.mark = ",")))
}

# Trimming variants
trim19 <- wage %>%
  group_by(female) %>%
  mutate(p01 = quantile(hourly_wage_clean, 0.01, na.rm = TRUE),
         p99 = quantile(hourly_wage_clean, 0.99, na.rm = TRUE)) %>%
  ungroup() %>%
  filter(hourly_wage_clean >= p01, hourly_wage_clean <= p99)
cat(sprintf("  %-45s  %10s\n", "Robustness: trim 1/99",
            format(nrow(trim19), big.mark = ",")))

notrim <- panel %>%
  filter(employed == 1, !is.na(hourly_wage_clean), hourly_wage_clean > 0)
cat(sprintf("  %-45s  %10s\n", "Robustness: no trim",
            format(nrow(notrim), big.mark = ",")))

cat("\n  NOTE: Use these counts to populate Appendix Table \\ref{tab:sample_map}.\n")
cat("  Differences from hardcoded table values indicate data-version changes.\n")
cat(strrep("=", 80), "\n\n")



################################################################################
# PART A: MAIN COUPLE ANALYSIS & BREADWINNER LOCK-IN
################################################################################

cat("Loading data...\n")
num_rows    <- format(nrow(panel), big.mark = ",")
num_persons <- format(n_distinct(panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))




# #############################################################################
# PART A: FATHERHOOD TRANSITION ANALYSIS (no partner linkage needed)
# #############################################################################

cat("\n")
cat(strrep("=", 80), "\n")
# Paper §6 (Household Specialisation and Breadwinner Lock-In)
# Paper §6.1 (Parenthood Transitions): "Among 7,791 men, 927 (11.9%) transition
#   ...Among 8,097 women, 1,058 (13.1%) become mothers"
# Sample: Individual-level panel (non-matched), broad sample for transitions,
#   wage sample for β₂ estimation.
cat("  PART A: FATHERHOOD TRANSITION — BREADWINNER LOCK-IN\n")
cat(strrep("=", 80), "\n")


# Paper §6.1: Fatherhood/motherhood transitions identified from ever_parent
#   changes 0→1 within the panel. Expected: ~925 men, ~1,031 women.
# Sample: Broad panel (all persons, not just wage sample).
# A1. IDENTIFY FATHERHOOD TRANSITIONS DURING PANEL

cat("\n--- A1. Fatherhood transitions during panel ---\n")

# Men who start as childless and become fathers during the panel
men_transitions <- panel %>%
  filter(female == 0) %>%
  group_by(person_id) %>%
  arrange(wave) %>%
  summarise(
    first_wave = first(wave),
    last_wave = last(wave),
    n_waves = n(),
    ever_parent_first = first(ever_parent),
    ever_parent_last = last(ever_parent),
    transition_wave = if (any(diff(ever_parent) > 0))
      wave[which(diff(ever_parent) > 0)[1] + 1] else NA_integer_,
    .groups = "drop"
  ) %>%
  mutate(
    transitioner = !is.na(transition_wave),
    always_childless = ever_parent_first == 0 & ever_parent_last == 0,
    always_father = ever_parent_first == 1 & ever_parent_last == 1
  )

cat(sprintf("  Total men: %s\n", format(nrow(men_transitions), big.mark = ",")))
cat(sprintf("  Transitioners (childless→father): %d (%.1f%%)\n",
            sum(men_transitions$transitioner),
            100 * mean(men_transitions$transitioner)))
cat(sprintf("  Always childless: %d\n", sum(men_transitions$always_childless)))
cat(sprintf("  Always father: %d\n", sum(men_transitions$always_father)))

# Same for women
women_transitions <- panel %>%
  filter(female == 1) %>%
  group_by(person_id) %>%
  arrange(wave) %>%
  summarise(
    first_wave = first(wave),
    last_wave = last(wave),
    n_waves = n(),
    ever_parent_first = first(ever_parent),
    ever_parent_last = last(ever_parent),
    transition_wave = if (any(diff(ever_parent) > 0))
      wave[which(diff(ever_parent) > 0)[1] + 1] else NA_integer_,
    .groups = "drop"
  ) %>%
  mutate(
    transitioner = !is.na(transition_wave),
    always_childless = ever_parent_first == 0 & ever_parent_last == 0,
    always_mother = ever_parent_first == 1 & ever_parent_last == 1
  )

cat(sprintf("\n  Total women: %s\n", format(nrow(women_transitions), big.mark = ",")))
cat(sprintf("  Transitioners (childless→mother): %d (%.1f%%)\n",
            sum(women_transitions$transitioner),
            100 * mean(women_transitions$transitioner)))


# A2. PRE vs POST TRANSITION COMPARISON

cat("\n\n--- A2. Pre vs Post transition: wages, hours, compounding ---\n")

# For men who transition: compare observables before vs after
men_trans_ids <- men_transitions %>% filter(transitioner) %>% pull(person_id)

men_trans_data <- wage %>%
  filter(female == 0, person_id %in% men_trans_ids) %>%
  left_join(men_transitions %>% select(person_id, transition_wave), by = "person_id") %>%
  mutate(
    period = case_when(
      wave < transition_wave ~ "Pre-fatherhood",
      wave >= transition_wave ~ "Post-fatherhood"
    ),
    years_from_transition = wave - transition_wave
  )

cat("\n  MEN transitioning to fatherhood:\n")
men_trans_data %>%
  group_by(period) %>%
  summarise(
    N = n(),
    N_persons = n_distinct(person_id),
    Mean_wage = round(mean(exp(ln_hourly_wage_real), na.rm = TRUE), 2),
    Mean_ln_wage = round(mean(ln_hourly_wage_real, na.rm = TRUE), 3),
    Mean_hours = round(mean(hours_worked_clean, na.rm = TRUE), 1),
    Mean_exp = round(mean(experience_years, na.rm = TRUE), 1),
    Pct_fulltime = round(100 * mean(fulltime == 1, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  print()

# Same for women
women_trans_ids <- women_transitions %>% filter(transitioner) %>% pull(person_id)

women_trans_data <- wage %>%
  filter(female == 1, person_id %in% women_trans_ids) %>%
  left_join(women_transitions %>% select(person_id, transition_wave), by = "person_id") %>%
  mutate(
    period = case_when(
      wave < transition_wave ~ "Pre-motherhood",
      wave >= transition_wave ~ "Post-motherhood"
    ),
    years_from_transition = wave - transition_wave
  )

cat("\n  WOMEN transitioning to motherhood:\n")
women_trans_data %>%
  group_by(period) %>%
  summarise(
    N = n(),
    N_persons = n_distinct(person_id),
    Mean_wage = round(mean(exp(ln_hourly_wage), na.rm = TRUE), 2),
    Mean_ln_wage = round(mean(ln_hourly_wage_real, na.rm = TRUE), 3),
    Mean_hours = round(mean(hours_worked_clean, na.rm = TRUE), 1),
    Mean_exp = round(mean(experience_years, na.rm = TRUE), 1),
    Pct_fulltime = round(100 * mean(fulltime == 1, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  print()


# Paper §6.1, Figure 2: "Men's compounding collapses at first birth"
# Sample: Wage-sample transitioners with event-time in [-3, +4].
#   Expected ~16,901 person-wave obs / ~3,295 persons (Appendix Table).
# A3. EVENT STUDY: WAGE GROWTH AROUND PARENTHOOD TRANSITION

cat("\n\n--- A3. Event study: wage growth around parenthood transition ---\n")

# FE wage model with event-time dummies for men
if (nrow(men_trans_data) > 100) {
  men_trans_data <- men_trans_data %>%
    mutate(
      event_time = years_from_transition,
      event_time_f = factor(
        pmax(-3, pmin(event_time, 4)),
        levels = -3:4
      )
    )
  
  cat("\n  MEN — Event-time distribution:\n")
  men_trans_data %>% count(event_time_f) %>% print()
  
  # FE model with event-time dummies (reference: t-1)
  men_event <- tryCatch(feols(
    ln_hourly_wage_real ~ event_time_f + experience_years + age_sq + married |
      person_id + wave,
    data = men_trans_data %>% mutate(event_time_f = relevel(event_time_f, ref = "-1")),
    cluster = ~person_id, notes = FALSE
  ), error = function(e) { cat("  Error:", e$message, "\n"); NULL })
  
  if (!is.null(men_event)) {
    cat("\n  MEN — FE wage effects relative to year before fatherhood:\n")
    s <- summary(men_event)
    et_coefs <- grep("event_time_f", names(coef(men_event)), value = TRUE)
    for (v in et_coefs) {
      b <- coef(men_event)[v]
      p <- s$coeftable[v, "Pr(>|t|)"]
      cat(sprintf("    %s: %+.3f%%%s\n", v, b*100, stars_fn(p)))
    }
  }
}

# Same for women
if (nrow(women_trans_data) > 100) {
  women_trans_data <- women_trans_data %>%
    mutate(
      event_time = years_from_transition,
      event_time_f = factor(
        pmax(-3, pmin(event_time, 4)),
        levels = -3:4
      )
    )
  
  cat("\n  WOMEN — Event-time distribution:\n")
  women_trans_data %>% count(event_time_f) %>% print()
  
  women_event <- tryCatch(feols(
    ln_hourly_wage_real ~ event_time_f + experience_years + age_sq + married |
      person_id + wave,
    data = women_trans_data %>% mutate(event_time_f = relevel(event_time_f, ref = "-1")),
    cluster = ~person_id, notes = FALSE
  ), error = function(e) { cat("  Error:", e$message, "\n"); NULL })
  
  if (!is.null(women_event)) {
    cat("\n  WOMEN — FE wage effects relative to year before motherhood:\n")
    s <- summary(women_event)
    et_coefs <- grep("event_time_f", names(coef(women_event)), value = TRUE)
    for (v in et_coefs) {
      b <- coef(women_event)[v]
      p <- s$coeftable[v, "Pr(>|t|)"]
      cat(sprintf("    %s: %+.3f%%%s\n", v, b*100, stars_fn(p)))
    }
  }
}


# Paper §6.2 (Breadwinner Lock-In): "For men transitioning to fatherhood,
#   level returns β_educ rise from 4.34% to 5.57% (+1.23 pp) while
#   compounding β₂ falls from 0.074% to 0.047% (−36%)"
# Sample: Male transitioners only (wage sample), split pre/post.
# A4. BREADWINNER LOCK-IN: β₂ BEFORE vs AFTER FATHERHOOD

cat("\n\n--- A4. Breadwinner lock-in: β₂ before vs after fatherhood ---\n")

# For male transitioners: estimate β₂ separately in pre and post periods
run_b2_period <- function(data, label) {
  d <- data %>%
    mutate(
      educ_c = educ_years - mean(educ_years, na.rm = TRUE),
      exp_c = experience_years - mean(experience_years, na.rm = TRUE),
      educ_exp_c = educ_c * exp_c
    )
  
  # OLS
  ols <- tryCatch(feols(
    ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years + age_sq + married | wave,
    data = d, cluster = ~person_id, notes = FALSE
  ), error = function(e) NULL)
  
  if (!is.null(ols) && "educ_exp_c" %in% names(coef(ols))) {
    s <- summary(ols)
    b <- coef(ols)["educ_exp_c"]
    p <- s$coeftable["educ_exp_c", "Pr(>|t|)"]
    b_educ <- if ("educ_years" %in% names(coef(ols))) coef(ols)["educ_years"] else NA
    b_educ_str <- if (!is.na(b_educ)) sprintf("%.2f%%", b_educ*100) else "NA"
    cat(sprintf("    %-30s  N=%5d  β_educ=%s  β₂=%.4f%%%s\n",
                label, nrow(d), b_educ_str, b*100, stars_fn(p)))
    return(list(b2 = b, p = p, b_educ = b_educ, n = nrow(d)))
  }
  cat(sprintf("    %-30s  N=%5d  FAILED\n", label, nrow(d)))
  return(NULL)
}

cat("\n  MEN — Pre vs Post fatherhood β₂ (transitioners only, OLS):\n")
r_pre_m <- run_b2_period(men_trans_data %>% filter(period == "Pre-fatherhood"),
                         "Pre-fatherhood")
r_post_m <- run_b2_period(men_trans_data %>% filter(period == "Post-fatherhood"),
                          "Post-fatherhood")

if (!is.null(r_pre_m) && !is.null(r_post_m)) {
  
  pct_change_b2 <- if (is.finite(r_pre_m$b2) && abs(r_pre_m$b2) > 0) {
    100 * (r_post_m$b2 - r_pre_m$b2) / abs(r_pre_m$b2)
  } else NA_real_
  
  cat(sprintf("    Change: β₂ %+.4f%% (%s),  β_educ %+.2f%%\n",
              (r_post_m$b2 - r_pre_m$b2)*100,
              ifelse(is.na(pct_change_b2), "NA", sprintf("%.0f%%", pct_change_b2)),
              (r_post_m$b_educ - r_pre_m$b_educ)*100))
  
  if (
    all(is.finite(c(r_post_m$b_educ, r_pre_m$b_educ,
                    r_post_m$b2, r_pre_m$b2))) &&
    r_post_m$b_educ > r_pre_m$b_educ &&
    r_post_m$b2 < r_pre_m$b2
  ) {
    cat("    → BREADWINNER LOCK-IN: β_educ rises, β₂ falls after fatherhood\n")
  }
}

cat("\n  WOMEN — Pre vs Post motherhood β₂ (transitioners only, OLS):\n")
r_pre_w <- run_b2_period(women_trans_data %>% filter(period == "Pre-motherhood"),
                         "Pre-motherhood")
r_post_w <- run_b2_period(women_trans_data %>% filter(period == "Post-motherhood"),
                          "Post-motherhood")

if (!is.null(r_pre_w) && !is.null(r_post_w)) {
  
  pct_change_b2_w <- if (is.finite(r_pre_w$b2) && abs(r_pre_w$b2) > 0) {
    100 * (r_post_w$b2 - r_pre_w$b2) / abs(r_pre_w$b2)
  } else NA_real_
  
  cat(sprintf("    Change: β₂ %+.4f%% (%s),  β_educ %+.2f%%\n",
              (r_post_w$b2 - r_pre_w$b2)*100,
              ifelse(is.na(pct_change_b2_w), "NA", sprintf("%.0f%%", pct_change_b2_w)),
              (r_post_w$b_educ - r_pre_w$b_educ)*100))
}


# Paper §6.2: Tests whether parenthood moderates β₂ using pooled
#   educ_exp_c × ever_parent interaction (baseline spec, Eq. 4).
# Sample: All men / all women in wage sample.
# A5. INTERACTION: FATHERHOOD × β₂ IN POOLED MODEL

cat("\n\n--- A5. Pooled interaction: does fatherhood moderate β₂? ---\n")

# All men, pooled: educ_exp_c × ever_parent
men_all <- wage %>%
  filter(female == 0) %>%
  mutate(
    educ_c = educ_years - mean(educ_years, na.rm = TRUE),
    exp_c = experience_years - mean(experience_years, na.rm = TRUE),
    educ_exp_c = educ_c * exp_c
  )

# OLS with interaction
# FIX: Removed state FE and weights to match baseline specification (Eq. 4).
# State × wave FE tested separately in robustness §5.13; weights in §5.2.
m_ols_int <- tryCatch(feols(
  ln_hourly_wage_real ~ educ_years + educ_exp_c * ever_parent +
    experience_years + age_sq + married | wave,
  data = men_all, cluster = ~person_id,
  notes = FALSE
), error = function(e) NULL)

if (!is.null(m_ols_int) && "educ_exp_c:ever_parent" %in% names(coef(m_ols_int))) {
  s <- summary(m_ols_int)
  b_base <- coef(m_ols_int)["educ_exp_c"]
  b_int  <- coef(m_ols_int)["educ_exp_c:ever_parent"]
  p_int  <- s$coeftable["educ_exp_c:ever_parent", "Pr(>|t|)"]
  cat(sprintf("  OLS:  β₂(childless men) = %.4f%%\n", b_base*100))
  cat(sprintf("        β₂(fathers) = %.4f%% (= base %+.4f%%%s)\n",
              (b_base + b_int)*100, b_int*100, stars_fn(p_int)))
}

# FE with interaction (no weights — matches baseline spec)
m_fe_int <- tryCatch(feols(
  ln_hourly_wage_real ~ educ_exp_c * ever_parent +
    experience_years + age_sq + married | person_id + wave,
  data = men_all, cluster = ~person_id,
  notes = FALSE
), error = function(e) NULL)

if (!is.null(m_fe_int) && "educ_exp_c:ever_parent" %in% names(coef(m_fe_int))) {
  s <- summary(m_fe_int)
  b_base <- coef(m_fe_int)["educ_exp_c"]
  b_int  <- coef(m_fe_int)["educ_exp_c:ever_parent"]
  p_int  <- s$coeftable["educ_exp_c:ever_parent", "Pr(>|t|)"]
  cat(sprintf("  FE:   β₂(childless men) = %.4f%%\n", b_base*100))
  cat(sprintf("        β₂(fathers) = %.4f%% (= base %+.4f%%%s)\n",
              (b_base + b_int)*100, b_int*100, stars_fn(p_int)))
  cat(sprintf("        p-value for fatherhood × β₂: %.4f\n", p_int))
}

# Same for women
women_all <- wage %>%
  filter(female == 1) %>%
  mutate(
    educ_c = educ_years - mean(educ_years, na.rm = TRUE),
    exp_c = experience_years - mean(experience_years, na.rm = TRUE),
    educ_exp_c = educ_c * exp_c
  )

cat("\n  WOMEN:\n")

w_ols_int <- tryCatch(feols(
  ln_hourly_wage_real ~ educ_years + educ_exp_c * ever_parent +
    experience_years + age_sq + married | wave,
  data = women_all, cluster = ~person_id,
  notes = FALSE
), error = function(e) NULL)

if (!is.null(w_ols_int) && "educ_exp_c:ever_parent" %in% names(coef(w_ols_int))) {
  s <- summary(w_ols_int)
  b_base <- coef(w_ols_int)["educ_exp_c"]
  b_int  <- coef(w_ols_int)["educ_exp_c:ever_parent"]
  p_int  <- s$coeftable["educ_exp_c:ever_parent", "Pr(>|t|)"]
  cat(sprintf("  OLS:  β₂(never-mothers) = %.4f%%\n", b_base*100))
  cat(sprintf("        β₂(mothers) = %.4f%% (= base %+.4f%%%s)\n",
              (b_base + b_int)*100, b_int*100, stars_fn(p_int)))
}

w_fe_int <- tryCatch(feols(
  ln_hourly_wage_real ~ educ_exp_c * ever_parent +
    experience_years + age_sq + married | person_id + wave,
  data = women_all, cluster = ~person_id,
  notes = FALSE
), error = function(e) NULL)

if (!is.null(w_fe_int) && "educ_exp_c:ever_parent" %in% names(coef(w_fe_int))) {
  s <- summary(w_fe_int)
  b_base <- coef(w_fe_int)["educ_exp_c"]
  b_int  <- coef(w_fe_int)["educ_exp_c:ever_parent"]
  p_int  <- s$coeftable["educ_exp_c:ever_parent", "Pr(>|t|)"]
  cat(sprintf("  FE:   β₂(never-mothers) = %.4f%%\n", b_base*100))
  cat(sprintf("        β₂(mothers) = %.4f%% (= base %+.4f%%%s)\n",
              (b_base + b_int)*100, b_int*100, stars_fn(p_int)))
  cat(sprintf("        p-value for motherhood × β₂: %.4f\n", p_int))
}


# A6. HOURS AND FULLTIME STATUS AROUND TRANSITION

cat("\n\n--- A6. Hours and fulltime status around parenthood transition ---\n")

# Men: do hours increase after fatherhood?
cat("\n  MEN — Hours change around fatherhood (broad sample):\n")
panel %>%
  filter(female == 0, person_id %in% men_trans_ids) %>%
  left_join(men_transitions %>% select(person_id, transition_wave), by = "person_id") %>%
  mutate(period = ifelse(wave < transition_wave, "Pre", "Post")) %>%
  group_by(period) %>%
  summarise(
    N = n(),
    Mean_hours = round(mean(hours_worked_clean, na.rm = TRUE), 1),
    Pct_employed = round(100 * mean(employed == 1, na.rm = TRUE), 1),
    Pct_fulltime = round(100 * mean(fulltime == 1, na.rm = TRUE), 1),
    Mean_ln_wage = round(mean(ln_hourly_wage_real, na.rm = TRUE), 3),
    .groups = "drop"
  ) %>%
  print()

# Women: do hours decrease after motherhood?
cat("\n  WOMEN — Hours change around motherhood (broad sample):\n")
panel %>%
  filter(female == 1, person_id %in% women_trans_ids) %>%
  left_join(women_transitions %>% select(person_id, transition_wave), by = "person_id") %>%
  mutate(period = ifelse(wave < transition_wave, "Pre", "Post")) %>%
  group_by(period) %>%
  summarise(
    N = n(),
    Mean_hours = round(mean(hours_worked_clean, na.rm = TRUE), 1),
    Pct_employed = round(100 * mean(employed == 1, na.rm = TRUE), 1),
    Pct_fulltime = round(100 * mean(fulltime == 1, na.rm = TRUE), 1),
    Mean_ln_wage = round(mean(ln_hourly_wage_real, na.rm = TRUE), 3),
    .groups = "drop"
  ) %>%
  print()


# #############################################################################
# PART B: COUPLE-LEVEL ANALYSIS (requires partner_id from rerun)
# #############################################################################

cat("\n\n")
cat(strrep("=", 80), "\n")
# Paper §3.3, Table 2: "5,170 unique couples observed for an average of
#   ten waves (51,805 couple-wave observations)"
# Sample: Heterosexual couples matched via HILDA partner ID (hhpxid).
#   Couple panel = 51,805 couple-waves / 5,170 couples (Appendix Table).
cat("  PART B: COUPLE-LEVEL ANALYSIS\n")
cat(strrep("=", 80), "\n")

if (!"partner_id" %in% names(panel) || all(is.na(panel$partner_id))) {
  cat("\n  ⚠ partner_id not available. Rerun LOADING_HILDA15_24.R with updated\n")
  cat("    variable mapping (hhpxid added). Delete wave_checkpoints/ to force\n")
  cat("    full reprocessing.\n")
  cat("\n  Skipping Part B. Part A results above are the pre-linkage analysis.\n")
} else {
  
  # =========================================================================
  # B0. DIAGNOSTICS: partner_id quality
  # =========================================================================
  cat("\n--- B0. Partner linkage diagnostics ---\n")
  
  n_total <- nrow(panel)
  n_has_partner <- sum(!is.na(panel$partner_id) & panel$partner_id != "", na.rm = TRUE)
  
  # partner_id_clean already created in global setup
  n_valid_partner <- sum(!is.na(panel$partner_id_clean))
  n_partner_in_panel <- sum(panel$partner_id_clean %in% panel$person_id, na.rm = TRUE)
  
  cat(sprintf("  Total obs: %s\n", format(n_total, big.mark = ",")))
  cat(sprintf("  Has partner_id (raw): %s (%.1f%%)\n",
              format(n_has_partner, big.mark = ","), 100*n_has_partner/n_total))
  cat(sprintf("  Valid partner_id (cleaned): %s (%.1f%%)\n",
              format(n_valid_partner, big.mark = ","), 100*n_valid_partner/n_total))
  cat(sprintf("  Partner also in panel: %s (%.1f%% of valid)\n",
              format(n_partner_in_panel, big.mark = ","),
              100*n_partner_in_panel/max(n_valid_partner,1)))
  
  # Coverage by group
  cat("\n  Partner linkage by group_ever:\n")
  panel %>%
    filter(!is.na(group_ever)) %>%
    group_by(group_ever) %>%
    summarise(
      N = n(),
      Pct_has_partner = round(100*mean(!is.na(partner_id_clean)), 1),
      Pct_partner_in_panel = round(100*mean(partner_id_clean %in% panel$person_id, na.rm = TRUE), 1),
      .groups = "drop"
    ) %>%
    print()
  
  
  # =========================================================================
  # B1. MATCH COUPLES
  # =========================================================================
  cat("\n--- B1. Building couple-wave panel ---\n")
  
  # Person 1 data (those with valid partner links)
  p1 <- panel %>%
    filter(!is.na(partner_id_clean)) %>%
    select(person_id, partner_id = partner_id_clean, wave, female, ever_parent,
           group_ever, group_3way_women, ln_hourly_wage_real,
           educ_years, experience_years, hours_worked_clean, employed,
           fulltime, in_wage_sample, married, age_sq, analysis_weight)
  
  # Person 2 data (potential partners)
  p2 <- panel %>%
    select(person_id, wave, female, ever_parent,
           group_ever, ln_hourly_wage_real,
           educ_years, experience_years, hours_worked_clean, employed,
           fulltime, in_wage_sample, married, age_sq)
  
  # Join: p1's partner_id matches p2's person_id in the same wave
  couples_raw <- p1 %>%
    inner_join(p2, by = c("partner_id" = "person_id", "wave" = "wave"),
               suffix = c("_f", "_m"))
  
  cat(sprintf("  Raw matched couple-waves: %s\n",
              format(nrow(couples_raw), big.mark = ",")))
  
  # Keep heterosexual couples only
  couples_raw <- couples_raw %>%
    filter(female_f != female_m)
  
  cat(sprintf("  Heterosexual couple-waves: %s\n",
              format(nrow(couples_raw), big.mark = ",")))
  
  # Standardize: female partner = "her", male partner = "him"
  couples <- couples_raw %>%
    mutate(
      # Assign roles
      her_wage = ifelse(female_f == 1, ln_hourly_wage_real_f, ln_hourly_wage_real_m),
      his_wage = ifelse(female_f == 0, ln_hourly_wage_real_f, ln_hourly_wage_real_m),
      her_hours = ifelse(female_f == 1, hours_worked_clean_f, hours_worked_clean_m),
      his_hours = ifelse(female_f == 0, hours_worked_clean_f, hours_worked_clean_m),
      her_employed = ifelse(female_f == 1, employed_f, employed_m),
      his_employed = ifelse(female_f == 0, employed_f, employed_m),
      her_educ = ifelse(female_f == 1, educ_years_f, educ_years_m),
      his_educ = ifelse(female_f == 0, educ_years_f, educ_years_m),
      her_exp = ifelse(female_f == 1, experience_years_f, experience_years_m),
      his_exp = ifelse(female_f == 0, experience_years_f, experience_years_m),
      her_fulltime = ifelse(female_f == 1, fulltime_f, fulltime_m),
      his_fulltime = ifelse(female_f == 0, fulltime_f, fulltime_m),
      her_in_wage = ifelse(female_f == 1, in_wage_sample_f, in_wage_sample_m),
      his_in_wage = ifelse(female_f == 0, in_wage_sample_f, in_wage_sample_m),
      # Parenthood
      has_children = as.integer(ever_parent_f == 1 | ever_parent_m == 1),
      her_ever_parent = ifelse(female_f == 1, ever_parent_f, ever_parent_m),
      his_ever_parent = ifelse(female_f == 0, ever_parent_f, ever_parent_m),
      # Couple ID: sort person IDs alphabetically for unique identifier
      couple_id = ifelse(person_id < partner_id,
                         paste0(person_id, "_", partner_id),
                         paste0(partner_id, "_", person_id))
    )
  
  n_couples <- n_distinct(couples$couple_id)
  cat(sprintf("  Unique couples: %s\n", format(n_couples, big.mark = ",")))
  cat(sprintf("  Couple-wave obs: %s\n", format(nrow(couples), big.mark = ",")))
  cat(sprintf("  Mean waves per couple: %.1f\n", nrow(couples) / n_couples))
  # Paper §3.3: "5,170 unique couples... 51,805 couple-wave observations"
  cat(sprintf("  [VERIFY vs paper: expect ~5,170 couples / ~51,805 couple-waves]\n"))
  
  
  # =========================================================================
  # B2. DESCRIPTIVE: COUPLE DYNAMICS BY PARENTHOOD
  # =========================================================================
  cat("\n--- B2. Couple descriptives by parenthood ---\n")
  
  couples %>%
    group_by(has_children) %>%
    summarise(
      N = n(),
      N_couples = n_distinct(couple_id),
      His_wage = round(mean(exp(his_wage), na.rm = TRUE), 1),
      Her_wage = round(mean(exp(her_wage), na.rm = TRUE), 1),
      Wage_ratio_HF = round(mean(exp(his_wage), na.rm=T) / mean(exp(her_wage), na.rm=T), 2),
      His_hours = round(mean(his_hours, na.rm = TRUE), 1),
      Her_hours = round(mean(her_hours, na.rm = TRUE), 1),
      Hours_gap = round(mean(his_hours, na.rm=T) - mean(her_hours, na.rm=T), 1),
      Her_emp = round(100 * mean(her_employed == 1, na.rm = TRUE), 1),
      His_emp = round(100 * mean(his_employed == 1, na.rm = TRUE), 1),
      Her_FT = round(100 * mean(her_fulltime == 1, na.rm = TRUE), 1),
      His_FT = round(100 * mean(his_fulltime == 1, na.rm = TRUE), 1),
      .groups = "drop"
    ) %>%
    print()
  
  
  # =========================================================================
  # Paper §6, P2 test (Dynamic compensation): Triple interaction
  #   educ_exp_c × female × children. Paper reports p = 0.741 (OLS).
  # Sample: Dual-earner couples (both in wage sample), stacked long.
  #   Expected: 32,805 couple-wave obs / 7,825 individuals (Appendix Table).
  #   Stacked: ~65,610 obs (his + her rows).
  # B3. WITHIN-COUPLE β₂ COMPARISON (KEY TEST)
  # =========================================================================
  cat("\n--- B3. Within-couple β₂: his vs her compounding ---\n")
  cat("  (Restricting to couples where BOTH partners are in wage sample)\n")
  
  # Keep only couple-waves where both have valid wages
  dual_earner <- couples %>%
    filter(his_in_wage == 1, her_in_wage == 1,
           !is.na(his_wage), !is.na(her_wage))
  
  num_rows    <- format(nrow(dual_earner), big.mark = ",")
  num_persons <- format(n_distinct(dual_earner$person_id), big.mark = ",")
  cat(paste(num_rows, "obs |", num_persons, "individuals\n"))
  
  # Stack: long format with his/her as separate obs, linked by couple_id+wave
  his_data <- dual_earner %>%
    transmute(couple_id, wave, has_children,
              ln_wage = his_wage, educ = his_educ, exp = his_exp,
              hours = his_hours, is_female = 0L,
              partner_educ = her_educ, partner_exp = her_exp,
              partner_hours = her_hours, partner_wage = her_wage)
  
  her_data <- dual_earner %>%
    transmute(couple_id, wave, has_children,
              ln_wage = her_wage, educ = her_educ, exp = her_exp,
              hours = her_hours, is_female = 1L,
              partner_educ = his_educ, partner_exp = his_exp,
              partner_hours = his_hours, partner_wage = his_wage)
  
  stacked <- bind_rows(his_data, her_data) %>%
    mutate(
      educ_c = educ - mean(educ, na.rm = TRUE),
      exp_c = exp - mean(exp, na.rm = TRUE),
      educ_exp_c = educ_c * exp_c,
      person_couple = paste0(couple_id, "_", is_female)  # unique person within couple
    )
  
  cat(sprintf("  Stacked obs: %s\n", format(nrow(stacked), big.mark = ",")))
  cat(sprintf("  [VERIFY: expect ~65,610 stacked obs for DML; dual-earner ~32,805 couple-waves]\n"))
  # Test: β₂ × is_female × has_children (triple interaction)
  cat("\n  Triple interaction: educ_exp_c × female × has_children\n")
  
  triple_ols <- tryCatch(feols(
    ln_wage ~ educ_exp_c * is_female * has_children +
      educ + exp + hours | wave,
    data = stacked, cluster = ~couple_id, notes = FALSE
  ), error = function(e) { cat("  Error:", e$message, "\n"); NULL })
  
  if (!is.null(triple_ols)) {
    s <- summary(triple_ols)
    key_terms <- c("educ_exp_c", "educ_exp_c:is_female",
                   "educ_exp_c:has_children",
                   "educ_exp_c:is_female:has_children")
    cat("\n  OLS results:\n")
    for (v in key_terms) {
      if (v %in% names(coef(triple_ols))) {
        b <- coef(triple_ols)[v]
        p <- s$coeftable[v, "Pr(>|t|)"]
        cat(sprintf("    %-45s  %+.4f%%%s  (p=%.4f)\n", v, b*100, stars_fn(p), p))
      }
    }
    
    # Implied β₂ for each cell
    b <- coef(triple_ols)
    get_b <- function(nm) if (nm %in% names(b)) b[nm] else 0
    
    b2_childless_men  <- get_b("educ_exp_c")
    b2_childless_women <- get_b("educ_exp_c") + get_b("educ_exp_c:is_female")
    b2_fathers <- get_b("educ_exp_c") + get_b("educ_exp_c:has_children")
    b2_mothers <- get_b("educ_exp_c") + get_b("educ_exp_c:is_female") +
      get_b("educ_exp_c:has_children") + get_b("educ_exp_c:is_female:has_children")
    
    cat("\n  Implied β₂ from triple interaction (within couples):\n")
    cat(sprintf("    Childless men:    %.4f%%\n", b2_childless_men * 100))
    cat(sprintf("    Childless women:  %.4f%%\n", b2_childless_women * 100))
    cat(sprintf("    Fathers:          %.4f%%\n", b2_fathers * 100))
    cat(sprintf("    Mothers:          %.4f%%\n", b2_mothers * 100))
    cat(sprintf("    Gender gap (childless): %.4f%%\n", (b2_childless_men - b2_childless_women) * 100))
    cat(sprintf("    Gender gap (parents):   %.4f%%\n", (b2_fathers - b2_mothers) * 100))
    cat(sprintf("    Motherhood penalty:     %.4f%%\n", (b2_mothers - b2_childless_women) * 100))
    cat(sprintf("    Fatherhood penalty:     %.4f%%\n", (b2_fathers - b2_childless_men) * 100))
  }
  
  # Couple FE version (absorbs all couple-level heterogeneity)
  cat("\n  Couple-FE version (within-couple variation identifies gender effect):\n")
  
  triple_cfe <- tryCatch(feols(
    ln_wage ~ educ_exp_c * is_female * has_children +
      exp + hours | couple_id + wave,
    data = stacked, cluster = ~couple_id, notes = FALSE
  ), error = function(e) { cat("  Error:", e$message, "\n"); NULL })
  
  if (!is.null(triple_cfe)) {
    s <- summary(triple_cfe)
    cat("\n  Couple-FE results:\n")
    for (v in key_terms) {
      if (v %in% names(coef(triple_cfe))) {
        b <- coef(triple_cfe)[v]
        p <- s$coeftable[v, "Pr(>|t|)"]
        cat(sprintf("    %-45s  %+.4f%%%s  (p=%.4f)\n", v, b*100, stars_fn(p), p))
      }
    }
  }
  
  
  # =========================================================================
  # Paper §6, P1 test (Static specialisation): "a 10-hour reduction in
  #   wives' weekly market hours is associated with a 0.92% increase in
  #   husbands' hourly wages (p = 0.005)"
  # Sample: Couple panel with ≥2 waves, first-differenced.
  # B4. SPECIALIZATION TEST: Δmother_hours → Δfather_wage
  # =========================================================================
  cat("\n\n--- B4. Specialization: does mother's hours change predict father's wage? ---\n")
  
  couple_panel <- couples %>%
    filter(!is.na(his_wage), !is.na(her_hours)) %>%
    group_by(couple_id) %>%
    filter(n() >= 2) %>%
    arrange(wave) %>%
    mutate(
      d_her_hours = her_hours - lag(her_hours),
      d_his_hours = his_hours - lag(his_hours),
      d_his_wage = his_wage - lag(his_wage),
      d_her_wage = her_wage - lag(her_wage),
      d_her_employed = her_employed - lag(her_employed),
      d_his_employed = his_employed - lag(his_employed)
    ) %>%
    ungroup() %>%
    filter(!is.na(d_her_hours))
  
  num_rows    <- format(nrow(couple_panel), big.mark = ",")
  num_persons <- format(n_distinct(couple_panel$person_id), big.mark = ",")
  cat(paste(num_rows, "obs |", num_persons, "individuals\n"))
  
  if (nrow(couple_panel) > 100) {
    
    # Test 1: When she reduces hours, does his wage increase?
    spec1 <- tryCatch(feols(
      d_his_wage ~ d_her_hours + his_exp + has_children | wave,
      data = couple_panel, cluster = ~couple_id, notes = FALSE
    ), error = function(e) NULL)
    
    if (!is.null(spec1) && "d_her_hours" %in% names(coef(spec1))) {
      s <- summary(spec1)
      b <- coef(spec1)["d_her_hours"]
      p <- s$coeftable["d_her_hours", "Pr(>|t|)"]
      cat(sprintf("  Δher_hours → Δhis_wage: %.5f%s (p=%.4f)\n", b, stars_fn(p), p))
      if (b < 0 && p < 0.10) {
        cat("  → SPECIALIZATION: when she cuts hours, his wage rises\n")
      } else if (b < 0) {
        cat("  → Negative (right direction) but not significant\n")
      } else {
        cat("  → Positive: no evidence of specialization (hours move together)\n")
      }
    }
    
    # Test 2: When she exits employment, does his wage jump?
    spec2 <- tryCatch(feols(
      d_his_wage ~ d_her_employed + his_exp + has_children | wave,
      data = couple_panel, cluster = ~couple_id, notes = FALSE
    ), error = function(e) NULL)
    
    if (!is.null(spec2) && "d_her_employed" %in% names(coef(spec2))) {
      s <- summary(spec2)
      b <- coef(spec2)["d_her_employed"]
      p <- s$coeftable["d_her_employed", "Pr(>|t|)"]
      cat(sprintf("  Δher_employed → Δhis_wage: %.4f%s (p=%.4f)\n", b, stars_fn(p), p))
    }
    
    # Test 3: Asymmetric — when his hours increase, does her wage fall?
    spec3 <- tryCatch(feols(
      d_her_wage ~ d_his_hours + her_exp + has_children | wave,
      data = couple_panel %>% filter(!is.na(d_her_wage)),
      cluster = ~couple_id, notes = FALSE
    ), error = function(e) NULL)
    
    if (!is.null(spec3) && "d_his_hours" %in% names(coef(spec3))) {
      s <- summary(spec3)
      b <- coef(spec3)["d_his_hours"]
      p <- s$coeftable["d_his_hours", "Pr(>|t|)"]
      cat(sprintf("  Δhis_hours → Δher_wage: %.5f%s (p=%.4f)\n", b, stars_fn(p), p))
    }
    
    # Test 4: Parenthood-specific — does specialization only happen for parents?
    cat("\n  Specialization × parenthood:\n")
    spec4 <- tryCatch(feols(
      d_his_wage ~ d_her_hours * has_children + his_exp | wave,
      data = couple_panel, cluster = ~couple_id, notes = FALSE
    ), error = function(e) NULL)
    
    if (!is.null(spec4)) {
      s <- summary(spec4)
      for (v in c("d_her_hours", "d_her_hours:has_children")) {
        if (v %in% names(coef(spec4))) {
          b <- coef(spec4)[v]
          p <- s$coeftable[v, "Pr(>|t|)"]
          cat(sprintf("    %-35s  %+.5f%s  (p=%.4f)\n", v, b, stars_fn(p), p))
        }
      }
    }
  }
  
  # --- B4b. LEVELS SPECIFICATION (couple FE) for paper's P1 test ---
  # Paper reports: "10-hour reduction in wives' market hours → 0.92% increase
  # in husbands' hourly wages (p = 0.005)". This levels specification with
  # couple FE provides the direct interpretation.
  cat("\n  B4b. Levels specification (couple FE):\n")
  
  couple_levels <- couples %>%
    filter(!is.na(his_wage), !is.na(her_hours)) %>%
    group_by(couple_id) %>%
    filter(n() >= 2) %>%
    ungroup() %>%
    mutate(his_exp = ifelse(is.na(his_exp), 0, his_exp))
  
  spec_levels <- tryCatch(feols(
    his_wage ~ her_hours + his_exp + has_children | couple_id + wave,
    data = couple_levels, cluster = ~couple_id, notes = FALSE
  ), error = function(e) NULL)
  
  if (!is.null(spec_levels) && "her_hours" %in% names(coef(spec_levels))) {
    s <- summary(spec_levels)
    b <- coef(spec_levels)["her_hours"]
    p <- s$coeftable["her_hours", "Pr(>|t|)"]
    cat(sprintf("    her_hours → his_wage (couple FE): %.5f%s (p=%.4f)\n",
                b, stars_fn(p), p))
    cat(sprintf("    Implied: 10-hr reduction in her hours → %+.2f%% his wage\n",
                -10 * b * 100))
  }
  
  # With parenthood interaction
  spec_levels_int <- tryCatch(feols(
    his_wage ~ her_hours * has_children + his_exp | couple_id + wave,
    data = couple_levels, cluster = ~couple_id, notes = FALSE
  ), error = function(e) NULL)
  
  if (!is.null(spec_levels_int) && "her_hours:has_children" %in% names(coef(spec_levels_int))) {
    s <- summary(spec_levels_int)
    b_int <- coef(spec_levels_int)["her_hours:has_children"]
    p_int <- s$coeftable["her_hours:has_children", "Pr(>|t|)"]
    cat(sprintf("    her_hours × children interaction: %.5f%s (p=%.4f)\n",
                b_int, stars_fn(p_int), p_int))
    cat("    Paper: 'The effect does not differ between childless and parent couples (p=0.545)'\n")
  }
  
  
  # =========================================================================
  # B5. HOUSEHOLD-LEVEL RETURNS
  # =========================================================================
  cat("\n\n--- B5. Household education returns ---\n")
  
  couple_hh <- couples %>%
    filter(!is.na(his_wage), !is.na(her_wage)) %>%
    mutate(
      hh_avg_wage = (exp(his_wage) + exp(her_wage)) / 2,
      ln_hh_wage = log(hh_avg_wage),
      total_educ = his_educ + her_educ,
      educ_gap = his_educ - her_educ,  # positive = he more educated
      total_exp = his_exp + her_exp,
      exp_gap = his_exp - her_exp,     # positive = he more experienced
      hours_gap = his_hours - her_hours
    )
  
  hh_mod <- tryCatch(feols(
    ln_hh_wage ~ total_educ + total_exp + educ_gap + exp_gap +
      hours_gap + has_children | wave,
    data = couple_hh, cluster = ~couple_id, notes = FALSE
  ), error = function(e) NULL)
  
  if (!is.null(hh_mod)) {
    cat("  Household average wage determinants:\n")
    s <- summary(hh_mod)
    for (v in c("total_educ", "total_exp", "educ_gap", "exp_gap",
                "hours_gap", "has_children")) {
      if (v %in% names(coef(hh_mod))) {
        b <- coef(hh_mod)[v]
        p <- s$coeftable[v, "Pr(>|t|)"]
        cat(sprintf("    %-20s  %+.4f%s (p=%.4f)\n", v, b, stars_fn(p), p))
      }
    }
  }
  
  # Couple FE version
  hh_fe <- tryCatch(feols(
    ln_hh_wage ~ total_exp + exp_gap + hours_gap + has_children | couple_id + wave,
    data = couple_hh, cluster = ~couple_id, notes = FALSE
  ), error = function(e) NULL)
  
  if (!is.null(hh_fe)) {
    cat("\n  Couple-FE (within-couple changes):\n")
    s <- summary(hh_fe)
    for (v in c("total_exp", "exp_gap", "hours_gap", "has_children")) {
      if (v %in% names(coef(hh_fe))) {
        b <- coef(hh_fe)[v]
        p <- s$coeftable[v, "Pr(>|t|)"]
        cat(sprintf("    %-20s  %+.4f%s (p=%.4f)\n", v, b, stars_fn(p), p))
      }
    }
  }
}


# SUMMARY

cat("\n\n")
cat(strrep("=", 80), "\n")
cat("  SUMMARY: HOUSEHOLD SPECIALIZATION AND BREADWINNER LOCK-IN\n")
cat(strrep("=", 80), "\n\n")

cat("KEY FINDINGS FROM MAIN RESULTS (context for couple analysis):\n\n")

cat("  The 'sacrifice' is NOT symmetric:\n")
cat("                    β_educ (level)    FE β₂ (compounding)\n")
cat("  Childless men:       4.78%              0.348%\n")
cat("  Fathers:             7.35%              0.073%\n")
cat("  Never-mothers:       4.50%              0.142%\n")
cat("  Mothers (ever):      6.75%              0.032%\n\n")
cat("  NOTE: Above values are hardcoded from Table 1. If data or spec changes,\n")
cat("  re-verify against actual estimates from the baseline estimation.\n\n")

cat("  → Parenthood INCREASES level returns (β_educ) for BOTH genders\n")
cat("    (selection: parents who stay employed are higher-ability)\n")
cat("  → Parenthood DECREASES compounding (β₂) for BOTH genders\n")
cat("    (lock-in: parents shift to stable jobs with flatter growth)\n")
cat("  → But the effect is ASYMMETRIC:\n")
cat("    Men:   β₂ drops 79% (0.348 → 0.073)\n")
cat("    Women: β₂ drops 77% (0.142 → 0.032)\n")
cat("  → Both genders lose ~80% of compounding when they become parents\n")
cat("  → The gender gap EXISTS BEFORE parenthood (0.348 vs 0.142)\n")
cat("  → Parenthood amplifies it: from 2.5:1 to 2.3:1 ratio\n")
cat("     but men start from a higher base, so the absolute gap widens\n")

cat("\n\n############################################\n")
cat("# COUPLE SPECIALIZATION ANALYSIS COMPLETE  #\n")
cat("############################################\n")

################################################################################
# PART B: HOUSEWORK MEDIATION & TIME-BUDGET TEST
################################################################################





# 0. LOAD DATA

cat(strrep("=", 70), "\n")
# Paper §6, Figures 12–14: Housework reallocation around birth.
# Tests Becker's time constraint: market + home = total.
# Sample: Broad panel for descriptives; couple panel for within-couple.
cat("  HOUSEWORK ANALYSIS — BECKER SPECIALISATION CHANNEL\n")
cat(strrep("=", 70), "\n\n")

# Ensure hw and total_hours exist for entire HW block
if (!"hw" %in% names(panel)) {
  .hw_col <- c("care_intensity", "hsjob", "jomfh", "hw_hours")[
    c("care_intensity", "hsjob", "jomfh", "hw_hours") %in% names(panel)][1]
  if (!is.na(.hw_col)) {
    panel$hw <- panel[[.hw_col]]
    cat(sprintf("  [HW] hw resolved from column '%s'  (non-NA: %d%%)\n",
                .hw_col, round(100 * mean(!is.na(panel$hw)))))
  } else {
    stop(paste("No housework column found. Available cols include:",
               paste(head(names(panel), 30), collapse = ", ")))
  }
}
if (!"total_hours" %in% names(panel)) {
  panel$total_hours <- ifelse(
    is.na(panel$hours_worked_clean) | is.na(panel$hw), NA_real_,
    panel$hours_worked_clean + panel$hw
  )
}
if (!"hw" %in% names(wage)) {
  wage$hw          <- panel$hw[match(paste(wage$person_id, wage$wave),
                                     paste(panel$person_id, panel$wave))]
  wage$total_hours <- panel$total_hours[match(paste(wage$person_id, wage$wave),
                                              paste(panel$person_id, panel$wave))]
}



num_rows    <- format(nrow(panel), big.mark = ",")
num_persons <- format(n_distinct(panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# Quick check housework coverage
hw_valid <- sum(!is.na(panel$hw) & panel$hw > 0)
cat(sprintf("Housework hours > 0: %s obs (%.1f%% of panel)\n",
            format(hw_valid, big.mark = ","),
            100 * hw_valid / nrow(panel)))
cat(sprintf("Housework == 0: %s obs\n",
            format(sum(panel$hw == 0, na.rm = TRUE), big.mark = ",")))
cat(sprintf("Housework NA: %s obs\n\n",
            format(sum(is.na(panel$hw)), big.mark = ",")))


# #############################################################################
# PART 1: DESCRIPTIVE — HOUSEWORK HOURS BY GROUP
# #############################################################################

cat(strrep("#", 70), "\n")
cat("#  PART 1: HOUSEWORK HOURS BY GROUP\n")
cat(strrep("#", 70), "\n\n")

# Ensure hw and total_hours exist (self-healing if global setup was not run)
if (!"hw" %in% names(panel)) {
  .hw_col <- c("care_intensity", "hsjob", "jomfh", "hw_hours")[
    c("care_intensity", "hsjob", "jomfh", "hw_hours") %in% names(panel)][1]
  if (!is.na(.hw_col)) {
    panel$hw <- panel[[.hw_col]]
    cat(sprintf("  [HW Part 1] hw resolved from '%s'\n", .hw_col))
  } else {
    stop("Cannot find housework column. Run: names(panel) to see available columns.")
  }
}
if (!"total_hours" %in% names(panel)) {
  panel$total_hours <- ifelse(
    is.na(panel$hours_worked_clean) | is.na(panel$hw), NA_real_,
    panel$hours_worked_clean + panel$hw
  )
}
if (!"hw" %in% names(wage)) {
  wage$hw          <- panel$hw[match(paste(wage$person_id, wage$wave),
                                     paste(panel$person_id, panel$wave))]
  wage$total_hours <- panel$total_hours[match(paste(wage$person_id, wage$wave),
                                              paste(panel$person_id, panel$wave))]
}

# --- 1A. Four-group comparison (broad sample) ---
cat("--- 1A. Four-group housework (broad sample) ---\n\n")

hw_by_group <- panel %>%
  filter(!is.na(group_ever)) %>%
  group_by(group_ever) %>%
  summarise(
    N = n(),
    mean_hw     = mean(hw, na.rm = TRUE),
    median_hw   = median(hw, na.rm = TRUE),
    sd_hw       = sd(hw, na.rm = TRUE),
    pct_zero_hw = mean(hw == 0, na.rm = TRUE) * 100,
    mean_market = mean(hours_worked_clean, na.rm = TRUE),
    mean_total  = mean(total_hours, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(group_label = label_group(group_ever))

cat(sprintf("  %-20s  %7s  %8s  %8s  %8s  %8s  %8s  %8s\n",
            "Group", "N", "HW_mean", "HW_med", "HW_sd", "%zero",
            "Market", "Total"))
cat("  ", strrep("-", 80), "\n")
for (i in 1:nrow(hw_by_group)) {
  r <- hw_by_group[i,]
  cat(sprintf("  %-20s  %7s  %8.1f  %8.1f  %8.1f  %7.1f%%  %8.1f  %8.1f\n",
              r$group_label, format(r$N, big.mark = ","),
              r$mean_hw, r$median_hw, r$sd_hw, r$pct_zero_hw,
              r$mean_market, r$mean_total))
}

# --- 1B. Three-way women split ---
cat("\n--- 1B. Three-way women housework ---\n\n")

hw_3way <- panel %>%
  filter(!is.na(group_3way_women)) %>%
  group_by(group_3way_women) %>%
  summarise(
    N = n(),
    mean_hw = mean(hw, na.rm = TRUE),
    mean_market = mean(hours_worked_clean, na.rm = TRUE),
    mean_total = mean(total_hours, na.rm = TRUE),
    .groups = "drop"
  )

cat(sprintf("  %-20s  %7s  %8s  %8s  %8s\n",
            "Group", "N", "HW_mean", "Market", "Total"))
cat("  ", strrep("-", 50), "\n")
for (i in 1:nrow(hw_3way)) {
  r <- hw_3way[i,]
  cat(sprintf("  %-20s  %7s  %8.1f  %8.1f  %8.1f\n",
              r$group_3way_women, format(r$N, big.mark = ","),
              r$mean_hw, r$mean_market, r$mean_total))
}

# --- 1C. Gender × parenthood (employed only) ---
cat("\n--- 1C. Employed persons: gender × parenthood ---\n\n")

hw_employed <- panel %>%
  filter(employed == 1, !is.na(group_ever)) %>%
  group_by(female, ever_parent) %>%
  summarise(
    N = n(),
    mean_hw     = mean(hw, na.rm = TRUE),
    mean_market = mean(hours_worked_clean, na.rm = TRUE),
    mean_total  = mean(total_hours, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(label = case_when(
    female == 0 & ever_parent == 0 ~ "Childless men (emp)",
    female == 0 & ever_parent == 1 ~ "Fathers (emp)",
    female == 1 & ever_parent == 0 ~ "Never-mothers (emp)",
    female == 1 & ever_parent == 1 ~ "Mothers (emp)"
  ))

cat(sprintf("  %-25s  %7s  %8s  %8s  %8s\n",
            "Group", "N", "HW", "Market", "Total"))
cat("  ", strrep("-", 55), "\n")
for (i in 1:nrow(hw_employed)) {
  r <- hw_employed[i,]
  cat(sprintf("  %-25s  %7s  %8.1f  %8.1f  %8.1f\n",
              r$label, format(r$N, big.mark = ","),
              r$mean_hw, r$mean_market, r$mean_total))
}

# Statistical test: gender × parenthood interaction on housework
cat("\n  Formal test: gender × parenthood → housework (employed)\n")
hw_test <- panel %>%
  filter(employed == 1, !is.na(ever_parent)) %>%
  mutate(fem = as.numeric(female), par = as.numeric(ever_parent))

m_hw <- feols(hw ~ fem * par + age_sq | wave,
              data = hw_test, cluster = ~person_id, notes = FALSE)
s <- summary(m_hw)$coeftable
cat(sprintf("    female:       %+.2f hrs%s (p=%.4f)\n",
            s["fem", 1], stars_fn(s["fem", 4]), s["fem", 4]))
cat(sprintf("    parent:       %+.2f hrs%s (p=%.4f)\n",
            s["par", 1], stars_fn(s["par", 4]), s["par", 4]))
cat(sprintf("    female×parent: %+.2f hrs%s (p=%.4f)\n",
            s["fem:par", 1], stars_fn(s["fem:par", 4]), s["fem:par", 4]))


# #############################################################################
# PART 2: TIME BUDGET — BECKER'S TIME CONSTRAINT
# #############################################################################

cat("\n\n")
cat(strrep("#", 70), "\n")
cat("#  PART 2: TIME BUDGET — MARKET + HOUSEWORK = TOTAL\n")
# Ensure hw exists in both panel and wage (self-healing)
if (!"hw" %in% names(panel)) {
  .hw_col <- c("care_intensity","hsjob","jomfh","hw_hours")[
    c("care_intensity","hsjob","jomfh","hw_hours") %in% names(panel)][1]
  if (!is.na(.hw_col)) { panel$hw <- panel[[.hw_col]] } else {
    stop(paste("No housework column found. Run names(panel) to diagnose.")) }
  panel$total_hours <- ifelse(is.na(panel$hours_worked_clean)|is.na(panel$hw),
                              NA_real_, panel$hours_worked_clean + panel$hw)
}
if (!"hw" %in% names(wage)) {
  wage$hw          <- panel$hw[match(paste(wage$person_id, wage$wave),
                                     paste(panel$person_id, panel$wave))]
  wage$total_hours <- panel$total_hours[match(paste(wage$person_id, wage$wave),
                                              paste(panel$person_id, panel$wave))]
}
cat("  If specialisation holds: mothers' total hours ≈ childless women\n")
cat("  (market hours down, housework up, total constant)\n\n")

# Test whether total productive hours differ by parenthood status (women only)
women <- panel %>% filter(female == 1, !is.na(ever_parent), !is.na(total_hours))

cat("  Women's time budget:\n")
women %>%
  group_by(ever_parent) %>%
  summarise(
    N = n(),
    market = mean(hours_worked_clean, na.rm = TRUE),
    housework = mean(hw, na.rm = TRUE),
    total = mean(total_hours, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(label = ifelse(ever_parent == 0, "Never-mothers", "Mothers (ever)")) %>%
  {
    for (i in 1:nrow(.)) {
      r <- .[i,]
      cat(sprintf("    %-16s  market=%5.1f  housework=%5.1f  total=%5.1f  (N=%s)\n",
                  r$label, r$market, r$housework, r$total,
                  format(r$N, big.mark = ",")))
    }
    invisible(.)
  }

tt_total <- t.test(total_hours ~ ever_parent, data = women)
cat(sprintf("\n  Total hours t-test (never-mothers vs mothers): diff=%+.2f, p=%.4f%s\n",
            diff(tt_total$estimate), tt_total$p.value, stars_fn(tt_total$p.value)))

cat("\n  Men's time budget:\n")
men <- panel %>% filter(female == 0, !is.na(ever_parent), !is.na(total_hours))
men %>%
  group_by(ever_parent) %>%
  summarise(
    N = n(),
    market = mean(hours_worked_clean, na.rm = TRUE),
    housework = mean(hw, na.rm = TRUE),
    total = mean(total_hours, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(label = ifelse(ever_parent == 0, "Childless men", "Fathers")) %>%
  {
    for (i in 1:nrow(.)) {
      r <- .[i,]
      cat(sprintf("    %-16s  market=%5.1f  housework=%5.1f  total=%5.1f  (N=%s)\n",
                  r$label, r$market, r$housework, r$total,
                  format(r$N, big.mark = ",")))
    }
    invisible(.)
  }

tt_men <- t.test(total_hours ~ ever_parent, data = men)
cat(sprintf("\n  Total hours t-test (childless men vs fathers): diff=%+.2f, p=%.4f%s\n",
            diff(tt_men$estimate), tt_men$p.value, stars_fn(tt_men$p.value)))

# FE version: within-person change in housework upon parenthood transition
cat("\n--- Within-person change (individual FE) ---\n")

for (sex in 0:1) {
  sex_lab <- ifelse(sex == 0, "Men", "Women")
  d <- panel %>%
    filter(female == sex, !is.na(ever_parent), !is.na(hw)) %>%
    mutate(par = as.numeric(ever_parent))
  
  m <- tryCatch(
    feols(hw ~ par + age_sq | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  
  if (!is.null(m) && "par" %in% names(coef(m))) {
    s <- summary(m)$coeftable
    cat(sprintf("  %-6s  FE effect of parenthood on housework: %+.2f hrs%s (p=%.4f)\n",
                sex_lab, s["par", 1], stars_fn(s["par", 4]), s["par", 4]))
  }
  
  # Market hours
  d2 <- d %>% filter(!is.na(hours_worked_clean))
  m2 <- tryCatch(
    feols(hours_worked_clean ~ par + age_sq | person_id + wave,
          data = d2, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  
  if (!is.null(m2) && "par" %in% names(coef(m2))) {
    s2 <- summary(m2)$coeftable
    cat(sprintf("  %-6s  FE effect of parenthood on market hrs: %+.2f hrs%s (p=%.4f)\n",
                sex_lab, s2["par", 1], stars_fn(s2["par", 4]), s2["par", 4]))
  }
  
  # Total hours
  d3 <- d %>% filter(!is.na(total_hours))
  m3 <- tryCatch(
    feols(total_hours ~ par + age_sq | person_id + wave,
          data = d3, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  
  if (!is.null(m3) && "par" %in% names(coef(m3))) {
    s3 <- summary(m3)$coeftable
    cat(sprintf("  %-6s  FE effect of parenthood on TOTAL hrs:  %+.2f hrs%s (p=%.4f)\n",
                sex_lab, s3["par", 1], stars_fn(s3["par", 4]), s3["par", 4]))
  }
  cat("\n")
}


# #############################################################################
# PART 3: WITHIN-COUPLE HOUSEWORK ALLOCATION
# #############################################################################

cat(strrep("#", 70), "\n")
cat("#  PART 3: WITHIN-COUPLE HOUSEWORK ALLOCATION\n")
cat(strrep("#", 70), "\n\n")

# Ensure partner_id_clean exists (self-healing in case of environment issues)
if (!"partner_id_clean" %in% names(panel)) {
  if (!"partner_id" %in% names(panel)) panel$partner_id <- NA_character_
  panel <- panel %>%
    mutate(partner_id_clean = dplyr::case_when(
      is.na(partner_id)       ~ NA_character_,
      partner_id == ""        ~ NA_character_,
      nchar(partner_id) < 5  ~ NA_character_,
      grepl("^-", partner_id) ~ NA_character_,
      TRUE                    ~ partner_id
    ))
}

p1 <- panel %>%
  filter(!is.na(partner_id_clean)) %>%
  select(person_id, partner_id = partner_id_clean, wave, year, female,
         ever_parent, hw, hours_worked_clean, total_hours,
         employed, fulltime, had_birth_this_wave)

p2 <- panel %>%
  select(person_id, wave, female, ever_parent,
         hw, hours_worked_clean, total_hours, employed, fulltime)

couples <- p1 %>%
  inner_join(p2, by = c("partner_id" = "person_id", "wave" = "wave"),
             suffix = c("_f", "_m")) %>%
  filter(female_f != female_m) %>%
  mutate(
    her_hw      = ifelse(female_f == 1, hw_f, hw_m),
    his_hw      = ifelse(female_f == 0, hw_f, hw_m),
    her_market  = ifelse(female_f == 1, hours_worked_clean_f, hours_worked_clean_m),
    his_market  = ifelse(female_f == 0, hours_worked_clean_f, hours_worked_clean_m),
    her_total   = ifelse(female_f == 1, total_hours_f, total_hours_m),
    his_total   = ifelse(female_f == 0, total_hours_f, total_hours_m),
    her_emp     = ifelse(female_f == 1, employed_f, employed_m),
    his_emp     = ifelse(female_f == 0, employed_f, employed_m),
    her_ft      = ifelse(female_f == 1, fulltime_f, fulltime_m),
    his_ft      = ifelse(female_f == 0, fulltime_f, fulltime_m),
    has_children = as.integer(ever_parent_f == 1 | ever_parent_m == 1),
    couple_id   = ifelse(person_id < partner_id,
                         paste0(person_id, "_", partner_id),
                         paste0(partner_id, "_", person_id))
  )

cat(sprintf("Couples: %s, couple-waves: %s\n\n",
            format(n_distinct(couples$couple_id), big.mark = ","),
            format(nrow(couples), big.mark = ",")))

# --- 3A. Couple-level time budget by parenthood ---
cat("--- 3A. Couple-level time allocation ---\n\n")

couple_time <- couples %>%
  group_by(has_children) %>%
  summarise(
    N = n(),
    his_market = mean(his_market, na.rm = TRUE),
    her_market = mean(her_market, na.rm = TRUE),
    his_hw     = mean(his_hw, na.rm = TRUE),
    her_hw     = mean(her_hw, na.rm = TRUE),
    his_total  = mean(his_total, na.rm = TRUE),
    her_total  = mean(her_total, na.rm = TRUE),
    hw_ratio_hf = mean(her_hw, na.rm = TRUE) / mean(his_hw, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(status = ifelse(has_children == 0, "Childless", "Parents"))

cat(sprintf("  %-12s  %6s  %s  |  %s  |  %s  |  %s\n",
            "Status", "N",
            "His: Market  HW   Total",
            "Her: Market  HW   Total",
            "HW ratio", "Market gap"))
cat("  ", strrep("-", 90), "\n")
for (i in 1:nrow(couple_time)) {
  r <- couple_time[i,]
  cat(sprintf("  %-12s  %6s  %6.1f  %5.1f  %5.1f  |  %6.1f  %5.1f  %5.1f  |  %5.2f  |  %+6.1f\n",
              r$status, format(r$N, big.mark = ","),
              r$his_market, r$his_hw, r$his_total,
              r$her_market, r$her_hw, r$her_total,
              r$hw_ratio_hf, r$his_market - r$her_market))
}

# --- 3B. Housework share (her share of couple's total housework) ---
cat("\n--- 3B. Housework share ---\n")

couples <- couples %>%
  mutate(
    couple_hw = his_hw + her_hw,
    her_hw_share = ifelse(couple_hw > 0, her_hw / couple_hw, NA_real_),
    couple_market = his_market + her_market,
    her_market_share = ifelse(couple_market > 0, her_market / couple_market, NA_real_)
  )

share_summary <- couples %>%
  group_by(has_children) %>%
  summarise(
    her_hw_share = mean(her_hw_share, na.rm = TRUE) * 100,
    her_market_share = mean(her_market_share, na.rm = TRUE) * 100,
    .groups = "drop"
  )

cat(sprintf("\n  Childless — her HW share: %.1f%%, her market share: %.1f%%\n",
            share_summary$her_hw_share[1], share_summary$her_market_share[1]))
cat(sprintf("  Parents  — her HW share: %.1f%%, her market share: %.1f%%\n",
            share_summary$her_hw_share[2], share_summary$her_market_share[2]))
cat("  → Parenthood amplifies the gender division of labour\n")


# #############################################################################
# PART 4: HOUSEWORK AROUND BIRTH (EVENT STUDY)
# #############################################################################

cat("\n\n")
cat(strrep("#", 70), "\n")
cat("#  PART 4: HOUSEWORK EVENT STUDY AROUND BIRTH\n")
cat(strrep("#", 70), "\n\n")

birth_events <- panel %>%
  filter(had_birth_this_wave == 1) %>%
  group_by(person_id) %>%
  summarise(birth_wave = min(wave), .groups = "drop")

event_hw <- panel %>%
  inner_join(birth_events, by = "person_id") %>%
  mutate(t = wave - birth_wave) %>%
  filter(t >= -3, t <= 4) %>%
  group_by(t, female) %>%
  summarise(
    N = n(),
    mean_hw     = mean(hw, na.rm = TRUE),
    mean_market = mean(hours_worked_clean, na.rm = TRUE),
    mean_total  = mean(total_hours, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(gender = ifelse(female == 0, "Men", "Women"))

cat(sprintf("  %3s  %-6s  %5s  %7s  %7s  %7s\n",
            "t", "Gender", "N", "HW", "Market", "Total"))
cat("  ", strrep("-", 45), "\n")
for (i in 1:nrow(event_hw)) {
  r <- event_hw[i,]
  cat(sprintf("  %+2d   %-6s  %5d  %7.1f  %7.1f  %7.1f\n",
              r$t, r$gender, r$N, r$mean_hw, r$mean_market, r$mean_total))
}


# #############################################################################
# PART 5: WITHIN-COUPLE REALLOCATION AROUND BIRTH
# #############################################################################

cat("\n\n")
cat(strrep("#", 70), "\n")
cat("#  PART 5: WITHIN-COUPLE HOUSEWORK AROUND BIRTH\n")
cat(strrep("#", 70), "\n\n")

couple_births <- couples %>%
  filter(had_birth_this_wave == 1) %>%
  group_by(couple_id) %>%
  summarise(birth_wave = min(wave), .groups = "drop")

cat(sprintf("Couples with observed birth: %s\n\n",
            format(nrow(couple_births), big.mark = ",")))

couple_event <- couples %>%
  inner_join(couple_births, by = "couple_id") %>%
  mutate(t = wave - birth_wave) %>%
  filter(t >= -3, t <= 4)

ce_hw <- couple_event %>%
  group_by(t) %>%
  summarise(
    N = n(),
    his_hw = mean(his_hw, na.rm = TRUE),
    her_hw = mean(her_hw, na.rm = TRUE),
    hw_gap = mean(her_hw - his_hw, na.rm = TRUE),
    his_market = mean(his_market, na.rm = TRUE),
    her_market = mean(her_market, na.rm = TRUE),
    market_gap = mean(his_market - her_market, na.rm = TRUE),
    his_total = mean(his_total, na.rm = TRUE),
    her_total = mean(her_total, na.rm = TRUE),
    her_hw_share = mean(her_hw_share, na.rm = TRUE) * 100,
    .groups = "drop"
  )

cat(sprintf("  %3s  %5s  | %s  | %s  | %s\n",
            "t", "N",
            "His: HW  Market Total",
            "Her: HW  Market Total",
            "HW_gap  Share%"))
cat("  ", strrep("-", 80), "\n")
for (i in 1:nrow(ce_hw)) {
  r <- ce_hw[i,]
  cat(sprintf("  %+2d   %5d  | %5.1f  %5.1f  %5.1f  | %5.1f  %5.1f  %5.1f  | %+5.1f  %5.1f%%\n",
              r$t, r$N,
              r$his_hw, r$his_market, r$his_total,
              r$her_hw, r$her_market, r$her_total,
              r$hw_gap, r$her_hw_share))
}


# #############################################################################
# PART 6: MEDIATION TEST — DOES HOUSEWORK EXPLAIN β₂?
# #############################################################################

cat("\n\n")
cat(strrep("#", 70), "\n")
cat("#  PART 6: MEDIATION — HOUSEWORK AND \u03b2\u2082\n")
# Ensure hw exists in both panel and wage (self-healing)
if (!"hw" %in% names(panel)) {
  .hw_col <- c("care_intensity","hsjob","jomfh","hw_hours")[
    c("care_intensity","hsjob","jomfh","hw_hours") %in% names(panel)][1]
  if (!is.na(.hw_col)) { panel$hw <- panel[[.hw_col]] } else {
    stop(paste("No housework column found. Run names(panel) to diagnose.")) }
  panel$total_hours <- ifelse(is.na(panel$hours_worked_clean)|is.na(panel$hw),
                              NA_real_, panel$hours_worked_clean + panel$hw)
}
if (!"hw" %in% names(wage)) {
  wage$hw          <- panel$hw[match(paste(wage$person_id, wage$wave),
                                     paste(panel$person_id, panel$wave))]
  wage$total_hours <- panel$total_hours[match(paste(wage$person_id, wage$wave),
                                              paste(panel$person_id, panel$wave))]
}

cat(strrep("#", 70), "\n")
cat("\n  NOTE: Housework is endogenous (same allocation decision as β₂).\n")
cat("  This is a MECHANISM test, not a robustness check.\n")
cat("  If β₂ for mothers increases when housework is controlled,\n")
cat("  housework is absorbing part of the compounding penalty.\n\n")

for (g in c("childless_men_ever", "fathers_ever",
            "never_mothers", "mothers_ever")) {
  
  g_label <- label_group(g)
  d <- wage %>%
    filter(group_ever == g, !is.na(hw)) %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c)
  
  # Baseline: without housework
  m_base <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  
  # + housework hours
  m_hw <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num + hw | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  
  # + housework × education interaction
  d <- d %>% mutate(hw_educ = hw * educ_c)
  m_hw_int <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num + hw + hw_educ | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  
  get_b2 <- function(m) {
    if (is.null(m) || !("educ_exp_c" %in% names(coef(m)))) return(c(NA, NA))
    s <- summary(m)$coeftable
    c(s["educ_exp_c", 1], s["educ_exp_c", 4])
  }
  
  b_base <- get_b2(m_base)
  b_hw   <- get_b2(m_hw)
  b_int  <- get_b2(m_hw_int)
  
  cat(sprintf("  %-20s  Baseline β₂=%+.4f%%%s | +HW: %+.4f%%%s | +HW×educ: %+.4f%%%s\n",
              g_label,
              b_base[1]*100, stars_fn(b_base[2]),
              b_hw[1]*100, stars_fn(b_hw[2]),
              b_int[1]*100, stars_fn(b_int[2])))
  
  # Report HW coefficient in wage equation
  if (!is.null(m_hw) && "hw" %in% names(coef(m_hw))) {
    s_hw <- summary(m_hw)$coeftable
    cat(sprintf("    %-18s  housework→wage: %+.5f%s (p=%.4f)\n",
                "", s_hw["hw", 1], stars_fn(s_hw["hw", 4]), s_hw["hw", 4]))
  }
  
  # Change in β₂
  if (!is.na(b_base[1]) && !is.na(b_hw[1])) {
    delta_pct <- (b_hw[1] - b_base[1]) / abs(b_base[1]) * 100
    cat(sprintf("    %-18s  Δβ₂ from adding HW: %+.1f%%\n", "", delta_pct))
  }
  cat("\n")
}


# #############################################################################
# PART 7: FIGURES
# #############################################################################

cat(strrep("#", 70), "\n")
cat("#  PART 7: FIGURES\n")
cat(strrep("#", 70), "\n\n")

# --- Fig HW1: Time budget bar chart by group ---
cat("--- Fig HW1: Time budget by group ---\n")

budget_data <- panel %>%
  filter(!is.na(group_ever)) %>%
  group_by(group_ever) %>%
  summarise(
    market = mean(hours_worked_clean, na.rm = TRUE),
    housework = mean(hw, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(group_label = factor(label_group(group_ever),
                              levels = c("Childless men", "Fathers", "Never-mothers", "Mothers (ever)"))) %>%
  pivot_longer(cols = c(market, housework), names_to = "type", values_to = "hours") %>%
  mutate(type = factor(ifelse(type == "market", "Market hours", "Housework hours"),
                       levels = c("Market hours", "Housework hours")))

fig_hw1 <- ggplot(budget_data, aes(x = group_label, y = hours, fill = type)) +
  geom_col(position = "stack", width = 0.65) +
  geom_text(aes(label = sprintf("%.1f", hours)),
            position = position_stack(vjust = 0.5), size = 3, colour = "white") +
  scale_fill_manual(values = c("Market hours" = "#4393C3", "Housework hours" = "#D6604D")) +
  labs(
    title = "Weekly Time Allocation: Market Work vs Housework",
    subtitle = "Broad sample (all observations). Becker's time constraint: market + home = total.",
    x = NULL, y = "Hours per week", fill = NULL,
    caption = "Source: HILDA Waves 15\u201324, ages 30\u201349. Absorbing definition."
  ) +
  theme_paper + theme(legend.position = "right")

save_fig(fig_hw1, "figHW1_time_budget")


# --- Fig HW2: Housework event study (individual) ---
cat("--- Fig HW2: Housework around birth ---\n")

event_hw_long <- event_hw %>%
  select(t, gender, Housework = mean_hw, Market = mean_market) %>%
  pivot_longer(cols = c(Housework, Market), names_to = "type", values_to = "hours")

fig_hw2 <- ggplot(event_hw_long,
                  aes(x = t, y = hours, colour = type, linetype = type)) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_line(linewidth = 1) +
  facet_wrap(~gender, nrow = 1) +
  scale_colour_manual(
    values = c("Market" = "#2166AC", "Housework" = "#B2182B"),
    labels = c("Market" = "Market hours", "Housework" = "Housework hours")
  ) +
  scale_linetype_manual(
    values = c("Market" = "solid", "Housework" = "dashed"),
    labels = c("Market" = "Market hours", "Housework" = "Housework hours")
  ) +
  scale_x_continuous(breaks = -3:4) +
  labs(
    title    = "Market Hours and Housework Hours Around First Birth",
    subtitle = NULL,
    x = "Years relative to first birth", y = "Hours per week",
    colour = NULL, linetype = NULL,
    caption  = "Source: HILDA Waves 15\u201324. Vertical dotted line = birth event."
  ) +
  theme_paper +
  theme(legend.position = "bottom",
        legend.key.width = unit(1.4, "cm"),
        legend.key.size  = unit(0.3, "cm"),
        legend.text      = element_text(size = 5.5),
        strip.text       = element_text(size = 6.5, face = "bold"))

save_fig(fig_hw2, "figHW2_hw_event_study", w = 14/2.54, h = 9/2.54)


# --- Fig HW3: Within-couple housework reallocation around birth ---
cat("--- Fig HW3: Within-couple housework around birth ---\n")

ce_hw_long <- ce_hw %>%
  select(t, his_hw, her_hw) %>%
  pivot_longer(-t, names_to = "who", values_to = "hw") %>%
  mutate(gender = ifelse(who == "his_hw", "Men", "Women"))

p_hw3a <- ggplot(ce_hw_long, aes(x = t, y = hw, colour = gender)) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_line(linewidth = 1) + geom_point(size = 2.5) +
  scale_colour_manual(values = pal_gender) +
  scale_x_continuous(breaks = -3:4) +
  labs(title = "A. Housework hours", y = "Hours/week", x = NULL) +
  theme_paper + theme(legend.position = c(0.22, 0.88),
                      legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
                      legend.key.size = unit(0.3, "cm"),
                      legend.text = element_text(size = 5.5))

p_hw3b <- ggplot(ce_hw, aes(x = t, y = hw_gap)) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_line(colour = "#7570B3", linewidth = 1) +
  geom_point(colour = "#7570B3", size = 2.5) +
  scale_x_continuous(breaks = -3:4) +
  labs(title = "B. Housework gap (hers \u2212 his)", y = "Hours/week", x = NULL) +
  theme_paper

p_hw3c <- ggplot(ce_hw, aes(x = t, y = her_hw_share)) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "grey60") +
  geom_line(colour = "#B2182B", linewidth = 1) +
  geom_point(colour = "#B2182B", size = 2.5) +
  scale_x_continuous(breaks = -3:4) +
  labs(title = "C. HW share (%)",
       y = "%", x = "Years from birth") +
  theme_paper

fig_hw3 <- (p_hw3a | p_hw3b | p_hw3c) +
  plot_annotation(
    title = "Within-Couple Housework Reallocation Around First Birth",
    subtitle = NULL,
    caption = "Source: HILDA Waves 15\u201324. Matched heterosexual couples with observed birth. The housework gap widens at birth and does not reverse.",
    theme = theme(plot.title = element_text(size = 7.5, face = "bold"),
                  plot.subtitle = element_text(size = 6, colour = "grey40"),
                  plot.caption = element_text(size = 6, colour = "grey50")))

save_fig(fig_hw3, "figHW3_couple_hw_birth", w = 18/2.54, h = 10/2.54)


# --- Fig HW4: Complete time budget around birth (stacked area) ---
cat("--- Fig HW4: Complete time budget around birth ---\n")

budget_event <- event_hw %>%
  select(t, gender, market = mean_market, housework = mean_hw) %>%
  pivot_longer(cols = c(market, housework), names_to = "type", values_to = "hours") %>%
  mutate(type = factor(ifelse(type == "market", "Market", "Housework"),
                       levels = c("Market", "Housework")))

fig_hw4 <- ggplot(budget_event, aes(x = t, y = hours, fill = type)) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_area(alpha = 0.7, position = "stack") +
  facet_wrap(~gender) +
  scale_fill_manual(values = c("Market" = "#4393C3", "Housework" = "#D6604D")) +
  scale_x_continuous(breaks = -3:4) +
  labs(
    title = "Total Productive Hours Around First Birth: Market + Housework",
    subtitle = NULL,
    x = "Years relative to first birth", y = "Hours per week", fill = NULL,
    caption = "Source: HILDA Waves 15\u201324. Women's market hours drop but housework rises only partially; men show minimal change."
  ) +
  theme_paper +
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.key.size  = unit(0.3, "cm"),
    legend.text      = element_text(size = 5.5),
    legend.margin    = margin(2, 4, 2, 4)
  )

save_fig(fig_hw4, "figHW4_total_budget_birth", w = 14/2.54, h = 9/2.54)


# --- Fig HW5: Housework by wave (composition drift companion) ---
cat("--- Fig HW5: Housework by wave ---\n")

hw_wave <- panel %>%
  filter(!is.na(group_ever)) %>%
  group_by(year, group_ever) %>%
  summarise(mean_hw = mean(hw, na.rm = TRUE), .groups = "drop") %>%
  mutate(group_label = factor(label_group(group_ever),
                              levels = c("Childless men", "Fathers", "Never-mothers", "Mothers (ever)")))

fig_hw5 <- ggplot(hw_wave, aes(x = year, y = mean_hw, colour = group_label)) +
  geom_line(linewidth = 0.9) + geom_point(size = 1.8) +
  scale_colour_manual(values = pal4) +
  scale_x_continuous(breaks = 2015:2024, labels = as.character(2015:2024)) +
  labs(
    title = "Housework Hours by Group Over Time",
    subtitle = "Broad sample. Absorbing definition.",
    x = NULL, y = "Hours per week",
    caption = "Source: HILDA Waves 15\u201324, ages 30\u201349."
  ) +
  theme_paper +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_fig(fig_hw5, "figHW5_hw_by_wave")


# COPY TO OUTPUTS + SAVE DATA

cat("\n--- Copying to ~/Figure_output_LE/ ---\n")
figs <- list.files(pattern = "^figHW.*\\.(pdf|png)$")
for (f in figs) {
  ok <- file.copy(f, file.path(outdir, f), overwrite = TRUE)
  if (ok) cat(sprintf("  \u2713 %s\n", f))
}

# Save summary data
hw_summary <- list(
  hw_by_group = hw_by_group,
  hw_3way = hw_3way,
  couple_time = couple_time,
  event_hw = event_hw,
  ce_hw = ce_hw
)
saveRDS(hw_summary, "housework_analysis.rds")
file.copy("housework_analysis.rds",
          file.path(outdir, "housework_analysis.rds"), overwrite = TRUE)

cat("\n")
cat(strrep("=", 70), "\n")
cat("  HOUSEWORK ANALYSIS COMPLETE\n")
cat(strrep("=", 70), "\n")

################################################################################
# PART C: PANEL IV + CR TEST
################################################################################

# Paper §5.10 (Panel IV), Table 8: Instruments educ_exp_c using
#   parental education × experience. "All first-stage F-statistics
#   comfortably exceed 200."
# Paper §5.10 (CR test): Contextual Robustness test (Ichimura 2025).
# Sample: Wage sample with non-missing parental education.
#   Expected: 63,694 obs / 13,001 persons (Appendix Table).
cat("=== PANEL IV + CR TEST (simplified) ===\n")

# Use shared panel object
df <- panel

# --- Load & construct parent_educ_avg ---

df <- df %>%
  mutate(
    parent_educ_avg = case_when(
      !is.na(father_educ_years) & !is.na(mother_educ_years) ~
        (father_educ_years + mother_educ_years) / 2,
      !is.na(father_educ_years) ~ father_educ_years,
      !is.na(mother_educ_years) ~ mother_educ_years,
      TRUE ~ NA_real_
    )
  )

cat(sprintf("Parent educ coverage: father=%.1f%%, mother=%.1f%%, either=%.1f%%\n",
            100 * mean(!is.na(df$father_educ_years)),
            100 * mean(!is.na(df$mother_educ_years)),
            100 * mean(!is.na(df$parent_educ_avg))))

wage <- df %>%
  filter(in_wage_sample == 1,
         !is.na(parent_educ_avg), !is.na(educ_years),
         !is.na(experience_years), !is.na(ln_hourly_wage_real))

rm(df); gc()

cat(sprintf("Wage sample with parent educ: %d obs, %d individuals\n",
            nrow(wage), n_distinct(wage$xwaveid)))

###############################################################################
# PART 0: VARIABLES
###############################################################################

wage <- wage %>%
  group_by(group_ever) %>%
  mutate(
    educ_c  = educ_years - mean(educ_years, na.rm = TRUE),
    exper_c = experience_years - mean(experience_years, na.rm = TRUE),
    educ_exp_c = educ_c * exper_c,
    parent_educ_c = parent_educ_avg - mean(parent_educ_avg, na.rm = TRUE),
    parent_educ_exp_c = parent_educ_c * exper_c
  ) %>%
  ungroup() %>%
  mutate(age_sq = age^2, married_num = as.numeric(married))

# Wave dummies for ivcrtest (needs flat data frame)
wave_dummies <- model.matrix(~ factor(wave) - 1, data = wage)
colnames(wave_dummies) <- paste0("wave_", sort(unique(wage$wave)))
wave_dummies <- wave_dummies[, -1]  # drop first
wage <- bind_cols(wage, as.data.frame(wave_dummies))
wave_dummy_names <- colnames(wave_dummies)

groups <- c("childless_men_ever", "fathers_ever", "never_mothers", "mothers_ever")
group_labels <- c("Childless men", "Fathers", "Never-mothers", "Mothers")
H_vars <- c("exper_c", "age_sq", "married_num", wave_dummy_names)

###############################################################################
# PART 1: PANEL 2SLS BY GROUP
###############################################################################

cat("\n=== PART 1: 2SLS ===\n")

iv_results <- list()
first_stage_results <- list()

for (i in seq_along(groups)) {
  g <- groups[i]
  d <- wage %>% filter(group_ever == g) %>% mutate(wave_f = factor(wave))
  n <- nrow(d); nid <- n_distinct(d$xwaveid)
  
  # First stage
  fs_level <- feols(educ_c ~ parent_educ_c + exper_c + age_sq + married_num | wave_f,
                    data = d, cluster = ~xwaveid)
  fs_inter <- feols(educ_exp_c ~ parent_educ_c + parent_educ_exp_c +
                      exper_c + age_sq + married_num | wave_f,
                    data = d, cluster = ~xwaveid)
  f_stat <- wald(fs_inter, c("parent_educ_c", "parent_educ_exp_c"))
  
  first_stage_results[[g]] <- list(
    group = group_labels[i], n = n, n_id = nid,
    fs_level_coef = coef(fs_level)["parent_educ_c"],
    fs_inter_coef = coef(fs_inter)["parent_educ_exp_c"],
    joint_F = f_stat$stat, joint_p = f_stat$p
  )
  
  cat(sprintf("\n%s (N=%d, %d id):\n", group_labels[i], n, nid))
  cat(sprintf("  Level FS: %.3f (p=%.4f)\n",
              coef(fs_level)["parent_educ_c"], pvalue(fs_level)["parent_educ_c"]))
  cat(sprintf("  Inter FS: %.3f (p=%.4f)\n",
              coef(fs_inter)["parent_educ_exp_c"], pvalue(fs_inter)["parent_educ_exp_c"]))
  cat(sprintf("  Joint F = %.1f (p=%.1e)\n", f_stat$stat, f_stat$p))
  
  # OLS
  ols <- feols(ln_hourly_wage_real ~ educ_c + educ_exp_c + exper_c + age_sq + married_num | wave_f,
               data = d, cluster = ~xwaveid)
  # FE
  fe <- feols(ln_hourly_wage_real ~ educ_exp_c + exper_c + age_sq + married_num | xwaveid + wave_f,
              data = d, cluster = ~xwaveid)
  # Pooled IV
  iv <- tryCatch(
    feols(ln_hourly_wage_real ~ exper_c + age_sq + married_num | wave_f |
            educ_c + educ_exp_c ~ parent_educ_c + parent_educ_exp_c,
          data = d, cluster = ~xwaveid),
    error = function(e) { cat("  IV failed:", e$message, "\n"); NULL })
  
  iv_results[[g]] <- list(
    group = group_labels[i], n = n,
    ols_b2 = coef(ols)["educ_exp_c"]*100, ols_se = se(ols)["educ_exp_c"]*100, ols_p = pvalue(ols)["educ_exp_c"],
    fe_b2 = coef(fe)["educ_exp_c"]*100,  fe_se = se(fe)["educ_exp_c"]*100,  fe_p = pvalue(fe)["educ_exp_c"]
  )
  
  if (!is.null(iv)) {
    iv_results[[g]]$iv_b2 <- coef(iv)["fit_educ_exp_c"]*100
    iv_results[[g]]$iv_se <- se(iv)["fit_educ_exp_c"]*100
    iv_results[[g]]$iv_p  <- pvalue(iv)["fit_educ_exp_c"]
    iv_results[[g]]$iv_F  <- tryCatch(fitstat(iv, "ivf")[[1]]$stat, error = function(e) NA)
  }
  
  cat(sprintf("  OLS β₂=%.3f%% FE β₂=%.3f%%", iv_results[[g]]$ols_b2, iv_results[[g]]$fe_b2))
  if (!is.null(iv)) cat(sprintf(" IV β₂=%.3f%% [F=%.0f]", iv_results[[g]]$iv_b2, iv_results[[g]]$iv_F))
  cat("\n")
  
  rm(d, fs_level, fs_inter, ols, fe, iv); gc()
}

###############################################################################
# PART 2: CR TESTS (level + interaction only, mc_B=200)
###############################################################################

cat("\n=== PART 2: CR TESTS (mc_B=200) ===\n")
cat("k=-1 (positive endogeneity), rxu ∈ (0, 0.8)\n")

cr_level_results <- list()
cr_inter_results <- list()

for (i in seq_along(groups)) {
  g <- groups[i]
  d <- wage %>% filter(group_ever == g)
  
  # --- 2A: Level (X=educ, Z=parent_educ) ---
  cat(sprintf("\n%s — Level (N=%d)...\n", group_labels[i], nrow(d)))
  cr_data <- d %>% select(ln_hourly_wage_real, educ_c, parent_educ_c, all_of(H_vars)) %>% drop_na()
  
  cr_level_results[[g]] <- tryCatch({
    iv_cr_test(data = cr_data, X = "educ_c", Y = "ln_hourly_wage_real", H = H_vars,
               Z = "parent_educ_c", n = nrow(cr_data), k = -1, alpha = 0.05,
               seed = 123, rxu_range = c(0, 0.8), bias_mc = TRUE, mc_B = 200)
  }, error = function(e) { cat("  ERROR:", e$message, "\n"); NULL })
  
  if (!is.null(cr_level_results[[g]])) {
    s <- as.data.frame(do.call(rbind, cr_level_results[[g]]))
    cat("  "); print(s[c("plug_in","CI_Bei","p_coverage","Zero_in_CI_Bei","CI_Bei_contains_TI"), , drop=FALSE])
  }
  rm(cr_data); gc()
  
  # --- 2B: Interaction (X=educ×exp, Z=parent_educ×exp) ---
  cat(sprintf("%s — Interaction (N=%d)...\n", group_labels[i], nrow(d)))
  cr_data <- d %>% select(ln_hourly_wage_real, educ_exp_c, parent_educ_exp_c, all_of(H_vars)) %>% drop_na()
  
  cr_inter_results[[g]] <- tryCatch({
    iv_cr_test(data = cr_data, X = "educ_exp_c", Y = "ln_hourly_wage_real", H = H_vars,
               Z = "parent_educ_exp_c", n = nrow(cr_data), k = -1, alpha = 0.05,
               seed = 123, rxu_range = c(0, 0.8), bias_mc = TRUE, mc_B = 200)
  }, error = function(e) { cat("  ERROR:", e$message, "\n"); NULL })
  
  if (!is.null(cr_inter_results[[g]])) {
    s <- as.data.frame(do.call(rbind, cr_inter_results[[g]]))
    cat("  "); print(s[c("plug_in","CI_Bei","p_coverage","Zero_in_CI_Bei","CI_Bei_contains_TI"), , drop=FALSE])
  }
  rm(cr_data, d); gc()
}

###############################################################################
# PART 3: FE-IV
###############################################################################

cat("\n=== PART 3: FE-IV ===\n")

feiv_results <- list()

for (i in seq_along(groups)) {
  g <- groups[i]
  d <- wage %>% filter(group_ever == g) %>% mutate(wave_f = factor(wave))
  
  feiv <- tryCatch(
    feols(ln_hourly_wage_real ~ exper_c + age_sq + married_num | xwaveid + wave_f |
            educ_exp_c ~ parent_educ_exp_c,
          data = d, cluster = ~xwaveid),
    error = function(e) { cat("  FE-IV failed:", group_labels[i], e$message, "\n"); NULL })
  
  if (!is.null(feiv)) {
    fs_F <- tryCatch(fitstat(feiv, "ivf")[[1]]$stat, error = function(e) NA)
    feiv_results[[g]] <- list(
      group = group_labels[i], n = nrow(d),
      b2 = coef(feiv)["fit_educ_exp_c"]*100,
      se = se(feiv)["fit_educ_exp_c"]*100,
      p  = pvalue(feiv)["fit_educ_exp_c"],
      F  = fs_F
    )
    cat(sprintf("  %s: FE-IV β₂=%.3f%% (p=%.4f) [F=%.0f]\n",
                group_labels[i], feiv_results[[g]]$b2, feiv_results[[g]]$p, fs_F))
  }
  rm(d, feiv); gc()
}

###############################################################################
# PART 4: SUMMARY
###############################################################################

cat("\n\n=== SUMMARY TABLE ===\n")
cat(sprintf("%-14s %6s %8s %8s %8s %8s %6s\n", "Group","N","OLS","FE","IV","FE-IV","FS F"))
cat(paste(rep("─",70), collapse=""), "\n")

star <- function(p) {
  if (is.null(p)||is.na(p)) return("")
  if (p<.001) "***" else if (p<.01) "**" else if (p<.05) "*" else if (p<.1) "†" else ""
}

for (i in seq_along(groups)) {
  g <- groups[i]
  r <- iv_results[[g]]
  iv_s  <- if (!is.null(r$iv_b2)) sprintf("%6.3f%s", r$iv_b2, star(r$iv_p)) else "   —"
  fiv_s <- if (!is.null(feiv_results[[g]])) sprintf("%6.3f%s", feiv_results[[g]]$b2, star(feiv_results[[g]]$p)) else "   —"
  f_s   <- if (!is.null(feiv_results[[g]]$F) && !is.na(feiv_results[[g]]$F)) sprintf("%6.0f", feiv_results[[g]]$F) else "   —"
  cat(sprintf("%-14s %6d %6.3f%-2s %6.3f%-2s %8s %8s %6s\n",
              group_labels[i], r$n,
              r$ols_b2, star(r$ols_p), r$fe_b2, star(r$fe_p),
              iv_s, fiv_s, f_s))
}
cat(paste(rep("─",70), collapse=""), "\n")

cat("\n=== CR TEST SUMMARY (interaction β₂) ===\n")
cat(sprintf("%-14s %16s %16s %8s %6s %6s\n", "Group","Ident.Set","CI(Bei)","p(cov)","0∈CI","Cont."))
cat(paste(rep("─",70), collapse=""), "\n")
for (i in seq_along(groups)) {
  g <- groups[i]
  if (!is.null(cr_inter_results[[g]])) {
    s <- as.data.frame(do.call(rbind, cr_inter_results[[g]]))
    cat(sprintf("%-14s %16s %16s %8s %6s %6s\n",
                group_labels[i], s["plug_in","V1"], s["CI_Bei","V1"],
                s["p_coverage","V1"], s["Zero_in_CI_Bei","V1"], s["CI_Bei_contains_TI","V1"]))
  }
}
cat(paste(rep("─",70), collapse=""), "\n")

# Save
all_results <- list(
  first_stage = first_stage_results, iv = iv_results, feiv = feiv_results,
  cr_level = cr_level_results, cr_inter = cr_inter_results
)
saveRDS(all_results, "iv_cr_test_results.rds")
cat("\nSaved: iv_cr_test_results.rds\nDone.\n")

################################################################################
# PART D: COUPLE-LEVEL DML + CAUSAL FOREST
################################################################################

# 0. LOAD DATA AND BUILD COUPLE-STACKED PANEL

cat(strrep("=", 80), "\n")
cat("  COUPLE-LEVEL DML — ICHIMURA (2025) FRAMEWORK\n")
cat(strrep("=", 80), "\n\n")
num_rows    <- format(nrow(panel), big.mark = ",")
num_persons <- format(n_distinct(panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# --- Clean partner_id ---

# --- Build couple panel (same logic as COUPLE_SPECIALIZATION Part B) ---
# Ensure partner_id_clean exists (self-healing)
if (!"partner_id_clean" %in% names(panel)) {
  if (!"partner_id" %in% names(panel)) panel$partner_id <- NA_character_
  panel <- panel %>%
    mutate(partner_id_clean = dplyr::case_when(
      is.na(partner_id)       ~ NA_character_,
      partner_id == ""        ~ NA_character_,
      nchar(partner_id) < 5  ~ NA_character_,
      grepl("^-", partner_id) ~ NA_character_,
      TRUE                    ~ partner_id
    ))
}
p1 <- panel %>%
  filter(!is.na(partner_id_clean)) %>%
  select(person_id, partner_id = partner_id_clean, wave, female, ever_parent,
         group_ever, group_3way_women, ln_hourly_wage_real,
         educ_years, experience_years, hours_worked_clean, employed,
         fulltime, in_wage_sample, married, age, age_sq, state,
         analysis_weight)

p2 <- panel %>%
  select(person_id, wave, female, ever_parent,
         group_ever, ln_hourly_wage_real,
         educ_years, experience_years, hours_worked_clean, employed,
         fulltime, in_wage_sample, married, age, age_sq)

couples_raw <- p1 %>%
  inner_join(p2, by = c("partner_id" = "person_id", "wave" = "wave"),
             suffix = c("_f", "_m")) %>%
  filter(female_f != female_m)  # heterosexual

# Standardize: her = female, him = male
couples <- couples_raw %>%
  mutate(
    her_wage = ifelse(female_f == 1, ln_hourly_wage_real_f, ln_hourly_wage_real_m),
    his_wage = ifelse(female_f == 0, ln_hourly_wage_real_f, ln_hourly_wage_real_m),
    her_educ = ifelse(female_f == 1, educ_years_f, educ_years_m),
    his_educ = ifelse(female_f == 0, educ_years_f, educ_years_m),
    her_exp = ifelse(female_f == 1, experience_years_f, experience_years_m),
    his_exp = ifelse(female_f == 0, experience_years_f, experience_years_m),
    her_hours = ifelse(female_f == 1, hours_worked_clean_f, hours_worked_clean_m),
    his_hours = ifelse(female_f == 0, hours_worked_clean_f, hours_worked_clean_m),
    her_employed = ifelse(female_f == 1, employed_f, employed_m),
    his_employed = ifelse(female_f == 0, employed_f, employed_m),
    her_fulltime = ifelse(female_f == 1, fulltime_f, fulltime_m),
    his_fulltime = ifelse(female_f == 0, fulltime_f, fulltime_m),
    her_age = ifelse(female_f == 1, age_f, age_m),
    his_age = ifelse(female_f == 0, age_f, age_m),
    her_age_sq = ifelse(female_f == 1, age_sq_f, age_sq_m),
    his_age_sq = ifelse(female_f == 0, age_sq_f, age_sq_m),
    her_married = ifelse(female_f == 1, married_f, married_m),
    his_married = ifelse(female_f == 0, married_f, married_m),
    her_in_wage = ifelse(female_f == 1, in_wage_sample_f, in_wage_sample_m),
    his_in_wage = ifelse(female_f == 0, in_wage_sample_f, in_wage_sample_m),
    has_children = as.integer(ever_parent_f == 1 | ever_parent_m == 1),
    couple_id = ifelse(person_id < partner_id,
                       paste0(person_id, "_", partner_id),
                       paste0(partner_id, "_", person_id))
  )

# Dual-earner restriction for wage analysis
dual_earner <- couples %>%
  filter(his_in_wage == 1, her_in_wage == 1,
         !is.na(his_wage), !is.na(her_wage))

num_rows    <- format(nrow(dual_earner), big.mark = ",")
num_persons <- format(n_distinct(dual_earner$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# --- Stack into long format ---
his_data <- dual_earner %>%
  transmute(couple_id, wave, has_children,
            ln_wage = his_wage, educ = his_educ, exp = his_exp,
            hours = his_hours, age_sq = his_age_sq,
            married = his_married, fulltime = his_fulltime,
            is_female = 0L,
            # Partner variables (key for DML — her characteristics as HIS controls)
            partner_educ = her_educ, partner_exp = her_exp,
            partner_hours = her_hours, partner_fulltime = her_fulltime)

her_data <- dual_earner %>%
  transmute(couple_id, wave, has_children,
            ln_wage = her_wage, educ = her_educ, exp = her_exp,
            hours = her_hours, age_sq = her_age_sq,
            married = her_married, fulltime = her_fulltime,
            is_female = 1L,
            partner_educ = his_educ, partner_exp = his_exp,
            partner_hours = his_hours, partner_fulltime = his_fulltime)

stacked <- bind_rows(his_data, her_data) %>%
  mutate(
    educ_c = educ - mean(educ, na.rm = TRUE),
    exp_c = exp - mean(exp, na.rm = TRUE),
    educ_exp_c = educ_c * exp_c,
    person_couple = paste0(couple_id, "_", is_female)
  ) %>%
  filter(complete.cases(.))

cat(sprintf("Stacked obs: %s (his: %s, her: %s)\n",
            format(nrow(stacked), big.mark = ","),
            format(sum(stacked$is_female == 0), big.mark = ","),
            format(sum(stacked$is_female == 1), big.mark = ",")))


# DML HELPER FUNCTIONS

# --- Within-transform by couple (couple-FE equivalent) ---
within_transform_couple <- function(data, vars, id_var = "couple_id") {
  data %>%
    group_by(across(all_of(id_var))) %>%
    mutate(across(all_of(vars), ~ .x - mean(.x, na.rm = TRUE),
                  .names = "{.col}_w")) %>%
    ungroup()
}

# --- DML-PLR wrapper ---
run_dml <- function(data, label, treatment, outcome, controls,
                    ml_method = "ranger", n_folds = 5, n_rep = 3) {
  all_vars <- unique(c(outcome, treatment, controls))
  dat <- data %>%
    dplyr::select(all_of(all_vars)) %>%
    filter(complete.cases(.))
  
  if (nrow(dat) < 300) {
    cat(sprintf("  %-50s  N=%d too small, skipping\n", label, nrow(dat)))
    return(NULL)
  }
  
  dml_data <- DoubleMLData$new(
    as.data.frame(dat),
    y_col = outcome,
    d_cols = treatment,
    x_cols = controls
  )
  
  if (ml_method == "ranger") {
    ml_l <- lrn("regr.ranger", num.trees = 500, min.node.size = 5)
    ml_m <- lrn("regr.ranger", num.trees = 500, min.node.size = 5)
  } else {
    ml_l <- lrn("regr.cv_glmnet", s = "lambda.min", alpha = 1)
    ml_m <- lrn("regr.cv_glmnet", s = "lambda.min", alpha = 1)
  }
  
  dml_plr <- tryCatch({
    m <- DoubleMLPLR$new(dml_data, ml_l, ml_m,
                         n_folds = n_folds, n_rep = n_rep,
                         score = "partialling out")
    m$fit()
    m
  }, error = function(e) {
    cat(sprintf("  %-50s  ERROR: %s\n", label, e$message))
    return(NULL)
  })
  
  if (is.null(dml_plr)) return(NULL)
  
  theta <- dml_plr$coef
  se    <- dml_plr$se
  p     <- dml_plr$pval
  
  cat(sprintf("  %-50s  θ=%+.4f%%%s  SE=%.4f  p=%.4f  N=%d\n",
              label, theta * 100, stars_fn(p), se * 100, p, nrow(dat)))
  
  list(model = dml_plr, theta = theta, se = se, pval = p, n = nrow(dat))
}


# #############################################################################
# PART 1: POOLED DML — β₂ BY GENDER × PARENTHOOD
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §4.2 (Household-level identification): DML-PLR with Random Forest
#   (500 trees). Treatment D = educ_exp_c. Controls W include partner vars.
# Paper P4 test: Within-couple DML gender gap → p = 0.216.
# Sample: Dual-earner stacked → 65,610 obs (Appendix Table).
#   DML by cell: Childless men 10,394 / Fathers 22,411 /
#                Childless women 10,394 / Mothers 22,411.
cat("#  PART 1: POOLED DML-PLR FOR β₂ (stacked couple data)\n")
cat(strrep("#", 80), "\n")

# Controls WITHOUT partner variables (for comparison with individual-level)
controls_own <- c("exp", "hours", "age_sq", "married", "fulltime",
                  "is_female", "has_children", "wave")

# Controls WITH partner variables (key innovation — Becker channel)
controls_partner <- c("exp", "hours", "age_sq", "married", "fulltime",
                      "is_female", "has_children", "wave",
                      "partner_educ", "partner_exp", "partner_hours",
                      "partner_fulltime")


# --- 1A. Overall β₂ on stacked data ---
cat("\n--- 1A. Overall β₂ (all stacked observations) ---\n")

cat("\n  Without partner controls:\n")
dml_all_own <- run_dml(stacked, "All stacked (own controls, RF)",
                       "educ_exp_c", "ln_wage", controls_own, "ranger")

cat("\n  With partner controls:\n")
dml_all_partner <- run_dml(stacked, "All stacked (+ partner controls, RF)",
                           "educ_exp_c", "ln_wage", controls_partner, "ranger")

# LASSO comparison
cat("\n  LASSO comparison:\n")
dml_all_lasso <- run_dml(stacked, "All stacked (own controls, LASSO)",
                         "educ_exp_c", "ln_wage", controls_own, "glmnet")
dml_all_partner_lasso <- run_dml(stacked, "All stacked (+ partner, LASSO)",
                                 "educ_exp_c", "ln_wage", controls_partner, "glmnet")


# --- 1B. β₂ by gender (stacked, with partner controls) ---
cat("\n\n--- 1B. β₂ by gender (within couples, with partner controls) ---\n")

# Controls for gender-specific models (drop is_female)
controls_gender <- c("exp", "hours", "age_sq", "married", "fulltime",
                     "has_children", "wave",
                     "partner_educ", "partner_exp", "partner_hours",
                     "partner_fulltime")

cat("\n  Random Forest:\n")
dml_his <- run_dml(stacked %>% filter(is_female == 0),
                   "His β₂ (RF, + partner controls)",
                   "educ_exp_c", "ln_wage", controls_gender, "ranger")

dml_her <- run_dml(stacked %>% filter(is_female == 1),
                   "Her β₂ (RF, + partner controls)",
                   "educ_exp_c", "ln_wage", controls_gender, "ranger")

# Formal test: his β₂ vs her β₂
if (!is.null(dml_his) && !is.null(dml_her)) {
  z_gender <- (dml_his$theta - dml_her$theta) /
    sqrt(dml_his$se^2 + dml_her$se^2)
  p_gender <- 2 * pnorm(-abs(z_gender))
  cat(sprintf("\n  Gender gap in DML β₂: %.4f%% (z=%.3f, p=%.4f%s)\n",
              (dml_his$theta - dml_her$theta) * 100, z_gender, p_gender,
              stars_fn(p_gender)))
}


# --- 1C. β₂ by gender × parenthood (four cells) ---
cat("\n\n--- 1C. β₂ by gender × parenthood (four cells) ---\n")

# Drop is_female and has_children from controls (they define the cells)
controls_cell <- c("exp", "hours", "age_sq", "married", "fulltime",
                   "wave", "partner_educ", "partner_exp",
                   "partner_hours", "partner_fulltime")

cells <- list(
  "Childless men"    = stacked %>% filter(is_female == 0, has_children == 0),
  "Fathers"          = stacked %>% filter(is_female == 0, has_children == 1),
  "Childless women"  = stacked %>% filter(is_female == 1, has_children == 0),
  "Mothers"          = stacked %>% filter(is_female == 1, has_children == 1)
)

cat("\n  Random Forest:\n")
dml_cells_rf <- list()
for (g in names(cells)) {
  dml_cells_rf[[g]] <- run_dml(cells[[g]], paste0(g, " (RF, + partner)"),
                               "educ_exp_c", "ln_wage", controls_cell, "ranger")
}

cat("\n  LASSO:\n")
dml_cells_lasso <- list()
for (g in names(cells)) {
  dml_cells_lasso[[g]] <- run_dml(cells[[g]], paste0(g, " (LASSO, + partner)"),
                                  "educ_exp_c", "ln_wage", controls_cell, "glmnet")
}

# Formal tests between cells
cat("\n  Formal DML comparisons (RF):\n")
compare_dml <- function(r1, r2, label) {
  if (is.null(r1) || is.null(r2)) return(invisible(NULL))
  z <- (r1$theta - r2$theta) / sqrt(r1$se^2 + r2$se^2)
  p <- 2 * pnorm(-abs(z))
  cat(sprintf("  %-40s  Δ=%+.4f%%  z=%.3f  p=%.4f%s\n",
              label, (r1$theta - r2$theta) * 100, z, p, stars_fn(p)))
}

compare_dml(dml_cells_rf[["Childless men"]], dml_cells_rf[["Fathers"]],
            "Childless men vs Fathers")
compare_dml(dml_cells_rf[["Childless women"]], dml_cells_rf[["Mothers"]],
            "Childless women vs Mothers")
compare_dml(dml_cells_rf[["Childless men"]], dml_cells_rf[["Childless women"]],
            "Childless men vs Childless women")
compare_dml(dml_cells_rf[["Fathers"]], dml_cells_rf[["Mothers"]],
            "Fathers vs Mothers")


# --- 1D. Does adding partner controls CHANGE β₂? ---
cat("\n\n--- 1D. Partner controls impact (Becker channel test) ---\n")

cat("\n  Without partner controls:\n")
dml_his_own <- run_dml(stacked %>% filter(is_female == 0),
                       "His β₂ (RF, own controls only)",
                       "educ_exp_c", "ln_wage",
                       c("exp", "hours", "age_sq", "married", "fulltime",
                         "has_children", "wave"), "ranger")
dml_her_own <- run_dml(stacked %>% filter(is_female == 1),
                       "Her β₂ (RF, own controls only)",
                       "educ_exp_c", "ln_wage",
                       c("exp", "hours", "age_sq", "married", "fulltime",
                         "has_children", "wave"), "ranger")

cat("\n  With partner controls:\n")
cat("  (Already estimated above as dml_his and dml_her)\n")

if (!is.null(dml_his_own) && !is.null(dml_his)) {
  cat(sprintf("\n  His β₂: own=%.4f%%, +partner=%.4f%%, Δ=%+.4f%%\n",
              dml_his_own$theta*100, dml_his$theta*100,
              (dml_his$theta - dml_his_own$theta)*100))
}
if (!is.null(dml_her_own) && !is.null(dml_her)) {
  cat(sprintf("  Her β₂: own=%.4f%%, +partner=%.4f%%, Δ=%+.4f%%\n",
              dml_her_own$theta*100, dml_her$theta*100,
              (dml_her$theta - dml_her_own$theta)*100))
}
cat("\n  If adding partner controls moves β₂:\n")
cat("    → Partner characteristics confound own compounding (Becker)\n")
cat("  If β₂ unchanged:\n")
cat("    → Own compounding is independent of partner (no spillover)\n")


# #############################################################################
# PART 2: WITHIN-COUPLE DML (couple-demeaned, FE equivalent)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §4.2: "within-couple DML specification in which all variables
#   are demeaned by couple". Absorbs household-level heterogeneity.
# Sample: Couples with ≥4 observations in stacked data.
#   Expected: 65,608 stacked obs / 4,001 couples (Appendix Table).
cat("#  PART 2: WITHIN-COUPLE DML-PLR (couple-demeaned)\n")
cat(strrep("#", 80), "\n")

# Within-transform: demean by couple_id (across his/her + waves)
# This absorbs all couple-level heterogeneity (assortative matching,
# household unobservables, neighbourhood effects)

vars_to_demean <- c("ln_wage", "educ_exp_c", "exp", "hours", "age_sq",
                    "married", "fulltime", "partner_exp", "partner_hours",
                    "partner_fulltime")

stacked_w <- stacked %>%
  group_by(couple_id) %>%
  filter(n() >= 4) %>%  # need variation within couple for FE
  ungroup()

cat(sprintf("\n  Couples with 4+ obs: %s (from %s stacked obs)\n",
            format(n_distinct(stacked_w$couple_id), big.mark = ","),
            format(nrow(stacked_w), big.mark = ",")))

stacked_w <- within_transform_couple(stacked_w, vars_to_demean, "couple_id")

# Controls for within-couple DML (demeaned versions)
controls_w <- c("exp_w", "hours_w", "age_sq_w", "married_w", "fulltime_w",
                "is_female", "has_children", "wave")

controls_w_partner <- c("exp_w", "hours_w", "age_sq_w", "married_w",
                        "fulltime_w", "is_female", "has_children", "wave",
                        "partner_exp_w", "partner_hours_w", "partner_fulltime_w")

cat("\n--- 2A. Overall within-couple DML β₂ ---\n")

dml_w_own <- run_dml(stacked_w, "Within-couple (own controls, RF)",
                     "educ_exp_c_w", "ln_wage_w", controls_w, "ranger")

dml_w_partner <- run_dml(stacked_w, "Within-couple (+ partner, RF)",
                         "educ_exp_c_w", "ln_wage_w", controls_w_partner, "ranger")


cat("\n--- 2B. Within-couple DML β₂ by gender ---\n")

controls_w_gender <- c("exp_w", "hours_w", "age_sq_w", "married_w",
                       "fulltime_w", "has_children", "wave",
                       "partner_exp_w", "partner_hours_w", "partner_fulltime_w")

dml_w_his <- run_dml(stacked_w %>% filter(is_female == 0),
                     "His within-couple β₂ (RF, + partner)",
                     "educ_exp_c_w", "ln_wage_w", controls_w_gender, "ranger")

dml_w_her <- run_dml(stacked_w %>% filter(is_female == 1),
                     "Her within-couple β₂ (RF, + partner)",
                     "educ_exp_c_w", "ln_wage_w", controls_w_gender, "ranger")

if (!is.null(dml_w_his) && !is.null(dml_w_her)) {
  z_w <- (dml_w_his$theta - dml_w_her$theta) /
    sqrt(dml_w_his$se^2 + dml_w_her$se^2)
  p_w <- 2 * pnorm(-abs(z_w))
  cat(sprintf("\n  Within-couple gender gap: %.4f%% (z=%.3f, p=%.4f%s)\n",
              (dml_w_his$theta - dml_w_her$theta) * 100, z_w, p_w,
              stars_fn(p_w)))
}


cat("\n--- 2C. Within-couple DML β₂ by gender × parenthood ---\n")

controls_w_cell <- c("exp_w", "hours_w", "age_sq_w", "married_w",
                     "fulltime_w", "wave",
                     "partner_exp_w", "partner_hours_w", "partner_fulltime_w")

w_cells <- list(
  "Childless men (W)"   = stacked_w %>% filter(is_female == 0, has_children == 0),
  "Fathers (W)"         = stacked_w %>% filter(is_female == 0, has_children == 1),
  "Childless women (W)" = stacked_w %>% filter(is_female == 1, has_children == 0),
  "Mothers (W)"         = stacked_w %>% filter(is_female == 1, has_children == 1)
)

dml_w_cells <- list()
for (g in names(w_cells)) {
  dml_w_cells[[g]] <- run_dml(w_cells[[g]], paste0(g, " (RF)"),
                              "educ_exp_c_w", "ln_wage_w",
                              controls_w_cell, "ranger")
}

cat("\n  Within-couple DML comparisons:\n")
compare_dml(dml_w_cells[["Childless men (W)"]], dml_w_cells[["Fathers (W)"]],
            "Childless men vs Fathers (within-couple)")
compare_dml(dml_w_cells[["Childless women (W)"]], dml_w_cells[["Mothers (W)"]],
            "Childless women vs Mothers (within-couple)")


# #############################################################################
# PART 3: CAUSAL FOREST ON COUPLE DATA
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §4.3 (Heterogeneity): Causal forest (2,000 trees) on stacked
#   couple data. "Own experience dominates (81.1%), partner variables
#   collectively scoring 9.1× lower."
# Sample: Stacked couple data, 65,610 obs.
cat("#  PART 3: COUPLE-LEVEL CAUSAL FOREST\n")
cat(strrep("#", 80), "\n")

cat("\n--- 3A. Pooled causal forest with partner covariates ---\n")

cf_data <- stacked %>%
  select(ln_wage, educ_exp_c, exp, hours, age_sq, married, fulltime,
         is_female, has_children, wave,
         partner_educ, partner_exp, partner_hours, partner_fulltime) %>%
  filter(complete.cases(.))

cat(sprintf("  CF data: N=%s\n", format(nrow(cf_data), big.mark = ",")))

# Covariates include PARTNER variables
X_vars <- c("exp", "hours", "age_sq", "married", "fulltime",
            "is_female", "has_children", "wave",
            "partner_educ", "partner_exp", "partner_hours", "partner_fulltime")
X <- as.matrix(cf_data[, X_vars])
Y <- cf_data$ln_wage
W <- cf_data$educ_exp_c  # treatment = education × experience interaction

cat("  Fitting causal forest (2000 trees)...\n")
cf <- tryCatch(
  causal_forest(X, Y, W, num.trees = 2000, min.node.size = 20, honesty = TRUE),
  error = function(e) { cat("  Error:", e$message, "\n"); NULL }
)

if (!is.null(cf)) {
  tau <- predict(cf)$predictions
  cf_data$tau_hat <- tau
  
  # ATE
  ate <- average_treatment_effect(cf)
  cat(sprintf("  Overall ATE: %.4f%% (SE %.4f%%)\n", ate[1]*100, ate[2]*100))
  
  # Calibration test
  cal <- tryCatch(test_calibration(cf), error = function(e) NULL)
  if (!is.null(cal)) {
    cat(sprintf("  Calibration: mean=%.3f (p=%.4f), diff=%.3f (p=%.4f)\n",
                cal[1,1], cal[1,4], cal[2,1], cal[2,4]))
    cat(sprintf("  Heterogeneity: p=%.4f %s\n", cal[2,4],
                ifelse(cal[2,4] < 0.05, "→ HETEROGENEOUS", "→ HOMOGENEOUS")))
  }
  
  # --- Variable importance ---
  cat("\n  Variable importance (higher = more drives heterogeneity):\n")
  vimp <- variable_importance(cf)
  vimp_df <- tibble(variable = X_vars, importance = as.numeric(vimp)) %>%
    arrange(desc(importance))
  for (i in 1:nrow(vimp_df)) {
    marker <- ifelse(grepl("partner", vimp_df$variable[i]), " ← PARTNER", "")
    cat(sprintf("    %-20s  %.4f%s\n",
                vimp_df$variable[i], vimp_df$importance[i], marker))
  }
  
  # KEY TEST: Do partner variables rank high?
  partner_vimp <- vimp_df %>% filter(grepl("partner", variable))
  own_vimp <- vimp_df %>% filter(!grepl("partner", variable))
  cat(sprintf("\n  Mean importance — Own: %.4f, Partner: %.4f, Ratio: %.2f\n",
              mean(own_vimp$importance), mean(partner_vimp$importance),
              mean(own_vimp$importance) / max(mean(partner_vimp$importance), 1e-6)))
  cat("  If partner importance is high → forest discovers Becker spillover\n")
  cat("  If partner importance is low → compounding is individual, not household\n")
  
  
  # --- CATE by group ---
  cat("\n--- 3B. CATE by gender × parenthood ---\n")
  
  cf_data$group <- case_when(
    cf_data$is_female == 0 & cf_data$has_children == 0 ~ "Childless men",
    cf_data$is_female == 0 & cf_data$has_children == 1 ~ "Fathers",
    cf_data$is_female == 1 & cf_data$has_children == 0 ~ "Childless women",
    cf_data$is_female == 1 & cf_data$has_children == 1 ~ "Mothers"
  )
  
  group_cate <- cf_data %>%
    group_by(group) %>%
    summarise(
      N = n(),
      Mean_CATE = mean(tau_hat) * 100,
      SD_CATE = sd(tau_hat) * 100,
      r_exp = cor(tau_hat, exp),
      r_partner_hours = cor(tau_hat, partner_hours),
      .groups = "drop"
    )
  
  cat(sprintf("  %-20s  %6s  %8s  %8s  %8s  %12s\n",
              "Group", "N", "Mean τ%", "SD τ%", "r(τ,exp)", "r(τ,p_hours)"))
  cat(strrep("-", 75), "\n")
  for (i in 1:nrow(group_cate)) {
    g <- group_cate[i,]
    cat(sprintf("  %-20s  %6d  %+.4f  %.4f  %+.4f  %+.4f\n",
                g$group, g$N, g$Mean_CATE, g$SD_CATE, g$r_exp, g$r_partner_hours))
  }
  
  cat("\n  Key: r(τ, partner_hours) = correlation between one's CATE and\n")
  cat("  partner's hours. If negative for men → when she works less, his\n")
  cat("  education benefit INCREASES (Becker specialization in CATE space).\n")
  
  
  # --- CATE-experience correlation with formal test ---
  cat("\n--- 3C. CATE-experience gradient by group (heterogeneity test) ---\n")
  
  for (g in unique(cf_data$group)) {
    sub <- cf_data %>% filter(group == g)
    ct <- cor.test(sub$tau_hat, sub$exp)
    cat(sprintf("  %-20s  r=%.4f  p=%.4f%s  %s\n",
                g, ct$estimate, ct$p.value, stars_fn(ct$p.value),
                ifelse(ct$p.value < 0.05, "COMPOUNDS",
                       ifelse(ct$p.value < 0.10, "WEAK", "FROZEN"))))
  }
  
  # Partner hours correlation test
  cat("\n  CATE × partner_hours (specialization in CATE space):\n")
  for (g in unique(cf_data$group)) {
    sub <- cf_data %>% filter(group == g)
    ct <- cor.test(sub$tau_hat, sub$partner_hours)
    cat(sprintf("  %-20s  r=%.4f  p=%.4f%s\n",
                g, ct$estimate, ct$p.value, stars_fn(ct$p.value)))
  }
}


# #############################################################################
# PART 4: COMPARISON TABLE — LINEAR vs DML
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  PART 4: LINEAR vs DML COMPARISON\n")
cat(strrep("#", 80), "\n\n")

# Linear estimates for comparison (on same stacked data)
cat("  Linear estimates on same stacked sample:\n\n")

linear_results <- list()
for (g in names(cells)) {
  d <- cells[[g]] %>%
    mutate(educ_c2 = educ - mean(educ, na.rm = TRUE),
           exp_c2 = exp - mean(exp, na.rm = TRUE),
           educ_exp_c2 = educ_c2 * exp_c2)
  
  m_ols <- tryCatch(feols(
    ln_wage ~ educ + educ_exp_c2 + exp + hours + age_sq + married +
      fulltime + partner_educ + partner_exp + partner_hours + partner_fulltime | wave,
    data = d, cluster = ~couple_id, notes = FALSE
  ), error = function(e) NULL)
  
  if (!is.null(m_ols) && "educ_exp_c2" %in% names(coef(m_ols))) {
    s <- summary(m_ols)
    b <- coef(m_ols)["educ_exp_c2"]
    p <- s$coeftable["educ_exp_c2", "Pr(>|t|)"]
    linear_results[[g]] <- list(b = b, p = p)
    cat(sprintf("  %-20s  OLS β₂ = %+.4f%%%s\n", g, b*100, stars_fn(p)))
  }
}

# Summary comparison
cat("\n\n  SUMMARY: Linear OLS vs DML-PLR (RF) on couple-stacked data:\n\n")
cat(sprintf("  %-20s  %12s  %12s  %12s\n",
            "Group", "OLS β₂", "DML β₂ (RF)", "DML β₂ (LASSO)"))
cat(strrep("-", 60), "\n")

for (g in names(cells)) {
  ols_b <- if (!is.null(linear_results[[g]])) sprintf("%+.4f%%%s",
                                                      linear_results[[g]]$b * 100, stars_fn(linear_results[[g]]$p)) else "—"
  
  dml_b_rf <- if (!is.null(dml_cells_rf[[g]])) sprintf("%+.4f%%%s",
                                                       dml_cells_rf[[g]]$theta * 100, stars_fn(dml_cells_rf[[g]]$pval)) else "—"
  
  dml_b_lasso <- if (!is.null(dml_cells_lasso[[g]])) sprintf("%+.4f%%%s",
                                                             dml_cells_lasso[[g]]$theta * 100, stars_fn(dml_cells_lasso[[g]]$pval)) else "—"
  
  cat(sprintf("  %-20s  %12s  %12s  %12s\n", g, ols_b, dml_b_rf, dml_b_lasso))
}

cat("\n  INTERPRETATION:\n")
cat("  If DML ≈ OLS → functional form is not driving the pattern\n")
cat("  If DML ≠ OLS → nonlinearity matters, linear model misleading\n")
cat("  If partner controls change β₂ → Becker spillover operates\n")
cat("  If partner controls don't change β₂ → compounding is individual\n")


# #############################################################################
# PART 5: DYNAMIC BECKER TEST — THE THREE PREDICTIONS
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  PART 5: DYNAMIC BECKER — THREE PREDICTIONS\n")
cat(strrep("#", 80), "\n\n")

cat("PREDICTION 1 (Static Becker): Gains from trade in LEVELS\n")
cat("  → Tested in COUPLE_SPECIALIZATION.R B4\n")
cat("  → Δher_hours → Δhis_wage = −0.00094** (p=0.004)\n")
cat("  → CONFIRMED: when she cuts hours, his wage rises\n\n")

cat("PREDICTION 2 (Dynamic Becker): Gains from trade in GROWTH\n")
cat("  → Triple interaction: educ_exp × female × children\n")

# Test with DML: does parenthood penalty differ by gender?
if (!is.null(dml_cells_rf[["Childless men"]]) && !is.null(dml_cells_rf[["Fathers"]]) &&
    !is.null(dml_cells_rf[["Childless women"]]) && !is.null(dml_cells_rf[["Mothers"]])) {
  
  # Fatherhood penalty on β₂
  father_penalty <- dml_cells_rf[["Fathers"]]$theta - dml_cells_rf[["Childless men"]]$theta
  father_se <- sqrt(dml_cells_rf[["Fathers"]]$se^2 + dml_cells_rf[["Childless men"]]$se^2)
  
  # Motherhood penalty on β₂
  mother_penalty <- dml_cells_rf[["Mothers"]]$theta - dml_cells_rf[["Childless women"]]$theta
  mother_se <- sqrt(dml_cells_rf[["Mothers"]]$se^2 + dml_cells_rf[["Childless women"]]$se^2)
  
  # Are the penalties DIFFERENT? (= triple interaction)
  triple <- (father_penalty - mother_penalty)
  triple_se <- sqrt(father_se^2 + mother_se^2)
  z_triple <- triple / triple_se
  p_triple <- 2 * pnorm(-abs(z_triple))
  
  cat(sprintf("  DML fatherhood penalty: %+.4f%% (SE %.4f)\n",
              father_penalty*100, father_se*100))
  cat(sprintf("  DML motherhood penalty: %+.4f%% (SE %.4f)\n",
              mother_penalty*100, mother_se*100))
  cat(sprintf("  DML triple (father − mother penalty): %+.4f%% (z=%.3f, p=%.4f%s)\n",
              triple*100, z_triple, p_triple, stars_fn(p_triple)))
  
  if (p_triple > 0.10) {
    cat("  → CONFIRMED: penalties are SYMMETRIC (Dynamic Becker REJECTED)\n")
    cat("    Parenthood destroys compounding equally for both partners\n")
  } else {
    cat("  → ASYMMETRIC: one partner loses more compounding than the other\n")
  }
}

cat(sprintf("\n  Linear triple interaction (from COUPLE_SPECIALIZATION.R): p=0.975\n"))
cat(sprintf("  DML triple interaction: p=%.4f\n",
            ifelse(exists("p_triple"), p_triple, NA)))
cat("  If both insignificant → symmetric penalty is ROBUST to functional form\n")

cat("\n\nPREDICTION 3 (Permanent scar): Lock-in is irreversible\n")
cat("  → From ABSORBING_MAIN_RESULTS: post-mothers FE β₂ = −0.040%\n")
cat("  → Active vs post-mothers: p = 0.946 (indistinguishable)\n")
cat("  → CONFIRMED: compounding loss persists after children leave\n")


cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  COUPLE-LEVEL DML ANALYSIS COMPLETE\n")
cat(strrep("#", 80), "\n")

################################################################################
# PART E: ROBUSTNESS BATTERY + ALL PUBLICATION FIGURES
################################################################################

# 0. LOAD DATA

cat(strrep("=", 80), "\n")
cat("  ROBUSTNESS BATTERY FOR JOURNAL SUBMISSION\n")
cat(strrep("=", 80), "\n\n")

num_rows    <- format(nrow(panel), big.mark = ",")
num_persons <- format(n_distinct(panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# Ensure numeric variables








# WPI deflators — applied wherever ln_hourly_wage_real needs to be constructed
# from scratch (no-trim panel, panel_notrim). Base = Wave 24 (2024, index 149.6).
# Note: hilda_panel_data.rds already contains ln_hourly_wage_real for the main
# wage sample; wpi_data is only needed when rebuilding wage samples outside
# the standard in_wage_sample flag.

# PART 1: CORE ESTIMATION FUNCTION

# Unified function: estimate β₂ for a given subsample under OLS and FE
# Returns a one-row tibble for stacking into the master table
estimate_beta2 <- function(data, group_var, group_val, label,
                           extra_fe = NULL, weights_col = NULL) {
  d <- data %>%
    filter(.data[[group_var]] == group_val,
           in_wage_sample == 1) %>%
    mutate(
      educ_c = educ_years - mean(educ_years, na.rm = TRUE),
      exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
      educ_exp_c = educ_c * exp_c
    ) %>%
    filter(complete.cases(ln_hourly_wage_real, educ_years, educ_exp_c,
                          experience_years, age_sq, married_num))
  
  if (nrow(d) < 100) {
    return(tibble(label = label, group = group_val,
                  N = nrow(d), N_id = n_distinct(d$person_id),
                  ols_b2 = NA, ols_p = NA, fe_b2 = NA, fe_p = NA))
  }
  
  # Weights
  w <- if (!is.null(weights_col) && weights_col %in% names(d)) {
    wt <- d[[weights_col]]
    wt[is.na(wt) | wt <= 0] <- 1e-6
    wt
  } else NULL
  
  # FE formula
  # FIX: educ_years removed — absorbed by person FE (paper §4.1: "the standalone
  # education level effect is absorbed by individual fixed effects")
  fe_fml <- if (!is.null(extra_fe)) {
    as.formula(paste0("ln_hourly_wage_real ~ educ_exp_c + ",
                      "experience_years + age_sq + married_num | person_id + ",
                      extra_fe))
  } else {
    ln_hourly_wage_real ~ educ_exp_c + experience_years +
      age_sq + married_num | person_id + wave
  }
  
  ols_fml <- if (!is.null(extra_fe)) {
    as.formula(paste0("ln_hourly_wage_real ~ educ_years + educ_exp_c + ",
                      "experience_years + age_sq + married_num | ",
                      extra_fe))
  } else {
    ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
      age_sq + married_num | wave
  }
  
  m_ols <- tryCatch(
    feols(ols_fml, data = d, cluster = ~person_id,
          weights = w, notes = FALSE),
    error = function(e) NULL
  )
  
  m_fe <- tryCatch(
    feols(fe_fml, data = d, cluster = ~person_id,
          weights = w, notes = FALSE),
    error = function(e) NULL
  )
  
  ols_b2 <- if (!is.null(m_ols) && "educ_exp_c" %in% names(coef(m_ols)))
    coef(m_ols)["educ_exp_c"] else NA
  ols_p <- if (!is.null(m_ols) && "educ_exp_c" %in% rownames(summary(m_ols)$coeftable))
    summary(m_ols)$coeftable["educ_exp_c", "Pr(>|t|)"] else NA
  
  fe_b2 <- if (!is.null(m_fe) && "educ_exp_c" %in% names(coef(m_fe)))
    coef(m_fe)["educ_exp_c"] else NA
  fe_p <- if (!is.null(m_fe) && "educ_exp_c" %in% rownames(summary(m_fe)$coeftable))
    summary(m_fe)$coeftable["educ_exp_c", "Pr(>|t|)"] else NA
  
  tibble(label = label, group = group_val,
         N = nrow(d), N_id = n_distinct(d$person_id),
         ols_b2 = ols_b2, ols_p = ols_p,
         fe_b2 = fe_b2, fe_p = fe_p)
}

# Wrapper: run all 4/6 groups for a given sample/spec
run_all_groups <- function(data, label_prefix, groups = "four",
                           extra_fe = NULL, weights_col = NULL) {
  if (groups == "four") {
    grps <- c("childless_men_ever", "fathers_ever",
              "never_mothers", "mothers_ever")
    grp_labels <- c("Childless men", "Fathers",
                    "Never-mothers", "Mothers (ever)")
  } else {
    grps <- c("never_mothers", "active_mothers", "post_mothers")
    grp_labels <- c("Never-mothers", "Active mothers", "Post-mothers")
  }
  
  results <- map2_dfr(grps, grp_labels, function(g, gl) {
    gvar <- if (groups == "four") "group_ever" else "group_3way_women"
    estimate_beta2(data, gvar, g, paste0(label_prefix, ": ", gl),
                   extra_fe = extra_fe, weights_col = weights_col)
  })
  results
}

# Pretty-print a results table
print_results <- function(results, title) {
  cat(sprintf("\n  %s\n", title))
  cat(sprintf("  %-45s  %7s %7s  %10s  %10s\n",
              "Label", "N", "N_id", "OLS β₂", "FE β₂"))
  cat("  ", strrep("-", 85), "\n")
  for (i in 1:nrow(results)) {
    r <- results[i, ]
    ols_str <- if (!is.na(r$ols_b2)) sprintf("%+.4f%%%s",
                                             r$ols_b2 * 100, stars_fn(r$ols_p)) else "—"
    fe_str <- if (!is.na(r$fe_b2)) sprintf("%+.4f%%%s",
                                           r$fe_b2 * 100, stars_fn(r$fe_p)) else "—"
    cat(sprintf("  %-45s  %7s %7s  %10s  %10s\n",
                r$label,
                format(r$N, big.mark = ","),
                format(r$N_id, big.mark = ","),
                ols_str, fe_str))
  }
}

# BASELINE (for comparison)

cat("\n")
cat(strrep("#", 80), "\n")
# Paper §5 (Robustness Analysis), Table 6: Master robustness summary.
# Paper Table 1: Baseline β₂ estimates (absorbing definition).
# Sample: Wage sample (in_wage_sample == 1), ~66,863 obs.
cat("#  BASELINE: Main results (absorbing definition, unweighted)\n")
cat(strrep("#", 80), "\n")

baseline_4 <- run_all_groups(panel, "Baseline", "four")
baseline_3 <- run_all_groups(panel, "Baseline", "three")
print_results(baseline_4, "Baseline: Four groups")
print_results(baseline_3, "Baseline: Three-way women")

master <- bind_rows(
  baseline_4 %>% mutate(test = "Baseline"),
  baseline_3 %>% mutate(test = "Baseline (3-way)")
)


# #############################################################################
# PART 2: WEIGHTING (5.1–5.3)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §5.1 (Weighting): "Three weighting schemes leave results
#   substantively unchanged."
# Samples: §5.1 longitudinal weight subsample → ~17,703 obs / 2,599 persons;
#   §5.2 cross-sectional weighted; §5.3 IPW for attrition.
cat("#  PART 2: WEIGHTING ROBUSTNESS (5.1–5.3)\n")
cat(strrep("#", 80), "\n")

# --- 5.1 Longitudinal weight subsample ---
cat("\n--- 5.1 Longitudinal weight subsample ---\n")
panel_longwt <- panel %>%
  filter(!is.na(longitudinal_weight) & longitudinal_weight > 0)
num_rows    <- format(nrow(panel_longwt), big.mark = ",")
num_persons <- format(n_distinct(panel_longwt$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))
cat(sprintf("  Coverage: %.1f%% of full panel\n",
            100 * nrow(panel_longwt) / nrow(panel)))

r51 <- run_all_groups(panel_longwt, "LongWt subsample", "four")
print_results(r51, "5.1: Longitudinal weight subsample (unweighted)")
master <- bind_rows(master, r51 %>% mutate(test = "5.1 LongWt subsample"))

# --- 5.2 Cross-sectional (hhwtrps) weighted ---
cat("\n--- 5.2 Cross-sectional weighted (analysis_weight) ---\n")
r52 <- run_all_groups(panel, "XS-weighted", "four",
                      weights_col = "analysis_weight")
print_results(r52, "5.2: Cross-sectional weighted")
master <- bind_rows(master, r52 %>% mutate(test = "5.2 XS-weighted"))

# --- 5.3 IPW for attrition ---
cat("\n--- 5.3 IPW for employment attrition ---\n")

# Build IPW: predict P(in_wage_sample) using baseline characteristics
# Use first-wave characteristics for each person
baseline_chars <- panel %>%
  group_by(person_id) %>%
  arrange(wave) %>%
  slice(1) %>%
  ungroup() %>%
  select(person_id, educ_years, age, female, married_num, state)

panel_ipw <- panel %>%
  left_join(baseline_chars %>% rename(bl_educ = educ_years, bl_age = age,
                                      bl_female = female, bl_married = married_num),
            by = "person_id") %>%
  mutate(in_wage_num = as.numeric(in_wage_sample == 1))

# Probit for employment
ipw_model <- tryCatch(
  glm(in_wage_num ~ bl_educ + bl_age + I(bl_age^2) + bl_female + bl_married +
        as.factor(wave),
      data = panel_ipw, family = binomial("probit")),
  error = function(e) NULL
)

if (!is.null(ipw_model)) {
  panel_ipw$p_employed <- predict(ipw_model, type = "response")
  panel_ipw$ipw <- 1 / pmax(panel_ipw$p_employed, 0.05)
  # Normalize
  panel_ipw$ipw <- panel_ipw$ipw / mean(panel_ipw$ipw[panel_ipw$in_wage_sample == 1],
                                        na.rm = TRUE)
  r53 <- run_all_groups(panel_ipw, "IPW-weighted", "four",
                        weights_col = "ipw")
  print_results(r53, "5.3: IPW-weighted (employment attrition)")
  master <- bind_rows(master, r53 %>% mutate(test = "5.3 IPW-weighted"))
} else {
  cat("  IPW model failed\n")
}


# #############################################################################
# PART 3: SAMPLE DEFINITIONS (5.4–5.7)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §5.2 (Sample Definition): Age windows, FT/PT, COVID exclusion.
# Samples: Age 25–54 → ~77,315; Full-time → ~53,696;
#   Part-time → ~20,201 (Appendix Table).
cat("#  PART 3: SAMPLE DEFINITION SENSITIVITY (5.4–5.7)\n")
cat(strrep("#", 80), "\n")

# --- 5.4 Wider age range 25–54 ---
cat("\n--- 5.4 Age 25–54 ---\n")
panel_wide <- panel %>% filter(age >= 25 & age <= 54)
cat(sprintf("  N: %s\n", format(nrow(panel_wide), big.mark = ",")))
r54 <- run_all_groups(panel_wide, "Age 25-54", "four")
print_results(r54, "5.4: Age 25-54")
master <- bind_rows(master, r54 %>% mutate(test = "5.4 Age 25-54"))

# --- 5.5 Narrow age range 35–49 ---
cat("\n--- 5.5 Age 35–49 ---\n")
panel_narrow <- panel %>% filter(age >= 35 & age <= 49)
cat(sprintf("  N: %s\n", format(nrow(panel_narrow), big.mark = ",")))
r55 <- run_all_groups(panel_narrow, "Age 35-49", "four")
print_results(r55, "5.5: Age 35-49 (established careers)")
master <- bind_rows(master, r55 %>% mutate(test = "5.5 Age 35-49"))

# --- 5.6a Full-time only ---
cat("\n--- 5.6a Full-time only ---\n")
panel_ft <- panel %>% filter(fulltime == 1)
cat(sprintf("  N: %s\n", format(nrow(panel_ft), big.mark = ",")))
r56a <- run_all_groups(panel_ft, "Full-time only", "four")
print_results(r56a, "5.6a: Full-time workers only")
master <- bind_rows(master, r56a %>% mutate(test = "5.6a Full-time only"))

# --- 5.6b Part-time only ---
cat("\n--- 5.6b Part-time only ---\n")
panel_pt <- panel %>% filter(fulltime == 0 & employed == 1)
cat(sprintf("  N: %s\n", format(nrow(panel_pt), big.mark = ",")))
r56b <- run_all_groups(panel_pt, "Part-time only", "four")
print_results(r56b, "5.6b: Part-time workers only")
master <- bind_rows(master, r56b %>% mutate(test = "5.6b Part-time only"))

# --- 5.7 Exclude COVID waves 2020–2021 (waves 20–21) ---
cat("\n--- 5.7 Exclude COVID (waves 20–21) ---\n")
panel_nocovid <- panel %>% filter(!(wave %in% c(20, 21)))
cat(sprintf("  N: %s\n", format(nrow(panel_nocovid), big.mark = ",")))
r57 <- run_all_groups(panel_nocovid, "No COVID", "four")
print_results(r57, "5.7: Excluding COVID waves 2020-2021")
master <- bind_rows(master, r57 %>% mutate(test = "5.7 No COVID"))


# #############################################################################
# PART 4: MOTHERHOOD DEFINITION SENSITIVITY (5.8)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §5.3, Table 5 (Definition Sensitivity): Time-varying vs absorbing
#   vs tchad-based. "23.3% of time-varying 'childless' observations are
#   post-mothers."
# Sample: Wage sample, women only for cross-tabulation.
cat("#  PART 4: MOTHERHOOD DEFINITION SENSITIVITY (5.8)\n")
cat(strrep("#", 80), "\n")

# Definition (a): Time-varying (children_under15 > 0)
cat("\n--- Def (a): Time-varying children in household ---\n")
panel_a <- panel %>%
  mutate(group_tv = case_when(
    female == 0 & ever_parent == 0 ~ "childless_men",
    female == 0 & ever_parent == 1 ~ "fathers",
    female == 1 & num_children_under15 > 0 ~ "mothers_current",
    female == 1 & num_children_under15 == 0 ~ "childless_women_current",
    TRUE ~ NA_character_
  ))

r_a <- map_dfr(
  list(c("childless_men", "Childless men"),
       c("fathers", "Fathers"),
       c("childless_women_current", "Childless women (TV)"),
       c("mothers_current", "Mothers (TV)")),
  function(x) estimate_beta2(panel_a, "group_tv", x[1],
                             paste0("Def(a) TV: ", x[2]))
)
print_results(r_a, "Definition (a): Time-varying")
master <- bind_rows(master, r_a %>% mutate(test = "5.8a Time-varying"))

# Definition (b): Absorbing — already the baseline
cat("\n  Definition (b): Absorbing = Baseline (already reported)\n")

# Definition (c): tchad only (total_children_ever_had > 0)
cat("\n--- Def (c): total_children_ever_had > 0 ---\n")
panel_c <- panel %>%
  mutate(group_tchad = case_when(
    female == 0 & (is.na(total_children_ever_had) | total_children_ever_had == 0) ~ "childless_men_tchad",
    female == 0 & total_children_ever_had > 0 ~ "fathers_tchad",
    female == 1 & (is.na(total_children_ever_had) | total_children_ever_had == 0) ~ "childless_women_tchad",
    female == 1 & total_children_ever_had > 0 ~ "mothers_tchad",
    TRUE ~ NA_character_
  ))

r_c <- map_dfr(
  list(c("childless_men_tchad", "Childless men"),
       c("fathers_tchad", "Fathers"),
       c("childless_women_tchad", "Childless women (tchad)"),
       c("mothers_tchad", "Mothers (tchad)")),
  function(x) estimate_beta2(panel_c, "group_tchad", x[1],
                             paste0("Def(c) tchad: ", x[2]))
)
print_results(r_c, "Definition (c): tchad-based")
master <- bind_rows(master, r_c %>% mutate(test = "5.8c tchad-based"))

# --- 6.2 Contamination cross-tab ---
cat("\n--- 6.2 Contamination cross-tab ---\n")
panel %>%
  filter(female == 1, in_wage_sample == 1) %>%
  mutate(
    current = ifelse(num_children_under15 > 0, "Mother (current)",
                     "Childless (current)"),
    ever = ifelse(ever_parent == 1, "Mother (ever)", "Never-mother")
  ) %>%
  count(current, ever) %>%
  pivot_wider(names_from = ever, values_from = n, values_fill = 0) %>%
  print()

cat("\n  Post-mothers contaminating 'childless' under current definition:\n")
contam <- panel %>%
  filter(female == 1, in_wage_sample == 1,
         num_children_under15 == 0, ever_parent == 1) %>%
  nrow()
total_childless_current <- panel %>%
  filter(female == 1, in_wage_sample == 1, num_children_under15 == 0) %>%
  nrow()
cat(sprintf("  %s / %s = %.1f%%\n",
            format(contam, big.mark = ","),
            format(total_childless_current, big.mark = ","),
            100 * contam / total_childless_current))


# #############################################################################
# PART 5: OUTCOME & TRIMMING (5.9–5.10)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §5.4 (Outcome and Trimming): Log weekly earnings; 1/99 trim;
#   no trim. "Results are insensitive to the treatment of wage outliers."
# Samples: Trim 1/99 → ~65,533; No trim → ~68,835 (Appendix Table).
cat("#  PART 5: OUTCOME & TRIMMING (5.9–5.10)\n")
cat(strrep("#", 80), "\n")

# --- 5.9 Weekly earnings instead of hourly wage ---
cat("\n--- 5.9 Weekly earnings ---\n")
panel_weekly <- panel %>%
  filter(!is.na(weekly_earnings) & weekly_earnings > 0) %>%
  mutate(
    ln_weekly = log(weekly_earnings),
    # Overwrite for the estimation function
    ln_hourly_wage_orig = ln_hourly_wage,
    ln_hourly_wage = ln_weekly,
    in_wage_sample = 1L  # all with positive weekly earnings
  )
cat(sprintf("  N with positive weekly earnings: %s\n",
            format(nrow(panel_weekly), big.mark = ",")))
r59 <- run_all_groups(panel_weekly, "Ln(weekly)", "four")
print_results(r59, "5.9: Log weekly earnings")
master <- bind_rows(master, r59 %>% mutate(test = "5.9 Weekly earnings"))

# --- 5.10 Alternative trimming ---
cat("\n--- 5.10 Tighter trimming (1st/99th) ---\n")
panel_trim <- panel %>%
  filter(in_wage_sample == 1) %>%
  group_by(female) %>%
  mutate(
    p01 = quantile(hourly_wage_clean, 0.01, na.rm = TRUE),
    p99 = quantile(hourly_wage_clean, 0.99, na.rm = TRUE),
    in_trim = hourly_wage_clean >= p01 & hourly_wage_clean <= p99
  ) %>%
  ungroup() %>%
  filter(in_trim)

cat(sprintf("  After 1%%/99%% trim: %s obs (dropped %s)\n",
            format(nrow(panel_trim), big.mark = ","),
            format(sum(panel$in_wage_sample == 1, na.rm = TRUE) - nrow(panel_trim),
                   big.mark = ",")))
r510 <- run_all_groups(panel_trim, "Trim 1/99", "four")
print_results(r510, "5.10: 1st/99th percentile trimming")
master <- bind_rows(master, r510 %>% mutate(test = "5.10 Trim 1/99"))

# No trimming at all
cat("\n  No trimming at all:\n")
panel_notrim <- panel %>%
  filter(employed == 1, !is.na(hourly_wage_clean), hourly_wage_clean > 0) %>%
  left_join(wpi_data, by = "wave") %>%
  mutate(ln_hourly_wage_real = log(hourly_wage_clean * deflator),
         in_wage_sample = 1L)
r510b <- run_all_groups(panel_notrim, "No trim", "four")
print_results(r510b, "5.10b: No trimming")
master <- bind_rows(master, r510b %>% mutate(test = "5.10b No trim"))


# #############################################################################
# PART 6: SPECIFICATION SENSITIVITY (5.11–5.14)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §5.5–5.8: Quadratic interaction, Occ×Wave FE, State×Wave FE, CRE.
# Key finding: "occupation-by-wave FE absorbs time-varying occupational
#   sorting. Childless men's β₂ falls 54%."
cat("#  PART 6: SPECIFICATION SENSITIVITY (5.11–5.14)\n")
cat(strrep("#", 80), "\n")

# --- 5.11 Quadratic interaction: educ × exp² ---
cat("\n--- 5.11 Quadratic interaction ---\n")

groups_5 <- list(
  "Childless men" = wage %>% filter(group_ever == "childless_men_ever"),
  "Fathers"       = wage %>% filter(group_ever == "fathers_ever"),
  "Never-mothers" = wage %>% filter(group_ever == "never_mothers"),
  "Mothers (ever)" = wage %>% filter(group_ever == "mothers_ever")
)

cat(sprintf("  %-20s  %10s  %10s  %10s\n",
            "Group", "β₂ (linear)", "β₂ (quad)", "β₃ (exp²)"))
cat("  ", strrep("-", 55), "\n")

for (g in names(groups_5)) {
  d <- groups_5[[g]] %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c,
           educ_exp2_c = educ_c * exp_c^2)
  
  m_q <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + educ_exp2_c +
            experience_years + age_sq + married_num | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL
  )
  
  if (!is.null(m_q)) {
    s <- summary(m_q)$coeftable
    b2 <- if ("educ_exp_c" %in% rownames(s)) s["educ_exp_c", "Estimate"] else NA
    b3 <- if ("educ_exp2_c" %in% rownames(s)) s["educ_exp2_c", "Estimate"] else NA
    p3 <- if ("educ_exp2_c" %in% rownames(s)) s["educ_exp2_c", "Pr(>|t|)"] else NA
    # Linear-only for comparison
    m_l <- tryCatch(
      feols(ln_hourly_wage_real ~ educ_exp_c +
              experience_years + age_sq + married_num | person_id + wave,
            data = d, cluster = ~person_id, notes = FALSE),
      error = function(e) NULL
    )
    b2_lin <- if (!is.null(m_l)) coef(m_l)["educ_exp_c"] else NA
    cat(sprintf("  %-20s  %+.4f%%  %+.4f%%  %+.6f%s\n",
                g, b2_lin * 100, b2 * 100, b3 * 100, stars_fn(p3)))
  }
}

# --- 5.12 Occupation × wave FE ---
cat("\n--- 5.12 Occupation × wave FE ---\n")
panel_occ <- panel %>%
  filter(!is.na(occupation_major), occupation_major != "")
cat(sprintf("  Obs with occupation: %s\n",
            format(sum(panel_occ$in_wage_sample == 1), big.mark = ",")))
r512 <- run_all_groups(panel_occ, "Occ×Wave FE", "four",
                       extra_fe = "occupation_major^wave")
print_results(r512, "5.12: Occupation × Wave FE")
master <- bind_rows(master, r512 %>% mutate(test = "5.12 Occ×Wave FE"))

# --- 5.13 State × wave FE ---
cat("\n--- 5.13 State × wave FE ---\n")
panel_st <- panel %>% filter(!is.na(state), state != "")
r513 <- run_all_groups(panel_st, "State×Wave FE", "four",
                       extra_fe = "state^wave")
print_results(r513, "5.13: State × Wave FE")
master <- bind_rows(master, r513 %>% mutate(test = "5.13 State×Wave FE"))

# --- 5.14 Mundlak CRE ---
cat("\n--- 5.14 Mundlak CRE ---\n")

cre_results <- tibble()
for (g in names(groups_5)) {
  d <- groups_5[[g]] %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c) %>%
    group_by(person_id) %>%
    mutate(
      exp_bar = mean(experience_years, na.rm = TRUE),
      hours_bar = mean(hours_worked_clean, na.rm = TRUE),
      married_bar = mean(married_num, na.rm = TRUE),
      educ_exp_bar = mean(educ_exp_c, na.rm = TRUE)
    ) %>%
    ungroup()
  
  m_cre <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
            age_sq + married_num + exp_bar + married_bar + educ_exp_bar | wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL
  )
  
  if (!is.null(m_cre) && "educ_exp_c" %in% names(coef(m_cre))) {
    s <- summary(m_cre)$coeftable
    b <- s["educ_exp_c", "Estimate"]
    p <- s["educ_exp_c", "Pr(>|t|)"]
    # Mundlak test: is educ_exp_bar significant?
    if ("educ_exp_bar" %in% rownames(s)) {
      bar_b <- s["educ_exp_bar", "Estimate"]
      bar_p <- s["educ_exp_bar", "Pr(>|t|)"]
      cat(sprintf("  %-20s CRE β₂=%+.4f%%%s  Mundlak_bar=%+.4f (p=%.3f%s)\n",
                  g, b*100, stars_fn(p), bar_b*100, bar_p, stars_fn(bar_p)))
    }
    cre_results <- bind_rows(cre_results,
                             tibble(label = paste0("CRE: ", g), group = g,
                                    N = nrow(d), N_id = n_distinct(d$person_id),
                                    ols_b2 = b, ols_p = p, fe_b2 = NA, fe_p = NA,
                                    test = "5.14 Mundlak CRE"))
  }
}
master <- bind_rows(master, cre_results)


# #############################################################################
# PART 6B: HECKMAN SELECTION CORRECTION (paper Table 3, §4.3)
# #############################################################################
# Two-step Heckman correction for employment selection.
# First stage: probit for employment using child-age and care-burden
# exclusion restrictions.
# Second stage: FE wage regression with inverse Mills ratio.

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §4.3, Table 3: "Corrections are negligible (Δ < 0.015 pp),
#   indicating that the 15-percentage-point employment gap between
#   never-mothers and active mothers does not drive the observed hierarchy."
# Sample: Broad panel for probit 1st stage; wage sample for 2nd stage.
cat("#  PART 6B: HECKMAN SELECTION CORRECTION (Table 3)\n")
cat(strrep("#", 80), "\n")

# Exclusion restrictions: child-age variables + care burden + marital status
# These affect employment but should not directly affect hourly wages
# conditional on being employed.

heckman_groups <- list(
  "Childless men"  = list(group_var = "group_ever", group_val = "childless_men_ever"),
  "Fathers (ever)" = list(group_var = "group_ever", group_val = "fathers_ever"),
  "Never-mothers"  = list(group_var = "group_ever", group_val = "never_mothers"),
  "Active mothers"  = list(group_var = "group_3way_women", group_val = "active_mothers"),
  "Post-mothers"    = list(group_var = "group_3way_women", group_val = "post_mothers")
)

heckman_results <- tibble()

for (g_name in names(heckman_groups)) {
  g_info <- heckman_groups[[g_name]]
  
  # Broad sample for selection equation
  d_broad <- panel %>%
    filter(.data[[g_info$group_var]] == g_info$group_val) %>%
    mutate(
      employed_num = as.numeric(employed == 1),
      has_young_child = as.numeric(!is.na(num_children_under15) & num_children_under15 > 0),
      educ_c = educ_years - mean(educ_years, na.rm = TRUE),
      exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
      educ_exp_c = educ_c * exp_c
    ) %>%
    filter(!is.na(educ_years), !is.na(experience_years), !is.na(age_sq))
  
  # First stage: probit for employment
  probit_mod <- tryCatch(
    glm(employed_num ~ educ_years + experience_years + age_sq +
          married_num + has_young_child + as.factor(wave),
        data = d_broad, family = binomial("probit")),
    error = function(e) NULL
  )
  
  if (is.null(probit_mod)) {
    cat(sprintf("  %-20s  Probit FAILED\n", g_name))
    next
  }
  
  # Compute inverse Mills ratio
  d_broad$probit_xb <- predict(probit_mod, type = "link")
  d_broad$imr <- dnorm(d_broad$probit_xb) / pmax(pnorm(d_broad$probit_xb), 1e-6)
  
  # Wage sample with IMR
  
  d_wage <- d_broad %>%
    filter(in_wage_sample == 1, !is.na(ln_hourly_wage_real), !is.na(imr))
  
  if (nrow(d_wage) < 100) {
    cat(sprintf("  %-20s  Too few wage obs: %d\n", g_name, nrow(d_wage)))
    next
  }
  
  # Raw FE (without correction)
  m_raw <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num | person_id + wave,
          data = d_wage, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL
  )
  
  # Corrected FE (with IMR)
  m_corr <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num + imr | person_id + wave,
          data = d_wage, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL
  )
  
  if (!is.null(m_raw) && !is.null(m_corr) &&
      "educ_exp_c" %in% names(coef(m_raw)) &&
      "educ_exp_c" %in% names(coef(m_corr))) {
    
    s_raw  <- summary(m_raw)$coeftable
    s_corr <- summary(m_corr)$coeftable
    
    b_raw  <- s_raw["educ_exp_c", 1]
    b_corr <- s_corr["educ_exp_c", 1]
    imr_b  <- s_corr["imr", 1]
    imr_p  <- s_corr["imr", 4]
    
    cat(sprintf("  %-20s  FE raw=%+.3f%%  FE corr=%+.3f%%  Δ=%+.3f  IMR=%+.3f (p=%.3f)\n",
                g_name, b_raw*100, b_corr*100, (b_corr - b_raw)*100,
                imr_b, imr_p))
    
    heckman_results <- bind_rows(heckman_results,
                                 tibble(group = g_name, fe_raw = b_raw*100, fe_corrected = b_corr*100,
                                        delta = (b_corr - b_raw)*100, imr_coef = imr_b, imr_p = imr_p))
  }
}

if (nrow(heckman_results) > 0) {
  cat("\n  Heckman Summary (Table 3):\n")
  cat(sprintf("  %-20s  %8s  %8s  %8s  %8s  %8s\n",
              "Group", "FE raw", "FE corr", "Δ", "IMR", "IMR p"))
  cat("  ", strrep("-", 62), "\n")
  for (i in 1:nrow(heckman_results)) {
    r <- heckman_results[i, ]
    cat(sprintf("  %-20s  %+.3f%%  %+.3f%%  %+.3f  %+.3f  %.3f%s\n",
                r$group, r$fe_raw, r$fe_corrected, r$delta,
                r$imr_coef, r$imr_p, stars_fn(r$imr_p)))
  }
}

cat("\n  Note: Corrections are expected to be negligible (Δ < 0.015 pp per paper)\n")


# #############################################################################
# PART 7: OSTER BOUNDS (from HILDA_Oster_bounds.R)
# #############################################################################
# Specification (matches HILDA_Oster_bounds.R exactly):
#   - Group-specific mean-centring (matches Table 1 / Tab main_beta2)
#   - Restricted model  : OLS with educ_years + educ_exp_c + experience_years
#   - Full model        : OLS + age_sq + married_num + wave FE
#   - Causal benchmark  : Individual + wave FE (same as Table 1)
#   - R²_max            : min(1, 1.3 × R²_full)  [Oster 2019 convention]
#
# Oster formula (Oster 2019, eq. 5):
#   Π = (β_restricted − β_full) · (R²_max − R²_full) / (R²_full − R²_restricted)
#   δ = (β_full − β_FE) / Π
#   β* (δ=1) = β_full - Π   [identified set endpoint under equal selection]
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §5.9, Table 7: Oster (2019) selection bounds.
#   "For childless men (δ = −38.14) and never-mothers (δ = +265.89),
#   unobservables would need to be at least 38 times more important."
# Sample: Wage sample by group, with group-specific centering.
#   Expected per group: CM ~13,668 / F ~17,989 / NM ~13,713 / M ~18,324.
cat("#  PART 7: OSTER BOUNDS (from HILDA_Oster_bounds.R)\n")
cat(strrep("#", 80), "\n")

compute_oster <- function(data, group_label,
                          r2_max_scalar = 1.3,
                          verbose = TRUE) {
  
  # Group-specific centering (MATCHES Table 1)
  d <- data %>%
    filter(in_wage_sample == 1) %>%
    mutate(
      educ_c     = educ_years      - mean(educ_years,      na.rm = TRUE),
      exp_c      = experience_years - mean(experience_years, na.rm = TRUE),
      educ_exp_c = educ_c * exp_c
    ) %>%
    filter(complete.cases(ln_hourly_wage_real, educ_years, educ_exp_c,
                          experience_years, age_sq, married_num))
  
  N    <- nrow(d)
  N_id <- n_distinct(d$person_id)
  
  # Model 1: Restricted OLS (no controls)
  m_r <- tryCatch(
    lm(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years,
       data = d),
    error = function(e) NULL)
  
  # Model 2: Full OLS (controls + wave FE)
  m_f <- tryCatch(
    lm(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
         age_sq + married_num + as.factor(wave),
       data = d),
    error = function(e) NULL)
  
  # Model 3: Individual + wave FE (causal benchmark = Table 1)
  m_fe <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  
  if (is.null(m_r) || is.null(m_f) || is.null(m_fe)) {
    warning(sprintf("Model failed for: %s", group_label))
    return(NULL)
  }
  
  b_r   <- coef(m_r)["educ_exp_c"]
  b_f   <- coef(m_f)["educ_exp_c"]
  
  fe_ct <- summary(m_fe)$coeftable
  b_fe  <- fe_ct["educ_exp_c", "Estimate"]
  se_fe <- fe_ct["educ_exp_c", "Std. Error"]
  p_fe  <- fe_ct["educ_exp_c", "Pr(>|t|)"]
  
  r2_r   <- summary(m_r)$r.squared
  r2_f   <- summary(m_f)$r.squared
  r2_max <- min(1, r2_max_scalar * r2_f)
  
  # Robust SE for full OLS β₂
  ct_f <- tryCatch({
    coeftest(m_f, vcov = vcovHC(m_f, "HC1"))["educ_exp_c", ]
  }, error = function(e) NULL)
  se_f <- if (!is.null(ct_f)) ct_f["Std. Error"] else NA
  p_f  <- if (!is.null(ct_f)) ct_f["Pr(>|t|)"]  else NA
  
  # Oster δ
  r2_gap <- r2_f - r2_r
  Pi     <- if (abs(r2_gap) > 1e-8) {
    (b_r - b_f) * (r2_max - r2_f) / r2_gap
  } else NA
  delta  <- if (!is.na(Pi) && abs(Pi) > 1e-8) (b_f - b_fe) / Pi else NA
  
  # β* when δ = 1 (equal selection)
  beta_star <- if (!is.na(Pi)) b_f - Pi else NA
  
  if (verbose) {
    cat(sprintf("  %-20s  N=%s (%s id)\n",
                group_label, format(N, big.mark = ","), format(N_id, big.mark = ",")))
    cat(sprintf("    Restricted OLS β₂ = %+.4f%%\n", b_r * 100))
    cat(sprintf("    Full OLS       β₂ = %+.4f%%%s  (R²=%.4f)\n",
                b_f * 100, stars_fn(p_f), r2_f))
    cat(sprintf("    Individual FE  β₂ = %+.4f%%%s  (R²_max=%.4f)\n",
                b_fe * 100, stars_fn(p_fe), r2_max))
    cat(sprintf("    β* (δ=1 equal sel.) = %+.4f%%\n",
                if (!is.na(beta_star)) beta_star * 100 else NA))
    cat(sprintf("    Oster δ = %+.2f\n", if (!is.na(delta)) delta else NA))
    
    if (!is.na(delta)) {
      if (abs(delta) > 1) {
        direction <- if (delta < 0) "opposite direction to" else "same direction as"
        cat(sprintf(
          "    → |δ|=%.2f > 1: unobservables %.1f× MORE important (%s observables). ROBUST.\n",
          abs(delta), abs(delta), direction))
      } else {
        cat(sprintf(
          "    → |δ|=%.2f < 1: selection could plausibly explain gap. INTERPRET WITH CAUTION.\n",
          abs(delta)))
      }
      if (delta < 0) {
        cat("    → δ < 0: FE > full OLS; selection must work AGAINST observables.\n")
      }
    }
    cat("\n")
  }
  
  tibble(
    group       = group_label,
    N           = N,
    N_id        = N_id,
    b_restricted = b_r   * 100,
    b_full_ols  = b_f   * 100,
    se_full_ols = se_f  * 100,
    p_full_ols  = p_f,
    b_fe        = b_fe  * 100,
    se_fe       = se_fe * 100,
    p_fe        = p_fe,
    r2_restricted = r2_r,
    r2_full     = r2_f,
    r2_max      = r2_max,
    beta_star   = if (!is.na(beta_star)) beta_star * 100 else NA_real_,
    delta       = delta,
    robust      = if (!is.na(delta)) abs(delta) > 1 else NA
  )
}

# --- Run for all four groups ---

cat(strrep("=", 70), "\n")
# Paper §5.9, Table 7. R²_max = min(1, 1.3 × R²_full) [Oster convention].
cat("  OSTER (2019) SELECTION BOUNDS FOR β₂\n")
cat("  Specification: group-specific centering (matches Table 1)\n")
cat("  R²_max = min(1, 1.3 × R²_full)  [Oster 2019 convention]\n")
cat(strrep("=", 70), "\n\n")

oster_groups <- list(
  "Childless men"  = wage %>% filter(group_ever == "childless_men_ever"),
  "Fathers"        = wage %>% filter(group_ever == "fathers_ever"),
  "Never-mothers"  = wage %>% filter(group_ever == "never_mothers"),
  "Mothers (ever)" = wage %>% filter(group_ever == "mothers_ever")
)

oster_results <- map_dfr(names(oster_groups), function(g) {
  compute_oster(oster_groups[[g]], g, verbose = TRUE)
})

# --- Summary table ---

cat(strrep("=", 70), "\n")
cat("  OSTER SUMMARY TABLE\n")
cat(strrep("=", 70), "\n\n")

cat(sprintf("  %-20s  %8s  %8s  %8s  %8s  %8s  %7s\n",
            "Group", "OLS(R)", "OLS(F)", "FE β₂", "β*(δ=1)", "R²_full", "δ"))
cat("  ", strrep("-", 72), "\n")

for (i in seq_len(nrow(oster_results))) {
  r <- oster_results[i, ]
  cat(sprintf("  %-20s  %+.3f%%  %+.3f%%%s  %+.3f%%%s  %+.3f%%  %.4f  %+.2f\n",
              r$group,
              r$b_restricted,
              r$b_full_ols, stars_fn(r$p_full_ols),
              r$b_fe, stars_fn(r$p_fe),
              if (!is.na(r$beta_star)) r$beta_star else NA_real_,
              r$r2_full,
              if (!is.na(r$delta)) r$delta else NA_real_))
}

cat("\n  OLS(R) = restricted (educ, educ×exp, exp only)\n")
cat("  OLS(F) = full OLS (+ controls + wave FE)\n")
cat("  FE β₂  = individual + wave FE (causal benchmark)\n")
cat("  β*(δ=1) = Oster bound under equal selection\n")
cat("  δ      = selection needed to explain OLS(F)→FE gap\n\n")

# --- Sensitivity: alternative R²_max scalars ---

cat(strrep("-", 70), "\n")
cat("  SENSITIVITY: Oster δ under alternative R²_max scalars\n")
cat(strrep("-", 70), "\n\n")

cat(sprintf("  %-20s  %8s  %8s  %8s\n",
            "Group", "δ(×1.0)", "δ(×1.3)", "δ(×2.0)"))
cat("  ", strrep("-", 50), "\n")

for (g in names(oster_groups)) {
  row <- list()
  for (sc in c(1.0, 1.3, 2.0)) {
    r <- compute_oster(oster_groups[[g]], g, r2_max_scalar = sc, verbose = FALSE)
    row[[as.character(sc)]] <- if (!is.null(r)) r$delta else NA
  }
  cat(sprintf("  %-20s  %+8.2f  %+8.2f  %+8.2f\n",
              g,
              if (!is.na(row[["1"]])) row[["1"]] else NA,
              if (!is.na(row[["1.3"]])) row[["1.3"]] else NA,
              if (!is.na(row[["2"]])) row[["2"]] else NA))
}

cat("\n  Note: R²_max = min(1, scalar × R²_full).\n")
cat("  Oster (2019) recommends scalar=1.3. Results are sign-stable across\n")
cat("  all scalars for groups where |δ| >> 1.\n\n")

# --- Identified sets [β*, b_full] for δ ∈ {0.5, 1.0, 2.0} ---

cat(strrep("-", 70), "\n")
cat("  IDENTIFIED SETS: β* at alternative δ values\n")
cat(strrep("-", 70), "\n\n")

cat(sprintf("  %-20s  %8s  %10s  %10s  %10s\n",
            "Group", "FE β₂", "β*(δ=0.5)", "β*(δ=1.0)", "β*(δ=2.0)"))
cat("  ", strrep("-", 65), "\n")

oster_group_key <- c(
  "Childless men"  = "childless_men_ever",
  "Fathers"        = "fathers_ever",
  "Never-mothers"  = "never_mothers",
  "Mothers (ever)" = "mothers_ever"
)

for (i in seq_len(nrow(oster_results))) {
  r  <- oster_results[i, ]
  dd <- wage %>%
    filter(group_ever == oster_group_key[r$group], in_wage_sample == 1) %>%
    mutate(
      educ_c     = educ_years       - mean(educ_years,       na.rm = TRUE),
      exp_c      = experience_years - mean(experience_years, na.rm = TRUE),
      educ_exp_c = educ_c * exp_c
    ) %>%
    filter(complete.cases(ln_hourly_wage_real, educ_years, educ_exp_c,
                          experience_years, age_sq, married_num))
  
  m_r_i  <- lm(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years, data = dd)
  m_f_i  <- lm(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
                 age_sq + married_num + as.factor(wave), data = dd)
  b_r_i  <- coef(m_r_i)["educ_exp_c"]
  b_f_i  <- coef(m_f_i)["educ_exp_c"]
  r2_r_i <- summary(m_r_i)$r.squared
  r2_f_i <- summary(m_f_i)$r.squared
  r2_mx  <- min(1, 1.3 * r2_f_i)
  Pi_i   <- (b_r_i - b_f_i) * (r2_mx - r2_f_i) / max(r2_f_i - r2_r_i, 1e-8)
  bstar  <- function(delta) (b_f_i - delta * Pi_i) * 100
  
  cat(sprintf("  %-20s  %+.3f%%   %+.3f%%    %+.3f%%    %+.3f%%\n",
              r$group, r$b_fe,
              bstar(0.5), bstar(1.0), bstar(2.0)))
}

cat("\n  β*(δ=1.0) is the standard Oster bound.\n")
cat("  If β*(δ=1.0) > 0 for childless groups → compounding is robust even\n")
cat("  under equal selection on unobservables.\n\n")

# --- LaTeX table (paste into paper) ---

cat(strrep("=", 70), "\n")
cat("  LaTeX TABLE (paste into paper)\n")
cat(strrep("=", 70), "\n\n")

cat("\\begin{tabular}{lcccccc}\n")
cat("\\toprule\n")
cat(sprintf("%-22s & %s & %s & %s & %s & %s & %s \\\\\n",
            "Group",
            "OLS(F) $\\hat{\\beta}_2$",
            "FE $\\hat{\\beta}_2$",
            "$\\beta^*(\\delta=1)$",
            "$R^2_{\\text{full}}$",
            "$R^2_{\\text{max}}$",
            "$\\delta$"))
cat("\\midrule\n")
for (i in seq_len(nrow(oster_results))) {
  r <- oster_results[i, ]
  cat(sprintf("%-22s & %+.3f\\%% & %+.3f\\%%%s & %+.3f\\%% & %.4f & %.4f & %+.2f \\\\\n",
              r$group,
              r$b_full_ols,
              r$b_fe, stars_fn(r$p_fe),
              if (!is.na(r$beta_star)) r$beta_star else NA_real_,
              r$r2_full,
              r$r2_max,
              if (!is.na(r$delta)) r$delta else NA_real_))
}
cat("\\bottomrule\n")
cat("\\end{tabular}\n\n")
cat("% OLS(F): full OLS with controls + wave FE.\n")
cat("% FE: individual + wave FE (causal benchmark).\n")
cat("% beta*(delta=1): Oster bound under equal selection.\n")
cat("% delta < 0 for childless groups: FE > OLS, selection must work against observables.\n\n")

# --- Save Oster results ---
saveRDS(oster_results, file.path(outdir, "oster_bounds.rds"))
write.csv(oster_results, file.path(outdir, "oster_bounds.csv"), row.names = FALSE)
cat(sprintf("  \u2713 Saved: %s\n", file.path(outdir, "oster_bounds.csv")))


# #############################################################################
# PART 8: AGE AT FIRST BIRTH HETEROGENEITY (3.1–3.3)
# Memory-efficient: pre-demean by person instead of feols person_id FE
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper §5.11, Figure 5: AFB gradient. "Early (<25): −0.002%;
#   Mid (25–31): +0.081%; Late (32+): +0.128%"
# Sample: Ever-mothers in wage sample with non-missing AFB.
#   Expected: Early ~5,170 / Mid ~8,420 / Late ~4,506.
cat("#  PART 8: AGE AT FIRST BIRTH HETEROGENEITY (3.1–3.3)\n")
cat(strrep("#", 80), "\n")

# Free memory from earlier parts
gc(verbose = FALSE)

mothers <- panel %>%
  filter(in_wage_sample == 1, group_ever == "mothers_ever",
         !is.na(approx_age_at_first_birth)) %>%
  select(person_id, wave, ln_hourly_wage_real, educ_years, experience_years,
         age_sq, married_num, approx_age_at_first_birth) %>%
  mutate(afb_group = case_when(
    approx_age_at_first_birth < 25 ~ "Early (<25)",
    approx_age_at_first_birth < 32 ~ "Mid (25-31)",
    TRUE ~ "Late (32+)"
  ))

num_rows    <- format(nrow(mothers), big.mark = ",")
num_persons <- format(n_distinct(mothers$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

cat("\n  Age at first birth distribution:\n")
mothers %>%
  group_by(afb_group) %>%
  summarise(N = n(), N_id = n_distinct(person_id),
            mean_afb = mean(approx_age_at_first_birth),
            mean_educ = mean(educ_years, na.rm = TRUE),
            .groups = "drop") %>%
  print()

# BUG FIX: compute centering reference means from the FULL mothers sample
# (not within each AFB sub-group). Sub-group centering absorbs the mean
# shift introduced by the experience fix, making estimates invariant to the
# dataset update. Using a shared reference mean correctly propagates any
# individual-specific corrections into educ_exp_c.
educ_mean_ref <- mean(mothers$educ_years,      na.rm = TRUE)
exp_mean_ref  <- mean(mothers$experience_years, na.rm = TRUE)

# Helper: within-person demean (absorbs person FE without building sparse matrix)
demean_by <- function(x, id) {
  gm <- ave(x, id, FUN = function(v) mean(v, na.rm = TRUE))
  x - gm
}

r8 <- map_dfr(c("Early (<25)", "Mid (25-31)", "Late (32+)"), function(afb) {
  d <- mothers %>%
    filter(afb_group == afb) %>%
    mutate(
      # FIX: center on full mothers reference means, not sub-group means
      educ_c     = educ_years      - educ_mean_ref,
      exp_c      = experience_years - exp_mean_ref,
      educ_exp_c = educ_c * exp_c
    )
  
  # Pre-demean all variables by person_id (equivalent to person FE)
  d <- d %>%
    mutate(across(c(ln_hourly_wage_real, educ_years, educ_exp_c, experience_years,
                    age_sq, married_num),
                  ~ demean_by(.x, person_id),
                  .names = "dm_{.col}"))
  
  # Wave dummies on demeaned data (equivalent to feols ... | person_id + wave)
  m_fe <- tryCatch(
    lm(dm_ln_hourly_wage_real ~ dm_educ_years + dm_educ_exp_c + dm_experience_years +
         dm_age_sq + dm_married_num + factor(wave),
       data = d),
    error = function(e) NULL
  )
  
  b <- if (!is.null(m_fe) && "dm_educ_exp_c" %in% names(coef(m_fe)))
    coef(m_fe)["dm_educ_exp_c"] else NA
  
  # Cluster-robust SE by person_id
  p <- tryCatch({
    vc <- sandwich::vcovCL(m_fe, cluster = d$person_id)
    se <- sqrt(vc["dm_educ_exp_c", "dm_educ_exp_c"])
    2 * pt(abs(b / se), df = n_distinct(d$person_id) - 1, lower.tail = FALSE)
  }, error = function(e) NA)
  
  cat(sprintf("  %-15s  FE β₂ = %+.4f%%%s  N=%s\n",
              afb, b*100, stars_fn(p),
              format(nrow(d), big.mark = ",")))
  
  tibble(label = paste0("AFB: ", afb), group = afb,
         N = nrow(d), N_id = n_distinct(d$person_id),
         ols_b2 = NA, ols_p = NA, fe_b2 = b, fe_p = p)
})
master <- bind_rows(master, r8 %>% mutate(test = "8. Age at first birth"))
rm(mothers); gc(verbose = FALSE)


# #############################################################################
# PART 9: WAVE-BY-WAVE β₂ (3.24–3.26)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
# Paper Appendix Figure A1: "β₂ hierarchy is stable across waves."
# Sample: Wage sample, by wave. Per wave ~1,300–2,000 per group.
cat("#  PART 9: WAVE-BY-WAVE β₂ WITH ABSORBING DEFINITION (3.24–3.26)\n")
cat(strrep("#", 80), "\n")

wave_results <- tibble()
for (w in 15:24) {
  w_data <- panel %>%
    filter(wave == w, in_wage_sample == 1)
  
  for (g in c("childless_men_ever", "fathers_ever",
              "never_mothers", "mothers_ever")) {
    d <- w_data %>%
      filter(group_ever == g) %>%
      mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
             exp_c = experience_years - mean(experience_years, na.rm = TRUE),
             educ_exp_c = educ_c * exp_c)
    
    m <- tryCatch(
      lm(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
           age_sq + married_num, data = d),
      error = function(e) NULL
    )
    
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      ct <- coeftest(m, vcov = vcovHC(m, type = "HC1"))
      b <- ct["educ_exp_c", "Estimate"]
      se <- ct["educ_exp_c", "Std. Error"]
      p <- ct["educ_exp_c", "Pr(>|t|)"]
      wave_results <- bind_rows(wave_results,
                                tibble(wave = w, year = 2000 + w, group = g,
                                       N = nrow(d), beta2 = b, se = se, pval = p))
    }
  }
}

# Print
cat("\n  Wave-by-wave OLS β₂ (absorbing groups):\n\n")
cat(sprintf("  %4s  %-25s  %7s  %10s  %6s\n",
            "Wave", "Group", "N", "β₂ × 100", "p"))
cat("  ", strrep("-", 60), "\n")
for (i in 1:nrow(wave_results)) {
  r <- wave_results[i,]
  cat(sprintf("  %4d  %-25s  %7d  %+.4f%%%s  %.3f\n",
              r$wave, r$group, r$N, r$beta2*100, stars_fn(r$pval), r$pval))
}


# #############################################################################
# PART 10: MASTER SUMMARY TABLE
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  PART 10: MASTER ROBUSTNESS SUMMARY\n")
cat(strrep("#", 80), "\n\n")

# Focus on key groups: childless men and never-mothers (cleanest comparison)
summary_tab <- master %>%
  filter(grepl("Childless men|Never-mothers", label)) %>%
  select(test, label, N, ols_b2, ols_p, fe_b2, fe_p)

cat("  CHILDLESS MEN — β₂ across specifications:\n\n")
cm <- master %>% filter(grepl("Childless men", label))
cat(sprintf("  %-35s  %7s  %10s  %10s\n", "Test", "N", "OLS β₂", "FE β₂"))
cat("  ", strrep("-", 65), "\n")
for (i in 1:nrow(cm)) {
  r <- cm[i,]
  ols_str <- if (!is.na(r$ols_b2)) sprintf("%+.4f%%%s", r$ols_b2*100, stars_fn(r$ols_p)) else "—"
  fe_str <- if (!is.na(r$fe_b2)) sprintf("%+.4f%%%s", r$fe_b2*100, stars_fn(r$fe_p)) else "—"
  cat(sprintf("  %-35s  %7s  %10s  %10s\n",
              r$test, format(r$N, big.mark = ","), ols_str, fe_str))
}

cat("\n\n  NEVER-MOTHERS — β₂ across specifications:\n\n")
nm <- master %>% filter(grepl("Never-mothers", label))
cat(sprintf("  %-35s  %7s  %10s  %10s\n", "Test", "N", "OLS β₂", "FE β₂"))
cat("  ", strrep("-", 65), "\n")
for (i in 1:nrow(nm)) {
  r <- nm[i,]
  ols_str <- if (!is.na(r$ols_b2)) sprintf("%+.4f%%%s", r$ols_b2*100, stars_fn(r$ols_p)) else "—"
  fe_str <- if (!is.na(r$fe_b2)) sprintf("%+.4f%%%s", r$fe_b2*100, stars_fn(r$fe_p)) else "—"
  cat(sprintf("  %-35s  %7s  %10s  %10s\n",
              r$test, format(r$N, big.mark = ","), ols_str, fe_str))
}

# Save master table
saveRDS(master, "robustness_master.rds")
write_csv(master, "robustness_master.csv")

cat("\n\n  Saved: robustness_master.rds / .csv\n")

# Save wave-by-wave results
saveRDS(wave_results, "wave_by_wave_beta2.rds")
write_csv(wave_results, "wave_by_wave_beta2.csv")

cat("  Saved: wave_by_wave_beta2.rds / .csv\n")

cat("\n")
cat(strrep("#", 80), "\n")
cat("#  ROBUSTNESS BATTERY COMPLETE\n")
cat("#  Total specifications: ", nrow(master), "\n")
cat(strrep("#", 80), "\n")




# PAPER_FIGURES.R
# All publication-quality figures for journal submission
#
# Self-contained: reads hilda_panel_data.rds, computes everything internally.
#
# OUTPUT (8 figures, PDF + PNG):
#   Fig 1: Wave-by-wave β₂ by group
#   Fig 2: Event study — β₂ around first birth
#   Fig 3: Employment / FT / hours around birth
#   Fig 4: Three-way women coefficient plot (OLS vs FE)
#   Fig 5: Employment rates by group across waves
#   Fig 6: Robustness forest plot
#   Fig 7: Age-at-first-birth gradient
#   Fig 8: Composition drift (education + experience over time)
#
# Requires: tidyverse, fixest, sandwich, lmtest, patchwork



# LOAD DATA

cat(strrep("=", 70), "\n")
cat("  PAPER FIGURES\n")
cat(strrep("=", 70), "\n\n")


# WPI deflators available for no-trim panel rebuild


num_rows    <- format(nrow(panel), big.mark = ",")
num_persons <- format(n_distinct(panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))
num_rows    <- format(nrow(wage), big.mark = ",")
num_persons <- format(n_distinct(wage$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# Group label helper


# #############################################################################
# FIGURE 1: WAVE-BY-WAVE β₂ BY GROUP
# #############################################################################

# Paper Appendix Figure A1 (fig8_wave_by_wave_beta2.pdf)
# Sample: Wage sample, rolling OLS by wave and group.
cat("--- Figure 1: Wave-by-wave \u03b2\u2082 ---\n")

wbw <- tibble()
for (w in 15:24) {
  for (g in c("childless_men_ever", "fathers_ever",
              "never_mothers", "mothers_ever")) {
    d <- wage %>%
      filter(wave == w, group_ever == g) %>%
      mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
             exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
             educ_exp_c = educ_c * exp_c)
    
    if (nrow(d) < 30) next
    
    m <- tryCatch(
      lm(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
           age_sq + married_num, data = d),
      error = function(e) NULL)
    
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      ct <- coeftest(m, vcov = vcovHC(m, "HC1"))
      wbw <- bind_rows(wbw,
                       tibble(wave = w, year = 2000 + w, group = g,
                              beta2 = ct["educ_exp_c", 1], se = ct["educ_exp_c", 2]))
    }
  }
}
wbw$group_label <- factor(label_group(wbw$group),
                          levels = c("Childless men", "Fathers", "Never-mothers", "Mothers (ever)"))

fig1 <- ggplot(wbw, aes(x = year, y = beta2 * 100,
                        colour = group_label, fill = group_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_ribbon(aes(ymin = (beta2 - 1.96*se)*100,
                  ymax = (beta2 + 1.96*se)*100), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = pal4) +
  scale_fill_manual(values = pal4) +
  scale_x_continuous(breaks = 2015:2024) +
  labs(title = expression(paste("Education\u2013Experience Compounding (",
                                beta[2], ") by Year and Group")),
       subtitle = NULL,
       x = NULL, y = expression(hat(beta)[2] %*% 100),
       caption = "Source: HILDA Waves 15\u201324, ages 30\u201349.") +
  theme_paper +
  theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1),
        legend.position = c(0.5, 0.92),
        legend.direction = "horizontal",
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 5.5))

ggsave( "fig1_wave_by_wave_beta2.pdf", fig1, width = 13/2.54, height = 10/2.54, units = "in")
ggsave( "fig1_wave_by_wave_beta2.png", fig1, width = 13/2.54, height = 10/2.54, dpi = 500, units = "in")

# #############################################################################
# FIGURE 2: EVENT STUDY — β₂ AROUND FIRST BIRTH
# #############################################################################

# Paper Figure 1 (fig1_event_study_beta2.pdf): "Men's Compounding
#   Collapses at First Birth; Women's Reflects Selection"
# Sample: Wage-sample persons with observed first birth during panel.
#   3-wave rolling OLS. Expected: ~16,901 obs / ~3,295 persons.
cat("--- Figure 2: Event study \u03b2\u2082 around birth ---\n")

# First birth event per person
birth_events <- panel %>%
  filter(had_birth_this_wave == 1) %>%
  group_by(person_id) %>%
  summarise(birth_wave = min(wave), .groups = "drop")

event_panel <- wage %>%
  inner_join(birth_events, by = "person_id") %>%
  mutate(t = wave - birth_wave) %>%
  filter(t >= -4, t <= 5)

num_rows    <- format(nrow(event_panel), big.mark = ",")
num_persons <- format(n_distinct(event_panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# Rolling 3-wave window β₂ at each event-time
ev_b2 <- tibble()
for (sex in 0:1) {
  sex_label <- ifelse(sex == 0, "Men", "Women")
  for (tt in -4:5) {
    win <- c(max(-4, tt - 1), tt, min(5, tt + 1))
    d <- event_panel %>%
      filter(female == sex, t %in% win) %>%
      mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
             exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
             educ_exp_c = educ_c * exp_c)
    
    if (nrow(d) < 40) next
    
    m <- tryCatch(
      feols(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
              age_sq + married_num | wave,
            data = d, cluster = ~person_id, notes = FALSE),
      error = function(e) NULL)
    
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      s <- summary(m)$coeftable
      ev_b2 <- bind_rows(ev_b2,
                         tibble(t = tt, gender = sex_label, N = nrow(d),
                                beta2 = s["educ_exp_c", 1], se = s["educ_exp_c", 2]))
    }
  }
}

fig2 <- ggplot(ev_b2, aes(x = t, y = beta2 * 100,
                          colour = gender, fill = gender)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_ribbon(aes(ymin = (beta2 - 1.96*se)*100,
                  ymax = (beta2 + 1.96*se)*100), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  scale_colour_manual(values = pal_gender) +
  scale_fill_manual(values = pal_gender) +
  scale_x_continuous(breaks = -4:5,
                     labels = c(paste0("t\u2212", 4:1), "Birth", paste0("t+", 1:5))) +
  annotate("text", x = -3.2,
           y = max(ev_b2$beta2 * 100, na.rm = TRUE) + 0.03,
           label = "Pre-birth", size = 2.2, colour = "grey40", vjust = 0) +
  annotate("text", x = 2.5,
           y = max(ev_b2$beta2 * 100, na.rm = TRUE) + 0.03,
           label = "Post-birth", size = 2.2, colour = "grey40", vjust = 0) +
  labs(title = expression(paste("Education\u2013Experience Compounding (",
                                beta[2], ") Around First Birth")),
       subtitle = NULL,
       x = "Years relative to first birth",
       y = expression(hat(beta)[2] %*% 100),
       caption = "Source: HILDA Waves 15\u201324. Sample restricted to individuals with observed first birth during panel.") +
  theme_paper +
  theme(legend.position = c(0.92, 0.92),
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 5.5))

ggsave( "fig2_event_study_beta2.pdf", fig2, width = 13/2.54, height = 10/2.54, units = "in")
ggsave( "fig2_event_study_beta2.png", fig2, width = 13/2.54, height = 10/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 3: EMPLOYMENT / FULL-TIME / HOURS AROUND BIRTH
# #############################################################################

# Paper Figure 2 (fig2_employment_birth.pdf): "Women's Employment,
#   Full-Time Rates, and Hours Collapse at Birth; Men's Are Flat"
# Sample: Broad panel (incl. non-employed), genuine transitions only.
#   Expected: ~1,985 genuine transitions (~927 men + ~1,058 women).
cat("--- Figure 3: Employment around birth ---\n")

# Derive birth event wave from ever_parent transitions.
# This is more robust than had_birth_this_wave, which may be NA/absent
# depending on how the panel RDS was constructed.
# Identify genuine transitions: person must have been OBSERVED as childless
# (ever_parent == 0) in at least one wave that precedes their first parent wave.
# This avoids the lag(default=0) artefact that flags people who enter the panel
# already as parents (in any wave 15–24) as false transitions.
# This exactly mirrors the transition logic in Part A and should yield ~1,985
# genuine transitions (~927 men + ~1,058 women).
birth_events_fig3 <- panel %>%
  filter(!is.na(ever_parent)) %>%
  group_by(person_id) %>%
  filter(
    any(ever_parent == 0L) &
      any(ever_parent == 1L) &
      min(wave[ever_parent == 0L]) < min(wave[ever_parent == 1L])
  ) %>%
  summarise(birth_wave = min(wave[ever_parent == 1L]), .groups = "drop")

cat(sprintf("  birth_events_fig3: %d genuine within-panel transitions\n",
            nrow(birth_events_fig3)))
cat(sprintf("  (expected ~1,985: ~927 men + ~1,058 women from Part A)\n"))

birth_emp <- panel %>%
  inner_join(birth_events_fig3, by = "person_id") %>%
  mutate(t = wave - birth_wave) %>%
  filter(t >= -3, t <= 4) %>%
  group_by(t, female) %>%
  summarise(
    emp   = mean(employed == 1, na.rm = TRUE) * 100,
    ft    = mean(fulltime == 1, na.rm = TRUE) * 100,
    hours = mean(hours_worked_clean, na.rm = TRUE),
    N     = n(),
    .groups = "drop"
  ) %>%
  mutate(gender = ifelse(female == 0, "Men", "Women"))

cat(sprintf("  birth_emp rows: %d\n", nrow(birth_emp)))

# Print table for console verification
if (nrow(birth_emp) > 0) {
  cat(sprintf("\n  %3s  %-6s  %5s  %8s  %8s  %8s\n",
              "t", "Gender", "N", "Emp%", "FT%", "Hours"))
  cat("  ", strrep("-", 47), "\n")
  for (i in 1:nrow(birth_emp)) {
    r <- birth_emp[i, ]
    cat(sprintf("  %+2d   %-6s  %5d  %7.1f%%  %7.1f%%  %7.1f\n",
                r$t, r$gender, r$N, r$emp, r$ft, r$hours))
  }
  cat("\n")
} else {
  cat("  WARNING: birth_emp is empty — Figure 3 will not be generated.\n")
  cat("  Check that panel contains ever_parent transitions.\n")
}

if (nrow(birth_emp) > 0) {
  p3a <- ggplot(birth_emp, aes(x = t, colour = gender)) +
    geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
    geom_line(aes(y = emp), linewidth = 1) +
    geom_point(aes(y = emp), size = 2) +
    scale_colour_manual(values = pal_gender) +
    labs(title = "A. Employment rate", y = "%", x = NULL) +
    theme_paper + theme(legend.position = "none")
  
  p3b <- ggplot(birth_emp, aes(x = t, colour = gender)) +
    geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
    geom_line(aes(y = ft), linewidth = 1) +
    geom_point(aes(y = ft), size = 2) +
    scale_colour_manual(values = pal_gender) +
    labs(title = "B. Full-time rate", y = "%", x = NULL) +
    theme_paper + theme(legend.position = "none")
  
  p3c <- ggplot(birth_emp, aes(x = t, colour = gender)) +
    geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
    geom_line(aes(y = hours), linewidth = 1) +
    geom_point(aes(y = hours), size = 2) +
    scale_colour_manual(values = pal_gender) +
    labs(title = "C. Weekly hours", y = "Hours", x = "Years from birth") +
    theme_paper
  
  fig3 <- (p3a | p3b | p3c) +
    plot_annotation(
      title = "Labour Market Outcomes Around First Birth",
      subtitle = "Broad sample (employed + non-employed). Vertical dotted line = birth event.",
      caption = "Source: HILDA Waves 15\u201324.",
      theme = theme(plot.title = element_text(size = 7.5, face = "bold"),
                    plot.subtitle = element_text(size = 6, colour = "grey40"),
                    plot.caption = element_text(size = 6, colour = "grey50")))
  
  tryCatch({
    ggsave("fig3_employment_birth.pdf", fig3, width = 18/2.54, height = 10/2.54, units = "in")
    ggsave("fig3_employment_birth.png", fig3, width = 18/2.54, height = 10/2.54, dpi = 500, units = "in")
    for (ext in c(".pdf", ".png")) {
      ff <- paste0("fig3_employment_birth", ext)
      if (file.exists(ff)) file.copy(ff, file.path(outdir, ff), overwrite = TRUE)
    }
    cat("  ✓ fig3_employment_birth saved\n")
  }, error = function(e) cat("  ERROR saving fig3:", e$message, "\n"))
} # end if nrow > 0



# #############################################################################
# FIGURE 4: THREE-WAY WOMEN COEFFICIENT PLOT
# #############################################################################

cat("--- Figure 4: Three-way women coefplot ---\n")

tw_data <- tibble()
for (g in c("never_mothers", "active_mothers", "post_mothers")) {
  d <- wage %>%
    filter(group_3way_women == g) %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c)
  
  for (est_info in list(
    list(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
         age_sq + married_num | wave, "OLS"),
    list(ln_hourly_wage_real ~ educ_exp_c + experience_years +
         age_sq + married_num | person_id + wave, "FE"))) {
    
    m <- tryCatch(feols(est_info[[1]], data = d, cluster = ~person_id,
                        notes = FALSE), error = function(e) NULL)
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      s <- summary(m)$coeftable
      tw_data <- bind_rows(tw_data,
                           tibble(group = g, estimator = est_info[[2]], N = nrow(d),
                                  beta2 = s["educ_exp_c", 1], se = s["educ_exp_c", 2]))
    }
  }
}

tw_data$group_label <- factor(
  case_when(tw_data$group == "never_mothers"  ~ "Never-mothers",
            tw_data$group == "active_mothers" ~ "Active mothers",
            tw_data$group == "post_mothers"   ~ "Post-mothers"),
  levels = c("Never-mothers", "Active mothers", "Post-mothers"))

cat("\n  Three-way women \u03b2\u2082 estimates:\n")
cat(sprintf("  %-18s  %-5s  %8s  %10s\n", "Group", "Est.", "N", "b2 x100"))
cat("  ", strrep("-", 50), "\n")
for (i in 1:nrow(tw_data)) {
  r <- tw_data[i, ]
  p_val <- 2 * pnorm(-abs(r$beta2 / r$se))
  cat(sprintf("  %-18s  %-5s  %8s  %+.4f%%%s\n",
              as.character(r$group_label), r$estimator,
              format(r$N, big.mark = ","),
              r$beta2 * 100, stars_fn(p_val)))
}

fig4 <- ggplot(tw_data,
               aes(x = group_label, y = beta2 * 100, colour = estimator)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(ymin = (beta2 - 1.96*se)*100,
                      ymax = (beta2 + 1.96*se)*100),
                  position = position_dodge(width = 0.5),
                  size = 0.7, linewidth = 0.9) +
  scale_colour_manual(values = c("OLS" = "#2166AC", "FE" = "#B2182B")) +
  labs(
    title = expression(paste("Three-Way Women Split: ", beta[2],
                             " (OLS vs Individual FE)")),
    subtitle = "Post-mothers = ever-parent with no current dependent children. 95% CI.",
    x = NULL, y = expression(hat(beta)[2] %*% 100),
    colour = NULL,
    caption = "Source: HILDA Waves 15\u201324, ages 30\u201349. Absorbing definition."
  ) +
  theme_paper +
  theme(legend.position = c(0.5, 0.92),
        legend.direction = "horizontal",
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 5.5))

ggsave( "fig4_threeway_coefplot.pdf", fig4, width = 13/2.54, height = 8/2.54, units = "in")
ggsave( "fig4_threeway_coefplot.png", fig4, width = 13/2.54, height = 8/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 5: EMPLOYMENT RATES BY GROUP ACROSS WAVES
# #############################################################################

cat("--- Figure 5: Employment across waves ---\n")

emp_wave <- panel %>%
  filter(!is.na(group_ever)) %>%
  group_by(year, group_ever) %>%
  summarise(emp = mean(employed == 1, na.rm = TRUE) * 100,
            N = n(), .groups = "drop") %>%
  mutate(group_label = factor(label_group(group_ever),
                              levels = c("Childless men", "Fathers", "Never-mothers", "Mothers (ever)")))


cat("\n  Employment rate by group and year:\n")
cat(sprintf("  %4s  %-20s  %7s  %6s\n", "Year", "Group", "N", "Emp%"))
cat("  ", strrep("-", 45), "\n")
for (i in 1:nrow(emp_wave)) {
  r <- emp_wave[i, ]
  cat(sprintf("  %4d  %-20s  %7d  %5.1f%%\n",
              r$year, as.character(r$group_label), r$N, r$emp))
}
fig5 <- ggplot(emp_wave, aes(x = year, y = emp, colour = group_label)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = pal4) +
  scale_x_continuous(breaks = 2015:2024) +
  scale_y_continuous(limits = c(60, 100)) +
  labs(title = "Employment Rate by Parenthood Status Over Time",
       subtitle = "Broad sample (ages 30\u201349). Absorbing (ever-parent) definition.",
       x = NULL, y = "Employment rate (%)",
       caption = "Source: HILDA Waves 15\u201324.") +
  theme_paper +
  theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1))

ggsave( "fig5_employment_waves.pdf", fig5, width = 13/2.54, height = 8/2.54, units = "in")
ggsave( "fig5_employment_waves.png", fig5, width = 13/2.54, height = 8/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 6: ROBUSTNESS FOREST PLOT
# #############################################################################

cat("--- Figure 6: Robustness forest plot ---\n")

# Estimate FE β₂ across specifications for childless men + never-mothers
est_fe <- function(data, gvar, gval, spec_label) {
  d <- data %>%
    filter(.data[[gvar]] == gval, in_wage_sample == 1) %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c) %>%
    filter(complete.cases(ln_hourly_wage_real, educ_exp_c, experience_years,
                          age_sq, married_num))
  if (nrow(d) < 80) return(NULL)
  m <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  if (is.null(m) || !("educ_exp_c" %in% names(coef(m)))) return(NULL)
  s <- summary(m)$coeftable
  tibble(spec = spec_label, group = gval, N = nrow(d),
         beta2 = s["educ_exp_c", 1], se = s["educ_exp_c", 2])
}

specs <- list(
  list(panel, "Baseline"),
  list(panel %>% filter(age >= 25 & age <= 54), "Age 25\u201354"),
  list(panel %>% filter(age >= 35 & age <= 49), "Age 35\u201349"),
  list(panel %>% filter(fulltime == 1), "Full-time only"),
  list(panel %>% filter(fulltime == 0, employed == 1), "Part-time only"),
  list(panel %>% filter(!(wave %in% c(20, 21))), "Excl. COVID")
)

# Tighter trim
panel_trim <- panel %>%
  filter(in_wage_sample == 1) %>%
  group_by(female) %>%
  mutate(p01 = quantile(hourly_wage_clean, 0.01, na.rm = TRUE),
         p99 = quantile(hourly_wage_clean, 0.99, na.rm = TRUE)) %>%
  ungroup() %>%
  filter(hourly_wage_clean >= p01, hourly_wage_clean <= p99)
specs <- c(specs, list(list(panel_trim, "Trim 1/99")))

# No trim
panel_notrim <- panel %>%
  filter(employed == 1, !is.na(hourly_wage_clean), hourly_wage_clean > 0) %>%
  left_join(wpi_data, by = "wave") %>%
  mutate(ln_hourly_wage_real = log(hourly_wage_clean * deflator), in_wage_sample = 1L)
specs <- c(specs, list(list(panel_notrim, "No trim")))

rob <- tibble()
for (sp in specs) {
  for (g in c("childless_men_ever", "never_mothers")) {
    r <- est_fe(sp[[1]], "group_ever", g, sp[[2]])
    if (!is.null(r)) rob <- bind_rows(rob, r)
  }
}

rob$group_label <- factor(
  ifelse(rob$group == "childless_men_ever", "Childless men", "Never-mothers"),
  levels = c("Childless men", "Never-mothers"))
rob$spec <- factor(rob$spec, levels = rev(unique(rob$spec)))

cat("\n  Robustness FE b2 across specifications:\n")
cat(sprintf("  %-22s  %-20s  %7s  %10s\n",
            "Spec", "Group", "N", "FE b2 x100"))
cat("  ", strrep("-", 65), "\n")
for (i in 1:nrow(rob)) {
  r <- rob[i, ]
  p_val <- 2 * pnorm(-abs(r$beta2 / r$se))
  cat(sprintf("  %-22s  %-20s  %7d  %+.4f%%%s\n",
              as.character(r$spec), as.character(r$group_label),
              r$N, r$beta2 * 100, stars_fn(p_val)))
}

fig6 <- ggplot(rob, aes(x = beta2 * 100, y = spec, colour = group_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(xmin = (beta2 - 1.96*se)*100,
                      xmax = (beta2 + 1.96*se)*100),
                  position = position_dodge(width = 0.6),
                  size = 0.5, linewidth = 0.7) +
  scale_colour_manual(values = c("Childless men" = "#2166AC",
                                 "Never-mothers" = "#B2182B")) +
  labs(
    title = expression(paste("Robustness: FE ", beta[2],
                             " Across Specifications")),
    subtitle = NULL,
    x = expression(hat(beta)[2] %*% 100), y = NULL,
    caption = "Source: HILDA Waves 15\u201324."
  ) +
  theme_paper +
  theme(legend.position = "right",
        panel.grid.major.y = element_line(colour = "grey92"))

ggsave( "fig6_robustness_forest.pdf", fig6, width = 13/2.54, height = 9/2.54, units = "in")
ggsave( "fig6_robustness_forest.png", fig6, width = 13/2.54, height = 9/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 7: AGE AT FIRST BIRTH GRADIENT
# #############################################################################

cat("--- Figure 7: Age-at-first-birth gradient ---\n")

# BUG FIX: compute centering reference means from the FULL mothers sample
# before the sub-group loop, so all AFB groups share a common reference.
mothers <- wage %>%
  filter(group_ever == "mothers_ever", !is.na(approx_age_at_first_birth)) %>%
  mutate(afb_group = case_when(
    approx_age_at_first_birth < 25 ~ "Early (<25)",
    approx_age_at_first_birth < 32 ~ "Mid (25\u201331)",
    TRUE ~ "Late (32+)"
  ))
educ_mean_ref_fig <- mean(mothers$educ_years,      na.rm = TRUE)
exp_mean_ref_fig  <- mean(mothers$experience_years, na.rm = TRUE)

afb_data <- tibble()
for (afb in c("Early (<25)", "Mid (25\u201331)", "Late (32+)")) {
  d <- mothers %>%
    filter(afb_group == afb) %>%
    mutate(educ_c     = educ_years      - educ_mean_ref_fig,
           exp_c      = experience_years - exp_mean_ref_fig,
           educ_exp_c = educ_c * exp_c)
  
  m <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  
  if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
    s <- summary(m)$coeftable
    afb_data <- bind_rows(afb_data,
                          tibble(afb_group = afb, N = nrow(d), N_id = n_distinct(d$person_id),
                                 mean_afb = mean(d$approx_age_at_first_birth),
                                 mean_educ = mean(d$educ_years, na.rm = TRUE),
                                 beta2 = s["educ_exp_c", 1], se = s["educ_exp_c", 2]))
  }
}

# Add never-mothers benchmark
nm_d <- wage %>%
  filter(group_ever == "never_mothers") %>%
  mutate(educ_c     = educ_years      - mean(educ_years,      na.rm = TRUE),
         exp_c      = experience_years - mean(experience_years, na.rm = TRUE),
         educ_exp_c = educ_c * exp_c)
nm_m <- feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
                age_sq + married_num | person_id + wave,
              data = nm_d, cluster = ~person_id, notes = FALSE)
nm_b2 <- summary(nm_m)$coeftable["educ_exp_c", 1]
nm_se <- summary(nm_m)$coeftable["educ_exp_c", 2]

afb_data$afb_group <- factor(afb_data$afb_group,
                             levels = c("Early (<25)", "Mid (25\u201331)", "Late (32+)"))

cat("\n  AFB gradient FE b2 by age at first birth:\n")
cat(sprintf("  %-14s  %7s %7s  %8s  %7s  %10s\n",
            "AFB group", "N", "N_id", "Mean AFB", "Mean Ed", "FE b2 x100"))
cat("  ", strrep("-", 65), "\n")
for (i in 1:nrow(afb_data)) {
  r <- afb_data[i, ]
  p_val <- 2 * pnorm(-abs(r$beta2 / r$se))
  cat(sprintf("  %-14s  %7d %7d  %8.1f  %7.1f  %+.4f%%%s\n",
              as.character(r$afb_group), r$N, r$N_id,
              r$mean_afb, r$mean_educ,
              r$beta2 * 100, stars_fn(p_val)))
}
cat(sprintf("  %-14s  (reference)  FE b2 = %+.4f%%%s\n",
            "Never-mothers", nm_b2 * 100,
            stars_fn(2 * pnorm(-abs(nm_b2 / nm_se)))))

fig7 <- ggplot(afb_data, aes(x = afb_group, y = beta2 * 100)) +
  # Never-mothers benchmark band
  annotate("rect", xmin = 0.4, xmax = 3.6,
           ymin = (nm_b2 - 1.96*nm_se)*100, ymax = (nm_b2 + 1.96*nm_se)*100,
           fill = "#B2182B", alpha = 0.08) +
  geom_hline(yintercept = nm_b2 * 100, linetype = "dashed", colour = "#B2182B",
             linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(ymin = (beta2 - 1.96*se)*100,
                      ymax = (beta2 + 1.96*se)*100),
                  colour = "#D6604D", size = 0.8, linewidth = 1) +
  # N and Educ labels: to the LEFT of each point, at the point y-value
  geom_text(aes(y = beta2 * 100,
                label = sprintf("N=%s\nEduc=%.1f yr",
                                format(N_id, big.mark = ","), mean_educ)),
            hjust = 1.25, size = 1.9, colour = "grey40", lineheight = 0.85) +
  # Never-mothers label: inside the pink CI band at left, below dashed line
  annotate("text", x = 0.5, y = (nm_b2 - 0.4*(nm_b2 - (nm_b2 - 1.96*nm_se))) * 100,
           label = "Never-\nmothers", colour = "#B2182B",
           size = 1.9, hjust = 0, vjust = 0.5, fontface = "italic",
           lineheight = 0.85) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.22))) +
  labs(
    title = expression(paste("Motherhood Timing and Compounding: FE ",
                             beta[2], " by Age at First Birth")),
    subtitle = NULL,
    x = "Age at first birth", y = expression(hat(beta)[2] %*% 100),
    caption = "Source: HILDA Waves 15\u201324, ages 30\u201349. Red dashed line = never-mothers benchmark (95% CI band)."
  ) +
  theme_paper

ggsave( "fig7_age_first_birth.pdf", fig7, width = 13/2.54, height = 10/2.54, units = "in")
ggsave( "fig7_age_first_birth.png", fig7, width = 13/2.54, height = 10/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 8: COMPOSITION DRIFT
# #############################################################################

cat("--- Figure 8: Composition drift ---\n")

comp <- wage %>%
  filter(!is.na(group_ever)) %>%
  group_by(year, group_ever) %>%
  summarise(
    N = n(),
    educ = mean(educ_years, na.rm = TRUE),
    exp  = mean(experience_years, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(group_label = factor(label_group(group_ever),
                              levels = c("Childless men", "Fathers", "Never-mothers", "Mothers (ever)")))

comp_long <- comp %>%
  pivot_longer(cols = c(educ, exp), names_to = "variable", values_to = "value") %>%
  mutate(variable = factor(
    ifelse(variable == "educ", "Mean education (years)", "Mean experience (years)"),
    levels = c("Mean education (years)", "Mean experience (years)")))

fig8 <- ggplot(comp_long, aes(x = year, y = value, colour = group_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_wrap(~variable, scales = "free_y") +
  scale_colour_manual(values = pal4) +
  scale_x_continuous(breaks = seq(2015, 2024, 2)) +
  labs(title = "Sample Composition Over Time",
       subtitle = "Wage sample, absorbing (ever-parent) definition.",
       x = NULL, y = NULL,
       caption = "Source: HILDA Waves 15\u201324, ages 30\u201349.") +
  theme_paper +
  theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1))

ggsave( "fig8_composition_drift.pdf", fig8, width = 14/2.54, height = 8/2.54, units = "in")
ggsave( "fig8_composition_drift.png", fig8, width = 14/2.54, height = 8/2.54, dpi = 500, units = "in")


# COPY ALL TO OUTPUTS

cat("\n--- Copying to ~/Figure_output_LE/ ---\n")
figs <- list.files(pattern = "^fig[0-9].*\\.(pdf|png)$")
for (f in figs) {
  ok <- file.copy(f, file.path(outdir, f), overwrite = TRUE)
  if (ok) cat(sprintf("  \u2713 %s\n", f))
}

# Save intermediate data for reproducibility
saveRDS(wbw, "wave_by_wave_beta2.rds")
saveRDS(ev_b2, "event_study_beta2.rds")
saveRDS(rob, "robustness_forest_data.rds")
saveRDS(afb_data, "age_first_birth_beta2.rds")
write_csv(ev_b2, "event_study_beta2.csv")
write_csv(rob, "robustness_forest_data.csv")

cat("\n")
cat(strrep("=", 70), "\n")
cat("  ALL 8 FIGURES COMPLETE\n")
cat(strrep("=", 70), "\n")


# COUPLE_FIGURES.R
# Couple-level figures for journal submission
#
# OUTPUT (6 figures, PDF + PNG):
#   Fig C1: Pooled vs within-couple β₂ (gender gap vanishes)
#   Fig C2: Four-cell DML β₂ with/without partner controls
#   Fig C3: Hours reallocation by parenthood (couple-level)
#   Fig C4: Within-couple hours and wage dynamics around birth
#   Fig C5: Causal forest variable importance (own vs partner)
#   Fig C6: CATE-experience gradient by group
#
# Requires: hilda_panel_data.rds, tidyverse, fixest, grf (for CF)


pal_4cell <- c(
  "Childless men"   = "#2166AC",
  "Fathers"         = "#92C5DE",
  "Childless women" = "#B2182B",
  "Mothers"         = "#F4A582"
)




# 0. LOAD + BUILD COUPLE PANEL

cat(strrep("=", 70), "\n")
cat("  COUPLE FIGURES\n")
cat(strrep("=", 70), "\n\n")


# WPI deflators available for no-trim panel rebuild

num_rows    <- format(nrow(panel), big.mark = ",")
num_persons <- format(n_distinct(panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# --- Build couple panel ---
cat("\n--- Building couple panel ---\n")

# Ensure partner_id_clean exists (self-healing)
if (!"partner_id_clean" %in% names(panel)) {
  if (!"partner_id" %in% names(panel)) panel$partner_id <- NA_character_
  panel <- panel %>%
    mutate(partner_id_clean = dplyr::case_when(
      is.na(partner_id)       ~ NA_character_,
      partner_id == ""        ~ NA_character_,
      nchar(partner_id) < 5  ~ NA_character_,
      grepl("^-", partner_id) ~ NA_character_,
      TRUE                    ~ partner_id
    ))
}
p1 <- panel %>%
  filter(!is.na(partner_id_clean)) %>%
  select(person_id, partner_id = partner_id_clean, wave, year, female, ever_parent,
         group_ever, ln_hourly_wage_real, educ_years, experience_years,
         hours_worked_clean, employed, fulltime, in_wage_sample, married, age_sq,
         had_birth_this_wave)

p2 <- panel %>%
  select(person_id, wave, female, ever_parent, ln_hourly_wage_real,
         educ_years, experience_years, hours_worked_clean, employed,
         fulltime, in_wage_sample, married, age_sq)

couples_raw <- p1 %>%
  inner_join(p2, by = c("partner_id" = "person_id", "wave" = "wave"),
             suffix = c("_f", "_m")) %>%
  filter(female_f != female_m)  # heterosexual only

# Standardise: her/his
couples <- couples_raw %>%
  mutate(
    her_wage  = ifelse(female_f == 1, ln_hourly_wage_real_f, ln_hourly_wage_real_m),
    his_wage  = ifelse(female_f == 0, ln_hourly_wage_real_f, ln_hourly_wage_real_m),
    her_hours = ifelse(female_f == 1, hours_worked_clean_f, hours_worked_clean_m),
    his_hours = ifelse(female_f == 0, hours_worked_clean_f, hours_worked_clean_m),
    her_educ  = ifelse(female_f == 1, educ_years_f, educ_years_m),
    his_educ  = ifelse(female_f == 0, educ_years_f, educ_years_m),
    her_exp   = ifelse(female_f == 1, experience_years_f, experience_years_m),
    his_exp   = ifelse(female_f == 0, experience_years_f, experience_years_m),
    her_employed = ifelse(female_f == 1, employed_f, employed_m),
    his_employed = ifelse(female_f == 0, employed_f, employed_m),
    her_fulltime = ifelse(female_f == 1, fulltime_f, fulltime_m),
    his_fulltime = ifelse(female_f == 0, fulltime_f, fulltime_m),
    her_in_wage = ifelse(female_f == 1, in_wage_sample_f, in_wage_sample_m),
    his_in_wage = ifelse(female_f == 0, in_wage_sample_f, in_wage_sample_m),
    has_children = as.integer(ever_parent_f == 1 | ever_parent_m == 1),
    couple_id = ifelse(person_id < partner_id,
                       paste0(person_id, "_", partner_id),
                       paste0(partner_id, "_", person_id))
  )

n_couples <- n_distinct(couples$couple_id)
cat(sprintf("  Couples: %s, couple-waves: %s\n",
            format(n_couples, big.mark = ","),
            format(nrow(couples), big.mark = ",")))

# Dual-earner stacked for β₂
dual <- couples %>%
  filter(his_in_wage == 1, her_in_wage == 1,
         !is.na(his_wage), !is.na(her_wage))

his_stack <- dual %>%
  transmute(couple_id, wave, year, has_children,
            ln_wage = his_wage, educ = his_educ, exp = his_exp,
            hours = his_hours, is_female = 0L,
            partner_educ = her_educ, partner_exp = her_exp,
            partner_hours = her_hours)

her_stack <- dual %>%
  transmute(couple_id, wave, year, has_children,
            ln_wage = her_wage, educ = her_educ, exp = her_exp,
            hours = her_hours, is_female = 1L,
            partner_educ = his_educ, partner_exp = his_exp,
            partner_hours = his_hours)

stacked <- bind_rows(his_stack, her_stack) %>%
  mutate(educ_c = educ - mean(educ, na.rm = TRUE),
         exp_c  = exp - mean(exp, na.rm = TRUE),
         educ_exp_c = educ_c * exp_c,
         person_couple = paste0(couple_id, "_", is_female))

num_rows    <- format(nrow(stacked), big.mark = ",")
num_persons <- format(n_distinct(stacked$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))


# #############################################################################
# FIG C1: POOLED vs WITHIN-COUPLE β₂ (GENDER GAP VANISHES)
# #############################################################################

cat("\n--- Fig C1: Pooled vs within-couple β₂ ---\n")

# Estimate β₂ four ways: pooled OLS, pooled FE, couple OLS, couple FE
c1_data <- tibble()

for (sex in 0:1) {
  sex_lab <- ifelse(sex == 0, "Men", "Women")
  
  # A) Individual-level (from main wage sample, NOT couple-restricted)
  d_ind <- wage %>%
    filter(female == sex) %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c)
  
  m_ols <- feols(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
                   age_sq + married | wave,
                 data = d_ind, cluster = ~person_id, notes = FALSE)
  m_fe  <- feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
                   age_sq + married | person_id + wave,
                 data = d_ind, cluster = ~person_id, notes = FALSE)
  
  s_ols <- summary(m_ols)$coeftable
  s_fe  <- summary(m_fe)$coeftable
  
  c1_data <- bind_rows(c1_data,
                       tibble(gender = sex_lab, spec = "Individual OLS",
                              beta2 = s_ols["educ_exp_c", 1], se = s_ols["educ_exp_c", 2]),
                       tibble(gender = sex_lab, spec = "Individual FE",
                              beta2 = s_fe["educ_exp_c", 1], se = s_fe["educ_exp_c", 2])
  )
  
  # B) Couple-stacked (with partner controls)
  d_couple <- stacked %>% filter(is_female == sex)
  
  m_c_ols <- feols(ln_wage ~ educ + educ_exp_c + exp + hours +
                     partner_educ + partner_exp + partner_hours | wave,
                   data = d_couple, cluster = ~couple_id, notes = FALSE)
  m_c_fe  <- feols(ln_wage ~ educ + educ_exp_c + exp + hours +
                     partner_educ + partner_exp + partner_hours | couple_id + wave,
                   data = d_couple, cluster = ~couple_id, notes = FALSE)
  
  s_c_ols <- summary(m_c_ols)$coeftable
  s_c_fe  <- summary(m_c_fe)$coeftable
  
  c1_data <- bind_rows(c1_data,
                       tibble(gender = sex_lab, spec = "Couple OLS\n(+ partner controls)",
                              beta2 = s_c_ols["educ_exp_c", 1], se = s_c_ols["educ_exp_c", 2]),
                       tibble(gender = sex_lab, spec = "Couple FE\n(+ partner controls)",
                              beta2 = s_c_fe["educ_exp_c", 1], se = s_c_fe["educ_exp_c", 2])
  )
}

c1_data$spec <- factor(c1_data$spec,
                       levels = c("Individual OLS", "Individual FE",
                                  "Couple OLS\n(+ partner controls)", "Couple FE\n(+ partner controls)"))

# Print for verification
cat("\n")
for (i in 1:nrow(c1_data)) {
  r <- c1_data[i,]
  cat(sprintf("  %-6s  %-30s  \u03b2\u2082=%+.4f%%  SE=%.4f\n",
              r$gender, gsub("\n", " ", r$spec), r$beta2*100, r$se*100))
}

# Compute gender gap for annotation
gap_ind_ols <- diff(c1_data$beta2[c1_data$spec == "Individual OLS"]) * 100
gap_ind_fe  <- diff(c1_data$beta2[c1_data$spec == "Individual FE"]) * 100
gap_cpl_fe  <- diff(c1_data$beta2[c1_data$spec == "Couple FE\n(+ partner controls)"]) * 100

fig_c1 <- ggplot(c1_data,
                 aes(x = spec, y = beta2 * 100, colour = gender)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(ymin = (beta2 - 1.96*se)*100,
                      ymax = (beta2 + 1.96*se)*100),
                  position = position_dodge(width = 0.5),
                  size = 0.7, linewidth = 0.9) +
  # Gap annotations
  annotate("segment", x = 0.75, xend = 1.25,
           y = max(c1_data$beta2[c1_data$spec == "Individual OLS"])*100,
           yend = max(c1_data$beta2[c1_data$spec == "Individual OLS"])*100,
           colour = "grey40", linewidth = 0.3) +
  annotate("text", x = 1, vjust = 0,
           y = (max(c1_data$beta2[c1_data$spec == "Individual OLS"]) +
                  1.96 * max(c1_data$se[c1_data$spec == "Individual OLS"])) * 100 + 0.008,
           label = sprintf("Gap: %.3f%%", abs(gap_ind_ols)),
           size = 2.2, colour = "grey30", hjust = 0.5) +
  annotate("text", x = 4, y = max(c1_data$beta2*100) + 0.02,
           label = sprintf("Gap: %.3f%%", abs(gap_cpl_fe)),
           size = 2.2, colour = "grey30") +
  scale_colour_manual(values = pal_gender) +
  labs(
    title = expression(paste("The Gender Gap in ", beta[2],
                             " Narrows Within Couples")),
    subtitle = "Individual-level estimates show a gender gap; couple FE with partner controls absorbs it.",
    x = NULL, y = expression(hat(beta)[2] %*% 100),
    caption = "Source: HILDA Waves 15\u201324. Couple FE absorbs between-couple heterogeneity."
  ) +
  theme_paper +
  theme(axis.text.x = element_text(size = 6))

ggsave( "figC1_gender_gap_vanishes.pdf", fig_c1, width = 13/2.54, height = 9/2.54, units = "in")
ggsave( "figC1_gender_gap_vanishes.png", fig_c1, width = 13/2.54, height = 9/2.54, dpi = 500, units = "in")


# #############################################################################
# FIG C2: FOUR-CELL β₂ WITH/WITHOUT PARTNER CONTROLS
# #############################################################################

cat("\n--- Fig C2: Four-cell \u03b2\u2082 with/without partner controls ---\n")

c2_data <- tibble()
for (sex in 0:1) {
  for (par in 0:1) {
    lab <- case_when(
      sex == 0 & par == 0 ~ "Childless men",
      sex == 0 & par == 1 ~ "Fathers",
      sex == 1 & par == 0 ~ "Childless women",
      sex == 1 & par == 1 ~ "Mothers"
    )
    d <- stacked %>% filter(is_female == sex, has_children == par)
    if (nrow(d) < 100) next
    
    # Without partner controls
    m_own <- tryCatch(
      feols(ln_wage ~ educ + educ_exp_c + exp + hours | wave,
            data = d, cluster = ~couple_id, notes = FALSE),
      error = function(e) NULL)
    
    # With partner controls
    m_part <- tryCatch(
      feols(ln_wage ~ educ + educ_exp_c + exp + hours +
              partner_educ + partner_exp + partner_hours | wave,
            data = d, cluster = ~couple_id, notes = FALSE),
      error = function(e) NULL)
    
    for (m_info in list(list(m_own, "Own controls"), list(m_part, "+ Partner controls"))) {
      m <- m_info[[1]]; est_lab <- m_info[[2]]
      if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
        s <- summary(m)$coeftable
        c2_data <- bind_rows(c2_data,
                             tibble(group = lab, controls = est_lab, N = nrow(d),
                                    beta2 = s["educ_exp_c", 1], se = s["educ_exp_c", 2]))
      }
    }
  }
}

c2_data$group <- factor(c2_data$group,
                        levels = c("Childless men", "Fathers", "Childless women", "Mothers"))

fig_c2 <- ggplot(c2_data,
                 aes(x = group, y = beta2 * 100, colour = controls)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(ymin = (beta2 - 1.96*se)*100,
                      ymax = (beta2 + 1.96*se)*100),
                  position = position_dodge(width = 0.5),
                  size = 0.6, linewidth = 0.8) +
  scale_colour_manual(values = c("Own controls" = "#4393C3",
                                 "+ Partner controls" = "#D6604D")) +
  labs(
    title = bquote("Partner Controls and " * beta[2] * " by Gender \u00d7 Parenthood"),
    subtitle = "Adding partner education, experience, and hours. Couple-stacked OLS with wave FE.",
    x = NULL, y = expression(hat(beta)[2] %*% 100),
    colour = NULL,
    caption = "Source: HILDA Waves 15\u201324. Dual-earner couples only."
  ) +
  theme_paper +
  theme(legend.position = "right")

ggsave( "figC2_four_cell_partner.pdf", fig_c2, width = 13/2.54, height = 8/2.54, units = "in")
ggsave( "figC2_four_cell_partner.png", fig_c2, width = 13/2.54, height = 8/2.54, dpi = 500, units = "in")


# #############################################################################
# FIG C3: HOURS REALLOCATION BY PARENTHOOD
# #############################################################################

cat("\n--- Fig C3: Hours reallocation ---\n")

hours_data <- couples %>%
  filter(!is.na(his_hours), !is.na(her_hours)) %>%
  group_by(has_children) %>%
  summarise(
    his_hours = mean(his_hours, na.rm = TRUE),
    her_hours = mean(her_hours, na.rm = TRUE),
    his_ft_pct = mean(his_fulltime == 1, na.rm = TRUE) * 100,
    her_ft_pct = mean(her_fulltime == 1, na.rm = TRUE) * 100,
    his_emp = mean(his_employed == 1, na.rm = TRUE) * 100,
    her_emp = mean(her_employed == 1, na.rm = TRUE) * 100,
    N = n(),
    .groups = "drop"
  ) %>%
  mutate(status = ifelse(has_children == 0, "Childless couples", "Parent couples"))

cat("\n  Within-couple hours by parenthood status:\n")
cat(sprintf("  %-18s  %7s  %7s  %7s  %7s  %7s\n",
            "Status", "N", "HisHrs", "HerHrs", "HisFT%", "HerFT%"))
cat("  ", strrep("-", 62), "\n")
for (i in 1:nrow(hours_data)) {
  r <- hours_data[i, ]
  cat(sprintf("  %-18s  %7d  %7.1f  %7.1f  %6.1f%%  %6.1f%%\n",
              r$status, r$N, r$his_hours, r$her_hours,
              r$his_ft_pct, r$her_ft_pct))
}

# Reshape for plotting
h_long <- hours_data %>%
  select(status, his_hours, her_hours, his_ft_pct, her_ft_pct) %>%
  pivot_longer(-status, names_to = "var", values_to = "val") %>%
  mutate(
    gender = ifelse(grepl("^his", var), "Men", "Women"),
    measure = ifelse(grepl("hours", var), "Weekly hours", "Full-time rate (%)")
  )

p3a <- h_long %>% filter(measure == "Weekly hours") %>%
  ggplot(aes(x = status, y = val, fill = gender)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.1f", val)),
            position = position_dodge(width = 0.7), vjust = -0.5, size = 2.2) +
  scale_fill_manual(values = pal_gender) +
  labs(title = "A. Mean weekly hours", y = "Hours", x = NULL) +
  coord_cartesian(ylim = c(0, 50)) +
  theme_paper + theme(legend.position = "none")

p3b <- h_long %>% filter(measure == "Full-time rate (%)") %>%
  ggplot(aes(x = status, y = val, fill = gender)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = sprintf("%.0f%%", val)),
            position = position_dodge(width = 0.7), vjust = -0.5, size = 2.2) +
  scale_fill_manual(values = pal_gender) +
  labs(title = "B. Full-time rate", y = "%", x = NULL) +
  coord_cartesian(ylim = c(0, 100)) +
  theme_paper

fig_c3 <- (p3a | p3b) +
  plot_annotation(
    title = "Within-Couple Hours Reallocation by Parenthood Status",
    subtitle = "Men's hours barely change; women's hours and FT rates drop sharply in parent couples.",
    caption = "Source: HILDA Waves 15\u201324. Matched heterosexual couples.",
    theme = theme(plot.title = element_text(size = 7.5, face = "bold"),
                  plot.subtitle = element_text(size = 6, colour = "grey40"),
                  plot.caption = element_text(size = 6, colour = "grey50")))

ggsave( "figC3_hours_reallocation.pdf", fig_c3, width = 13/2.54, height = 8/2.54, units = "in")
ggsave( "figC3_hours_reallocation.png", fig_c3, width = 13/2.54, height = 8/2.54, dpi = 500, units = "in")


# #############################################################################
# FIG C4: WITHIN-COUPLE DYNAMICS AROUND BIRTH
# #############################################################################

cat("\n--- Fig C4: Within-couple dynamics around birth ---\n")

# Find couples with birth events
couple_births <- couples %>%
  filter(had_birth_this_wave == 1) %>%
  group_by(couple_id) %>%
  summarise(birth_wave = min(wave), .groups = "drop")

cat(sprintf("  Couples with birth during panel: %s\n",
            format(nrow(couple_births), big.mark = ",")))

couple_event <- couples %>%
  inner_join(couple_births, by = "couple_id") %>%
  mutate(t = wave - birth_wave) %>%
  filter(t >= -3, t <= 4)

ce_summary <- couple_event %>%
  group_by(t) %>%
  summarise(
    N = n(),
    his_hours = mean(his_hours, na.rm = TRUE),
    her_hours = mean(her_hours, na.rm = TRUE),
    hours_gap = mean(his_hours - her_hours, na.rm = TRUE),
    his_ft = mean(his_fulltime == 1, na.rm = TRUE) * 100,
    her_ft = mean(her_fulltime == 1, na.rm = TRUE) * 100,
    her_emp = mean(her_employed == 1, na.rm = TRUE) * 100,
    his_emp = mean(his_employed == 1, na.rm = TRUE) * 100,
    .groups = "drop"
  )

cat("\n  Within-couple dynamics around birth:\n")
cat(sprintf("  %3s  %5s  %7s  %7s  %8s  %7s  %7s  %7s  %7s\n",
            "t", "N", "HisHrs", "HerHrs", "HrsGap",
            "HisFT%", "HerFT%", "HisEmp", "HerEmp"))
cat("  ", strrep("-", 78), "\n")

for (i in 1:nrow(ce_summary)) {
  r <- ce_summary[i, ]
  cat(sprintf(
    "  %+2d   %5d  %7.1f  %7.1f  %+8.1f  %6.1f%%  %6.1f%%  %6.1f%%  %6.1f%%\n",
    r$t, r$N, r$his_hours, r$her_hours, r$hours_gap,
    r$his_ft, r$her_ft, r$his_emp, r$her_emp
  ))
}
# Panel A: hours
ce_hours <- ce_summary %>%
  select(t, his_hours, her_hours) %>%
  pivot_longer(-t, names_to = "who", values_to = "hours") %>%
  mutate(gender = ifelse(who == "his_hours", "Men", "Women"))

p4a <- ggplot(ce_hours, aes(x = t, y = hours, colour = gender)) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_line(linewidth = 1) + geom_point(size = 2.5) +
  scale_colour_manual(values = pal_gender) +
  scale_x_continuous(breaks = -3:4) +
  labs(title = "A. Weekly hours", y = "Hours", x = NULL) +
  theme_paper + theme(legend.position = "none")

# Panel B: hours gap
p4b <- ggplot(ce_summary, aes(x = t, y = hours_gap)) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_line(colour = "#7570B3", linewidth = 1) +
  geom_point(colour = "#7570B3", size = 2.5) +
  scale_x_continuous(breaks = -3:4) +
  labs(title = "B. Hours gap (his \u2212 hers)", y = "Hours", x = NULL) +
  theme_paper

# Panel C: her employment + FT
ce_emp <- ce_summary %>%
  select(t, her_emp, her_ft) %>%
  pivot_longer(-t, names_to = "measure", values_to = "pct") %>%
  mutate(measure = ifelse(measure == "her_emp", "Employment", "Full-time"))

p4c <- ggplot(ce_emp, aes(x = t, y = pct, linetype = measure)) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_line(colour = "#B2182B", linewidth = 1) +
  geom_point(colour = "#B2182B", size = 2) +
  scale_x_continuous(breaks = -3:4) +
  labs(title = "C. Emp. & FT rate",
       y = "%", x = "Years from birth") +
  theme_paper + theme(legend.position = "bottom")

fig_c4 <- (p4a | p4b | p4c) +
  plot_annotation(
    title = "Within-Couple Labour Market Dynamics Around First Birth",
    subtitle = "Matched couples observed before and after birth. Vertical line = birth event.",
    caption = "Source: HILDA Waves 15\u201324. Matched heterosexual couples with observed birth during panel.",
    theme = theme(plot.title = element_text(size = 7.5, face = "bold"),
                  plot.subtitle = element_text(size = 6, colour = "grey40"),
                  plot.caption = element_text(size = 6, colour = "grey50")))

ggsave( "figC4_couple_birth_dynamics.pdf", fig_c4, width = 18/2.54, height = 10/2.54, units = "in")
ggsave( "figC4_couple_birth_dynamics.png", fig_c4, width = 18/2.54, height = 10/2.54, dpi = 500, units = "in")


###########################################################################
# FIG C5: TRIPLE INTERACTION — IMPLIED β₂ BY CELL
###########################################################################

cat("\n--- Fig C5: Triple interaction implied β₂ ---\n")

###########################################################################
# 1. OLS (STACKED)
###########################################################################

triple_ols <- feols(
  ln_wage ~ educ_exp_c * is_female * has_children + educ + exp + hours | wave,
  data = stacked,
  cluster = ~couple_id,
  notes = FALSE
)

###########################################################################
# 2. DELTA-METHOD IMPLIED β₂
###########################################################################

get_implied_delta <- function(mod, label) {
  
  b  <- coef(mod)
  V  <- vcov(mod)
  
  # helper to safely extract coefficient index
  idx <- function(nm) match(nm, names(b), nomatch = 0)
  
  coef_vec <- function(weights) {
    w <- rep(0, length(b))
    names(w) <- names(b)
    w[names(weights)] <- weights
    w
  }
  
  cells <- list(
    
    "Childless men" =
      coef_vec(c("educ_exp_c" = 1)),
    
    "Childless women" =
      coef_vec(c("educ_exp_c" = 1,
                 "educ_exp_c:is_female" = 1)),
    
    "Fathers" =
      coef_vec(c("educ_exp_c" = 1,
                 "educ_exp_c:has_children" = 1)),
    
    "Mothers" =
      coef_vec(c("educ_exp_c" = 1,
                 "educ_exp_c:is_female" = 1,
                 "educ_exp_c:has_children" = 1,
                 "educ_exp_c:is_female:has_children" = 1))
  )
  
  map_dfr(names(cells), function(g) {
    
    a <- cells[[g]]
    
    beta_hat <- sum(a * b)
    
    # delta-method SE
    se_hat <- sqrt( t(a) %*% V %*% a )
    
    tibble(
      group = g,
      beta2 = beta_hat,
      se = as.numeric(se_hat),
      estimator = label
    )
  })
}

ols_cells <- get_implied_delta(triple_ols, "OLS (stacked)")

cat("\n  Implied b2 by cell (OLS stacked, delta-method SEs):\n")
cat(sprintf("  %-18s  %10s  %8s\n", "Group", "b2 x100", "SE x100"))
cat("  ", strrep("-", 42), "\n")
for (i in 1:nrow(ols_cells)) {
  r <- ols_cells[i, ]
  p_val <- 2 * pnorm(-abs(r$beta2 / r$se))
  cat(sprintf("  %-18s  %+.4f%%%s  %.4f%%\n",
              r$group, r$beta2 * 100, stars_fn(p_val), r$se * 100))
}

###########################################################################
# 3. DML (RF) — replace Couple FE
###########################################################################

library(dplyr)
library(purrr)
library(tibble)

# Debug: check what dml_cells_rf contains
cat(sprintf("\n  dml_cells_rf has %d entries: %s\n",
            length(dml_cells_rf), paste(names(dml_cells_rf), collapse = ", ")))
if (length(dml_cells_rf) > 0) {
  cat(sprintf("  First entry structure: theta=%s, se=%s\n",
              paste(class(dml_cells_rf[[1]]$theta), collapse="/"),
              paste(class(dml_cells_rf[[1]]$se), collapse="/")))
}

# Build DML tibble — force scalars with as.numeric()[1]
dml_cells <- imap_dfr(dml_cells_rf, function(x, group_name) {
  if (is.null(x)) return(tibble())
  tibble(
    group     = group_name,
    beta2     = as.numeric(x$theta)[1],
    se        = as.numeric(x$se)[1],
    estimator = "DML (RF)"
  )
})

cat(sprintf("\n  DML cells: %d rows, columns: %s\n",
            nrow(dml_cells), paste(names(dml_cells), collapse = ", ")))

cat("\n  DML (RF) implied β₂ by cell:\n")
cat(sprintf("  %-18s  %10s  %8s\n", "Group", "β₂ x100", "SE x100"))
cat("  ", strrep("-", 42), "\n")
for (i in seq_len(nrow(dml_cells))) {
  r <- dml_cells[i, ]
  p_val <- 2 * pnorm(-abs(r$beta2 / r$se))
  cat(sprintf("  %-18s  %+.4f%%%s  %.4f%%\n",
              r$group, r$beta2 * 100, stars_fn(p_val), r$se * 100))
}

###########################################################################
# 4. COMBINE DATA
###########################################################################

# Ensure both have exactly the same columns for bind_rows
ols_for_plot <- ols_cells %>% select(group, beta2, se, estimator)
dml_for_plot <- dml_cells %>% select(group, beta2, se, estimator)

cat(sprintf("\n  OLS rows: %d, DML rows: %d\n", nrow(ols_for_plot), nrow(dml_for_plot)))
cat(sprintf("  OLS beta2 range: [%.4f, %.4f]\n", min(ols_for_plot$beta2)*100, max(ols_for_plot$beta2)*100))
if (nrow(dml_for_plot) > 0) {
  cat(sprintf("  DML beta2 range: [%.4f, %.4f]\n", min(dml_for_plot$beta2)*100, max(dml_for_plot$beta2)*100))
}

c5_data <- bind_rows(ols_for_plot, dml_for_plot)

cat(sprintf("  Combined: %d rows, any NA in beta2: %s\n",
            nrow(c5_data), any(is.na(c5_data$beta2))))

c5_data$group <- factor(
  c5_data$group,
  levels = c("Childless men","Childless women","Fathers","Mothers")
)

###########################################################################
# 5. DYNAMIC ANNOTATION VALUES
###########################################################################

# OLS: gender gap p-value from triple interaction model
extract_p <- function(model, coef_name) {
  # Get the summary object
  s <- summary(model, infer = TRUE)
  
  # Determine where the coefficient table is
  tab <- if (!is.null(s$coeftable)) {
    s$coeftable
  } else if (!is.null(s$coefficients) && is.matrix(s$coefficients)) {
    s$coefficients
  } else if (!is.null(s$coefficients) && is.numeric(s$coefficients)) {
    # If it's a named numeric vector (like your felm summary sometimes)
    stop("Cannot extract p-values: coefficient table not found; only point estimates exist.")
  } else {
    stop("No coefficient table found.")
  }
  
  # If column names exist, find p-value column
  if (!is.null(colnames(tab))) {
    p_col <- grep("^Pr|P\\|>t\\|", colnames(tab))[1]
  } else {
    # fallback: p-value is usually the last column
    p_col <- ncol(tab)
  }
  
  # Return the p-value for the requested coefficient
  if (!(coef_name %in% rownames(tab))) {
    stop(paste0("Coefficient '", coef_name, "' not found in model."))
  }
  
  tab[coef_name, p_col]
}

p_gender_ols <- extract_p(triple_ols, "educ_exp_c:is_female")

# DML: triple difference p-value (fatherhood penalty vs motherhood penalty)
# Fatherhood penalty = Fathers θ − Childless men θ
# Motherhood penalty = Mothers θ − Childless women θ
# Triple = fatherhood penalty − motherhood penalty
if (all(c("Childless men", "Fathers", "Childless women", "Mothers") %in%
        names(dml_cells_rf))) {
  fp_theta <- dml_cells_rf[["Fathers"]]$theta - dml_cells_rf[["Childless men"]]$theta
  fp_se    <- sqrt(dml_cells_rf[["Fathers"]]$se^2 + dml_cells_rf[["Childless men"]]$se^2)
  mp_theta <- dml_cells_rf[["Mothers"]]$theta - dml_cells_rf[["Childless women"]]$theta
  mp_se    <- sqrt(dml_cells_rf[["Mothers"]]$se^2 + dml_cells_rf[["Childless women"]]$se^2)
  triple_diff <- fp_theta - mp_theta
  triple_se   <- sqrt(fp_se^2 + mp_se^2)
  z_triple    <- triple_diff / triple_se
  p_triple_dml <- 2 * pnorm(-abs(z_triple))
} else {
  p_triple_dml <- NA_real_
}

cat(sprintf("\n  Annotation p-values: OLS gender gap = %.4f, DML triple = %.4f\n",
            p_gender_ols, p_triple_dml))

# Print full combined data for verification
cat("\n  Combined c5_data for plot:\n")
print(c5_data)


###########################################################################
# 6. PLOT
###########################################################################

# Compute annotation y-position safely
annot_y <- max(c5_data$beta2 * 100, na.rm = TRUE) + 0.05

fig_c5 <- ggplot(
  c5_data,
  aes(x = group, y = beta2 * 100, colour = estimator)
) +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             colour = "grey60") +
  
  geom_pointrange(
    aes(ymin = (beta2 - 1.96*se)*100,
        ymax = (beta2 + 1.96*se)*100),
    position = position_dodge(width = 0.5),
    size = 0.6,
    linewidth = 0.8
  ) +
  
  scale_colour_manual(
    values = c(
      "OLS (stacked)" = "#2166AC",
      "DML (RF)"      = "#B2182B"
    )
  ) +
  
  # Gender gap annotation (OLS)
  annotate(
    "text",
    x = 1.5,
    y = annot_y,
    label = sprintf("Gender gap within childless couples\n(OLS): p=%.3f", p_gender_ols),
    size = 2.0,
    colour = "#2166AC",
    hjust = 0.5,
    lineheight = 0.9
  ) +
  
  # Triple penalty annotation (DML)
  annotate(
    "text",
    x = 3.5,
    y = annot_y,
    label = sprintf("Symmetric parenthood penalty across genders\n(DML): p=%.3f", p_triple_dml),
    size = 2.0,
    colour = "#B2182B",
    hjust = 0.5,
    lineheight = 0.9
  ) +
  
  labs(
    title = expression(
      paste("Triple Interaction: Implied ", beta[2],
            " by Gender × Parenthood (Within Couples)")
    ),
    subtitle = expression(
      paste("From: ", ln(w) == beta[2] %.%
              "(educ×exp) × female × parent + controls")
    ),
    x = NULL,
    y = expression("Implied " * hat(beta)[2] %*% 100),
    colour = NULL,
    caption = "Source: HILDA Waves 15–24. Couple-stacked dual-earner panel."
  ) +
  
  theme_paper +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.size = unit(0.3, "cm"),
    legend.text = element_text(size = 5.5)
  )

###########################################################################
# 7. SAVE
###########################################################################

ggsave("figC5_triple_interaction.pdf",
       fig_c5,
       width = 13/2.54,
       height = 9/2.54,
       units = "in")

ggsave("figC5_triple_interaction.png",
       fig_c5,
       width = 13/2.54,
       height = 9/2.54,
       dpi = 500,
       units = "in")



# #############################################################################
# FIG C6: COUPLE-LEVEL WAGE TRAJECTORIES (educ × exp profile)
# #############################################################################

cat("\n--- Fig C6: Predicted wage profiles ---\n")

# =============================================================================
# FIG 15 (C6): SCATTERPLOT — Education × Experience Wage Profiles
#
# Replaces the predicted-line version with a scatterplot showing raw data
# + linear fits for high vs low education, on a uniform y-axis.
#
# PREREQUISITES: Run after the couple-stacked panel ('stacked') is built
# in HILDA_within_couples_MASTER.R (around line 2400). This code block
# can replace the existing FIG C6 block (lines 4991–5090).
# =============================================================================

cat("\n--- Fig C6 (scatterplot): Education × experience wage profiles ---\n")

# ── 1. Classify workers as high/low education (median split within group) ────

scatter_data <- stacked %>%
  filter(!is.na(ln_wage), !is.na(exp), !is.na(educ)) %>%
  mutate(
    group = case_when(
      is_female == 0 & has_children == 0 ~ "Childless men",
      is_female == 0 & has_children == 1 ~ "Fathers",
      is_female == 1 & has_children == 0 ~ "Childless women",
      is_female == 1 & has_children == 1 ~ "Mothers"
    )
  ) %>%
  filter(!is.na(group))

# Within each group, define high/low education relative to group mean
scatter_data <- scatter_data %>%
  group_by(group) %>%
  mutate(
    educ_group_mean = mean(educ, na.rm = TRUE),
    educ_label = ifelse(
      educ >= educ_group_mean + 1.5,
      "High educ (mean + 3 yr)",
      ifelse(educ <= educ_group_mean - 1.5,
             "Low educ (mean \u2212 3 yr)",
             NA_character_)
    )
  ) %>%
  ungroup() %>%
  filter(!is.na(educ_label))  # Keep only the tails, not the middle

cat(sprintf("  Scatterplot observations: %s (high + low education tails)\n",
            format(nrow(scatter_data), big.mark = ",")))
cat(sprintf("  By group:\n"))
scatter_data %>%
  count(group, educ_label) %>%
  mutate(label = sprintf("    %-20s %-25s N=%s", group, educ_label,
                         format(n, big.mark = ","))) %>%
  pull(label) %>%
  cat(sep = "\n")
cat("\n")

# ── 2. Residualise wages (remove wave FE) for cleaner visual ─────────────────

# Quick within-wave demeaning so profiles are comparable across waves
scatter_data <- scatter_data %>%
  group_by(group, wave) %>%
  mutate(ln_wage_demean = ln_wage - mean(ln_wage, na.rm = TRUE)) %>%
  ungroup()

# ── 3. Set factor levels ─────────────────────────────────────────────────────

scatter_data$group <- factor(scatter_data$group,
                             levels = c("Childless men", "Childless women",
                                        "Fathers", "Mothers"))

scatter_data$educ_label <- factor(scatter_data$educ_label,
                                  levels = c("Low educ (mean \u2212 3 yr)",
                                             "High educ (mean + 3 yr)"))

# ── 4. Plot ──────────────────────────────────────────────────────────────────

fig_c6 <- ggplot(scatter_data,
                 aes(x = exp, y = ln_wage_demean, colour = educ_label)) +
  # Raw data as transparent points
  geom_point(alpha = 0.04, size = 0.3, shape = 16) +
  # Linear fits with SE bands
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              linewidth = 0.8, alpha = 0.2) +
  # Uniform y-axis across all panels
  facet_wrap(~group, nrow = 1) +
  coord_cartesian(ylim = c(-0.6, 0.6)) +
  # Colours
  scale_colour_manual(
    values = c("Low educ (mean \u2212 3 yr)"  = "#2166AC",
               "High educ (mean + 3 yr)" = "#B2182B"),
    labels = c("Low educ (mean \u2212 3 yr)"  = "Low educ (mean \u2212 3 yr)",
               "High educ (mean + 3 yr)" = "High educ (mean + 3 yr)")
  ) +
  labs(
    title    = NULL,
    x        = "Experience (years)",
    y        = "Demeaned ln(hourly wage)",
    colour   = NULL,
    caption  = "Source: HILDA Waves 15\u201324. Couple-stacked panel. Wave-demeaned within group."
  ) +
  theme_paper +
  theme(
    legend.position  = "bottom",
    legend.key.width = unit(0.7, "cm"),
    legend.key.size  = unit(0.3, "cm"),
    legend.text      = element_text(size = 6),
    strip.text       = element_text(size = 7, face = "bold"),
    plot.caption     = element_text(size = 5, hjust = 0)
  )

# ── 5. Save ──────────────────────────────────────────────────────────────────

ggsave("fig15C6_wage_profiles.pdf", fig_c6,
       width = 16/2.54, height = 8/2.54, units = "in")
ggsave("fig15C6_wage_profiles.png", fig_c6,
       width = 16/2.54, height = 8/2.54, dpi = 500, units = "in")

# Copy to output directory
if (exists("outdir") && dir.exists(outdir)) {
  file.copy("fig15C6_wage_profiles.pdf",
            file.path(outdir, "fig15C6_wage_profiles.pdf"), overwrite = TRUE)
  file.copy("fig15C6_wage_profiles.png",
            file.path(outdir, "fig15C6_wage_profiles.png"), overwrite = TRUE)
  cat("  \u2713 Copied to", outdir, "\n")
}

cat("  \u2713 fig15C6_wage_profiles saved (scatterplot version)\n")


# COPY TO OUTPUTS

cat("\n--- Copying to ~/Figure_output_LE/ ---\n")
figs <- list.files(pattern = "^figC[0-9].*\\.(pdf|png)$")
for (f in figs) {
  ok <- file.copy(f, file.path(outdir, f), overwrite = TRUE)
  if (ok) cat(sprintf("  \u2713 %s\n", f))
}

cat("\n")
cat(strrep("=", 70), "\n")
cat("  ALL 6 COUPLE FIGURES COMPLETE\n")
cat(strrep("=", 70), "\n")

# PAPER_FIGURES.R
# All publication-quality figures for journal submission
#
# Self-contained: reads hilda_panel_data.rds, computes everything internally.
#
# OUTPUT (8 figures, PDF + PNG):
#   Fig 1: Wave-by-wave β₂ by group
#   Fig 2: Event study — β₂ around first birth
#   Fig 3: Employment / FT / hours around birth
#   Fig 4: Three-way women coefficient plot (OLS vs FE)
#   Fig 5: Employment rates by group across waves
#   Fig 6: Robustness forest plot
#   Fig 7: Age-at-first-birth gradient
#   Fig 8: Composition drift (education + experience over time)
#
# Requires: tidyverse, fixest, sandwich, lmtest, patchwork


# LOAD DATA

cat(strrep("=", 70), "\n")
cat("  PAPER FIGURES\n")
cat(strrep("=", 70), "\n\n")


# WPI deflators available for no-trim panel rebuild


num_rows    <- format(nrow(panel), big.mark = ",")
num_persons <- format(n_distinct(panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))
num_rows    <- format(nrow(wage), big.mark = ",")
num_persons <- format(n_distinct(wage$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# Group label helper


# #############################################################################
# FIGURE 1: WAVE-BY-WAVE β₂ BY GROUP
# #############################################################################

cat("--- Figure 1: Wave-by-wave \u03b2\u2082 ---\n")

wbw <- tibble()
for (w in 15:24) {
  for (g in c("childless_men_ever", "fathers_ever",
              "never_mothers", "mothers_ever")) {
    d <- wage %>%
      filter(wave == w, group_ever == g) %>%
      mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
             exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
             educ_exp_c = educ_c * exp_c)
    
    if (nrow(d) < 30) next
    
    m <- tryCatch(
      lm(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
           age_sq + married_num, data = d),
      error = function(e) NULL)
    
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      ct <- coeftest(m, vcov = vcovHC(m, "HC1"))
      wbw <- bind_rows(wbw,
                       tibble(wave = w, year = 2000 + w, group = g,
                              beta2 = ct["educ_exp_c", 1], se = ct["educ_exp_c", 2]))
    }
  }
}
wbw$group_label <- factor(label_group(wbw$group),
                          levels = c("Childless men", "Fathers", "Never-mothers", "Mothers (ever)"))

fig1 <- ggplot(wbw, aes(x = year, y = beta2 * 100,
                        colour = group_label, fill = group_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_ribbon(aes(ymin = (beta2 - 1.96*se)*100,
                  ymax = (beta2 + 1.96*se)*100), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = pal4) +
  scale_fill_manual(values = pal4) +
  scale_x_continuous(breaks = 2015:2024) +
  labs(title = expression(paste("Education\u2013Experience Compounding (",
                                beta[2], ") by Year and Group")),
       subtitle = NULL,
       x = NULL, y = expression(hat(beta)[2] %*% 100),
       caption = "Source: HILDA Waves 15\u201324, ages 30\u201349.") +
  theme_paper +
  theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1),
        legend.position = c(0.5, 0.92),
        legend.direction = "horizontal",
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 5.5))

ggsave( "fig1_wave_by_wave_beta2.pdf", fig1, width = 13/2.54, height = 10/2.54, units = "in")
ggsave( "fig1_wave_by_wave_beta2.png", fig1, width = 13/2.54, height = 10/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 2: EVENT STUDY — β₂ AROUND FIRST BIRTH
# #############################################################################

cat("--- Figure 2: Event study \u03b2\u2082 around birth ---\n")

# First birth event per person
birth_events <- panel %>%
  filter(had_birth_this_wave == 1) %>%
  group_by(person_id) %>%
  summarise(birth_wave = min(wave), .groups = "drop")

event_panel <- wage %>%
  inner_join(birth_events, by = "person_id") %>%
  mutate(t = wave - birth_wave) %>%
  filter(t >= -4, t <= 5)

num_rows    <- format(nrow(event_panel), big.mark = ",")
num_persons <- format(n_distinct(event_panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# Rolling 3-wave window β₂ at each event-time
ev_b2 <- tibble()
for (sex in 0:1) {
  sex_label <- ifelse(sex == 0, "Men", "Women")
  for (tt in -4:5) {
    win <- c(max(-4, tt - 1), tt, min(5, tt + 1))
    d <- event_panel %>%
      filter(female == sex, t %in% win) %>%
      mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
             exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
             educ_exp_c = educ_c * exp_c)
    
    if (nrow(d) < 40) next
    
    m <- tryCatch(
      feols(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
              age_sq + married_num | wave,
            data = d, cluster = ~person_id, notes = FALSE),
      error = function(e) NULL)
    
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      s <- summary(m)$coeftable
      ev_b2 <- bind_rows(ev_b2,
                         tibble(t = tt, gender = sex_label, N = nrow(d),
                                beta2 = s["educ_exp_c", 1], se = s["educ_exp_c", 2]))
    }
  }
}

fig2 <- ggplot(ev_b2, aes(x = t, y = beta2 * 100,
                          colour = gender, fill = gender)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
  geom_ribbon(aes(ymin = (beta2 - 1.96*se)*100,
                  ymax = (beta2 + 1.96*se)*100), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  scale_colour_manual(values = pal_gender) +
  scale_fill_manual(values = pal_gender) +
  scale_x_continuous(breaks = -4:5,
                     labels = c(paste0("t\u2212", 4:1), "Birth", paste0("t+", 1:5))) +
  annotate("text", x = -3.2,
           y = max(ev_b2$beta2 * 100, na.rm = TRUE) + 0.03,
           label = "Pre-birth", size = 2.2, colour = "grey40", vjust = 0) +
  annotate("text", x = 2.5,
           y = max(ev_b2$beta2 * 100, na.rm = TRUE) + 0.03,
           label = "Post-birth", size = 2.2, colour = "grey40", vjust = 0) +
  labs(title = expression(paste("Education\u2013Experience Compounding (",
                                beta[2], ") Around First Birth")),
       subtitle = NULL,
       x = "Years relative to first birth",
       y = expression(hat(beta)[2] %*% 100),
       caption = "Source: HILDA Waves 15\u201324. Sample restricted to individuals with observed first birth during panel.") +
  theme_paper +
  theme(legend.position = c(0.92, 0.92),
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 5.5))

ggsave( "fig2_event_study_beta2.pdf", fig2, width = 13/2.54, height = 10/2.54, units = "in")
ggsave( "fig2_event_study_beta2.png", fig2, width = 13/2.54, height = 10/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 3: EMPLOYMENT / FULL-TIME / HOURS AROUND BIRTH
# #############################################################################

cat("--- Figure 3: Employment around birth ---\n")

# Derive birth event wave from ever_parent transitions.
# This is more robust than had_birth_this_wave, which may be NA/absent
# depending on how the panel RDS was constructed.
# Identify genuine transitions: person must have been OBSERVED as childless
# (ever_parent == 0) in at least one wave that precedes their first parent wave.
# This avoids the lag(default=0) artefact that flags people who enter the panel
# already as parents (in any wave 15–24) as false transitions.
# This exactly mirrors the transition logic in Part A and should yield ~1,985
# genuine transitions (~927 men + ~1,058 women).
birth_events_fig3 <- panel %>%
  filter(!is.na(ever_parent)) %>%
  group_by(person_id) %>%
  filter(
    any(ever_parent == 0L) &
      any(ever_parent == 1L) &
      min(wave[ever_parent == 0L]) < min(wave[ever_parent == 1L])
  ) %>%
  summarise(birth_wave = min(wave[ever_parent == 1L]), .groups = "drop")

cat(sprintf("  birth_events_fig3: %d genuine within-panel transitions\n",
            nrow(birth_events_fig3)))
cat(sprintf("  (expected ~1,985: ~927 men + ~1,058 women from Part A)\n"))

birth_emp <- panel %>%
  inner_join(birth_events_fig3, by = "person_id") %>%
  mutate(t = wave - birth_wave) %>%
  filter(t >= -3, t <= 4) %>%
  group_by(t, female) %>%
  summarise(
    emp   = mean(employed == 1, na.rm = TRUE) * 100,
    ft    = mean(fulltime == 1, na.rm = TRUE) * 100,
    hours = mean(hours_worked_clean, na.rm = TRUE),
    N     = n(),
    .groups = "drop"
  ) %>%
  mutate(gender = ifelse(female == 0, "Men", "Women"))

cat(sprintf("  birth_emp rows: %d\n", nrow(birth_emp)))

# Print table for console verification
if (nrow(birth_emp) > 0) {
  cat(sprintf("\n  %3s  %-6s  %5s  %8s  %8s  %8s\n",
              "t", "Gender", "N", "Emp%", "FT%", "Hours"))
  cat("  ", strrep("-", 47), "\n")
  for (i in 1:nrow(birth_emp)) {
    r <- birth_emp[i, ]
    cat(sprintf("  %+2d   %-6s  %5d  %7.1f%%  %7.1f%%  %7.1f\n",
                r$t, r$gender, r$N, r$emp, r$ft, r$hours))
  }
  cat("\n")
} else {
  cat("  WARNING: birth_emp is empty — Figure 3 will not be generated.\n")
  cat("  Check that panel contains ever_parent transitions.\n")
}

if (nrow(birth_emp) > 0) {
  p3a <- ggplot(birth_emp, aes(x = t, colour = gender)) +
    geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
    geom_line(aes(y = emp), linewidth = 1) +
    geom_point(aes(y = emp), size = 2) +
    scale_colour_manual(values = pal_gender) +
    labs(title = "A. Employment rate", y = "%", x = NULL) +
    theme_paper + theme(legend.position = "none")
  
  p3b <- ggplot(birth_emp, aes(x = t, colour = gender)) +
    geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
    geom_line(aes(y = ft), linewidth = 1) +
    geom_point(aes(y = ft), size = 2) +
    scale_colour_manual(values = pal_gender) +
    labs(title = "B. Full-time rate", y = "%", x = NULL) +
    theme_paper + theme(legend.position = "none")
  
  p3c <- ggplot(birth_emp, aes(x = t, colour = gender)) +
    geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey40") +
    geom_line(aes(y = hours), linewidth = 1) +
    geom_point(aes(y = hours), size = 2) +
    scale_colour_manual(values = pal_gender) +
    labs(title = "C. Weekly hours", y = "Hours", x = "Years from birth") +
    theme_paper
  
  fig3 <- (p3a | p3b | p3c) +
    plot_annotation(
      title = "Labour Market Outcomes Around First Birth",
      subtitle = "Broad sample (employed + non-employed). Vertical dotted line = birth event.",
      caption = "Source: HILDA Waves 15\u201324.",
      theme = theme(plot.title = element_text(size = 7.5, face = "bold"),
                    plot.subtitle = element_text(size = 6, colour = "grey40"),
                    plot.caption = element_text(size = 6, colour = "grey50")))
  
  tryCatch({
    ggsave("fig3_employment_birth.pdf", fig3, width = 18/2.54, height = 10/2.54, units = "in")
    ggsave("fig3_employment_birth.png", fig3, width = 18/2.54, height = 10/2.54, dpi = 500, units = "in")
    for (ext in c(".pdf", ".png")) {
      ff <- paste0("fig3_employment_birth", ext)
      if (file.exists(ff)) file.copy(ff, file.path(outdir, ff), overwrite = TRUE)
    }
    cat("  ✓ fig3_employment_birth saved\n")
  }, error = function(e) cat("  ERROR saving fig3:", e$message, "\n"))
} # end if nrow > 0



# #############################################################################
# FIGURE 4: THREE-WAY WOMEN COEFFICIENT PLOT
# #############################################################################

cat("--- Figure 4: Three-way women coefplot ---\n")

tw_data <- tibble()
for (g in c("never_mothers", "active_mothers", "post_mothers")) {
  d <- wage %>%
    filter(group_3way_women == g) %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c)
  
  for (est_info in list(
    list(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
         age_sq + married_num | wave, "OLS"),
    list(ln_hourly_wage_real ~ educ_exp_c + experience_years +
         age_sq + married_num | person_id + wave, "FE"))) {
    
    m <- tryCatch(feols(est_info[[1]], data = d, cluster = ~person_id,
                        notes = FALSE), error = function(e) NULL)
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      s <- summary(m)$coeftable
      tw_data <- bind_rows(tw_data,
                           tibble(group = g, estimator = est_info[[2]], N = nrow(d),
                                  beta2 = s["educ_exp_c", 1], se = s["educ_exp_c", 2]))
    }
  }
}

tw_data$group_label <- factor(
  case_when(tw_data$group == "never_mothers"  ~ "Never-mothers",
            tw_data$group == "active_mothers" ~ "Active mothers",
            tw_data$group == "post_mothers"   ~ "Post-mothers"),
  levels = c("Never-mothers", "Active mothers", "Post-mothers"))

cat("\n  Three-way women \u03b2\u2082 estimates:\n")
cat(sprintf("  %-18s  %-5s  %8s  %10s\n", "Group", "Est.", "N", "b2 x100"))
cat("  ", strrep("-", 50), "\n")
for (i in 1:nrow(tw_data)) {
  r <- tw_data[i, ]
  p_val <- 2 * pnorm(-abs(r$beta2 / r$se))
  cat(sprintf("  %-18s  %-5s  %8s  %+.4f%%%s\n",
              as.character(r$group_label), r$estimator,
              format(r$N, big.mark = ","),
              r$beta2 * 100, stars_fn(p_val)))
}

fig4 <- ggplot(tw_data,
               aes(x = group_label, y = beta2 * 100, colour = estimator)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(ymin = (beta2 - 1.96*se)*100,
                      ymax = (beta2 + 1.96*se)*100),
                  position = position_dodge(width = 0.5),
                  size = 0.7, linewidth = 0.9) +
  scale_colour_manual(values = c("OLS" = "#2166AC", "FE" = "#B2182B")) +
  labs(
    title = expression(paste("Three-Way Women Split: ", beta[2],
                             " (OLS vs Individual FE)")),
    subtitle = "Post-mothers = ever-parent with no current dependent children. 95% CI.",
    x = NULL, y = expression(hat(beta)[2] %*% 100),
    colour = NULL,
    caption = "Source: HILDA Waves 15\u201324, ages 30\u201349. Absorbing definition."
  ) +
  theme_paper +
  theme(legend.position = c(0.5, 0.92),
        legend.direction = "horizontal",
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 5.5))

ggsave( "fig4_threeway_coefplot.pdf", fig4, width = 13/2.54, height = 8/2.54, units = "in")
ggsave( "fig4_threeway_coefplot.png", fig4, width = 13/2.54, height = 8/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 5: EMPLOYMENT RATES BY GROUP ACROSS WAVES
# #############################################################################

cat("--- Figure 5: Employment across waves ---\n")

emp_wave <- panel %>%
  filter(!is.na(group_ever)) %>%
  group_by(year, group_ever) %>%
  summarise(emp = mean(employed == 1, na.rm = TRUE) * 100,
            N = n(), .groups = "drop") %>%
  mutate(group_label = factor(label_group(group_ever),
                              levels = c("Childless men", "Fathers", "Never-mothers", "Mothers (ever)")))


cat("\n  Employment rate by group and year:\n")
cat(sprintf("  %4s  %-20s  %7s  %6s\n", "Year", "Group", "N", "Emp%"))
cat("  ", strrep("-", 45), "\n")
for (i in 1:nrow(emp_wave)) {
  r <- emp_wave[i, ]
  cat(sprintf("  %4d  %-20s  %7d  %5.1f%%\n",
              r$year, as.character(r$group_label), r$N, r$emp))
}
fig5 <- ggplot(emp_wave, aes(x = year, y = emp, colour = group_label)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = pal4) +
  scale_x_continuous(breaks = 2015:2024) +
  scale_y_continuous(limits = c(60, 100)) +
  labs(title = "Employment Rate by Parenthood Status Over Time",
       subtitle = "Broad sample (ages 30\u201349). Absorbing (ever-parent) definition.",
       x = NULL, y = "Employment rate (%)",
       caption = "Source: HILDA Waves 15\u201324.") +
  theme_paper +
  theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1))

ggsave( "fig5_employment_waves.pdf", fig5, width = 13/2.54, height = 8/2.54, units = "in")
ggsave( "fig5_employment_waves.png", fig5, width = 13/2.54, height = 8/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 6: ROBUSTNESS FOREST PLOT
# #############################################################################

cat("--- Figure 6: Robustness forest plot ---\n")

# Estimate FE β₂ across specifications for childless men + never-mothers
est_fe <- function(data, gvar, gval, spec_label) {
  d <- data %>%
    filter(.data[[gvar]] == gval, in_wage_sample == 1) %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c) %>%
    filter(complete.cases(ln_hourly_wage_real, educ_exp_c, experience_years,
                          age_sq, married_num))
  if (nrow(d) < 80) return(NULL)
  m <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  if (is.null(m) || !("educ_exp_c" %in% names(coef(m)))) return(NULL)
  s <- summary(m)$coeftable
  tibble(spec = spec_label, group = gval, N = nrow(d),
         beta2 = s["educ_exp_c", 1], se = s["educ_exp_c", 2])
}

specs <- list(
  list(panel, "Baseline"),
  list(panel %>% filter(age >= 25 & age <= 54), "Age 25\u201354"),
  list(panel %>% filter(age >= 35 & age <= 49), "Age 35\u201349"),
  list(panel %>% filter(fulltime == 1), "Full-time only"),
  list(panel %>% filter(fulltime == 0, employed == 1), "Part-time only"),
  list(panel %>% filter(!(wave %in% c(20, 21))), "Excl. COVID")
)

# Tighter trim
panel_trim <- panel %>%
  filter(in_wage_sample == 1) %>%
  group_by(female) %>%
  mutate(p01 = quantile(hourly_wage_clean, 0.01, na.rm = TRUE),
         p99 = quantile(hourly_wage_clean, 0.99, na.rm = TRUE)) %>%
  ungroup() %>%
  filter(hourly_wage_clean >= p01, hourly_wage_clean <= p99)
specs <- c(specs, list(list(panel_trim, "Trim 1/99")))

# No trim
panel_notrim <- panel %>%
  filter(employed == 1, !is.na(hourly_wage_clean), hourly_wage_clean > 0) %>%
  left_join(wpi_data, by = "wave") %>%
  mutate(ln_hourly_wage_real = log(hourly_wage_clean * deflator), in_wage_sample = 1L)
specs <- c(specs, list(list(panel_notrim, "No trim")))

rob <- tibble()
for (sp in specs) {
  for (g in c("childless_men_ever", "never_mothers")) {
    r <- est_fe(sp[[1]], "group_ever", g, sp[[2]])
    if (!is.null(r)) rob <- bind_rows(rob, r)
  }
}

rob$group_label <- factor(
  ifelse(rob$group == "childless_men_ever", "Childless men", "Never-mothers"),
  levels = c("Childless men", "Never-mothers"))
rob$spec <- factor(rob$spec, levels = rev(unique(rob$spec)))

cat("\n  Robustness FE b2 across specifications:\n")
cat(sprintf("  %-22s  %-20s  %7s  %10s\n",
            "Spec", "Group", "N", "FE b2 x100"))
cat("  ", strrep("-", 65), "\n")
for (i in 1:nrow(rob)) {
  r <- rob[i, ]
  p_val <- 2 * pnorm(-abs(r$beta2 / r$se))
  cat(sprintf("  %-22s  %-20s  %7d  %+.4f%%%s\n",
              as.character(r$spec), as.character(r$group_label),
              r$N, r$beta2 * 100, stars_fn(p_val)))
}

fig6 <- ggplot(rob, aes(x = beta2 * 100, y = spec, colour = group_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(xmin = (beta2 - 1.96*se)*100,
                      xmax = (beta2 + 1.96*se)*100),
                  position = position_dodge(width = 0.6),
                  size = 0.5, linewidth = 0.7) +
  scale_colour_manual(values = c("Childless men" = "#2166AC",
                                 "Never-mothers" = "#B2182B")) +
  labs(
    title = expression(paste("Robustness: FE ", beta[2],
                             " Across Specifications")),
    subtitle = NULL,
    x = expression(hat(beta)[2] %*% 100), y = NULL,
    caption = "Source: HILDA Waves 15\u201324."
  ) +
  theme_paper +
  theme(legend.position = "right",
        panel.grid.major.y = element_line(colour = "grey92"))

ggsave( "fig6_robustness_forest.pdf", fig6, width = 13/2.54, height = 9/2.54, units = "in")
ggsave( "fig6_robustness_forest.png", fig6, width = 13/2.54, height = 9/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 7: AGE AT FIRST BIRTH GRADIENT
# #############################################################################

cat("--- Figure 7: Age-at-first-birth gradient ---\n")

# BUG FIX: compute centering reference means from the FULL mothers sample
# before the sub-group loop, so all AFB groups share a common reference.
mothers <- wage %>%
  filter(group_ever == "mothers_ever", !is.na(approx_age_at_first_birth)) %>%
  mutate(afb_group = case_when(
    approx_age_at_first_birth < 25 ~ "Early (<25)",
    approx_age_at_first_birth < 32 ~ "Mid (25\u201331)",
    TRUE ~ "Late (32+)"
  ))
educ_mean_ref_fig <- mean(mothers$educ_years,      na.rm = TRUE)
exp_mean_ref_fig  <- mean(mothers$experience_years, na.rm = TRUE)

afb_data <- tibble()
for (afb in c("Early (<25)", "Mid (25\u201331)", "Late (32+)")) {
  d <- mothers %>%
    filter(afb_group == afb) %>%
    mutate(educ_c     = educ_years      - educ_mean_ref_fig,
           exp_c      = experience_years - exp_mean_ref_fig,
           educ_exp_c = educ_c * exp_c)
  
  m <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL)
  
  if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
    s <- summary(m)$coeftable
    afb_data <- bind_rows(afb_data,
                          tibble(afb_group = afb, N = nrow(d), N_id = n_distinct(d$person_id),
                                 mean_afb = mean(d$approx_age_at_first_birth),
                                 mean_educ = mean(d$educ_years, na.rm = TRUE),
                                 beta2 = s["educ_exp_c", 1], se = s["educ_exp_c", 2]))
  }
}

# Add never-mothers benchmark
nm_d <- wage %>%
  filter(group_ever == "never_mothers") %>%
  mutate(educ_c     = educ_years      - mean(educ_years,      na.rm = TRUE),
         exp_c      = experience_years - mean(experience_years, na.rm = TRUE),
         educ_exp_c = educ_c * exp_c)
nm_m <- feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
                age_sq + married_num | person_id + wave,
              data = nm_d, cluster = ~person_id, notes = FALSE)
nm_b2 <- summary(nm_m)$coeftable["educ_exp_c", 1]
nm_se <- summary(nm_m)$coeftable["educ_exp_c", 2]

afb_data$afb_group <- factor(afb_data$afb_group,
                             levels = c("Early (<25)", "Mid (25\u201331)", "Late (32+)"))

cat("\n  AFB gradient FE b2 by age at first birth:\n")
cat(sprintf("  %-14s  %7s %7s  %8s  %7s  %10s\n",
            "AFB group", "N", "N_id", "Mean AFB", "Mean Ed", "FE b2 x100"))
cat("  ", strrep("-", 65), "\n")
for (i in 1:nrow(afb_data)) {
  r <- afb_data[i, ]
  p_val <- 2 * pnorm(-abs(r$beta2 / r$se))
  cat(sprintf("  %-14s  %7d %7d  %8.1f  %7.1f  %+.4f%%%s\n",
              as.character(r$afb_group), r$N, r$N_id,
              r$mean_afb, r$mean_educ,
              r$beta2 * 100, stars_fn(p_val)))
}
cat(sprintf("  %-14s  (reference)  FE b2 = %+.4f%%%s\n",
            "Never-mothers", nm_b2 * 100,
            stars_fn(2 * pnorm(-abs(nm_b2 / nm_se)))))

fig7 <- ggplot(afb_data, aes(x = afb_group, y = beta2 * 100)) +
  # Never-mothers benchmark band
  annotate("rect", xmin = 0.4, xmax = 3.6,
           ymin = (nm_b2 - 1.96*nm_se)*100, ymax = (nm_b2 + 1.96*nm_se)*100,
           fill = "#B2182B", alpha = 0.08) +
  geom_hline(yintercept = nm_b2 * 100, linetype = "dashed", colour = "#B2182B",
             linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(ymin = (beta2 - 1.96*se)*100,
                      ymax = (beta2 + 1.96*se)*100),
                  colour = "#D6604D", size = 0.8, linewidth = 1) +
  # N and Educ labels: to the LEFT of each point, at the point y-value
  geom_text(aes(y = beta2 * 100,
                label = sprintf("N=%s\nEduc=%.1f yr",
                                format(N_id, big.mark = ","), mean_educ)),
            hjust = 1.25, size = 1.9, colour = "grey40", lineheight = 0.85) +
  # Never-mothers label: inside the pink CI band at left, below dashed line
  annotate("text", x = 0.5, y = (nm_b2 - 0.4*(nm_b2 - (nm_b2 - 1.96*nm_se))) * 100,
           label = "Never-\nmothers", colour = "#B2182B",
           size = 1.9, hjust = 0, vjust = 0.5, fontface = "italic",
           lineheight = 0.85) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.22))) +
  labs(
    title = expression(paste("Motherhood Timing and Compounding: FE ",
                             beta[2], " by Age at First Birth")),
    subtitle = NULL,
    x = "Age at first birth", y = expression(hat(beta)[2] %*% 100),
    caption = "Source: HILDA Waves 15\u201324, ages 30\u201349. Red dashed line = never-mothers benchmark (95% CI band)."
  ) +
  theme_paper

ggsave( "fig7_age_first_birth.pdf", fig7, width = 13/2.54, height = 10/2.54, units = "in")
ggsave( "fig7_age_first_birth.png", fig7, width = 13/2.54, height = 10/2.54, dpi = 500, units = "in")


# #############################################################################
# FIGURE 8: COMPOSITION DRIFT
# #############################################################################

cat("--- Figure 8: Composition drift ---\n")

comp <- wage %>%
  filter(!is.na(group_ever)) %>%
  group_by(year, group_ever) %>%
  summarise(
    N = n(),
    educ = mean(educ_years, na.rm = TRUE),
    exp  = mean(experience_years, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(group_label = factor(label_group(group_ever),
                              levels = c("Childless men", "Fathers", "Never-mothers", "Mothers (ever)")))

comp_long <- comp %>%
  pivot_longer(cols = c(educ, exp), names_to = "variable", values_to = "value") %>%
  mutate(variable = factor(
    ifelse(variable == "educ", "Mean education (years)", "Mean experience (years)"),
    levels = c("Mean education (years)", "Mean experience (years)")))

fig8 <- ggplot(comp_long, aes(x = year, y = value, colour = group_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_wrap(~variable, scales = "free_y") +
  scale_colour_manual(values = pal4) +
  scale_x_continuous(breaks = 2015:2024, labels = as.character(2015:2024)) +
  labs(title = "Sample Composition Over Time",
       subtitle = "Wage sample, absorbing (ever-parent) definition.",
       x = NULL, y = NULL,
       caption = "Source: HILDA Waves 15\u201324, ages 30\u201349.") +
  theme_paper +
  theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1))

ggsave( "fig8_composition_drift.pdf", fig8, width = 14/2.54, height = 8/2.54, units = "in")
ggsave( "fig8_composition_drift.png", fig8, width = 14/2.54, height = 8/2.54, dpi = 500, units = "in")


# COPY ALL TO OUTPUTS

cat("\n--- Copying to ~/Figure_output_LE/ ---\n")
figs <- list.files(pattern = "^fig[0-9].*\\.(pdf|png)$")
for (f in figs) {
  ok <- file.copy(f, file.path(outdir, f), overwrite = TRUE)
  if (ok) cat(sprintf("  \u2713 %s\n", f))
}

# Save intermediate data for reproducibility
saveRDS(wbw, "wave_by_wave_beta2.rds")
saveRDS(ev_b2, "event_study_beta2.rds")
saveRDS(rob, "robustness_forest_data.rds")
saveRDS(afb_data, "age_first_birth_beta2.rds")
write_csv(ev_b2, "event_study_beta2.csv")
write_csv(rob, "robustness_forest_data.csv")

cat("\n")
cat(strrep("=", 70), "\n")
cat("  ALL 8 FIGURES COMPLETE\n")
cat(strrep("=", 70), "\n")


# PAPER_TABLES_FIGURES.R
# High-priority remaining items for journal submission
#
# PART 1: Birth event study — β₂ before/after birth (2.13, 3.15, 6.9)
# PART 2: Selection diagnostics (2.2, 2.8–2.10, 2.11–2.12)
# PART 3: Composition drift (4.10)
# PART 4: Paper-ready figures (6.6–6.8)
# PART 5: Paper-ready tables (6.1, 6.3–6.5)
#
# Requires: hilda_panel_data.rds, wave_by_wave_beta2.rds


# Colour palette for groups
group_cols <- c(
  "Childless men" = "#2166AC",
  "Fathers"       = "#67A9CF",
  "Never-mothers" = "#B2182B",
  "Mothers (ever)" = "#EF8A62",
  "Active mothers" = "#D6604D",
  "Post-mothers"  = "#F4A582"
)

# 0. LOAD DATA

cat(strrep("=", 80), "\n")
cat("  PAPER TABLES & FIGURES + EVENT STUDY\n")
cat(strrep("=", 80), "\n\n")

num_rows    <- format(nrow(panel), big.mark = ",")
num_persons <- format(n_distinct(panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))




# #############################################################################
# PART 1: BIRTH EVENT STUDY — β₂ AROUND BIRTH EVENTS (2.13, 3.15, 6.9)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  PART 1: BIRTH EVENT STUDY — β₂ BEFORE/AFTER BIRTH\n")
cat(strrep("#", 80), "\n")

# --- 1A. Identify birth events and create event-time variable ---
cat("\n--- 1A. Identify birth events ---\n")

# For each person, find the first wave they had a birth
birth_events <- panel %>%
  filter(had_birth_this_wave == 1) %>%
  group_by(person_id) %>%
  summarise(birth_wave = min(wave), .groups = "drop")

cat(sprintf("  Individuals with birth during panel: %s\n",
            format(nrow(birth_events), big.mark = ",")))
cat(sprintf("    Women: %s\n",
            format(nrow(birth_events %>%
                          inner_join(panel %>% filter(female == 1) %>%
                                       distinct(person_id), by = "person_id")), big.mark = ",")))
cat(sprintf("    Men: %s\n",
            format(nrow(birth_events %>%
                          inner_join(panel %>% filter(female == 0) %>%
                                       distinct(person_id), by = "person_id")), big.mark = ",")))

# Create event-time panel for those with births
event_panel <- wage %>%
  inner_join(birth_events, by = "person_id") %>%
  mutate(
    event_time = wave - birth_wave,
    # Window: -4 to +5
    event_time_win = pmax(-4, pmin(event_time, 5))
  ) %>%
  filter(event_time >= -4 & event_time <= 5)

num_rows    <- format(nrow(event_panel), big.mark = ",")
num_persons <- format(n_distinct(event_panel$person_id), big.mark = ",")
cat(paste(num_rows, "obs |", num_persons, "individuals\n"))

# --- 1B. Rolling-window β₂ estimation ---
cat("\n--- 1B. Rolling-window β₂ by event time ---\n")

# For each event_time window, estimate β₂ separately for men and women
# Use 3-wave rolling windows for sufficient N

event_beta2 <- tibble()

for (gender in c(0, 1)) {
  gender_label <- ifelse(gender == 0, "Men", "Women")
  
  for (t in -4:5) {
    # Use a 3-wave window centred on t (or t, t+1 for endpoints)
    window <- c(max(-4, t-1), t, min(5, t+1))
    d <- event_panel %>%
      filter(female == gender, event_time_win %in% window) %>%
      mutate(
        educ_c = educ_years - mean(educ_years, na.rm = TRUE),
        exp_c = experience_years - mean(experience_years, na.rm = TRUE),
        educ_exp_c = educ_c * exp_c
      )
    
    if (nrow(d) < 50) next
    
    m <- tryCatch(
      feols(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
              age_sq + married_num | wave,
            data = d, cluster = ~person_id, notes = FALSE),
      error = function(e) NULL
    )
    
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      s <- summary(m)$coeftable
      b <- s["educ_exp_c", "Estimate"]
      se <- s["educ_exp_c", "Std. Error"]
      p <- s["educ_exp_c", "Pr(>|t|)"]
      
      event_beta2 <- bind_rows(event_beta2,
                               tibble(event_time = t, gender = gender_label,
                                      beta2 = b, se = se, pval = p, N = nrow(d)))
    }
  }
}

# Print
cat(sprintf("\n  %5s  %-8s  %7s  %10s  %6s\n",
            "t", "Gender", "N", "β₂×100", "p"))
cat("  ", strrep("-", 45), "\n")
for (i in 1:nrow(event_beta2)) {
  r <- event_beta2[i,]
  cat(sprintf("  %+3d    %-8s  %7d  %+.4f%%%s  %.3f\n",
              r$event_time, r$gender, r$N,
              r$beta2 * 100, stars_fn(r$pval), r$pval))
}

# --- 1C. Event study figure ---
cat("\n--- 1C. Event study figure ---\n")

p_event <- ggplot(event_beta2,
                  aes(x = event_time, y = beta2 * 100, colour = gender, fill = gender)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey30") +
  geom_ribbon(aes(ymin = (beta2 - 1.96*se)*100,
                  ymax = (beta2 + 1.96*se)*100),
              alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  scale_colour_manual(values = c("Men" = "#2166AC", "Women" = "#B2182B")) +
  scale_fill_manual(values = c("Men" = "#2166AC", "Women" = "#B2182B")) +
  scale_x_continuous(breaks = -4:5,
                     labels = c(paste0("t", -4:-1), "Birth", paste0("t+", 1:5))) +
  labs(
    title = expression(paste("Education-Experience Compounding (", beta[2],
                             ") Around First Birth")),
    subtitle = "3-wave rolling OLS with 95% CI. Vertical line = birth event.",
    x = "Years relative to first birth",
    y = expression(beta[2] %*% 100)
  ) +
  theme_paper +
  annotate("text", x = -3, y = max(event_beta2$beta2*100, na.rm = TRUE) * 0.9,
           label = "Pre-birth", hjust = 0, size = 2.2, colour = "grey40") +
  annotate("text", x = 1, y = max(event_beta2$beta2*100, na.rm = TRUE) * 0.9,
           label = "Post-birth", hjust = 0, size = 2.2, colour = "grey40")

ggsave("fig_event_study_beta2.pdf", p_event, width = 13/2.54, height = 10/2.54, units = "in")
ggsave("fig_event_study_beta2.png", p_event, width = 13/2.54, height = 10/2.54, dpi = 500, units = "in"
)
cat("  Saved: fig_event_study_beta2.pdf / .png\n")


# --- 1D. Pre vs post β₂ formal test ---
cat("\n--- 1D. Pre vs post birth: formal β₂ comparison ---\n")

for (gender in c(0, 1)) {
  gender_label <- ifelse(gender == 0, "Men", "Women")
  
  for (period in c("pre", "post")) {
    
    # Define period condition OUTSIDE filter
    period_condition <- if (period == "pre") {
      event_panel$event_time < 0
    } else {
      event_panel$event_time >= 1
    }
    
    d <- event_panel %>%
      filter(female == gender & period_condition) %>%
      mutate(
        educ_c = educ_years - mean(educ_years, na.rm = TRUE),
        exp_c  = experience_years - mean(experience_years, na.rm = TRUE),
        educ_exp_c = educ_c * exp_c
      )
    
    m <- tryCatch(
      feols(
        ln_hourly_wage_real ~ educ_exp_c + experience_years +
          age_sq + married_num | person_id + wave,
        data = d,
        cluster = ~person_id,
        notes = FALSE
      ),
      error = function(e) NULL
    )
    
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      s <- summary(m)$coeftable
      b <- s["educ_exp_c", "Estimate"]
      p <- s["educ_exp_c", "Pr(>|t|)"]
      
      cat(sprintf("  %-8s %-5s  FE β₂ = %+.4f%%%s  N=%s\n",
                  gender_label, period, b * 100, stars_fn(p),
                  format(nrow(d), big.mark = ",")))
    }
  }
}

# #############################################################################
# PART 2: SELECTION DIAGNOSTICS (2.2, 2.8–2.12)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  PART 2: SELECTION DIAGNOSTICS\n")
cat(strrep("#", 80), "\n")

# --- 2.2 Employment transitions after birth ---
cat("\n--- 2.2 Employment transitions after birth ---\n")

birth_emp <- panel %>%
  inner_join(birth_events, by = "person_id") %>%
  mutate(event_time = wave - birth_wave) %>%
  filter(event_time >= -2 & event_time <= 3) %>%
  group_by(female, event_time) %>%
  summarise(
    N = n(),
    emp_rate = mean(employed == 1, na.rm = TRUE),
    ft_rate = mean(fulltime == 1, na.rm = TRUE),
    mean_hours = mean(hours_worked_clean, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(gender = ifelse(female == 0, "Men", "Women"))

cat(sprintf("  %5s  %-6s  %7s  %8s  %8s  %8s\n",
            "t", "Gender", "N", "Emp%", "FT%", "Hours"))
cat("  ", strrep("-", 50), "\n")
for (i in 1:nrow(birth_emp)) {
  r <- birth_emp[i,]
  cat(sprintf("  %+3d    %-6s  %7d  %7.1f%%  %7.1f%%  %7.1f\n",
              r$event_time, r$gender, r$N,
              r$emp_rate * 100, r$ft_rate * 100, r$mean_hours))
}

# Figure: employment around birth
p_emp_birth <- ggplot(birth_emp, aes(x = event_time, colour = gender)) +
  geom_vline(xintercept = -0.5, linetype = "dotted", colour = "grey30") +
  geom_line(aes(y = emp_rate * 100), linewidth = 1) +
  geom_point(aes(y = emp_rate * 100), size = 2.5) +
  geom_line(aes(y = ft_rate * 100), linetype = "dashed", linewidth = 0.8) +
  scale_colour_manual(values = c("Men" = "#2166AC", "Women" = "#B2182B")) +
  scale_x_continuous(breaks = -2:3) +
  labs(title = "Employment and Full-Time Rates Around First Birth",
       subtitle = "Solid = employment rate; Dashed = full-time rate",
       x = "Years relative to first birth", y = "Percentage") +
  theme_paper

ggsave("fig_employment_birth.pdf", p_emp_birth, width = 18/2.54, height = 10/2.54, units = "in")
ggsave("fig_employment_birth.png", p_emp_birth, width = 18/2.54, height = 10/2.54, dpi = 500, units = "in"
)
cat("  Saved: fig_employment_birth.pdf / .png\n")


# --- 2.8–2.9 Stayer vs leaver comparison ---
cat("\n--- 2.8–2.9 Stayer vs leaver comparison ---\n")

# Stayers: observed in 8+ waves; leavers: observed in ≤ 3 waves
person_waves <- panel %>%
  group_by(person_id) %>%
  summarise(n_waves = n_distinct(wave),
            first_wave = min(wave),
            .groups = "drop")

stayer_leaver <- panel %>%
  left_join(person_waves, by = "person_id") %>%
  mutate(stayer = ifelse(n_waves >= 8, "Stayer (8+ waves)",
                         ifelse(n_waves <= 3, "Leaver (≤3 waves)", "Middle")))

cat("\n  Distribution:\n")
stayer_leaver %>%
  distinct(person_id, stayer) %>%
  count(stayer) %>%
  print()

# Compare on observables at first observation
first_obs <- stayer_leaver %>%
  group_by(person_id) %>%
  arrange(wave) %>%
  slice(1) %>%
  ungroup()

cat("\n  Stayer vs Leaver characteristics (first observation):\n")
cat(sprintf("  %-20s  %12s  %12s  %8s\n",
            "Variable", "Stayer", "Leaver", "p-value"))
cat("  ", strrep("-", 55), "\n")

for (v in c("educ_years", "experience_years", "age",
            "ln_hourly_wage_real", "hours_worked_clean")) {
  s <- first_obs %>% filter(stayer %in% c("Stayer (8+ waves)", "Leaver (≤3 waves)"))
  if (v %in% names(s)) {
    tt <- tryCatch(t.test(s[[v]] ~ s$stayer), error = function(e) NULL)
    if (!is.null(tt)) {
      means <- s %>% group_by(stayer) %>% summarise(m = mean(.data[[v]], na.rm = TRUE))
      s_val <- means$m[means$stayer == "Stayer (8+ waves)"]
      l_val <- means$m[means$stayer == "Leaver (≤3 waves)"]
      cat(sprintf("  %-20s  %12.2f  %12.2f  %8.4f%s\n",
                  v, s_val, l_val, tt$p.value, stars_fn(tt$p.value)))
    }
  }
}

# β₂ for stayers vs full sample
cat("\n  β₂ for stayers (8+ waves) vs full sample:\n")
for (g in c("childless_men_ever", "fathers_ever",
            "never_mothers", "mothers_ever")) {
  for (stype in c("Stayer (8+ waves)", "all")) {
    d <- if (stype == "all") {
      wage %>% filter(group_ever == g)
    } else {
      stayer_leaver %>% filter(group_ever == g, stayer == stype, in_wage_sample == 1)
    }
    d <- d %>%
      mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
             exp_c = experience_years - mean(experience_years, na.rm = TRUE),
             educ_exp_c = educ_c * exp_c)
    
    m <- tryCatch(
      feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
              age_sq + married_num | person_id + wave,
            data = d, cluster = ~person_id, notes = FALSE),
      error = function(e) NULL
    )
    
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      s <- summary(m)$coeftable
      b <- s["educ_exp_c", "Estimate"]
      p <- s["educ_exp_c", "Pr(>|t|)"]
      cat(sprintf("  %-25s %-10s  FE β₂=%+.4f%%%s  N=%s\n",
                  g, stype, b*100, stars_fn(p),
                  format(nrow(d), big.mark = ",")))
    }
  }
}


# --- 2.11–2.12 Motherhood transition analysis ---
cat("\n--- 2.11–2.12 Motherhood transition analysis ---\n")

# Women who start as childless and transition
women_start <- panel %>%
  filter(female == 1) %>%
  group_by(person_id) %>%
  arrange(wave) %>%
  mutate(first_status = first(ever_parent)) %>%
  ungroup()

childless_start <- women_start %>%
  filter(first_status == 0) %>%
  distinct(person_id)

transition_women <- women_start %>%
  filter(person_id %in% childless_start$person_id) %>%
  group_by(person_id) %>%
  summarise(
    transitioned = any(ever_parent == 1),
    n_waves = n_distinct(wave),
    mean_educ = mean(educ_years, na.rm = TRUE),
    mean_exp_first = first(experience_years),
    .groups = "drop"
  )

cat(sprintf("  Women starting childless: %s\n",
            format(nrow(transition_women), big.mark = ",")))
cat(sprintf("  Transitioned to mother: %s (%.1f%%)\n",
            sum(transition_women$transitioned),
            100 * mean(transition_women$transitioned)))
cat(sprintf("  Stayed childless: %s (%.1f%%)\n",
            sum(!transition_women$transitioned),
            100 * mean(!transition_women$transitioned)))

# Compare transitioners vs stayers
cat("\n  Pre-transition characteristics:\n")
cat(sprintf("  %-25s  %12s  %12s  %8s\n",
            "", "Transitioned", "Stayed", "p-value"))
for (v in c("mean_educ", "mean_exp_first", "n_waves")) {
  tt <- tryCatch(t.test(transition_women[[v]] ~ transition_women$transitioned),
                 error = function(e) NULL)
  if (!is.null(tt)) {
    means <- transition_women %>%
      group_by(transitioned) %>%
      summarise(m = mean(.data[[v]], na.rm = TRUE))
    cat(sprintf("  %-25s  %12.2f  %12.2f  %8.4f\n",
                v, means$m[means$transitioned == TRUE],
                means$m[means$transitioned == FALSE],
                tt$p.value))
  }
}


# #############################################################################
# PART 3: COMPOSITION DRIFT (4.10)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  PART 3: COMPOSITION DRIFT BY WAVE (4.10)\n")
cat(strrep("#", 80), "\n")

comp_drift <- wage %>%
  group_by(wave, group_ever) %>%
  summarise(
    N = n(),
    mean_educ = mean(educ_years, na.rm = TRUE),
    mean_exp = mean(experience_years, na.rm = TRUE),
    mean_age = mean(age, na.rm = TRUE),
    pct_fulltime = mean(fulltime == 1, na.rm = TRUE) * 100,
    mean_wage = mean(exp(ln_hourly_wage_real), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    group_label = case_when(
      group_ever == "childless_men_ever" ~ "Childless men",
      group_ever == "fathers_ever" ~ "Fathers",
      group_ever == "never_mothers" ~ "Never-mothers",
      group_ever == "mothers_ever" ~ "Mothers (ever)"
    ),
    year = 2000 + wave
  )

cat("\n  Composition drift — mean education by wave:\n")
cat(sprintf("  %4s  %-16s  %5s  %5s  %5s  %5s\n",
            "Wave", "Group", "N", "Educ", "Exp", "FT%"))
cat("  ", strrep("-", 55), "\n")
for (i in 1:nrow(comp_drift)) {
  r <- comp_drift[i,]
  cat(sprintf("  %4d  %-16s  %5d  %5.1f  %5.1f  %5.1f\n",
              r$wave, r$group_label, r$N, r$mean_educ, r$mean_exp, r$pct_fulltime))
}

# Composition drift figure
p_comp <- comp_drift %>%
  select(year, group_label, mean_educ, mean_exp) %>%
  pivot_longer(cols = c(mean_educ, mean_exp),
               names_to = "variable", values_to = "value") %>%
  mutate(variable = ifelse(variable == "mean_educ",
                           "Mean education (years)",
                           "Mean experience (years)")) %>%
  ggplot(aes(x = year, y = value, colour = group_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_wrap(~variable, scales = "free_y") +
  scale_colour_manual(values = group_cols) +
  labs(title = "Sample Composition Over Time by Group",
       subtitle = "Absorbing (ever-parent) definition",
       x = "Year", y = NULL) +
  theme_paper

ggsave("fig_composition_drift.pdf", p_comp, width = 14/2.54, height = 8/2.54, units = "in")
ggsave("fig_composition_drift.png", p_comp, width = 14/2.54, height = 8/2.54, dpi = 500, units = "in"
)
cat("  Saved: fig_composition_drift.pdf / .png\n")


# #############################################################################
# PART 4: PAPER-READY FIGURES (6.6–6.8)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  PART 4: PAPER-READY FIGURES\n")
cat(strrep("#", 80), "\n")

# --- 6.6 Wave-by-wave β₂ with absorbing definition ---
cat("\n--- 6.6 Wave-by-wave β₂ figure ---\n")

if (file.exists("wave_by_wave_beta2.rds")) {
  wbw <- readRDS("wave_by_wave_beta2.rds")
} else {
  # Recompute if not available
  wbw <- tibble()
  for (w in 15:24) {
    for (g in c("childless_men_ever", "fathers_ever",
                "never_mothers", "mothers_ever")) {
      d <- wage %>%
        filter(wave == w, group_ever == g) %>%
        mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
               exp_c = experience_years - mean(experience_years, na.rm = TRUE),
               educ_exp_c = educ_c * exp_c)
      m <- tryCatch(lm(ln_hourly_wage_real ~ educ_years + educ_exp_c +
                         experience_years + age_sq + married_num, data = d),
                    error = function(e) NULL)
      if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
        ct <- coeftest(m, vcov = vcovHC(m, "HC1"))
        wbw <- bind_rows(wbw,
                         tibble(wave = w, year = 2000 + w, group = g,
                                N = nrow(d), beta2 = ct["educ_exp_c", "Estimate"],
                                se = ct["educ_exp_c", "Std. Error"],
                                pval = ct["educ_exp_c", "Pr(>|t|)"]))
      }
    }
  }
}

wbw <- wbw %>%
  mutate(group_label = case_when(
    group == "childless_men_ever" ~ "Childless men",
    group == "fathers_ever" ~ "Fathers",
    group == "never_mothers" ~ "Never-mothers",
    group == "mothers_ever" ~ "Mothers (ever)"
  ))

p_wbw <- ggplot(wbw, aes(x = year, y = beta2 * 100,
                         colour = group_label, fill = group_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = (beta2 - 1.96*se)*100,
                  ymax = (beta2 + 1.96*se)*100),
              alpha = 0.1, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_colour_manual(values = group_cols) +
  scale_fill_manual(values = group_cols) +
  scale_x_continuous(breaks = 2015:2024) +
  labs(
    title = expression(paste("Wave-by-Wave Education-Experience Compounding (",
                             beta[2], ")")),
    subtitle = "OLS with HC1 standard errors. Absorbing (ever-parent) definition.",
    x = "Year", y = expression(beta[2] %*% 100)
  ) +
  theme_paper +
  theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1))

ggsave("fig_wave_by_wave_beta2.pdf", p_wbw, width = 13/2.54, height = 10/2.54, units = "in")
ggsave("fig_wave_by_wave_beta2.png", p_wbw, width = 13/2.54, height = 10/2.54, dpi = 500, units = "in")
cat("  Saved: fig_wave_by_wave_beta2.pdf / .png\n")


# --- 6.7 Coefficient plot: three-way women β₂ ---
cat("\n--- 6.7 Coefficient plot: three-way women ---\n")

threeway_data <- tibble()
for (g in c("never_mothers", "active_mothers", "post_mothers")) {
  d <- wage %>%
    filter(group_3way_women == g) %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c)
  
  # OLS
  m_ols <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_years + educ_exp_c + experience_years +
            age_sq + married_num | wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL
  )
  
  # FE
  m_fe <- tryCatch(
    feols(ln_hourly_wage_real ~ educ_exp_c + experience_years +
            age_sq + married_num | person_id + wave,
          data = d, cluster = ~person_id, notes = FALSE),
    error = function(e) NULL
  )
  
  for (m_info in list(list(m_ols, "OLS"), list(m_fe, "FE"))) {
    m <- m_info[[1]]; est <- m_info[[2]]
    if (!is.null(m) && "educ_exp_c" %in% names(coef(m))) {
      s <- summary(m)$coeftable
      threeway_data <- bind_rows(threeway_data,
                                 tibble(group = g, estimator = est,
                                        beta2 = s["educ_exp_c", "Estimate"],
                                        se = s["educ_exp_c", "Std. Error"],
                                        pval = s["educ_exp_c", "Pr(>|t|)"],
                                        N = nrow(d)))
    }
  }
}

threeway_data <- threeway_data %>%
  mutate(group_label = case_when(
    group == "never_mothers" ~ "Never-mothers",
    group == "active_mothers" ~ "Active mothers",
    group == "post_mothers" ~ "Post-mothers"
  ),
  group_label = factor(group_label,
                       levels = c("Never-mothers", "Active mothers", "Post-mothers")))

p_threeway <- ggplot(threeway_data,
                     aes(x = group_label, y = beta2 * 100, colour = estimator)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(ymin = (beta2 - 1.96*se)*100,
                      ymax = (beta2 + 1.96*se)*100),
                  position = position_dodge(width = 0.4), size = 0.6) +
  scale_colour_manual(values = c("OLS" = "#4393C3", "FE" = "#D6604D")) +
  labs(
    title = expression(paste("Three-Way Women Split: ", beta[2],
                             " Estimates (OLS vs FE)")),
    subtitle = "Post-mothers: ever-parent, no current dependent children",
    x = NULL, y = expression(beta[2] %*% 100),
    colour = "Estimator"
  ) +
  theme_paper +
  theme(legend.position = "right")

ggsave("fig_threeway_coefplot.pdf", p_threeway, width = 13/2.54, height = 8/2.54, units = "in")
ggsave("fig_threeway_coefplot.png", p_threeway, width = 13/2.54, height = 8/2.54, dpi = 500, units = "in"
)
cat("  Saved: fig_threeway_coefplot.pdf / .png\n")


# --- 6.8 Employment rate by motherhood status across waves ---
cat("\n--- 6.8 Employment rate across waves ---\n")

emp_by_wave <- panel %>%
  filter(!is.na(group_ever)) %>%
  group_by(wave, group_ever) %>%
  summarise(
    N = n(),
    emp_rate = mean(employed == 1, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  mutate(
    group_label = case_when(
      group_ever == "childless_men_ever" ~ "Childless men",
      group_ever == "fathers_ever" ~ "Fathers",
      group_ever == "never_mothers" ~ "Never-mothers",
      group_ever == "mothers_ever" ~ "Mothers (ever)"
    ),
    year = 2000 + wave
  )

p_emp <- ggplot(emp_by_wave, aes(x = year, y = emp_rate, colour = group_label)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_colour_manual(values = group_cols) +
  scale_x_continuous(breaks = 2015:2024) +
  scale_y_continuous(limits = c(60, 100)) +
  labs(
    title = "Employment Rate by Motherhood Status Over Time",
    subtitle = "Broad sample (ages 30-49). Absorbing definition.",
    x = "Year", y = "Employment rate (%)"
  ) +
  theme_paper +
  theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1))

ggsave("fig_employment_waves.pdf", p_emp, width = 13/2.54, height = 8/2.54, units = "in")
ggsave("fig_employment_waves.png", p_emp, width = 13/2.54, height = 8/2.54, dpi = 500, units = "in")
cat("  Saved: fig_employment_waves.pdf / .png\n")


# #############################################################################
# PART 5: PAPER-READY TABLES (6.1, 6.3–6.5)
# #############################################################################

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  PART 5: PAPER-READY TABLES\n")
cat(strrep("#", 80), "\n")

# --- 6.1 Descriptive table: four groups (broad + wage) ---
cat("\n--- 6.1 Descriptive table ---\n\n")

desc_table <- panel %>%
  filter(!is.na(group_ever)) %>%
  group_by(group_ever) %>%
  summarise(
    N_broad = n(),
    N_id_broad = n_distinct(person_id),
    N_wage = sum(in_wage_sample == 1, na.rm = TRUE),
    N_id_wage = n_distinct(person_id[in_wage_sample == 1]),
    mean_educ = mean(educ_years[in_wage_sample == 1], na.rm = TRUE),
    mean_exp = mean(experience_years[in_wage_sample == 1], na.rm = TRUE),
    mean_age = mean(age[in_wage_sample == 1], na.rm = TRUE),
    mean_wage = mean(exp(ln_hourly_wage_real[in_wage_sample == 1]), na.rm = TRUE),
    pct_ft = mean(fulltime[in_wage_sample == 1] == 1, na.rm = TRUE) * 100,
    pct_married = mean(married[in_wage_sample == 1] == 1, na.rm = TRUE) * 100,
    pct_employed = mean(employed == 1, na.rm = TRUE) * 100,
    .groups = "drop"
  )

cat(sprintf("  %-20s  %7s %7s  %5s  %5s  %5s  %7s  %5s  %5s  %5s\n",
            "Group", "N_wage", "N_id", "Educ", "Exp", "Age",
            "Wage$", "FT%", "Mar%", "Emp%"))
cat("  ", strrep("-", 80), "\n")
for (i in 1:nrow(desc_table)) {
  r <- desc_table[i,]
  cat(sprintf("  %-20s  %7s %7s  %5.1f  %5.1f  %5.1f  %7.1f  %5.1f  %5.1f  %5.1f\n",
              r$group_ever,
              format(r$N_wage, big.mark = ","),
              format(r$N_id_wage, big.mark = ","),
              r$mean_educ, r$mean_exp, r$mean_age, r$mean_wage,
              r$pct_ft, r$pct_married, r$pct_employed))
}


# --- 6.1b Three-way women descriptive (fills Table 1 footnote-a cells) ---
cat("\n\n--- 6.1b Three-way women descriptive (wage sample) ---\n\n")

threeway_desc <- wage %>%
  filter(!is.na(group_3way_women)) %>%
  group_by(group_3way_women) %>%
  summarise(
    N_obs       = n(),
    N_id        = n_distinct(person_id),
    mean_educ   = mean(educ_years,          na.rm = TRUE),
    mean_exp    = mean(experience_years,    na.rm = TRUE),
    mean_lnwage = mean(ln_hourly_wage_real, na.rm = TRUE),
    mean_wage   = mean(exp(ln_hourly_wage_real), na.rm = TRUE),
    pct_ft      = mean(fulltime == 1,       na.rm = TRUE) * 100,
    pct_emp     = mean(employed == 1,       na.rm = TRUE) * 100,
    mean_waves  = n() / n_distinct(person_id),
    .groups = "drop"
  )

cat(sprintf("  %-18s  %7s %7s  %6s  %6s  %7s  %7s  %6s  %6s  %6s\n",
            "Group", "N_obs", "N_id", "Educ", "Exp",
            "Ln wage", "Wage($)", "FT%", "Emp%", "Waves"))
cat("  ", strrep("-", 80), "\n")
for (i in 1:nrow(threeway_desc)) {
  r <- threeway_desc[i, ]
  cat(sprintf("  %-18s  %7s %7s  %6.1f  %6.1f  %7.3f  %7.1f  %6.1f  %6.1f  %6.1f\n",
              r$group_3way_women,
              format(r$N_obs, big.mark = ","),
              format(r$N_id,  big.mark = ","),
              r$mean_educ, r$mean_exp, r$mean_lnwage, r$mean_wage,
              r$pct_ft, r$pct_emp, r$mean_waves))
}
cat("\n  → Use these values to fill the active-mothers and post-mothers cells\n")
cat("    (rows: Education, Experience, Ln real wage) in Table 1 of the paper.\n")


# --- 6.3 Main results table: OLS and FE under both definitions ---
cat("\n\n--- 6.3 Main results: OLS/FE × absorbing/time-varying ---\n\n")

cat(sprintf("  %-20s  %12s  %12s  %12s  %12s\n",
            "Group", "OLS(absorb)", "FE(absorb)", "OLS(TV)", "FE(TV)"))
cat("  ", strrep("-", 70), "\n")

for (g_abs in c("childless_men_ever", "fathers_ever",
                "never_mothers", "mothers_ever")) {
  
  d_abs <- wage %>%
    filter(group_ever == g_abs) %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c)
  
  m_ols_a <- tryCatch(feols(ln_hourly_wage_real ~ educ_years + educ_exp_c +
                              experience_years + age_sq + married_num | wave,
                            data = d_abs, cluster = ~person_id, notes = FALSE), error = function(e) NULL)
  m_fe_a <- tryCatch(feols(ln_hourly_wage_real ~ educ_exp_c +
                             experience_years + age_sq + married_num | person_id + wave,
                           data = d_abs, cluster = ~person_id, notes = FALSE), error = function(e) NULL)
  
  get_b2 <- function(m) {
    if (is.null(m) || !("educ_exp_c" %in% names(coef(m)))) return("—")
    s <- summary(m)$coeftable
    sprintf("%+.3f%s", s["educ_exp_c","Estimate"]*100,
            stars_fn(s["educ_exp_c","Pr(>|t|)"]))
  }
  
  # Time-varying equivalent
  g_tv <- switch(g_abs,
                 "childless_men_ever" = "childless_men",
                 "fathers_ever" = "fathers",
                 "never_mothers" = "childless_women_current",
                 "mothers_ever" = "mothers_current"
  )
  
  panel_tv <- panel %>%
    mutate(group_tv = case_when(
      female == 0 & ever_parent == 0 ~ "childless_men",
      female == 0 & ever_parent == 1 ~ "fathers",
      female == 1 & num_children_under15 > 0 ~ "mothers_current",
      female == 1 & num_children_under15 == 0 ~ "childless_women_current"
    ))
  
  d_tv <- panel_tv %>%
    filter(in_wage_sample == 1, group_tv == g_tv) %>%
    mutate(educ_c = educ_years - mean(educ_years, na.rm = TRUE),
           exp_c = experience_years - mean(experience_years, na.rm = TRUE),
           educ_exp_c = educ_c * exp_c)
  
  m_ols_t <- tryCatch(feols(ln_hourly_wage_real ~ educ_years + educ_exp_c +
                              experience_years + age_sq + married_num | wave,
                            data = d_tv, cluster = ~person_id, notes = FALSE), error = function(e) NULL)
  m_fe_t <- tryCatch(feols(ln_hourly_wage_real ~ educ_exp_c +
                             experience_years + age_sq + married_num | person_id + wave,
                           data = d_tv, cluster = ~person_id, notes = FALSE), error = function(e) NULL)
  
  cat(sprintf("  %-20s  %12s  %12s  %12s  %12s\n",
              g_abs, get_b2(m_ols_a), get_b2(m_fe_a),
              get_b2(m_ols_t), get_b2(m_fe_t)))
}


# --- 6.5 Employment selection table ---
cat("\n\n--- 6.5 Employment selection table ---\n\n")

emp_selection <- panel %>%
  filter(!is.na(group_3way_women) | (female == 0 & !is.na(group_ever))) %>%
  mutate(group_label = case_when(
    group_ever == "childless_men_ever" ~ "Childless men",
    group_ever == "fathers_ever" ~ "Fathers",
    group_3way_women == "never_mothers" ~ "Never-mothers",
    group_3way_women == "active_mothers" ~ "Active mothers",
    group_3way_women == "post_mothers" ~ "Post-mothers",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group_label)) %>%
  group_by(group_label) %>%
  summarise(
    N = n(),
    emp_rate = mean(employed == 1, na.rm = TRUE) * 100,
    wage_rate = mean(in_wage_sample == 1, na.rm = TRUE) * 100,
    ft_given_emp = mean(fulltime[employed == 1] == 1, na.rm = TRUE) * 100,
    mean_hours_emp = mean(hours_worked_clean[employed == 1], na.rm = TRUE),
    .groups = "drop"
  )

cat(sprintf("  %-20s  %7s  %7s  %7s  %7s  %7s\n",
            "Group", "N", "Emp%", "Wage%", "FT|Emp", "Hours"))
cat("  ", strrep("-", 55), "\n")
for (i in 1:nrow(emp_selection)) {
  r <- emp_selection[i,]
  cat(sprintf("  %-20s  %7s  %6.1f%%  %6.1f%%  %6.1f%%  %7.1f\n",
              r$group_label, format(r$N, big.mark = ","),
              r$emp_rate, r$wage_rate, r$ft_given_emp, r$mean_hours_emp))
}

cat("\n  Key gaps:\n")
nm <- emp_selection %>% filter(group_label == "Never-mothers")
am <- emp_selection %>% filter(group_label == "Active mothers")
pm <- emp_selection %>% filter(group_label == "Post-mothers")
if (nrow(nm) > 0 && nrow(am) > 0) {
  cat(sprintf("  Never-mothers vs Active mothers: %.1fpp employment gap\n",
              nm$emp_rate - am$emp_rate))
}
if (nrow(nm) > 0 && nrow(pm) > 0) {
  cat(sprintf("  Never-mothers vs Post-mothers: %.1fpp employment gap\n",
              nm$emp_rate - pm$emp_rate))
}


# SAVE ALL FIGURES AND DATA

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  FILES SAVED\n")
cat(strrep("#", 80), "\n\n")

# Copy figures to outputs
cat("\n--- Copying to ~/Figure_output_LE/ ---\n")
figs <- list.files(pattern = "^fig_.*\\.(pdf|png)$")
cat("  Figures:\n")
for (f in figs) {
  ok <- file.copy(f, file.path(outdir, f), overwrite = TRUE)
  if (ok) cat(sprintf("  \u2713 %s\n", f))
}

# Save event study data
saveRDS(event_beta2, "event_study_beta2.rds")
write_csv(event_beta2, "event_study_beta2.csv")
file.copy("event_study_beta2.csv",
          file.path(outdir, "event_study_beta2.csv"), overwrite = TRUE)
cat("  Data: event_study_beta2.csv\n")

cat("\n")
cat(strrep("#", 80), "\n")
cat("#  PAPER TABLES & FIGURES COMPLETE\n")
cat(strrep("#", 80), "\n")


###############################################################################
# AFB_GRADIENT_FIGURE.R
# Fig 17 for WG_main.pdf: Age at First Birth β₂ Gradient
#
# Shows OLS and FE β₂ for mothers split by age at first birth:
#   Early (<25), Mid (25–31), Late (32+)
# Plus never-mothers as reference
#
# Key finding from §8.7: +0.009pp β₂ per year of delayed motherhood
#   Early: 0.039%, Mid: 0.075%, Late: 0.126%, Never-mothers: 0.142%
###############################################################################


# Paper §5.11, Figure 5: "Later motherhood preserves more compounding."
#   "+0.009pp β₂ per year of delayed motherhood"
# Sample: Ever-mothers in wage sample with non-missing AFB, plus
#   never-mothers as reference.
cat("=== AFB Gradient Figure (Fig 17) ===\n")

# --- Use panel already in memory (no need to reload) ---


# --- Construct AFB groups ---
# For mothers_ever, split by age at first birth
# Never-mothers as reference group
wage <- wage %>%
  mutate(
    afb_group = case_when(
      group_ever == "never_mothers" ~ "Never-mothers",
      group_ever == "mothers_ever" & !is.na(approx_age_at_first_birth) & approx_age_at_first_birth < 25 ~ "Early (<25)",
      group_ever == "mothers_ever" & !is.na(approx_age_at_first_birth) & approx_age_at_first_birth >= 25 & approx_age_at_first_birth <= 31 ~ "Mid (25–31)",
      group_ever == "mothers_ever" & !is.na(approx_age_at_first_birth) & approx_age_at_first_birth >= 32 ~ "Late (32+)",
      group_ever == "mothers_ever" & is.na(approx_age_at_first_birth) ~ NA_character_,
      TRUE ~ NA_character_  # exclude men for this figure
    )
  )

# Check group sizes
cat("\nAFB group sizes (wage sample):\n")
wage %>% 
  filter(!is.na(afb_group)) %>%
  count(afb_group) %>%
  print()

# Centre variables within each AFB group
wage_afb <- wage %>%
  filter(!is.na(afb_group)) %>%
  group_by(afb_group) %>%
  mutate(
    educ_c = educ_years - mean(educ_years, na.rm = TRUE),
    exper_c = experience_years - mean(experience_years, na.rm = TRUE),
    educ_exp_c = educ_c * exper_c,
    age_sq = age^2
  ) %>%
  ungroup()

# --- Estimate OLS and FE β₂ for each AFB group ---
afb_levels <- c("Early (<25)", "Mid (25–31)", "Late (32+)", "Never-mothers")
results <- list()

for (g in afb_levels) {
  d <- wage_afb %>% filter(afb_group == g)
  
  ols <- feols(ln_hourly_wage_real ~ educ_c + educ_exp_c + exper_c + age_sq + married_num | wave,
               data = d, cluster = ~person_id)
  
  fe <- feols(ln_hourly_wage_real ~ educ_exp_c + exper_c + age_sq + married_num | person_id + wave,
              data = d, cluster = ~person_id)
  
  results[[g]] <- tibble(
    group = g,
    n = nrow(d),
    n_id = n_distinct(d$person_id),
    ols_beta2 = coef(ols)["educ_exp_c"] * 100,
    ols_se = se(ols)["educ_exp_c"] * 100,
    ols_p = pvalue(ols)["educ_exp_c"],
    fe_beta2 = coef(fe)["educ_exp_c"] * 100,
    fe_se = se(fe)["educ_exp_c"] * 100,
    fe_p = pvalue(fe)["educ_exp_c"]
  )
  
  cat(sprintf("\n%s (N=%d, %d individuals):\n", g, nrow(d), n_distinct(d$person_id)))
  cat(sprintf("  OLS β₂ = %.3f%% (SE=%.3f, p=%.4f)\n", 
              results[[g]]$ols_beta2, results[[g]]$ols_se, results[[g]]$ols_p))
  cat(sprintf("  FE  β₂ = %.3f%% (SE=%.3f, p=%.4f)\n",
              results[[g]]$fe_beta2, results[[g]]$fe_se, results[[g]]$fe_p))
}

results_df <- bind_rows(results)

# --- Build coefplot data ---
plot_data <- bind_rows(
  results_df %>%
    transmute(group, estimator = "OLS", beta2 = ols_beta2, se = ols_se, p = ols_p),
  results_df %>%
    transmute(group, estimator = "FE (within-person)", beta2 = fe_beta2, se = fe_se, p = fe_p)
) %>%
  mutate(
    ci_lo = beta2 - 1.96 * se,
    ci_hi = beta2 + 1.96 * se,
    group = factor(group, levels = rev(afb_levels)),
    estimator = factor(estimator, levels = c("OLS", "FE (within-person)")),
    star = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", p < 0.10 ~ "†", TRUE ~ "")
  )

# --- Figure 17: Coefplot ---
p <- ggplot(plot_data, aes(x = beta2, y = group, colour = estimator, shape = estimator)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi),
                  position = position_dodge(width = 0.5),
                  linewidth = 0.6, size = 0.8) +
  geom_text(aes(label = sprintf("%.3f%s", beta2, star)),
            position = position_dodge(width = 0.5),
            vjust = -1.2, size = 2, show.legend = FALSE) +
  scale_colour_manual(
    values = c("OLS" = "#2166AC", "FE (within-person)" = "#B2182B"),
    name = "Estimator"
  ) +
  scale_shape_manual(
    values = c("OLS" = 16, "FE (within-person)" = 17),
    name = "Estimator"
  ) +
  labs(
    title = expression(paste("Education\u2013Experience Compounding (", beta[2], ") by Age at First Birth")),
    subtitle = expression(paste(
      "Mothers split by AFB; never-mothers as reference. ",
      beta[2], " = % wage gain per additional year of education \u00d7 experience."
    )),
    x = expression(paste(hat(beta)[2], " (\u00d7 100)")),
    y = NULL,
    caption = "95% CI, clustered at individual level. *** p<0.001, ** p<0.01, * p<0.05, † p<0.10"
  ) +
  theme_minimal(base_size = 7) +
  theme(
    plot.title = element_text(face = "bold", size = 7.5),
    plot.subtitle = element_text(size = 6, colour = "grey30"),
    plot.caption = element_text(size = 6, colour = "grey50"),
    legend.position = "bottom",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 6)
  )

ggsave( "fig17_afb_gradient.pdf", p, width = 13/2.54, height = 10/2.54, units = "in")
ggsave( "fig17_afb_gradient.png", p, width = 13/2.54, height = 10/2.54, dpi = 500, units = "in")
ggsave("fig17_afb_gradient.pdf", p, width = 13/2.54, height = 10/2.54, units = "in")
cat("\nSaved: fig17_afb_gradient.png + .pdf\n")

# --- Also compute the linear gradient ---
mothers_only <- wage_afb %>%
  filter(afb_group != "Never-mothers", !is.na(approx_age_at_first_birth))

# FE regression with continuous AFB interaction
mothers_only <- mothers_only %>%
  mutate(
    afb_c = approx_age_at_first_birth - mean(approx_age_at_first_birth, na.rm = TRUE),
    educ_exp_afb = educ_exp_c * afb_c
  )

fe_afb <- feols(ln_hourly_wage_real ~ educ_exp_c + educ_exp_afb + exper_c + age_sq + married_num | person_id + wave,
                data = mothers_only, cluster = ~person_id)

cat(sprintf("\nContinuous AFB gradient (FE, mothers only):\n"))
cat(sprintf("  β₂ (at mean AFB) = %.4f%% (p=%.4f)\n", 
            coef(fe_afb)["educ_exp_c"]*100, pvalue(fe_afb)["educ_exp_c"]))
cat(sprintf("  β₂ × AFB         = %.5f%% per year (p=%.4f)\n",
            coef(fe_afb)["educ_exp_afb"]*100, pvalue(fe_afb)["educ_exp_afb"]))
cat(sprintf("  Mean AFB = %.1f years\n", mean(mothers_only$approx_age_at_first_birth, na.rm = TRUE)))

# --- Print summary table ---
cat("\n\nSummary Table for §8.7:\n")
cat(paste(rep("─", 75), collapse=""), "\n")
cat(sprintf("%-15s %7s %7s %10s %10s\n", "AFB Group", "N", "N_id", "OLS β₂", "FE β₂"))
cat(paste(rep("─", 75), collapse=""), "\n")
for (g in afb_levels) {
  r <- results_df %>% filter(group == g)
  ols_star <- case_when(r$ols_p < 0.001 ~ "***", r$ols_p < 0.01 ~ "**", r$ols_p < 0.05 ~ "*", r$ols_p < 0.10 ~ "†", TRUE ~ "")
  fe_star <- case_when(r$fe_p < 0.001 ~ "***", r$fe_p < 0.01 ~ "**", r$fe_p < 0.05 ~ "*", r$fe_p < 0.10 ~ "†", TRUE ~ "")
  cat(sprintf("%-15s %7d %7d %7.3f%-3s %7.3f%-3s\n",
              g, r$n, r$n_id, r$ols_beta2, ols_star, r$fe_beta2, fe_star))
}
cat(paste(rep("─", 75), collapse=""), "\n")

# =============================================================================
# FINAL VERIFICATION: KEY PAPER VALUES
# =============================================================================
# This section prints all key numerical claims from the paper alongside
# the estimates computed above, for audit purposes.
# Paper: "Household Specialisation and Career Dynamics" (within_couples_updatedRD8.tex)

cat("\n\n")
cat(strrep("#", 80), "\n")
cat("#  FINAL VERIFICATION: KEY PAPER VALUES vs COMPUTED ESTIMATES\n")
cat("#  Use this output to verify consistency with the manuscript.\n")
cat(strrep("#", 80), "\n\n")

cat("─── §3 DATA ───────────────────────────────────────────────────────────────\n")
cat(sprintf("  Paper: '91,279 person-wave obs across 16,276 individuals'\n"))
cat(sprintf("  Computed full panel:    %s obs / %s persons\n",
            format(nrow(panel), big.mark = ","),
            format(n_distinct(panel$person_id), big.mark = ",")))
cat(sprintf("  Paper: 'wage sample...66,863 observations across 13,649 individuals'\n"))
cat(sprintf("  Computed wage sample:   %s obs / %s persons\n\n",
            format(nrow(wage), big.mark = ","),
            format(n_distinct(wage$person_id), big.mark = ",")))

cat("─── Table 1: BASELINE β₂ (×100) ──────────────────────────────────────────\n")
cat("  Paper Table 1 (Panel A):  CM=+0.348*** F=+0.073 NM=+0.142*** M=+0.032\n")
cat("  (Verify these from baseline_4 estimates above)\n\n")

cat("─── §6.1 PARENTHOOD TRANSITIONS ──────────────────────────────────────────\n")
cat(sprintf("  Paper: '7,791 men...927 (11.9%%) transition'\n"))
cat(sprintf("  Paper: '8,097 women...1,058 (13.1%%) become mothers'\n"))
cat("  (Verify from Part A console output above)\n\n")

cat("─── §6.2 BREADWINNER LOCK-IN ─────────────────────────────────────────────\n")
cat("  Paper: 'β_educ rises from 4.34%% to 5.57%% (+1.23 pp)'\n")
cat("  Paper: 'β₂ falls from 0.074%% to 0.047%% (−36%%)'\n")
cat("  (Verify from A4 pre/post output above)\n\n")

cat("─── P1: STATIC SPECIALISATION ────────────────────────────────────────────\n")
cat("  Paper: '10-hour reduction in wives\\'...0.92%% increase (p = 0.005)'\n")
cat("  Paper: 'does not differ between childless and parent couples (p = 0.545)'\n")
cat("  (Verify from B4/B4b output above)\n\n")

cat("─── P2: TRIPLE INTERACTION ───────────────────────────────────────────────\n")
cat("  Paper: 'p = 0.741 under OLS; p = 0.588 under DML'\n")
cat("  (Verify from B3 triple interaction and DML output above)\n\n")

cat("─── P3: PERSISTENT SCAR ──────────────────────────────────────────────────\n")
cat("  Paper: 'post-mothers β₂ = −0.040%%, ...indistinguishable from active (p = 0.946)'\n")
cat("  (Verify from Table 1 Panel B output above)\n\n")

cat("─── P4: ASSORTATIVE MATCHING ─────────────────────────────────────────────\n")
cat("  Paper: 'his β₂ ≈ 0.156%%, hers ≈ 0.124%%, p = 0.216'\n")
cat("  (Verify from within-couple DML output above)\n\n")

cat("─── §5.3 CONTAMINATION ───────────────────────────────────────────────────\n")
cat("  Paper: '23.3%% of women labelled childless under conventional definitions\n")
cat("    are in fact post-mothers'\n")
cat("  (Verify from Part 4 contamination cross-tab above)\n\n")

cat("─── §5.9 OSTER BOUNDS ────────────────────────────────────────────────────\n")
cat("  Paper: 'childless men δ = −38.14; never-mothers δ = +265.89'\n")
cat("  (Verify from Part 7 Oster output above)\n\n")

cat("─── §5.10 IV ─────────────────────────────────────────────────────────────\n")
cat("  Paper: 'IV β₂ for childless men +0.412%% (p < 0.05), F > 200 all groups'\n")
cat("  (Verify from Part C output above)\n\n")

cat("─── §5.11 AGE AT FIRST BIRTH ────────────────────────────────────────────\n")
cat("  Paper: 'Early: −0.002%%; Mid: +0.081%%; Late: +0.128%%'\n")
cat("  Paper: 'continuous slope 0.007 pp per year (p = 0.280)'\n")
cat("  (Verify from Part 8 and AFB gradient output above)\n\n")

cat("─── CAUSAL FOREST ────────────────────────────────────────────────────────\n")
cat("  Paper: 'own experience dominates (81.1%%), partner 9.1× lower'\n")
cat("  Paper: 'CATE-partner-hours correlation −0.036 (p < 0.001)'\n")
cat("  (Verify from Part 3 causal forest output above)\n\n")

cat(strrep("#", 80), "\n")
cat("#  ANALYSIS COMPLETE\n")
cat(strrep("#", 80), "\n")

cat("\nDone.\n")




# ==============================================================================
# SAVE ALL DML RESULTS — COUPLE-LEVEL ANALYSIS
# Run this immediately after PART D completes
# Saves: dial_dml_results.rds  (full objects, reloadable)
#        dial_dml_summary.csv  (all scalar estimates in one flat table)
#        dial_cf_vimp.csv      (causal forest variable importance)
#        dial_cf_group_cate.csv (CATE by gender × parenthood)
# ==============================================================================

cat(strrep("=", 70), "\n")
cat("  SAVING DML RESULTS\n")
cat(strrep("=", 70), "\n\n")

# ------------------------------------------------------------------------------
# HELPER: safely strip the large DoubleML model object but keep all scalars
# ------------------------------------------------------------------------------
strip_model <- function(x) {
  if (is.null(x)) return(NULL)
  x$model <- NULL
  x
}

# ------------------------------------------------------------------------------
# 1.  COLLECT EVERYTHING INTO ONE LIST
# ------------------------------------------------------------------------------

dial_dml_results <- list(
  
  # ── Part 1A: Pooled DML ────────────────────────────────────────────────────
  pooled = list(
    all_own          = strip_model(dml_all_own),
    all_partner      = strip_model(dml_all_partner),
    all_lasso_own    = strip_model(dml_all_lasso),
    all_lasso_partner = strip_model(dml_all_partner_lasso)
  ),
  
  # ── Part 1B: By gender ─────────────────────────────────────────────────────
  by_gender = list(
    his          = strip_model(dml_his),
    her          = strip_model(dml_her),
    his_own_only = strip_model(dml_his_own),
    her_own_only = strip_model(dml_her_own)
  ),
  
  # ── Part 1C: Four cells (RF + LASSO) ───────────────────────────────────────
  cells_rf    = lapply(dml_cells_rf,    strip_model),
  cells_lasso = lapply(dml_cells_lasso, strip_model),
  
  # ── Part 2: Within-couple (couple-demeaned) ────────────────────────────────
  within = list(
    overall_own     = strip_model(dml_w_own),
    overall_partner = strip_model(dml_w_partner),
    his             = strip_model(dml_w_his),
    her             = strip_model(dml_w_her),
    cells           = lapply(dml_w_cells, strip_model)
  ),
  
  # ── Part 3: Causal forest ─────────────────────────────────────────────────
  # The forest object itself is large; keep derived quantities separately.
  # Set save_forest = TRUE below if you want the full grf object.
  cf = if (exists("cf") && !is.null(cf)) list(
    ate         = if (exists("ate"))         ate         else NULL,
    calibration = if (exists("cal"))         cal         else NULL,
    vimp        = if (exists("vimp_df"))     vimp_df     else NULL,
    group_cate  = if (exists("group_cate"))  group_cate  else NULL
  ) else NULL,
  
  # ── Part 4: Linear OLS comparison ─────────────────────────────────────────
  linear = if (exists("linear_results")) linear_results else NULL,
  
  # ── Part 5: Becker triple interaction ─────────────────────────────────────
  becker = if (exists("p_triple")) list(
    father_penalty = father_penalty,
    father_se      = father_se,
    mother_penalty = mother_penalty,
    mother_se      = mother_se,
    triple         = triple,
    triple_se      = triple_se,
    z_triple       = z_triple,
    p_triple       = p_triple
  ) else NULL,
  
  # ── Metadata ───────────────────────────────────────────────────────────────
  meta = list(
    saved_at    = Sys.time(),
    n_stacked   = if (exists("stacked"))   nrow(stacked)                  else NA,
    n_couples   = if (exists("stacked"))   n_distinct(stacked$couple_id)  else NA,
    n_within    = if (exists("stacked_w")) nrow(stacked_w)                else NA,
    r_version   = R.version.string
  )
)

# ------------------------------------------------------------------------------
# 2.  SAVE RDS (full reloadable list)
# ------------------------------------------------------------------------------
saveRDS(dial_dml_results, "dial_dml_results.rds")
cat(sprintf("Saved: dial_dml_results.rds  (%s MB)\n",
            round(file.size("dial_dml_results.rds") / 1e6, 2)))

# Optionally save the causal forest object separately (can be large)
save_forest <- FALSE   # set TRUE if you want the full grf object
if (save_forest && exists("cf") && !is.null(cf)) {
  saveRDS(cf, "dial_cf_forest.rds")
  cat(sprintf("Saved: dial_cf_forest.rds  (%s MB)\n",
              round(file.size("dial_cf_forest.rds") / 1e6, 2)))
}

# ------------------------------------------------------------------------------
# 3.  BUILD FLAT SUMMARY TABLE FOR CSV
# ------------------------------------------------------------------------------

stars_fn <- function(p) {
  dplyr::case_when(
    is.na(p)   ~ "",
    p < 0.001  ~ "***",
    p < 0.01   ~ "**",
    p < 0.05   ~ "*",
    p < 0.10   ~ "†",
    TRUE       ~ ""
  )
}

make_row <- function(section, label, estimator, controls, result) {
  if (is.null(result)) {
    return(data.frame(section = section, label = label,
                      estimator = estimator, controls = controls,
                      theta_pct = NA, se_pct = NA, pval = NA,
                      stars = NA, n = NA, stringsAsFactors = FALSE))
  }
  data.frame(
    section   = section,
    label     = label,
    estimator = estimator,
    controls  = controls,
    theta_pct = round(result$theta * 100, 5),
    se_pct    = round(result$se    * 100, 5),
    pval      = round(result$pval,          5),
    stars     = stars_fn(result$pval),
    n         = result$n,
    stringsAsFactors = FALSE
  )
}

rows <- list(
  
  # ── Part 1A ─────────────────────────────────────────────────────────────────
  make_row("1A_pooled", "All stacked",      "RF",    "own",     dml_all_own),
  make_row("1A_pooled", "All stacked",      "RF",    "partner", dml_all_partner),
  make_row("1A_pooled", "All stacked",      "LASSO", "own",     dml_all_lasso),
  make_row("1A_pooled", "All stacked",      "LASSO", "partner", dml_all_partner_lasso),
  
  # ── Part 1B ─────────────────────────────────────────────────────────────────
  make_row("1B_gender", "His",              "RF",    "partner", dml_his),
  make_row("1B_gender", "Her",              "RF",    "partner", dml_her),
  make_row("1B_gender", "His",              "RF",    "own",     dml_his_own),
  make_row("1B_gender", "Her",              "RF",    "own",     dml_her_own),
  
  # ── Part 1C ─────────────────────────────────────────────────────────────────
  make_row("1C_cells_RF",    "Childless men",   "RF",    "partner", dml_cells_rf[["Childless men"]]),
  make_row("1C_cells_RF",    "Fathers",         "RF",    "partner", dml_cells_rf[["Fathers"]]),
  make_row("1C_cells_RF",    "Childless women", "RF",    "partner", dml_cells_rf[["Childless women"]]),
  make_row("1C_cells_RF",    "Mothers",         "RF",    "partner", dml_cells_rf[["Mothers"]]),
  make_row("1C_cells_LASSO", "Childless men",   "LASSO", "partner", dml_cells_lasso[["Childless men"]]),
  make_row("1C_cells_LASSO", "Fathers",         "LASSO", "partner", dml_cells_lasso[["Fathers"]]),
  make_row("1C_cells_LASSO", "Childless women", "LASSO", "partner", dml_cells_lasso[["Childless women"]]),
  make_row("1C_cells_LASSO", "Mothers",         "LASSO", "partner", dml_cells_lasso[["Mothers"]]),
  
  # ── Part 2A ─────────────────────────────────────────────────────────────────
  make_row("2A_within",      "All (within)",    "RF",    "own",     dml_w_own),
  make_row("2A_within",      "All (within)",    "RF",    "partner", dml_w_partner),
  
  # ── Part 2B ─────────────────────────────────────────────────────────────────
  make_row("2B_within_gender", "His (within)",  "RF",    "partner", dml_w_his),
  make_row("2B_within_gender", "Her (within)",  "RF",    "partner", dml_w_her),
  
  # ── Part 2C ─────────────────────────────────────────────────────────────────
  make_row("2C_within_cells", "Childless men (W)",   "RF", "partner", dml_w_cells[["Childless men (W)"]]),
  make_row("2C_within_cells", "Fathers (W)",         "RF", "partner", dml_w_cells[["Fathers (W)"]]),
  make_row("2C_within_cells", "Childless women (W)", "RF", "partner", dml_w_cells[["Childless women (W)"]]),
  make_row("2C_within_cells", "Mothers (W)",         "RF", "partner", dml_w_cells[["Mothers (W)"]])
)

summary_df <- do.call(rbind, rows)

# Add linear OLS for Part 4 comparison
if (exists("linear_results") && !is.null(linear_results)) {
  for (g in names(linear_results)) {
    lr <- linear_results[[g]]
    if (!is.null(lr)) {
      summary_df <- rbind(summary_df, data.frame(
        section   = "4_OLS_comparison",
        label     = g,
        estimator = "OLS-FE",
        controls  = "partner",
        theta_pct = round(lr$b  * 100, 5),
        se_pct    = NA,
        pval      = round(lr$p,         5),
        stars     = stars_fn(lr$p),
        n         = NA,
        stringsAsFactors = FALSE
      ))
    }
  }
}

# Add derived tests as extra rows
if (exists("p_triple") && !is.null(p_triple)) {
  summary_df <- rbind(summary_df, data.frame(
    section   = "5_becker_triple",
    label     = "Father penalty vs Mother penalty",
    estimator = "RF (derived)",
    controls  = "partner",
    theta_pct = round(triple        * 100, 5),
    se_pct    = round(triple_se     * 100, 5),
    pval      = round(p_triple,             5),
    stars     = stars_fn(p_triple),
    n         = NA,
    stringsAsFactors = FALSE
  ))
}

write.csv(summary_df, "dial_dml_summary.csv", row.names = FALSE)
cat(sprintf("Saved: dial_dml_summary.csv  (%d rows)\n", nrow(summary_df)))

# ------------------------------------------------------------------------------
# 4.  CAUSAL FOREST SUPPLEMENTARY CSVs
# ------------------------------------------------------------------------------

if (!is.null(dial_dml_results$cf$vimp)) {
  write.csv(dial_dml_results$cf$vimp, "dial_cf_vimp.csv", row.names = FALSE)
  cat("Saved: dial_cf_vimp.csv\n")
}

if (!is.null(dial_dml_results$cf$group_cate)) {
  write.csv(dial_dml_results$cf$group_cate, "dial_cf_group_cate.csv", row.names = FALSE)
  cat("Saved: dial_cf_group_cate.csv\n")
}

# ------------------------------------------------------------------------------
# 5.  PRINT RELOAD INSTRUCTIONS
# ------------------------------------------------------------------------------

cat("\n", strrep("-", 70), "\n")
cat("  HOW TO RELOAD\n")
cat(strrep("-", 70), "\n\n")
cat('  res <- readRDS("dial_dml_results.rds")\n\n')
cat("  # Key objects:\n")
cat('  res$cells_rf[["Childless men"]]$theta   # DML β₂ estimate\n')
cat('  res$cells_rf[["Mothers"]]$se            # standard error\n')
cat('  res$cells_rf[["Fathers"]]$pval          # p-value\n')
cat('  res$within$cells[["Mothers (W)"]]$theta # within-couple estimate\n')
cat('  res$cf$ate                              # causal forest ATE\n')
cat('  res$cf$vimp                             # variable importance table\n')
cat('  res$becker$p_triple                     # Becker triple test\n')
cat('  res$meta                                # sample sizes + timestamp\n\n')

cat("  # Flat table (for tables / DIAL input):\n")
cat('  df <- read.csv("dial_dml_summary.csv")\n')
cat('  df[df$section == "1C_cells_RF", ]\n\n')

cat(strrep("=", 70), "\n")
cat("  SAVE COMPLETE\n")
cat(strrep("=", 70), "\n")

# seed and package versions
cat("\n=== SESSION INFO ===\n")
sessionInfo()