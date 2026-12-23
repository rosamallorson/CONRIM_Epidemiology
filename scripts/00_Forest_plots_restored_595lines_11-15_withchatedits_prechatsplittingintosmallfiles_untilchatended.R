library(dplyr)
library(tidyr)
library(stringr)
library(lubridate)
library(purrr)
library(broom)
library(ggplot2)
library(janitor)

# Load from JinjaFiles folder (or use results$survey and results$followup)
short_raw <- read.csv("JinjaFiles/CONRIMSHORTFRM.csv") %>% janitor::clean_names()
fu_raw    <- read.csv("JinjaFiles/CONRIMFOLLOW.csv") %>% janitor::clean_names()

# Standardize helper for "alive" coding (handles "yes"/"no")
is_alive <- function(x) {
  x_clean <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    x_clean %in% c("yes") ~ TRUE,
    x_clean %in% c("no") ~ FALSE,
    TRUE ~ NA
  )
 }

# Prepare short form (First Visit)
sf <- short_raw %>%
  transmute(
    survey_participant_number = trimws(as.character(survey_participant_number)),
    survey_survey_date        = as.Date(survey_survey_date),
    infant_dob_sf             = as.Date(infant_dob),
    infant_alive_sf           = is_alive(infant_alive),
    infant_dod_sf             = as.Date(infant_dod),
    infant_cod_sf             = infant_causeofdeath,
    infant_cod_other_sf       = infant_causeofdeath_other,
    infant_sex                = factor(infant_sex),
    infant_cordcare, infant_cordcare_other, environment_eat_drink,
    environment_practices, environment_practices_other, environment_childpractices, environment_statepractices, environment_statepractices_other,
    environment_watersrc_rainy, environment_watersrc_rainy_other,
    environment_watersrc_dry, environment_watersrc_dry_other,
    environment_handwash_when, environment_handwash, environment_latrine, environment_animals, environment_animals_other
  )

# Prepare 28-day follow-up (FU)
fu <- fu_raw %>%
  transmute(
    survey_participant_number = trimws(as.character(survey_participant_number)),
    address_age_at_followup    = as.numeric(address_age_at_followup),
    infant_dob_fu             = as.Date(infant_dob),
    infant_alive_fu           = is_alive(infant_alive),
    infant_dod_fu             = as.Date(infant_dod),
    infant_cod_fu             = infant_causeofdeath,
    infant_cod_other_fu       = infant_causeofdeath_other
  )

# Deduplicate Short Form (1 row per participant)
sf_clean <- sf %>%
  filter(!is.na(survey_participant_number), survey_participant_number != "") %>%
  arrange(survey_participant_number, is.na(infant_alive_sf), survey_survey_date) %>%
  distinct(survey_participant_number, .keep_all = TRUE)

# Deduplicate Follow-Up (1 row per participant, prioritizing known vital status & latest visit)
fu_clean <- fu %>%
  filter(!is.na(survey_participant_number), survey_participant_number != "") %>%
  arrange(survey_participant_number, is.na(infant_alive_fu), desc(address_age_at_followup)) %>%
  distinct(survey_participant_number, .keep_all = TRUE)

# Join the deduplicated tables
merged_data <- sf_clean %>%
  left_join(fu_clean, by = "survey_participant_number", relationship = "one-to-one") %>%
  mutate(
    dob = coalesce(infant_dob_sf, infant_dob_fu),
    dod = coalesce(infant_dod_sf, infant_dod_fu),
    age_at_death_days = as.numeric(dod - dob),
    dob_mismatch = !is.na(infant_dob_sf) & !is.na(infant_dob_fu) & (infant_dob_sf != infant_dob_fu),

# Audit status across First Visit -> Follow-Up
    survival_trajectory = case_when(
      infant_alive_sf == TRUE  & infant_alive_fu == TRUE  ~ "Valid: Alive -> Alive",
      infant_alive_sf == TRUE  & infant_alive_fu == FALSE ~ "Valid: Alive -> Died at FU",
      infant_alive_sf == FALSE & is.na(infant_alive_fu)   ~ "Valid: Died at First Visit (No FU)",
      infant_alive_sf == FALSE & infant_alive_fu == FALSE ~ "Valid: Died at First Visit -> Confirmed Dead",
      infant_alive_sf == TRUE  & is.na(infant_alive_fu)   ~ "Pending/Lost to FU: Alive at First Visit, Missing FU",
      infant_alive_sf == FALSE & infant_alive_fu == TRUE  ~ "ERROR: Dead at First Visit -> Alive at FU",
      is.na(infant_alive_sf)                              ~ "ERROR: Missing First Visit Status",
      TRUE                                                ~ "Other / Review"
    ),
    date_error = case_when(
      !is.na(dod) & !is.na(dob) & dod < dob ~ "ERROR: Death date before DOB",
      !is.na(dod) & !is.na(survey_survey_date) & infant_alive_sf == TRUE & dod < survey_survey_date ~ "ERROR: Alive at survey but DOD is earlier",
      !is.na(age_at_death_days) & age_at_death_days < 0 ~ "ERROR: Negative age at death",
      TRUE ~ "OK"
    )
  ) 
# Save/view records that don't make sense for data cleaning log
inconsistent_records <- merged_data %>%
  filter(str_starts(survival_trajectory, "ERROR") | date_error != "OK" | dob_mismatch) %>%
  select(
    survey_participant_number, survey_survey_date,
    infant_dob_sf, infant_dob_fu,
    infant_alive_sf, infant_alive_fu,
    infant_dod_sf, infant_dod_fu,
    survival_trajectory, date_error
  )

View(inconsistent_records)

# Filter out impossible trajectories/dates and define 28-day neonatal mortality
analysis_df <- merged_data %>%
  filter(!str_starts(survival_trajectory, "ERROR"), date_error == "OK") %>%
  mutate(
    died_any = (infant_alive_sf == FALSE) | (!is.na(infant_alive_fu) & infant_alive_fu == FALSE),
    mort_28d = case_when(
      # Died within 28 days of birth (0 to 28 days)
      died_any & !is.na(age_at_death_days) & age_at_death_days >= 0 & age_at_death_days <= 28 ~ 1L,
      # Died at first visit or 28-day FU without an exact DOD recorded
      died_any & is.na(age_at_death_days) & (is.na(address_age_at_followup) | address_age_at_followup <= 28) ~ 1L,
      # Died after day 28 (post-neonatal death -> survived neonatal period)
      died_any & !is.na(age_at_death_days) & age_at_death_days > 28 ~ 0L,
      # Confirmed alive at 28-day follow-up
      infant_alive_fu == TRUE ~ 0L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(!is.na(mort_28d))

# Print overall 28-Day Neonatal Mortality Rate (per 1,000 live births)
analysis_df %>%
  summarise(
    total_births    = n(),
    neonatal_deaths = sum(mort_28d),
    nmr_per_1000    = round((neonatal_deaths / total_births) * 1000, 1)
  ) %>%
  print()

# 1. Inspect top raw categories across all 7 WASH variables (including eat_drink)
raw_wash_vars <- c(
  "environment_eat_drink",
  "environment_watersrc_rainy",
  "environment_watersrc_dry",
  "environment_handwash",
  "environment_handwash_when",
  "environment_latrine",
  "environment_animals"
)

lapply(analysis_df[raw_wash_vars], function(x) head(sort(table(x), decreasing = TRUE), 8))

# STEP 2: Clean Multi-Select & Text WASH Variables Using Exact ODK Labels
analysis_wash <- analysis_df %>%
  mutate(
    # 1. Latrine (Yes vs. No; blanks -> NA)
    has_latrine = case_when(
      tolower(trimws(environment_latrine)) == "yes" ~ "Yes",
      tolower(trimws(environment_latrine)) == "no"  ~ "No",
      TRUE ~ NA_character_
    ),

    # 2. Eat/Drink given (Any reported item vs. Blank/None)
    any_eat_drink = case_when(
      !is.na(environment_eat_drink) & trimws(environment_eat_drink) != "" ~ "Yes",
      TRUE ~ "No"
    ),

    # 3. Animals present (None_4rm_above -> No; Poultry/Goats/Cows -> Yes; blanks -> NA)
    animals_present = case_when(
      is.na(environment_animals) | trimws(environment_animals) == "" ~ NA_character_,
      str_detect(tolower(environment_animals), "none_4rm_above") ~ "No",
      TRUE ~ "Yes"
    ),

    # 4. Handwashing agent (Soap/Sanitiser vs. Water only; blanks -> NA)
    handwash_soap = case_when(
      is.na(environment_handwash) | trimws(environment_handwash) == "" ~ NA_character_,
      str_detect(tolower(environment_handwash), "soap|sanitiser") ~ "Yes",
      TRUE ~ "No"
    ),

    # 5. Handwashing at all 3 critical times (before_eating, before_handling, before_feeding_baby)
    handwash_all_3_times = case_when(
      is.na(environment_handwash_when) | trimws(environment_handwash_when) == "" ~ NA_character_,
      str_detect(tolower(environment_handwash_when), "before_eating") &
        str_detect(tolower(environment_handwash_when), "before_handling") &
        str_detect(tolower(environment_handwash_when), "before_feeding_baby") ~ "Yes",
      TRUE ~ "No"
    ),

    # 6. Rainy season water source (Protected vs. Unprotected; blanks & "_specify" -> NA)
    protected_water_rainy = case_when(
      is.na(environment_watersrc_rainy) | trimws(environment_watersrc_rainy) %in% c("", "_specify") ~ NA_character_,
      str_detect(tolower(environment_watersrc_rainy), "tap|borehole|protected|harvested|rain") ~ "Yes",
      TRUE ~ "No"
    ),

    # 7. Dry season water source (Protected vs. Unprotected; blanks & "_specify" -> NA)
    protected_water_dry = case_when(
      is.na(environment_watersrc_dry) | trimws(environment_watersrc_dry) %in% c("", "_specify") ~ NA_character_,
      str_detect(tolower(environment_watersrc_dry), "tap|borehole|protected|harvested|rain") ~ "Yes",
      TRUE ~ "No"
    )
  )

clean_wash_vars <- c(
  "any_eat_drink",
  "has_latrine",
  "animals_present",
  "handwash_soap",
  "handwash_all_3_times",
  "protected_water_rainy",
  "protected_water_dry"
)

# Verify clean counts before plotting
lapply(analysis_wash[clean_wash_vars], table, useNA = "ifany")

# Attach deaths / N for each exposure level and its reference group
add_group_counts <- function(res, df_sub, ref_level) {
  counts <- df_sub %>%
    group_by(exposure = as.character(exposure)) %>%
    summarise(deaths = sum(mort_28d), n = n(), .groups = "drop")
  ref <- filter(counts, exposure == ref_level)

  res %>%
    left_join(counts, by = c("level" = "exposure")) %>%
    mutate(ref_deaths = ref$deaths, ref_n = ref$n)
}

# STEP 3: Fast Univariate Forest Plots (WASH & Sex) + Stratified NMR
fit_univariate_or_fast <- function(data, vars) {
  map_dfr(vars, function(v) {
    df_sub <- data %>%
      select(mort_28d, exposure = all_of(v)) %>%
      filter(!is.na(exposure), exposure != "") %>%
      mutate(exposure = factor(exposure))
    
    if (nlevels(df_sub$exposure) < 2) return(NULL)
    
    # Set "No" as reference group so OR shows Yes vs. No
    if ("No" %in% levels(df_sub$exposure)) {
      df_sub$exposure <- relevel(df_sub$exposure, ref = "No")
    }
    
    ref_level <- levels(df_sub$exposure) [1]
    mod <- glm(mort_28d ~ exposure, data = df_sub, family = binomial())
    
    tidy(mod, conf.int = FALSE, exponentiate = FALSE) %>%
      filter(term != "(Intercept)") %>%
      mutate(
        or_est    = exp(estimate),
        conf.low  = exp(estimate - 1.96 * std.error),
        conf.high = exp(estimate + 1.96 * std.error),
        variable  = v,
        level     = str_remove(term, "^exposure"),
        label     = paste0(v, ": ", level, " (vs. ", ref_level, ")")
      ) %>%
      add_group_counts(df_sub, ref_level)
  })
}

# Drop estimates whose CI is unestimable (separation / empty cells -> 0 to Inf)
drop_unestimable <- function(res, max_ci_ratio = 1000) {
  keep <- is.finite(res$conf.low) & is.finite(res$conf.high) &
    res$conf.low > 0 & (res$conf.high / res$conf.low) < max_ci_ratio
  if (any(!keep)) {
    message("Excluded (unestimable CI): ", paste(res$label[!keep], collapse = "; "))
  }
  res[keep, ]
}

# Forest plot with label, OR (95% CI) and deaths/N columns on the left.
# Columns are built into monospaced y-axis text so they stay aligned (incl. facets).
forest_table_plot <- function(res, label_col = "label", facet_col = NULL,
                              title, subtitle, point_color = "#1F78B4",
                              point_size = 2.8, base_size = 11, xlim = NULL) {
  res <- drop_unestimable(res) %>%
    mutate(
      row_text = .data[[label_col]],
      or_text  = sprintf("%.2f (%.2f-%.2f)", or_est, conf.low, conf.high),
      n_text   = sprintf("%d/%d vs %d/%d", deaths, n, ref_deaths, ref_n)
    )

  hdr <- c("Exposure", "OR (95% CI)", "Deaths/N (group vs ref)")
  w <- c(max(nchar(c(res$row_text, hdr[1]))),
         max(nchar(c(res$or_text, hdr[2]))),
         max(nchar(c(res$n_text, hdr[3]))))
  fmt <- function(a, b, c) {
    paste(str_pad(a, w[1], "right"), str_pad(b, w[2], "right"), str_pad(c, w[3], "right"), sep = "  ")
  }

  res <- res %>% mutate(row_label = fmt(row_text, or_text, n_text))
  header_row <- tibble::tibble(row_label = fmt(hdr[1], hdr[2], hdr[3]))

  if (!is.null(facet_col)) {
    fac_levels <- levels(droplevels(res[[facet_col]]))
    header_row[[facet_col]] <- factor(fac_levels[1], levels = fac_levels)
    res[[facet_col]] <- droplevels(res[[facet_col]])
  }

  plot_df <- bind_rows(res, header_row) %>%
    mutate(row_label = factor(row_label, levels = c(row_label[!is.na(or_est)][order(or_est[!is.na(or_est)])],
                                                   header_row$row_label)))

  # Symmetric limits on the log scale so OR = 1 sits in the middle
  if (is.null(xlim)) {
    m <- max(res$conf.high, 1 / res$conf.low)
    xlim <- c(1 / m, m)
  }

  g <- ggplot(plot_df, aes(x = or_est, y = row_label)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "#D9534F", linewidth = 0.8) +
    geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.25,
                   color = "#2C3E50", na.rm = TRUE) +
    geom_point(size = point_size, color = point_color, na.rm = TRUE) +
    scale_x_log10(limits = xlim) +
    labs(title = title, subtitle = subtitle, x = "Odds Ratio (95% CI, log scale)", y = NULL) +
    theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(family = "mono", hjust = 0, size = rel(0.85))
    )

  if (!is.null(facet_col)) {
    g <- g +
      facet_grid(reformulate(".", facet_col), scales = "free_y", space = "free_y") +
      theme(
        strip.text.y     = element_text(angle = 0, face = "bold", hjust = 0),
        strip.background = element_rect(fill = "#F0F4F8", color = NA),
        panel.spacing.y  = unit(0.6, "lines")
      )
  }
  g
}

# --- PLOT 1: Univariate Forest Plot for WASH ---
wash_or <- fit_univariate_or_fast(analysis_wash, clean_wash_vars)

p_wash <- forest_table_plot(
  wash_or,
  title    = "Univariate Association of WASH Factors with 28-Day Neonatal Mortality",
  subtitle = "Odds Ratios (95% Wald CI) on log scale; dashed line = null effect (OR = 1.0)",
  point_size = 3.2
)

print(p_wash)

# --- PLOT 2: Univariate Forest Plot for Infant Sex ---
sex_or <- fit_univariate_or_fast(analysis_wash, "infant_sex")

p_sex <- forest_table_plot(
  sex_or,
  title       = "Univariate Association of Infant Sex with 28-Day Neonatal Mortality",
  subtitle    = "Odds Ratio (95% Wald CI) on log scale",
  point_color = "#E67E22",
  point_size  = 4,
  xlim        = c(0.2, 5)
)

print(p_sex)

# --- PLOT 3A: Stratified 28-Day Neonatal Mortality Rate (WASH x Infant Sex) ---
strat_nmr <- analysis_wash %>%
  filter(!is.na(infant_sex), infant_sex != "") %>%
  pivot_longer(cols = all_of(clean_wash_vars), names_to = "wash_domain", values_to = "category") %>%
  filter(!is.na(category), category != "") %>%
  group_by(wash_domain, category, infant_sex) %>%
  summarise(
    n_births = n(),
    deaths   = sum(mort_28d),
    nmr      = (deaths / n_births) * 1000,
    # Wilson score interval (better than Wald for small n / rare events)
    p        = deaths / n_births,
    wilson_c = (p + 1.96^2 / (2 * n_births)) / (1 + 1.96^2 / n_births),
    wilson_h = 1.96 * sqrt(p * (1 - p) / n_births + 1.96^2 / (4 * n_births^2)) / (1 + 1.96^2 / n_births),
    ci_low   = (wilson_c - wilson_h) * 1000,
    ci_high  = (wilson_c + wilson_h) * 1000,
    .groups  = "drop"
  ) %>%
  select(-p, -wilson_c, -wilson_h)

p_strat_nmr <- ggplot(strat_nmr, aes(x = category, y = nmr, fill = infant_sex)) +
  geom_col(aes(alpha = n_births < 50, group = infant_sex), position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high),
    position = position_dodge(width = 0.8),
    width = 0.2
  ) +
  geom_text(
    aes(y = ci_high, label = paste0("n=", n_births), group = infant_sex),
    position = position_dodge(width = 0.8),
    vjust = -0.4, size = 2.8
  ) +
  facet_wrap(~ wash_domain, scales = "free") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  # Faded bars flag groups with fewer than 50 infants
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.35), labels = c("50 or more", "Fewer than 50")) +
  labs(
    title    = "28-Day Neonatal Mortality Rate Stratified by WASH Exposure and Sex",
    subtitle = "Deaths per 1,000 live births with 95% Wilson confidence intervals; n = infants in group",
    x        = NULL,
    y        = "Neonatal Mortality Rate (per 1,000 live births)",
    fill     = "Infant Sex",
    alpha    = "Group size"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

print(p_strat_nmr)

# --- PLOT 4: Univariate Forest Plot for WASH (Multi-Category) ---
# Clean spelling/blanks while preserving all individual categories
analysis_wash_cats <- analysis_df %>%
  mutate(
    # Rainy water source (keep all individual categories, set blanks/_specify to NA)
    rainy_water = case_when(
      is.na(environment_watersrc_rainy) | trimws(environment_watersrc_rainy) %in% c("", "_specify") ~ NA_character_,
      TRUE ~ trimws(as.character(environment_watersrc_rainy))
    ),
    # Dry water source (keep all individual categories, set blanks/_specify to NA)
    dry_water = case_when(
      is.na(environment_watersrc_dry) | trimws(environment_watersrc_dry) %in% c("", "_specify") ~ NA_character_,
      TRUE ~ trimws(as.character(environment_watersrc_dry))
    ),
    # Handwashing agent (keep soap, water, sanitiser separately)
    handwash_agent = case_when(
      is.na(environment_handwash) | trimws(environment_handwash) == "" ~ NA_character_,
      TRUE ~ trimws(as.character(environment_handwash))
    ),
    # Latrine (Yes vs. No)
    latrine_status = case_when(
      tolower(trimws(environment_latrine)) == "yes" ~ "Yes",
      tolower(trimws(environment_latrine)) == "no"  ~ "No",
      TRUE ~ NA_character_
    ),
    # Eat/Drink categories (standardize Milk & Breastmilk spellings)
    eat_drink_cat = case_when(
      is.na(environment_eat_drink) | trimws(environment_eat_drink) == "" ~ "None / Blank",
      str_detect(tolower(environment_eat_drink), "breast") ~ "Breastmilk",
      str_detect(tolower(environment_eat_drink), "milk")   ~ "Milk (Non-breast)",
      str_detect(tolower(environment_eat_drink), "bcg")    ~ "BCG",
      TRUE ~ "Other Item"
    ),
    # Multi-select Animals -> individual animal indicators (Yes vs. No)
    animal_poultry = if_else(is.na(environment_animals) | trimws(environment_animals) == "", NA_character_,
                             if_else(str_detect(environment_animals, "Poultry"), "Yes", "No")),
    animal_goats   = if_else(is.na(environment_animals) | trimws(environment_animals) == "", NA_character_,
                             if_else(str_detect(environment_animals, "Goats"), "Yes", "No")),
    animal_cows    = if_else(is.na(environment_animals) | trimws(environment_animals) == "", NA_character_,
                             if_else(str_detect(environment_animals, "Cows"), "Yes", "No")),

    # Multi-select Handwash When -> individual timing indicators (Yes vs. No)
    hw_before_eating   = if_else(is.na(environment_handwash_when) | trimws(environment_handwash_when) == "", NA_character_,
                                 if_else(str_detect(environment_handwash_when, "before_eating"), "Yes", "No")),
    hw_before_handling = if_else(is.na(environment_handwash_when) | trimws(environment_handwash_when) == "", NA_character_,
                                 if_else(str_detect(environment_handwash_when, "before_handling"), "Yes", "No")),
    hw_before_feeding  = if_else(is.na(environment_handwash_when) | trimws(environment_handwash_when) == "", NA_character_,
                                 if_else(str_detect(environment_handwash_when, "before_feeding_baby"), "Yes", "No"))
  )

multi_cat_vars <- c(
  "eat_drink_cat",
  "rainy_water",
  "dry_water",
  "handwash_agent",
  "latrine_status",
  "animal_poultry",
  "animal_goats",
  "animal_cows",
  "hw_before_eating",
  "hw_before_handling",
  "hw_before_feeding"
)

# Fit univariate logistic models setting the largest category as the reference group
fit_univariate_multicat <- function(data, vars, min_n = 10) {
  map_dfr(vars, function(v) {
    df_sub <- data %>%
      select(mort_28d, exposure = all_of(v)) %>%
      filter(!is.na(exposure), exposure != "") %>%
      group_by(exposure) %>%
      filter(n() >= min_n) %>%
      ungroup()
    
    if (n_distinct(df_sub$exposure) < 2) return(NULL)
    
    # Set the most frequent category (or "No" for binary) as reference
    counts <- sort(table(df_sub$exposure), decreasing = TRUE)
    ref_cat <- if ("No" %in% names(counts)) "No" else first(names(counts))
    df_sub$exposure <- relevel(factor(df_sub$exposure), ref = ref_cat)
    
    mod <- glm(mort_28d ~ exposure, data = df_sub, family = binomial())
    
    tidy(mod, conf.int = FALSE, exponentiate = FALSE) %>%
      filter(term != "(Intercept)") %>%
      mutate(
        or_est    = exp(estimate),
        conf.low  = exp(estimate - 1.96 * std.error),
        conf.high = exp(estimate + 1.96 * std.error),
        variable  = v,
        level     = str_remove(term, "^exposure"),
        label     = paste0(v, ": ", level, " (vs. ", ref_cat, ")")
      ) %>%
      add_group_counts(df_sub, ref_cat)
  })
}

# --- PLOT 1: Detailed Multi-Category WASH Forest Plot ---
wash_or_detailed <- fit_univariate_multicat(analysis_wash_cats, multi_cat_vars)

p_wash_detailed <- forest_table_plot(
  wash_or_detailed,
  title     = "Univariate WASH Associations with 28-Day Neonatal Mortality (All Categories)",
  subtitle  = "Odds Ratios (95% Wald CI) on log scale vs. largest reference category",
  base_size = 10.5
)

print(p_wash_detailed)

# For better order
# 1. Fit univariate models across all multi-category WASH variables
fit_univariate_multicat <- function(data, vars, min_n = 10) {
  map_dfr(vars, function(v) {
    df_sub <- data %>%
      select(mort_28d, exposure = all_of(v)) %>%
      filter(!is.na(exposure), exposure != "") %>%
      group_by(exposure) %>%
      filter(n() >= min_n) %>%
      ungroup()
    
    if (n_distinct(df_sub$exposure) < 2) return(NULL)
    
    counts <- sort(table(df_sub$exposure), decreasing = TRUE)
    ref_cat <- if ("No" %in% names(counts)) "No" else first(names(counts))
    df_sub$exposure <- relevel(factor(df_sub$exposure), ref = ref_cat)
    
    mod <- glm(mort_28d ~ exposure, data = df_sub, family = binomial())
    
    tidy(mod, conf.int = FALSE, exponentiate = FALSE) %>%
      filter(term != "(Intercept)") %>%
      mutate(
        or_est    = exp(estimate),
        conf.low  = exp(estimate - 1.96 * std.error),
        conf.high = exp(estimate + 1.96 * std.error),
        variable  = v,
        level     = str_remove(term, "^exposure"),
        label     = paste0(v, ": ", level, " (vs. ", ref_cat, ")")
      ) %>%
      add_group_counts(df_sub, ref_cat)
  })
}

wash_or_detailed <- fit_univariate_multicat(analysis_wash_cats, multi_cat_vars)

# 2. Group results by WASH domain and clean row labels
wash_or_grouped <- wash_or_detailed %>%
  mutate(
    domain = case_when(
      variable == "eat_drink_cat" ~ "Pre-lacteal / Eat & Drink",
      variable == "rainy_water" ~ "Water Source (Rainy)",
      variable == "dry_water" ~ "Water Source (Dry)",
      variable == "handwash_agent" ~ "Handwashing Agent",
      str_starts(variable, "hw_before_") ~ "Handwashing Timing",
      variable == "latrine_status" ~ "Sanitation / Latrine",
      str_starts(variable, "animal_") ~ "Household Animals",
      TRUE ~ variable
    ),
    domain = factor(domain, levels = c(
      "Water Source (Rainy)",
      "Water Source (Dry)",
      "Sanitation / Latrine",
      "Handwashing Agent",
      "Handwashing Timing",
      "Household Animals",
      "Pre-lacteal / Eat & Drink"
    )),
    clean_label = case_when(
      variable == "animal_poultry"     ~ "Poultry: Yes (vs. No)",
      variable == "animal_goats"       ~ "Goats: Yes (vs. No)",
      variable == "animal_cows"        ~ "Cows: Yes (vs. No)",
      variable == "hw_before_eating"   ~ "Before eating: Yes (vs. No)",
      variable == "hw_before_handling" ~ "Before handling: Yes (vs. No)",
      variable == "hw_before_feeding"  ~ "Before feeding baby: Yes (vs. No)",
      TRUE ~ str_remove(label, "^[^:]+: ")
    )
  )

# 3. Render grouped forest plot
p_wash_grouped <- forest_table_plot(
  wash_or_grouped,
  label_col = "clean_label",
  facet_col = "domain",
  title     = "Univariate WASH Associations with 28-Day Neonatal Mortality",
  subtitle  = "Grouped by WASH domain; Odds Ratios (95% Wald CI) on log scale"
)

print(p_wash_grouped)
