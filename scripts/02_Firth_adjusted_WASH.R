# 1. Core adjusted WASH model: neonatal death by day 28 among live births (stillbirths excluded).
# One Firth penalized logistic model (profile-likelihood CIs) with latrine, soap for handwashing,
# dry-season protected water, plus infant sex, folic acid uptake and twins.
# Adjusted ORs are compared with unadjusted ORs fitted on the same complete-case sample.
# Run from the CONRIM project folder. Needs the logistf package.
source("scripts/output_helpers.R")

library(logistf)

if (!exists("nmr_wash") || !"neonatal_death_28d" %in% names(nmr_wash)) source("scripts/Load_data.R")
source("scripts/forest_helpers.R")

outcome <- "neonatal_death_28d"

# Exposure -> reference level and display label
exposures <- tribble(
  ~variable,                ~ref,      ~label,
  "has_latrine",            "No",      "Latrine",
  "handwash_soap",          "No",      "Soap for handwashing",
  "protected_water_dry",    "No",      "Protected water (dry season)",
  "infant_sex",             "Female",  "Infant sex: Male",
  "pregnancy_folic_uptake", "No",      "Folic acid in pregnancy",
  "introduction_hh_twins",  "One",     "Twins / multiple birth"
)

# Complete cases: blanks count as missing
model_df <- nmr_wash %>%
  select(y = all_of(outcome), all_of(exposures$variable)) %>%
  mutate(across(-y, ~ na_if(as.character(.x), ""))) %>%
  drop_na()

for (i in seq_len(nrow(exposures))) {
  v <- exposures$variable[i]
  model_df[[v]] <- relevel(factor(model_df[[v]]), ref = exposures$ref[i])
}

# Sample flow: twins is blank for a large share of records, so check how many are lost
n_all <- nrow(nmr_wash)
cat(sprintf("Live births: %d (%d deaths). Complete cases: %d (%d deaths).\n",
            n_all, sum(nmr_wash[[outcome]]), nrow(model_df), sum(model_df$y)))

# Tidy a logistf fit into OR / CI / p, dropping the intercept
tidy_firth <- function(fit) {
  tibble(
    term      = names(fit$coefficients),
    or_est    = exp(fit$coefficients),
    conf.low  = exp(fit$ci.lower),
    conf.high = exp(fit$ci.upper),
    p.value   = unname(fit$prob)
  ) %>%
    filter(term != "(Intercept)")
}

# Adjusted model (all exposures together)
fit_adj <- logistf(reformulate(exposures$variable, response = "y"), data = model_df)

adj <- tidy_firth(fit_adj) %>% rename_with(~ paste0(.x, "_adj"), c(or_est, conf.low, conf.high, p.value))

# Unadjusted: one Firth model per exposure on the same complete-case sample
unadj_same <- map_dfr(exposures$variable, function(v) {
  tidy_firth(logistf(reformulate(v, response = "y"), data = model_df))
}) %>% rename_with(~ paste0(.x, "_unadj"), c(or_est, conf.low, conf.high, p.value))

# Unadjusted on all available data for each exposure (the univariate result reported elsewhere)
unadj_all <- map_dfr(exposures$variable, function(v) {
  d <- nmr_wash %>%
    select(y = all_of(outcome), x = all_of(v)) %>%
    filter(!is.na(x), x != "") %>%
    mutate(x = relevel(factor(x), ref = exposures$ref[exposures$variable == v]))
  tidy_firth(logistf(y ~ x, data = d)) %>% mutate(term = sub("^x", v, term))
}) %>% rename_with(~ paste0(.x, "_crude_all"), c(or_est, conf.low, conf.high, p.value))

# Combine, labelling each term by its exposure
or_adjusted <- adj %>%
  mutate(variable = exposures$variable[match(TRUE, startsWith(term, exposures$variable))],
         .by = term) %>%
  left_join(exposures %>% select(variable, label), by = "variable") %>%
  left_join(unadj_same, by = "term") %>%
  left_join(unadj_all,  by = "term") %>%
  mutate(pct_change_or = 100 * (or_est_adj - or_est_unadj) / or_est_unadj)

fmt_or <- function(or, lo, hi) sprintf("%.2f (%.2f-%.2f)", or, lo, hi)

or_table <- or_adjusted %>%
  transmute(
    exposure     = label,
    crude_all    = fmt_or(or_est_crude_all, conf.low_crude_all, conf.high_crude_all),
    unadjusted   = fmt_or(or_est_unadj, conf.low_unadj, conf.high_unadj),
    p_unadjusted = signif(p.value_unadj, 2),
    adjusted     = fmt_or(or_est_adj, conf.low_adj, conf.high_adj),
    p_adjusted   = signif(p.value_adj, 2),
    pct_change_or = round(pct_change_or, 1)
  )

options(width = 250)
or_table %>% as.data.frame() %>% save_table("firth_adjusted_wash_nmr") %>% print()

# --- Forest plot: unadjusted vs adjusted (same sample) ---
plot_df <- or_adjusted %>%
  select(label, starts_with("or_est_"), starts_with("conf.low_"), starts_with("conf.high_")) %>%
  select(label, ends_with("_unadj"), ends_with("_adj")) %>%
  pivot_longer(-label, names_to = c(".value", "model"), names_pattern = "(or_est|conf.low|conf.high)_(unadj|adj)") %>%
  mutate(
    model = factor(model, levels = c("unadj", "adj"), labels = c("Unadjusted", "Adjusted")),
    label = factor(label, levels = rev(exposures$label))
  )

p_adj <- ggplot(plot_df, aes(x = or_est, y = label, color = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#D9534F", linewidth = 0.8) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), orientation = "y", width = 0.3,
                position = position_dodge(width = 0.6, orientation = "y")) +
  geom_point(size = 2.8, position = position_dodge(width = 0.6, orientation = "y")) +
  scale_x_log10() +
  labs(
    title    = "Core WASH Model: Unadjusted vs. Adjusted Odds of Neonatal Death by Day 28",
    subtitle = sprintf("Firth penalized logistic regression (95%% profile-likelihood CI), n = %d, deaths = %d",
                       nrow(model_df), sum(model_df$y)),
    x = "Odds Ratio (log scale)", y = NULL, color = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title.position = "plot", legend.position = "bottom")

show_plot(p_adj, "Firth_adjusted_WASH_nmr", width = 10, height = 6)
