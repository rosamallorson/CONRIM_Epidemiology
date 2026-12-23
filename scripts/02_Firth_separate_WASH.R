# 2. Separate adjusted WASH models: neonatal death by day 28 among live births (stillbirths excluded).
# Three Firth penalized logistic models (profile-likelihood CIs), one per WASH exposure:
#   latrine, soap for handwashing, or dry-season protected water,
# each adjusted for the same covariates: infant sex and twins (outcome predictors) and
# folic acid uptake (proxy confounder). All models use the same complete-case sample
# (non-missing on all three WASH exposures and all covariates), so ORs are comparable.
# Run from the CONRIM project folder. Needs the logistf package.
source("scripts/output_helpers.R")

library(logistf)

if (!exists("nmr_wash") || !"neonatal_death_28d" %in% names(nmr_wash)) source("scripts/Load_data.R")
source("scripts/forest_helpers.R")

outcome <- "neonatal_death_28d"

wash <- tribble(
  ~variable,                ~label,
  "has_latrine",            "Latrine",
  "handwash_soap",          "Soap for handwashing",
  "protected_water_dry",    "Protected water (dry season)"
)

covariates <- tribble(
  ~variable,                ~ref,
  "infant_sex",             "Female",
  "pregnancy_folic_uptake", "No",
  "introduction_hh_twins",  "One"
)

# Shared complete-case sample: blanks count as missing
model_df <- nmr_wash %>%
  select(y = all_of(outcome), all_of(wash$variable), all_of(covariates$variable)) %>%
  mutate(across(-y, ~ na_if(as.character(.x), ""))) %>%
  drop_na() %>%
  mutate(across(all_of(wash$variable), ~ relevel(factor(.x), ref = "No")))

for (i in seq_len(nrow(covariates))) {
  v <- covariates$variable[i]
  model_df[[v]] <- relevel(factor(model_df[[v]]), ref = covariates$ref[i])
}

cat(sprintf("Live births: %d (%d deaths). Shared complete-case sample: %d (%d deaths).\n",
            nrow(nmr_wash), sum(nmr_wash[[outcome]]), nrow(model_df), sum(model_df$y)))

firth_or <- function(fit, term) {
  i <- match(term, names(fit$coefficients))
  tibble(or_est = exp(fit$coefficients[i]), conf.low = exp(fit$ci.lower[i]),
         conf.high = exp(fit$ci.upper[i]), p.value = unname(fit$prob[i]))
}

# Unadjusted and adjusted fit for each WASH exposure (same sample)
results <- map_dfr(seq_len(nrow(wash)), function(i) {
  v    <- wash$variable[i]
  term <- paste0(v, "Yes")
  unadj <- logistf(reformulate(v, response = "y"), data = model_df)
  adj   <- logistf(reformulate(c(v, covariates$variable), response = "y"), data = model_df)
  bind_rows(
    firth_or(unadj, term) %>% mutate(model = "Unadjusted"),
    firth_or(adj,   term) %>% mutate(model = "Adjusted")
  ) %>%
    mutate(exposure = wash$label[i],
           deaths_exposed = sum(model_df$y[model_df[[v]] == "Yes"]),
           n_exposed      = sum(model_df[[v]] == "Yes"),
           deaths_ref     = sum(model_df$y[model_df[[v]] == "No"]),
           n_ref          = sum(model_df[[v]] == "No"))
})

or_table <- results %>%
  mutate(or_ci = sprintf("%.2f (%.2f-%.2f)", or_est, conf.low, conf.high),
         p.value = signif(p.value, 2)) %>%
  select(exposure, model, or_ci, p.value) %>%
  pivot_wider(names_from = model, values_from = c(or_ci, p.value)) %>%
  select(exposure, or_ci_Unadjusted, p.value_Unadjusted, or_ci_Adjusted, p.value_Adjusted)

options(width = 250)
or_table %>% as.data.frame() %>% save_table("firth_separate_wash_nmr") %>% print()

# --- Forest plot: unadjusted vs adjusted per exposure (same sample) ---
plot_df <- results %>%
  mutate(model    = factor(model, levels = c("Unadjusted", "Adjusted")),
         exposure = factor(exposure, levels = rev(wash$label)))

p_sep <- ggplot(plot_df, aes(x = or_est, y = exposure, color = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#D9534F", linewidth = 0.8) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), orientation = "y", width = 0.3,
                position = position_dodge(width = 0.6, orientation = "y")) +
  geom_point(size = 2.8, position = position_dodge(width = 0.6, orientation = "y")) +
  scale_x_log10() +
  labs(
    title    = "WASH Exposures and Neonatal Death by Day 28: Unadjusted vs. Adjusted",
    subtitle = sprintf("Separate Firth models (95%% profile CI); adjusted for infant sex, twins, folic acid; n = %d, deaths = %d",
                       nrow(model_df), sum(model_df$y)),
    x = "Odds Ratio (log scale)", y = NULL, color = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title.position = "plot", legend.position = "bottom")

show_plot(p_sep, "Firth_separate_WASH_nmr", width = 10, height = 5)
