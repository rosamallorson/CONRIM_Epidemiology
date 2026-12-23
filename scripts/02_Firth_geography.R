# 3. Geography models: neonatal death by day 28 among live births (stillbirths excluded).
# Two Firth penalized logistic models (profile-likelihood CIs), one per geographic predictor:
#   district or subcounty (nested, so never in the same model),
# each adjusted for the same covariates: infant sex and twins (outcome predictors) and
# folic acid uptake (proxy confounder). Both models use the same complete-case sample
# (non-missing on district, subcounty and all covariates). Reference = largest category.
# Run from the CONRIM project folder. Needs the logistf package.
source("scripts/output_helpers.R")

library(logistf)

if (!exists("nmr_wash") || !"neonatal_death_28d" %in% names(nmr_wash)) source("scripts/Load_data.R")
source("scripts/forest_helpers.R")

outcome <- "neonatal_death_28d"

geo <- tribble(
  ~variable,                       ~label,
  "survey_participant_district",   "District",
  "survey_participant_subcounty",  "Subcounty"
)

covariates <- tribble(
  ~variable,                ~ref,
  "infant_sex",             "Female",
  "pregnancy_folic_uptake", "No",
  "introduction_hh_twins",  "One"
)

# Shared complete-case sample: blanks count as missing
model_df <- nmr_wash %>%
  select(y = all_of(outcome), all_of(geo$variable), all_of(covariates$variable)) %>%
  mutate(across(-y, ~ na_if(as.character(.x), ""))) %>%
  drop_na()

for (i in seq_len(nrow(covariates))) {
  v <- covariates$variable[i]
  model_df[[v]] <- relevel(factor(model_df[[v]]), ref = covariates$ref[i])
}

# Reference = largest category
for (v in geo$variable) {
  ref <- names(sort(table(model_df[[v]]), decreasing = TRUE))[1]
  model_df[[v]] <- relevel(factor(model_df[[v]]), ref = ref)
}

cat(sprintf("Live births: %d (%d deaths). Shared complete-case sample: %d (%d deaths).\n",
            nrow(nmr_wash), sum(nmr_wash[[outcome]]), nrow(model_df), sum(model_df$y)))

firth_or <- function(fit, variable) {
  tibble(term = names(fit$coefficients), or_est = exp(fit$coefficients),
         conf.low = exp(fit$ci.lower), conf.high = exp(fit$ci.upper),
         p.value = unname(fit$prob)) %>%
    filter(startsWith(term, variable)) %>%
    mutate(level = sub(paste0("^", variable), "", term))
}

results <- map_dfr(seq_len(nrow(geo)), function(i) {
  v <- geo$variable[i]
  unadj <- logistf(reformulate(v, response = "y"), data = model_df)
  adj   <- logistf(reformulate(c(v, covariates$variable), response = "y"), data = model_df)
  ref   <- levels(model_df[[v]])[1]
  counts <- model_df %>%
    group_by(level = .data[[v]]) %>%
    summarise(n = n(), deaths = sum(y), .groups = "drop") %>%
    mutate(level = as.character(level))
  bind_rows(
    firth_or(unadj, v) %>% mutate(model = "Unadjusted"),
    firth_or(adj,   v) %>% mutate(model = "Adjusted")
  ) %>%
    mutate(predictor = geo$label[i], ref = ref) %>%
    left_join(counts, by = "level")
})

or_table <- results %>%
  mutate(or_ci = sprintf("%.2f (%.2f-%.2f)", or_est, conf.low, conf.high),
         p.value = signif(p.value, 2)) %>%
  select(predictor, level, ref, n, deaths, model, or_ci, p.value) %>%
  pivot_wider(names_from = model, values_from = c(or_ci, p.value)) %>%
  select(predictor, level, ref, n, deaths, or_ci_Unadjusted, p.value_Unadjusted, or_ci_Adjusted, p.value_Adjusted)

options(width = 250)
or_table %>% as.data.frame() %>% save_table("firth_geography_nmr") %>% print()

# --- Forest plot: unadjusted vs adjusted, one panel per predictor ---
plot_df <- results %>%
  mutate(model     = factor(model, levels = c("Unadjusted", "Adjusted")),
         predictor = factor(predictor, levels = geo$label),
         level     = tools::toTitleCase(tolower(level)),
         level     = factor(level, levels = rev(unique(level))))

p_geo <- ggplot(plot_df, aes(x = or_est, y = level, color = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#D9534F", linewidth = 0.8) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), orientation = "y", width = 0.3,
                position = position_dodge(width = 0.6, orientation = "y")) +
  geom_point(size = 2.5, position = position_dodge(width = 0.6, orientation = "y")) +
  facet_grid(predictor ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10() +
  labs(
    title    = "Geography and Neonatal Death by Day 28: Unadjusted vs. Adjusted",
    subtitle = sprintf("Separate Firth models (95%% profile CI) vs. largest category; adjusted for infant sex, twins, folic acid; n = %d, deaths = %d",
                       nrow(model_df), sum(model_df$y)),
    x = "Odds Ratio (log scale)", y = NULL, color = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title.position = "plot", legend.position = "bottom",
        strip.text.y = element_text(angle = 0, face = "bold", hjust = 0),
        strip.background = element_rect(fill = "#F0F4F8", color = NA))

show_plot(p_geo, "Firth_geography_nmr", width = 11, height = 7)
