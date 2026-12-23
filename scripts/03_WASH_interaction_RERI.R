# Latrine x soap interaction on neonatal mortality (28 d)
# Cohort study: aRR (modified Poisson, log-binomial) with aOR (logistic) as a
# rare-outcome comparison. Exposures are coded as ABSENCE of latrine / soap
# (risk-factor direction) with "both present" as reference, so RERI is
# interpretable. Adjusted for infant sex and folic acid.
# Requires nmr_wash (built by scripts/Load_data.R).

library(dplyr)

if (!exists("nmr_wash")) invisible(capture.output(suppressMessages(source("scripts/Load_data.R"))))

dat <- nmr_wash |>
  transmute(y = neonatal_death_28d, latrine = has_latrine, soap = handwash_soap,
            sex = infant_sex, folic = pregnancy_folic_uptake) |>
  filter(!is.na(y), !is.na(latrine), !is.na(soap),
         folic %in% c("Yes", "No"), sex %in% c("Female", "Male")) |>
  mutate(
    nolat  = factor(ifelse(latrine == "No", "Yes", "No"), c("No", "Yes")),
    nosoap = factor(ifelse(soap == "No", "Yes", "No"), c("No", "Yes")),
    latrine = relevel(factor(latrine), "No"),
    soap    = relevel(factor(soap), "No"),
    folic   = relevel(factor(folic), "No"),
    sex     = relevel(factor(sex), "Female"),
    g2 = factor(case_when(
      nolat == "No"  & nosoap == "No"  ~ "both_present",
      nolat == "Yes" & nosoap == "No"  ~ "no_latrine_only",
      nolat == "No"  & nosoap == "Yes" ~ "no_soap_only",
      TRUE                             ~ "neither"),
      c("both_present", "no_latrine_only", "no_soap_only", "neither"))
  )

model_labels <- c(pois = "aRR (modified Poisson)", lb = "aRR (log-binomial)", lg = "aOR (logistic)")

# Modified Poisson: robust (HC0) sandwich variance
robust_vcov <- function(fit) {
  X <- model.matrix(fit); mu <- fitted(fit); r <- fit$y - mu
  bread <- solve(crossprod(X, X * mu))
  bread %*% crossprod(X * r) %*% bread
}

fit_all <- function(rhs, data = dat) {
  f <- reformulate(rhs, "y")
  list(pois = glm(f, poisson, data),
       lb   = glm(f, binomial("log"), data),
       lg   = glm(f, binomial, data))
}
V_of <- function(f, nm) if (nm == "pois") robust_vcov(f) else vcov(f)

effects <- function(models, terms) {
  bind_rows(lapply(names(models), function(nm) {
    f <- models[[nm]]; b <- coef(f)[terms]; se <- sqrt(diag(V_of(f, nm)))[terms]
    tibble(model = model_labels[[nm]], term = terms, est = exp(b),
           lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))
  }))
}

# Models
M_lat  <- fit_all(c("nolat", "sex", "folic"))      # single exposure
M_soap <- fit_all(c("nosoap", "sex", "folic"))
M_4    <- fit_all(c("g2", "sex", "folic"))         # four-category joint exposure
M_int  <- fit_all(c("nolat * nosoap", "sex", "folic"))
terms4 <- c("g2no_latrine_only", "g2no_soap_only", "g2neither")

tab_single <- bind_rows(
  effects(M_lat,  "nolatYes")  |> mutate(exposure = "No latrine"),
  effects(M_soap, "nosoapYes") |> mutate(exposure = "No soap for handwashing")) |>
  select(exposure, model, est, lo, hi)

tab_joint <- effects(M_4, terms4) |>
  mutate(group = recode(term, g2no_latrine_only = "No latrine only",
                        g2no_soap_only = "No soap only", g2neither = "Neither")) |>
  select(group, model, est, lo, hi)

# Multiplicative interaction (ratio of RRs / ORs; Wald p)
tab_mult <- effects(M_int, "nolatYes:nosoapYes") |>
  mutate(p = 2 * pnorm(-abs(log(est) / ((log(hi) - log(lo)) / 3.92)))) |>
  select(model, est, lo, hi, p)

# Additive interaction: RERI and AP (delta method)
tab_reri <- bind_rows(lapply(names(M_4), function(nm) {
  f <- M_4[[nm]]; V <- V_of(f, nm)[terms4, terms4]; e <- exp(coef(f)[terms4])
  R <- unname(e[3] - e[1] - e[2] + 1)
  g <- c(-e[1], -e[2], e[3]);                  s  <- sqrt(drop(t(g)  %*% V %*% g))
  ap <- R / unname(e[3])
  ga <- c(-e[1], -e[2], e[1] + e[2] - 1) / e[3]; sa <- sqrt(drop(t(ga) %*% V %*% ga))
  tibble(model = model_labels[[nm]], RERI = R, RERI_lo = R - 1.96 * s, RERI_hi = R + 1.96 * s,
         RERI_p = 2 * pnorm(-abs(R / s)), AP = ap, AP_lo = ap - 1.96 * sa, AP_hi = ap + 1.96 * sa)
}))

# Baseline risk (reference = latrine and soap both present)
ref <- dat |> filter(g2 == "both_present") |> summarise(n = n(), deaths = sum(y))
bt  <- binom.test(ref$deaths, ref$n)
{
  f <- M_4$pois; V <- robust_vcov(f); X <- model.matrix(f); X[, terms4] <- 0
  mu <- exp(drop(X %*% coef(f))); base <- mean(mu)
  gr <- colSums(X * mu) / nrow(X); se <- sqrt(drop(t(gr) %*% V %*% gr)) / base
}
tab_base <- tibble(n = ref$n, deaths = ref$deaths, crude = ref$deaths / ref$n,
                   crude_lo = bt$conf.int[1], crude_hi = bt$conf.int[2],
                   adj = base, adj_lo = base * exp(-1.96 * se), adj_hi = base * exp(1.96 * se))

tab_counts <- dat |> group_by(group = g2) |>
  summarise(n = n(), deaths = sum(y), risk = mean(y), .groups = "drop")
