# Animals x latrine, animals x soap interactions, and latrine x soap adjusted for animals.
# Neonatal mortality (28 d). Exposed level = absence of latrine, absence of soap, presence of animals.
# Reference = latrine present, soap present, no animals. Adjusted for infant sex and folic acid.
# Requires nmr_wash (built by scripts/Load_data.R).

library(dplyr)

if (!exists("nmr_wash")) invisible(capture.output(suppressMessages(source("scripts/Load_data.R"))))

yn <- function(x) factor(x, c("No", "Yes"))

dat_all <- nmr_wash |>
  transmute(y = neonatal_death_28d, latrine = has_latrine, soap = handwash_soap,
            animals = animals_present, sex = infant_sex, folic = pregnancy_folic_uptake)

# Missing-data accounting
miss <- tibble(
  step = c("Live births", "Missing animals", "Missing latrine", "Missing soap",
           "Missing animals but latrine and soap answered", "Complete case (analysis sample)"),
  n = c(nrow(dat_all), sum(is.na(dat_all$animals)), sum(is.na(dat_all$latrine)), sum(is.na(dat_all$soap)),
        sum(is.na(dat_all$animals) & !is.na(dat_all$latrine) & !is.na(dat_all$soap)), NA_integer_))

dat <- dat_all |>
  filter(!is.na(y), !is.na(latrine), !is.na(soap), !is.na(animals),
         folic %in% c("Yes", "No"), sex %in% c("Female", "Male")) |>
  mutate(nolat = yn(ifelse(latrine == "No", "Yes", "No")),
         nosoap = yn(ifelse(soap == "No", "Yes", "No")),
         animals = yn(animals),
         folic = relevel(factor(folic), "No"), sex = relevel(factor(sex), "Female"))
miss$n[6] <- nrow(dat)

model_labels <- c(pois = "aRR (modified Poisson)", lb = "aRR (log-binomial)", lg = "aOR (logistic)")

robust_vcov <- function(fit) {
  X <- model.matrix(fit); mu <- fitted(fit); r <- fit$y - mu
  bread <- solve(crossprod(X, X * mu)); bread %*% crossprod(X * r) %*% bread
}
V_of <- function(f, nm) if (nm == "pois") robust_vcov(f) else vcov(f)
fit_all <- function(rhs, data) {
  f <- reformulate(rhs, "y")
  list(pois = glm(f, poisson, data), lb = glm(f, binomial("log"), data), lg = glm(f, binomial, data))
}
effects <- function(models, terms) {
  bind_rows(lapply(names(models), function(nm) {
    f <- models[[nm]]; b <- coef(f)[terms]; se <- sqrt(diag(V_of(f, nm)))[terms]
    tibble(model = model_labels[[nm]], term = terms, est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))
  }))
}

# Pairwise analysis for two binary exposures a, b (Yes = exposed), optional extra covariates
pair_analysis <- function(a, b, labs, extra = NULL) {
  d <- dat |> mutate(.a = .data[[a]], .b = .data[[b]],
    g = factor(case_when(.a == "No" & .b == "No" ~ "ref", .a == "Yes" & .b == "No" ~ "a_only",
                         .a == "No" & .b == "Yes" ~ "b_only", TRUE ~ "both"), c("ref", "a_only", "b_only", "both")))
  cov <- c("sex", "folic", extra)
  M4 <- fit_all(c("g", cov), d); Mi <- fit_all(c(".a * .b", cov), d)
  t4 <- c("ga_only", "gb_only", "gboth")
  counts <- d |> group_by(g) |> summarise(n = n(), deaths = sum(y), risk = mean(y), .groups = "drop") |>
    mutate(group = c(paste0("Neither (reference)"), paste0(labs[1], " only"), paste0(labs[2], " only"), paste0(labs[1], " + ", labs[2]))[as.integer(g)]) |>
    select(group, n, deaths, risk)
  joint <- effects(M4, t4) |> mutate(group = c(paste0(labs[1], " only"), paste0(labs[2], " only"), paste0(labs[1], " + ", labs[2]))[match(term, t4)]) |>
    select(group, model, est, lo, hi)
  mult <- effects(Mi, ".aYes:.bYes") |> mutate(p = 2 * pnorm(-abs(log(est) / ((log(hi) - log(lo)) / 3.92)))) |> select(model, est, lo, hi, p)
  reri <- bind_rows(lapply(names(M4), function(nm) {
    f <- M4[[nm]]; V <- V_of(f, nm)[t4, t4]; e <- exp(coef(f)[t4]); R <- unname(e[3] - e[1] - e[2] + 1)
    g <- c(-e[1], -e[2], e[3]); s <- sqrt(drop(t(g) %*% V %*% g))
    tibble(model = model_labels[[nm]], RERI = R, lo = R - 1.96 * s, hi = R + 1.96 * s, p = 2 * pnorm(-abs(R / s)))
  }))
  list(counts = counts, joint = joint, mult = mult, reri = reri, min_cell = min(counts$n), min_deaths = min(counts$deaths))
}

res_lat_soap_adj <- pair_analysis("nolat", "nosoap", c("No latrine", "No soap"), extra = "animals")
res_animals_lat  <- pair_analysis("animals", "nolat", c("Animals", "No latrine"))
res_animals_soap <- pair_analysis("animals", "nosoap", c("Animals", "No soap"))
res_lat_soap_crude_adj <- pair_analysis("nolat", "nosoap", c("No latrine", "No soap"))  # same sample, no animals term

# Animals main effect in the latrine x soap model
animals_effect <- effects(fit_all(c("nolat", "nosoap", "animals", "sex", "folic"), dat), "animalsYes")
