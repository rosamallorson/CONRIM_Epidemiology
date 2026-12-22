# =============================================================================
# analysis/wealth_mortality_model.R
#
# WorldPop household wealth by village (Jinja) -> linked to CONRIM survey
# -> logistic regression of 28-day infant mortality -> HTML summary.
#
# Run from the CONRIM project root (the folder containing R/, Data/, JinjaFiles/).
#
# Inputs
#   Data/ (village shapefile, population, SRTM, HydroSHEDS; see R/spatial.R)
#   ~/Downloads/UGA_Maternal_and_child_socioeconomic/*.tif   (WorldPop)
#   JinjaFiles/CONRIMSHORTFRM.csv   survey records (the .xlsx is only the ODK form definition)
#   JinjaFiles/CONRIMFOLLOW.csv     28-day follow-up
# Outputs (in BusogaFiles/)
#   jinja_village_wealth.csv, CONRIM_wealth_mortality_summary.html
#
# Memory/disk: raster layers are cropped to Jinja before use, shapefiles are not
# written (write = FALSE), and the water-source zip is not needed.
# =============================================================================

suppressMessages({
  library(terra); library(sf); library(dplyr); library(magrittr)
  library(stringr); library(ggplot2); library(jsonlite)
})
stopifnot("Run from the CONRIM project root" = dir.exists("R") && dir.exists("JinjaFiles"))
invisible(lapply(list.files("R", pattern = "\\.R$", full.names = TRUE), source))
paths <- busoga_paths()
wp_dir <- "~/Downloads/UGA_Maternal_and_child_socioeconomic"
dir.create(paths$out, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Village polygons + covariates (lighter raster step) ------------------
# Overrides R/spatial.R::build_covariate_stack: crops each WorldPop raster to
# Jinja before loading it, so Uganda-wide rasters are never held in memory.
build_covariate_stack <- function(villages, paths = busoga_paths()) {
  e <- terra::ext(villages) + 0.02
  pop_dir <- file.path(paths$data, "Population", "AgeStructured", "Constrained")
  rd <- function(f) terra::crop(terra::rast(file.path(pop_dir, f)), e)
  pop_m  <- rd("uga_T_M_2024_CN_100m_R2025A_v1.tif")
  pop_f  <- rd("uga_T_F_2024_CN_100m_R2025A_v1.tif")
  pop_t0 <- rd("uga_t_00_2024_CN_100m_R2025A_v1.tif")
  pop_m  <- replace(pop_m, is.na(pop_m), 0.000005)
  pop_f  <- replace(pop_f, is.na(pop_f), 0.000005)
  pop_t0 <- replace(pop_t0, is.na(pop_t0), 0.00001)
  pop_t <- pop_m + pop_f
  names(pop_t0) <- "popInf"; names(pop_t) <- "pop"
  elev <- terra::rast(file.path(paths$data, "SRTM 1 Arc-Second Global", "n00_e033_1arc_v3.bil"))
  names(elev) <- "elev"
  basins <- terra::project(terra::vect(file.path(paths$data, "HydroSHEDS", "uga_BasinATLAS_v10_lev12.shp")), elev)
  elev_norm <- terra::crop(normalise_elevation_by_basin(elev, basins), terra::ext(villages))
  stack <- c(pop_t, pop_t0, terra::resample(elev, pop_t), terra::resample(elev_norm, pop_t))
  list(stack = terra::crop(stack, villages), basins = terra::crop(basins, elev))
}

sp <- prepare_spatial_covariates(paths, write = FALSE)
v <- sp$villages

# ---- 2. WorldPop wealth per village -----------------------------------------
ws <- rast(file.path(wp_dir, c("UGA_HWEALTH_MEAN.tif", "UGA_MEDUCATION_MEAN.tif", "UGA_DECISION_MEAN.tif")))
names(ws) <- c("hwealth", "meduc", "decision")
ws <- crop(ws, ext(v) + 0.05)
ex <- terra::extract(ws, v, fun = mean, na.rm = TRUE)       # terra:: needed (masked by dplyr/base)
vdf <- as.data.frame(v) |> mutate(ID = v$ID) |> left_join(ex, by = "ID")

key <- function(d) paste(toupper(trimws(d$Subcounty)), toupper(trimws(d$Parish)), toupper(trimws(d$Village)))
vw <- vdf |>
  transmute(ID, Subcounty, Parish, Village, x, y, PW_X, PW_Y, pop, hwealth, meduc, decision) |>
  mutate(key = key(pick(Subcounty, Parish, Village)))
stopifnot(!anyDuplicated(vw$key))
write.csv(select(vw, -key), file.path(paths$out, "jinja_village_wealth.csv"), row.names = FALSE)

map_plot <- ggplot(sf::st_as_sf(v) |> left_join(vdf[, c("ID", "hwealth")], by = "ID")) +
  geom_sf(aes(fill = hwealth), color = "grey30", linewidth = 0.1) +
  scale_fill_distiller(palette = "YlGnBu", direction = 1, name = "Mean household\nwealth index") +
  labs(title = "WorldPop household wealth by village, Jinja") + theme_minimal()

# ---- 3. Survey records -> villages (exact, upper-cased name match) -----------
x <- read.csv(file.path(paths$raw, "CONRIMSHORTFRM.csv"))
fu <- read.csv(file.path(paths$raw, "CONRIMFOLLOW.csv"))

p <- x |> transmute(district = survey.participant_district, Subcounty = survey.participant_subcounty,
                    Parish = survey.participant_parish, Village = survey.participant_village)
p$key <- key(p)
pm <- left_join(p, vw[, c("key", "hwealth")], by = "key")
pm_rate <- sprintf("%.1f", 100 * mean(!is.na(pm$hwealth)))
dist <- pm |> group_by(district) |>
  summarise(n = n(), matched = sum(!is.na(hwealth)), pct = sprintf("%.1f%%", 100 * matched / n))

# ---- 4. 28-day outcome from survey + follow-up -------------------------------
m <- x |>
  filter(infant.alive %in% c("Yes", "No")) |>
  mutate(dob = as.Date(infant.dob), dod = as.Date(infant.dod), sdate = as.Date(survey.survey_date),
         age_d = as.numeric(sdate - dob), dday = as.numeric(dod - dob),
         weight = ifelse(infant.weight < 0, NA, infant.weight),          # -999 = missing
         pn = survey.participant_number)

# follow-up: one row per infant (linked on participant number)
f1 <- fu |>
  mutate(fdob = as.Date(infant.dob), fdod = as.Date(infant.dod), fage = as.numeric(address.age_at_followup)) |>
  group_by(pn = survey.participant_number) |>
  summarise(fu_n = n(), fu_dead = any(infant.alive == "No"),
            fu_alive28 = any(infant.alive == "Yes" & fage >= 28, na.rm = TRUE),
            fu_dod = suppressWarnings(min(fdod[infant.alive == "No"], na.rm = TRUE)), .groups = "drop") |>
  mutate(fu_dod = if_else(is.finite(fu_dod), fu_dod, as.Date(NA)))
sb_fu <- unique(fu$survey.participant_number[fu$infant.causeofdeath == "Stillbirth"])

m <- m |>
  left_join(f1, by = "pn") |>
  mutate(dod_any = coalesce(dod, fu_dod), dday2 = as.numeric(dod_any - dob),
         dead_any = infant.alive == "No" | coalesce(fu_dead, FALSE),
         # death within 28 d = 1; death after 28 d or alive at >= 28 d = 0; otherwise unknown
         died28 = case_when(dead_any & !is.na(dday2) & dday2 <= 28 ~ 1L,
                            dead_any & !is.na(dday2) & dday2 > 28 ~ 0L,
                            !dead_any & (coalesce(fu_alive28, FALSE) | (!is.na(age_d) & age_d >= 28)) ~ 0L,
                            TRUE ~ NA_integer_),
         stillbirth = infant.causeofdeath == "Stillbirth" | pn %in% sb_fu,
         key = key(data.frame(Subcounty = survey.participant_subcounty,
                              Parish = survey.participant_parish, Village = survey.participant_village))) |>
  left_join(vw[, c("key", "hwealth")], by = "key") |>
  mutate(across(c(infant.encephalocele, infant.microcephaly, infant.backswellings), ~ na_if(.x, "Dont_know")),
         latrine = factor(environment.latrine, levels = c("Yes", "No")),
         birthterm = factor(na_if(infant.birthterm, "Dontknow"), levels = c("Term", "Preterm")),
         sex = factor(infant.sex, levels = c("Male", "Female")),
         birthplace = factor(ifelse(infant.birthplace %in% c("Healthcentre", "Hospital", "Home", "Private", "TBA"),
                                    infant.birthplace, NA),
                             levels = c("Healthcentre", "Hospital", "Home", "Private", "TBA")),
         enceph = factor(infant.encephalocele, levels = c("No", "Yes")),
         micro = factor(infant.microcephaly, levels = c("No", "Yes")),
         backsw = factor(infant.backswellings, levels = c("No", "Yes")),
         # three anomalies are too rare to model separately -> one indicator
         anomaly = factor(ifelse(enceph == "Yes" | micro == "Yes" | backsw == "Yes", "Yes", "No"), levels = c("No", "Yes")),
         hwealth10 = hwealth * 10)                                       # per 0.1 of the index

m_live <- m[!m$stillbirth, ]               # stillbirths removed
mo <- m_live[!is.na(m_live$died28), ]      # outcome known

# ---- 5. Model ----------------------------------------------------------------
vars <- c("died28", "latrine", "hwealth10", "birthterm", "weight", "sex", "birthplace", "anomaly")
cc <- mo[complete.cases(mo[, vars]), ]
fit <- glm(died28 ~ latrine + hwealth10 + birthterm + weight + sex + birthplace + anomaly,
           family = binomial, data = cc)
est <- cbind(OR = coef(fit), confint.default(fit)) |> exp()
pv <- summary(fit)$coefficients[, 4]
print(round(cbind(est, p = pv), 3))

# sensitivity: same model without wealth (keeps infants in unmatched villages)
cc0 <- mo[complete.cases(mo[, setdiff(vars, "hwealth10")]), ]
fit0 <- glm(died28 ~ latrine + birthterm + weight + sex + birthplace + anomaly, family = binomial, data = cc0)
cat("without wealth: n =", nrow(cc0), " deaths =", sum(cc0$died28), " latrine OR =", round(exp(coef(fit0)["latrineNo"]), 2), "\n")

# ---- 6. Data-lost table ------------------------------------------------------
cur <- mo
rows <- list(c("Survey records in CSV", nrow(x), "", ""),
             c("Infant records with alive/dead status", nrow(m), "", ""),
             c("Less: stillbirths (cause of death = stillbirth)", nrow(m_live), "", nrow(m) - nrow(m_live)),
             c("28-day outcome known (survey + follow-up)", nrow(mo), sum(mo$died28), nrow(m_live) - nrow(mo)))
for (s in list(c("latrine", "Latrine"), c("birthterm", "Birth term"), c("weight", "Birth weight"),
               c("sex", "Sex"), c("birthplace", "Birthplace"))) {
  n0 <- nrow(cur); cur <- cur[!is.na(cur[[s[1]]]), ]
  rows[[length(rows) + 1]] <- c(paste("After dropping missing:", s[2]), nrow(cur), sum(cur$died28), n0 - nrow(cur))
}
rows[[length(rows) + 1]] <- c("After dropping missing anomaly answers and village wealth (no village match): analysis set",
                              nrow(cc), sum(cc$died28), nrow(cur) - nrow(cc))
print(do.call(rbind, rows))

# ---- 7. HTML summary ---------------------------------------------------------
png_f <- tempfile(fileext = ".png")
ggsave(png_f, map_plot, width = 7, height = 5.5, dpi = 130)
img <- paste0("data:image/png;base64,", gsub("\n", "", base64_enc(readBin(png_f, "raw", file.size(png_f)))))

tbl <- function(rows, head) paste0("<table><tr>", paste0("<th>", head, "</th>", collapse = ""), "</tr>",
  paste(sapply(rows, function(r) paste0("<tr>", paste0("<td>", r, "</td>", collapse = ""), "</tr>")), collapse = ""), "</table>")
lab <- c("(Intercept)" = "Intercept", latrineNo = "No latrine (vs latrine)", hwealth10 = "Village wealth index, per 0.1",
         birthtermPreterm = "Preterm (vs term)", weight = "Birth weight, per kg", sexFemale = "Female (vs male)",
         birthplaceHospital = "Birthplace: hospital (vs health centre)", birthplaceHome = "Birthplace: home",
         birthplacePrivate = "Birthplace: private", birthplaceTBA = "Birthplace: TBA",
         anomalyYes = "Any anomaly (encephalocele/microcephaly/back swellings)")
t_res <- tbl(lapply(names(coef(fit)), function(n)
  c(lab[n], sprintf("%.2f", est[n, 1]), sprintf("%.2f - %.2f", est[n, 2], est[n, 3]),
    ifelse(pv[n] < 0.001, "<0.001", sprintf("%.3f", pv[n])))), c("Term", "Odds ratio", "95% CI", "p"))
t_att  <- tbl(rows, c("Step", "Records", "Deaths", "Dropped"))
t_dist <- tbl(lapply(seq_len(nrow(dist)), function(i) unlist(dist[i, ])), c("District", "Records", "Matched", "Match rate"))

html <- sprintf('<!DOCTYPE html><html><head><meta charset="utf-8"><title>CONRIM: village wealth and 28-day mortality</title>
<style>body{font-family:-apple-system,Helvetica,Arial,sans-serif;max-width:900px;margin:2em auto;padding:0 1em;line-height:1.5;color:#222}
table{border-collapse:collapse;margin:1em 0}th,td{border:1px solid #ccc;padding:4px 10px;text-align:left}th{background:#f0f0f0}
img{max-width:100%%}code,pre{background:#f6f6f6;padding:2px 5px}pre{padding:10px}.note{background:#fff8e1;border-left:4px solid #e0a800;padding:8px 12px}</style></head><body>
<h1>Village wealth and 28-day infant mortality, Jinja, Uganda</h1>
<p>Generated %s. How WorldPop household wealth was linked to the CONRIM survey and used in a logistic regression of 28-day mortality among live births.</p>
<h2>1. Map: WorldPop household wealth by village</h2>
<img src="%s" alt="Map of household wealth by village">
<p>Mean WorldPop household wealth index (0 to 1) per village polygon, Jinja. %d villages; values range from %.2f to %.2f.</p>
<h2>2. How the data were obtained and matched</h2>
<ol>
<li><b>Wealth raster.</b> <code>UGA_HWEALTH_MEAN.tif</code> from the WorldPop maternal and child socioeconomic download (about 1 km, WGS84). There is no raster named poverty, so wealth is used (lower wealth = higher poverty). Education and decision-making rasters were extracted but are not in the model.</li>
<li><b>Village boundaries.</b> <code>scripts/02_prepare_spatial.R</code> and <code>R/spatial.R</code> filter the 2014 Uganda village shapefile to Jinja and merge parts to one polygon per subcounty/parish/village. This script sources the <code>R/</code> files and uses a lighter raster step that crops each WorldPop raster to Jinja before loading it.</li>
<li><b>Zonal mean.</b> <code>terra::extract(..., fun = mean)</code> of the raster cells touching each village. Villages smaller than a cell share values, so neighbouring villages are similar.</li>
<li><b>Linking to participants.</b> <code>CONRIMSHORTFRM.xlsx</code> is the ODK form definition, not data. Records come from <code>JinjaFiles/CONRIMSHORTFRM.csv</code>. Records were matched to villages on exact, upper-cased, trimmed subcounty + parish + village names, with no <code>clean_locator()</code> and no fuzzy matching.</li>
<li><b>28-day follow-up.</b> <code>JinjaFiles/CONRIMFOLLOW.csv</code> was joined to the short form on <code>survey.participant_number</code> (%s rows for %s participants, collapsed to one row per infant).</li>
<li><b>Output.</b> <code>BusogaFiles/jinja_village_wealth.csv</code>, one row per village.</li>
</ol>
<p>Village match rate: <b>%s%%</b> of all %s survey records received a wealth value.</p>%s
<p>Unmatched records are concentrated in Butagaya, Jinja North and South Divisions, Buwenge, Namagera and Kakira Town Councils. Likely causes (not all confirmed): repeated internal spaces in survey names (for example "Mafubira  A"), differing numeral/letter suffixes, "Ward" parish names, and post-2014 administrative units missing from the 2014 layer.</p>
<p class="note">Because <code>participant_district</code> has only two values (Jinja City, Jinja District) and the 2014 layer has one Jinja district, wealth is used at village level, not district level.</p>
<h2>3. Outcome definition and data lost</h2>
<p><b>Stillbirths are excluded</b> (cause of death = stillbirth in either form). The outcome is death within 28 days of birth. A survivor is an infant alive at a follow-up taken at day 28 or later, or alive at enrolment when already at least 28 days old. Infants with no follow-up contact, a "Don\'t know" answer, or under 28 days old and alive are excluded because the outcome is unknown. Weight of -999 was set to missing; "Don\'t know" answers were treated as missing.</p>
%s
<p>The largest losses are infants with no 28-day outcome and the missing village wealth from unmatched villages.</p>
<h2>4. Model</h2>
<p>Logistic regression (<code>glm</code>, binomial, complete cases):</p>
<pre>logit P(died within 28 days) = b0 + b1*latrine(No) + b2*wealth(per 0.1) + b3*birthterm(Preterm)
                              + b4*weight(kg) + b5*sex(Female) + b6*birthplace
                              + b7*any_anomaly</pre>
<p>Reference levels: latrine Yes, term, male, health centre, no anomaly. Encephalocele, microcephaly and back swellings are combined into one indicator because there are very few cases and separate coefficients were not estimable. Standard errors are ordinary (not clustered by village or household).</p>
<h2>5. Results</h2>
<p>N = %d infants, %d deaths.</p>
%s
<p class="note">Interpret with caution: %d deaths and wide intervals. Infants without a findable follow-up are excluded, and missing weight, latrine and wealth values are probably not random. Observational data; associations are not causal. Without wealth in the model (n = %d, %d deaths) the no-latrine odds ratio is %.2f.</p>
</body></html>',
  format(Sys.Date()), img, nrow(vw), min(vw$hwealth), max(vw$hwealth),
  format(nrow(fu), big.mark = ","), format(length(unique(fu$survey.participant_number)), big.mark = ","),
  pm_rate, format(nrow(pm), big.mark = ","), t_dist, t_att,
  nrow(cc), sum(cc$died28), t_res, sum(cc$died28), nrow(cc0), sum(cc0$died28), exp(coef(fit0)["latrineNo"]))
out_html <- file.path(paths$out, "CONRIM_wealth_mortality_summary.html")
writeLines(html, out_html)
message("Wrote ", out_html)
