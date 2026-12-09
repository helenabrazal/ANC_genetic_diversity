# Objective 7d: the adjusted effect of malaria transmission on parasite
# genomic diversity.
#
# WHERE THIS SITS
#   7a  Spearman correlations, burden against each genomic metric
#   7b  univariate models, each diversity metric as the outcome
#   7c  which random-effect structure those models should carry
#   7d  THIS SCRIPT: the adjusted models, and the reported result
#
# THE QUESTION
# Does a district-year with more malaria have more diverse parasites, once
# the things that could produce that association without any causal link are
# allowed for? Each of the five genomic metrics is the outcome and burden is
# the exposure. Burden is measured three ways, and each one is a SEPARATE
# model rather than three terms in one: annual incidence, monthly incidence
# over the months actually sampled, and ANC RDT prevalence are three readings
# of the same quantity and would be collinear together.
#
# EVERYTHING IS AT DISTRICT-YEAR LEVEL
# One row per district and year. That is the level the exposure exists at: an
# annual case count is a property of a district-year and not of a woman, so
# repeating it on each of that district's samples would hand the likelihood
# the same number dozens of times and report a precision the data have not
# got. The same holds for the covariates, which is why age, HIV status and
# parasite density are not here. Their district-year versions are a mean age
# and percentages, which cannot be read as effects on an individual woman,
# and 7b showed the density association was between district-years rather
# than within them, so it was a property of which districts were sampled and
# not of the infections.
#
# WHAT IS ADJUSTED FOR, AND WHY ONLY THIS
#   % rainy season   the share of that district-year's samples collected in
#                    the rainy season. Transmission and the composition of
#                    the sample both move with season, so this is the one
#                    covariate that could produce the association on its own.
#   year (fixed)     2022 and 2023 were genotyped with different MAD4HatTeR
#                    versions, so part of any between-year difference in
#                    these metrics is the assay. Year is structural: it is in
#                    every model, as a fixed effect, whatever the AIC says. A
#                    random intercept on two levels would shrink the very
#                    difference being adjusted for.
#
# The adjustment set stops there deliberately. ANC has roughly 15 district-
# years. With the exposure, the covariate, year and a district intercept
# already accounting for four or five parameters, every further covariate is
# bought out of the precision of the effect being estimated. % primigravidae
# is therefore fitted in its OWN models (section 7) rather than added to
# these, so what it costs is visible instead of absorbed.
#
# THE RANDOM INTERCEPT
# A district contributes a 2022 and a 2023 row, so those two rows are not
# independent observations, and every model here carries (1 | district) for
# that reason. That is the structure the analysis is reported on.
#
# ONE CAVEAT TO CARRY INTO THE WRITE-UP, because section 6 of 7c found it and
# the intercept does not make it go away. In ANC the intercept produced a
# degenerate fit for incidence: naive COI against annual incidence was 0.25
# (-1.13 to 1.63), p = 0.72 without it and 3.93 (3.10 to 4.75), p = 8e-21
# with it, on 14 district-years. The diagnostic is that the interval got
# NARROWER, a standard-error ratio of 0.60, and adding clustering cannot
# legitimately make a between-district exposure more precise. The intercept
# had absorbed the between-district variance, the residual had gone towards
# zero, and the slope was being fitted almost exactly to what was left.
#
# There is a mechanism behind it rather than just an optimiser problem. A
# district intercept turns the exposure effect into a WITHIN-district
# contrast, and in ANC that contrast is 2022 against 2023 inside the five
# districts sampled twice, which is precisely the comparison the MAD4HatTeR
# version change makes uninterpretable. Year as a fixed effect is meant to
# absorb it, but on 14 rows with 9 districts year and the within-district
# change in incidence are nearly the same variable.
#
# In HFS, where there are 28 district-years and 17 districts, the intercept
# is well behaved: it changed no verdict and cost 3 to 26% of the interval
# width.
#
# So read the ANC incidence rows with that in mind, and treat a very small
# p-value there as a property of the fit rather than of the parasites. The
# same models without the random effect are in 7c, section 6
# (obj7c_adjusted_re_vs_fe.csv), which is where that comparison lives.
#
# THE FAMILY OF EACH METRIC, as in 7b so the two scripts are comparable
#   Naive COI, eCOI     Gaussian. The effect is a DIFFERENCE in the mean
#                       metric per 10-fold of burden; null value 0.
#   % polyclonal        beta-binomial, polyclonal out of total.
#   He, % related pairs beta, on the 0-1 scale. Ordered beta where the
#                       installed glmmTMB has it, since these can sit exactly
#                       at 0 or 1 and the beta density is zero there;
#                       otherwise the Smithson & Verkuilen (2006) squeeze.
#   Those three give ODDS RATIOS, null value 1. An odds ratio and a
#   difference must never be read off the same column without the label.
#
# Input:  objective2_incidence/obj2_district_year.rds  (from 07_prep)
# Output: obj7d_multivariate.csv              every model, every column
#         obj7d_multivariate_ANC_vs_HFS.docx  the reported table
#         obj7d_gravidity_interaction.csv     section 6
#         obj7d_forest_<metric>.png, obj7d_forest_all_metrics.png

library(tidyverse)
library(glmmTMB)
library(flextable)
library(officer)
library(patchwork)


# 1. Input --------------------------------------------------------

directory <- "G:/My Drive/codigos/ANC_genetic_diversity"
out_dir   <- file.path(directory, "objective2_incidence")
dir.create(out_dir, showWarnings = FALSE)

dy_file <- file.path(out_dir, "obj2_district_year.rds")
if (!file.exists(dy_file)) {
  stop("obj2_district_year.rds is not in\n  ", out_dir,
       "\nRun 07_prep_district_year.R first.", call. = FALSE)
}

district_year <- readRDS(dy_file) %>%
  mutate(He_prop      = He,                 # the two proportions beta needs,
         related_prop = pct_related / 100,  # on the 0-1 scale
         year         = factor(year))

if (!all(c("n_poly", "n_mono") %in% names(district_year))) {
  stop("No n_poly / n_mono in obj2_district_year.rds: % polyclonal needs ",
       "them as its denominator. Re-run 07_prep_district_year.R.",
       call. = FALSE)
}

cat("\nDistrict-years read:\n")
count(district_year, population, year) %>% print()


# 2. The outcomes, the exposures and the adjustment set -----------
# `need` lists the columns a model must have, space separated, so this stays
# a plain table with no list columns in it.

metrics <- tribble(
  ~metric,       ~label,                                     ~family,        ~response,               ~need,            ~scale,
  "Naive_coi",   "Naive COI (mean)",                         "gaussian",     "Naive_coi",             "Naive_coi",      "difference",
  "eCOI",        "eCOI (mean)",                              "gaussian",     "eCOI",                  "eCOI",           "difference",
  "pct_poly",    "% polyclonal",                             "betabinomial", "cbind(n_poly, n_mono)", "n_poly n_mono",  "odds ratio",
  "He",          "He",                                       "beta",         "He_prop",               "He_prop",        "odds ratio",
  "pct_related", "% related pairs (IBD >= 12.5%, p < 0.05)",  "beta",        "related_prop",          "related_prop",   "odds ratio"
)

exposures <- tribble(
  ~exposure,                 ~exposure_label,
  "log10_incidence",         "Annual malaria incidence (per 10-fold)",
  "log10_monthly_incidence", "Monthly incidence, months sampled (per 10-fold)",
  "log10_prevalence",        "ANC RDT prevalence (per 10-fold)"
)

# The covariate every model carries. Year is added in section 3 rather than
# here, because it is a factor and goes in only where two years are present.
adjust_for <- "pct_rainy_10"

# One model only: with the district random intercept. See THE RANDOM
# INTERCEPT in the header for what that costs in ANC.
variants <- tribble(
  ~variant, ~variant_label,                   ~with_district,
  "re",     "with district random intercept", TRUE
)


# 3. One model ----------------------------------------------------
# The steps, in the order they happen, and why each one can stop a model:
#
#   1 COMPLETE CASES on everything this model needs: the outcome, the
#     exposure, the covariates, district and year. A covariate recorded in
#     one arm only is not a failed model in the other, so it is not run there
#     at all and the cell carries a footnote instead.
#   2 ENOUGH ROWS. With an exposure, a covariate and year the model already
#     has four parameters, so below 8 district-years there is nothing to
#     estimate and a fit would return numbers with no information in them.
#     Where an entirely empty column is what removed the rows, it is named,
#     because "too few district-years" on an arm of fifteen is baffling until
#     you know that.
#   3 THE EXPOSURE AND EVERY COVARIATE MUST VARY. A constant column has no
#     slope, and glmmTMB will report one anyway.
#   4 THE DISTRIBUTION, chosen by what the metric is. See the header.
#   5 THE STRUCTURAL TERMS, kept only where they are identifiable. Year needs
#     both years present. The district intercept needs at least one district
#     appearing more than once, and where it does not, the WITH variant is
#     reported as not fitted rather than quietly becoming the WITHOUT one.
#   6 THE FIT COUNTS only if the optimiser reached a positive-definite
#     Hessian AND every standard error is finite. Either failing means the
#     estimates cannot be interpreted however reasonable they look. There is
#     no silent fallback here: 7b dropped the district intercept where it
#     would not converge, but in this script that intercept is the thing
#     being compared, so a failure is reported as a failure.

has_ordbeta <- "ordbeta" %in% getNamespaceExports("glmmTMB")

# The family for one metric, and the data it should be fitted on. Only the
# beta branch changes the data: the beta distribution gives zero density at
# exactly 0 and exactly 1, which He and % related pairs can both hit. Ordered
# beta models those points properly where the installed glmmTMB has it;
# otherwise the values are squeezed just off the boundary by the Smithson &
# Verkuilen (2006) transformation. Shared with section 6, so the interaction
# and stratified models use the same families as the main ones.
prepare_fit_7d <- function(d, mo) {
  if (mo$family == "gaussian")     return(list(data = d, family = gaussian()))
  if (mo$family == "betabinomial") return(list(data = d, family = betabinomial()))
  
  y <- d[[mo$response]]
  if (!any(y <= 0 | y >= 1, na.rm = TRUE)) {
    return(list(data = d, family = beta_family()))
  }
  if (has_ordbeta) return(list(data = d, family = ordbeta()))
  
  n <- sum(!is.na(y))
  list(data = d %>% mutate(across(all_of(mo$response),
                                  ~ (.x * (n - 1) + 0.5) / n)),
       family = beta_family())
}

fit_one <- function(population, metric, exposure, variant,
                    extra = character(0), data = district_year) {
  mo  <- metrics   %>% filter(metric   == .env$metric)
  ex  <- exposures %>% filter(exposure == .env$exposure)
  va  <- variants  %>% filter(variant  == .env$variant)
  arm <- data %>% filter(population == .env$population)
  
  covariates <- c(adjust_for, extra)
  
  out <- tibble(population = population, metric = metric,
                metric_label = mo$label, exposure = exposure,
                exposure_label = ex$exposure_label,
                variant = variant, variant_label = va$variant_label,
                adjusted_for = str_flatten_comma(covariates),
                family = mo$family, effect_scale = mo$scale)
  
  # STEP 1. A covariate or exposure that does not exist in this arm at all.
  absent <- setdiff(c(exposure, covariates), names(arm))
  if (length(absent) > 0) {
    return(out %>% mutate(n_district_years = 0L, n_districts = 0L,
                          skipped = str_c("not recorded in this arm: ",
                                          str_flatten_comma(absent))))
  }
  
  need <- c(str_split_1(mo$need, " "), exposure, covariates,
            "district", "year") %>%
    intersect(names(arm))
  d <- arm %>% drop_na(all_of(need))
  
  out <- out %>% mutate(n_district_years = nrow(d),
                        n_districts = n_distinct(d$district))
  
  # STEP 2
  if (nrow(d) < 8) {
    empty <- need %>% keep(~ nrow(arm) > 0 && all(is.na(arm[[.x]])))
    return(out %>% mutate(skipped = str_c(
      "not fitted: fewer than 8 district-years (", nrow(d), " of ", nrow(arm),
      " usable",
      if (length(empty) > 0)
        str_c("; nothing at all in ", str_flatten_comma(empty)) else "", ")")))
  }
  
  # STEP 3
  flat <- c(exposure, covariates) %>% keep(~ n_distinct(d[[.x]]) < 2)
  if (length(flat) > 0) {
    return(out %>% mutate(skipped = str_c(
      "not fitted: ", str_flatten_comma(flat), " is one value in this arm")))
  }
  
  # STEP 4
  response <- mo$response
  prepared <- prepare_fit_7d(d, mo)
  d        <- prepared$data
  fam      <- prepared$family
  
  # STEP 5
  two_years <- n_distinct(d$year) > 1
  repeats   <- any(duplicated(d$district))
  
  if (va$with_district && !repeats) {
    return(out %>% mutate(skipped = str_c(
      "not fitted: no district appears more than once, so a district ",
      "intercept is not identifiable")))
  }
  
  rhs <- str_flatten(c(exposure, covariates,
                       if (two_years) "year",
                       if (va$with_district) "(1 | district)"), " + ")
  
  note <- str_c(mo$family, if (two_years) " + year" else " (one year)",
                if (va$with_district) " + (1 | district)" else "")
  
  m <- suppressMessages(suppressWarnings(tryCatch(
    glmmTMB(as.formula(str_c(response, " ~ ", rhs)), data = d, family = fam),
    error = function(e) NULL)))
  
  # STEP 6
  ok <- !is.null(m) && isTRUE(m$sdr$pdHess) &&
    all(is.finite(coef(summary(m))$cond[, "Std. Error"]))
  
  if (!ok) {
    return(out %>% mutate(model = note, skipped = str_c(
      "not fitted: no convergence, or a standard error is infinite")))
  }
  
  co <- coef(summary(m))$cond %>%
    as_tibble(rownames = "term") %>%
    rename(beta = Estimate, se = `Std. Error`, p = `Pr(>|z|)`) %>%
    filter(term == exposure)
  
  if (nrow(co) == 0 || !is.finite(co$beta) || !is.finite(co$se)) {
    return(out %>% mutate(model = note,
                          skipped = "not fitted: exposure not estimable"))
  }
  
  # Gaussian is an identity link, so the coefficient IS the effect in the
  # metric's own units. Beta and beta-binomial are logit, so exp(beta) is an
  # odds ratio and is NOT a change in percentage points.
  on_scale <- if (mo$scale == "difference") identity else exp
  
  out %>%
    mutate(model = note,
           AIC   = AIC(m),
           beta  = co$beta, se = co$se, p = co$p,
           estimate = on_scale(co$beta),
           lower    = on_scale(co$beta - 1.96 * co$se),
           upper    = on_scale(co$beta + 1.96 * co$se),
           effect_ci = sprintf(if (mo$scale == "difference")
             "%.3f (%.3f to %.3f)" else "%.2f (%.2f to %.2f)",
             estimate, lower, upper),
           significant = !is.na(p) & p < 0.05,
           skipped  = NA_character_)
}


# 4. Fit everything -----------------------------------------------

models <- expand_grid(population = c("ANC", "HFS"),
                      metric     = metrics$metric,
                      exposure   = exposures$exposure,
                      variant    = variants$variant) %>%
  pmap_dfr(fit_one) %>%
  # Benjamini-Hochberg across the five metrics, within each exposure, arm
  # and model variant: that is the family of tests the objective asks and the
  # set a reader scans together.
  group_by(population, exposure, variant) %>%
  mutate(p_BH = if (all(is.na(p))) NA_real_ else p.adjust(p, method = "BH")) %>%
  ungroup()

write_csv(models, file.path(out_dir, "obj7d_multivariate.csv"))

if (all(!is.na(models$skipped))) {
  stop("Not one model fitted. The `skipped` column of\n  ",
       file.path(out_dir, "obj7d_multivariate.csv"), "\nsays why for each.",
       call. = FALSE)
}

cat("\nFitted", sum(is.na(models$skipped)), "of", nrow(models), "models.\n")

models %>%
  filter(is.na(skipped)) %>%
  mutate(across(any_of(c("estimate", "lower", "upper")), ~ round(.x, 3)),
         across(any_of(c("p", "p_BH")), ~ signif(.x, 2))) %>%
  select(any_of(c("population", "metric_label", "exposure_label",
                  "variant_label", "n_district_years", "estimate", "lower",
                  "upper", "p", "p_BH"))) %>%
  print(n = Inf, width = Inf)

if (any(!is.na(models$skipped))) {
  cat("\nNot fitted, and why:\n")
  models %>% filter(!is.na(skipped)) %>%
    count(population, metric_label, exposure_label, variant_label, skipped) %>%
    print(n = Inf, width = Inf)
}


# 4b. Estimates too wide to interpret -----------------------------
# An odds ratio of 12.4 with an interval running to 173 is not a result, it
# is a model telling you the data cannot locate the effect. Flagging those
# rows here keeps them out of the discussion rather than leaving a reader to
# notice the interval. The threshold is a 20-fold span for odds ratios; for
# the two Gaussian metrics it is an interval wider than 4 units of COI,
# which is wider than the whole plausible range of the metric.

models <- models %>%
  mutate(span = case_when(
    !is.na(skipped)              ~ NA_real_,
    effect_scale == "odds ratio" ~ upper / lower,
    .default                     = upper - lower),
    unstable = case_when(
      is.na(span)                                     ~ NA,
      effect_scale == "odds ratio" & span > 20        ~ TRUE,
      effect_scale == "difference" & span > 4         ~ TRUE,
      .default                                        = FALSE))

if (any(isTRUE(models$unstable))) {
  cat("\nEstimates too wide to interpret. Reported in the table, but the\n",
      "interval says the data cannot locate the effect:\n")
  models %>%
    filter(isTRUE(unstable)) %>%
    select(population, metric_label, exposure_label, variant_label,
           n_district_years, estimate, lower, upper, p) %>%
    mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
    print(n = Inf, width = Inf)
}

# How much of each arm each exposure actually covers. ANC RDT prevalence in
# particular exists only where an ANC survey covered that district-year, so
# it is fitted on fewer rows than incidence is, and a smaller n is a reason
# an effect is less certain rather than less real.
cat("\nDistrict-years available per exposure:\n")
exposures$exposure %>%
  set_names() %>%
  map_dfr(function(x) district_year %>%
            group_by(population) %>%
            summarise(district_years = n(),
                      with_exposure  = sum(!is.na(.data[[x]])),
                      .groups = "drop"),
          .id = "exposure") %>%
  left_join(exposures, by = "exposure") %>%
  select(exposure_label, population, district_years, with_exposure) %>%
  print(n = Inf, width = Inf)


# 5. The table ----------------------------------------------------
# One shaded block per METRIC. Inside it, each measure of burden twice: the
# headline model with the district intercept, then the same model with no
# random effect directly underneath, so the pair reads without turning
# between two tables. ANC and HFS side by side.
#
# A model that could not be fitted shows NA and a footnote marker rather than
# its reason, which was too long for a cell. The reason for every one of them
# is in obj7d_multivariate.csv, column `skipped`.

fmt_p <- function(p) case_when(is.na(p)  ~ "-",
                               p < 0.001 ~ "<0.001",
                               .default  = formatC(p, digits = 2, format = "g"))

# Three reasons a cell can be empty, each with its own marker, because they
# mean completely different things to a reader.
mark_of <- function(skipped) {
  case_when(is.na(skipped)                        ~ NA_character_,
            str_detect(skipped, "not recorded")   ~ "NA\u1d43",   # a
            str_detect(skipped, "nothing at all") ~ "NA\u1d47",   # b
            .default                              = "NA\u1d9c")   # c
}

wide <- models %>%
  mutate(cell = if_else(is.na(skipped),
                        str_c(effect_ci, " [", n_district_years, "]"),
                        mark_of(skipped)),
         p_txt  = if_else(is.na(skipped), fmt_p(p), "-"),
         BH_txt = if_else(is.na(skipped), fmt_p(p_BH), "-"),
         row_label = exposure_label) %>%
  select(metric, metric_label, exposure, variant, row_label, population,
         cell, p_txt, BH_txt) %>%
  pivot_wider(names_from = population, values_from = c(cell, p_txt, BH_txt),
              names_glue = "{population}_{.value}")

# An arm with nothing fitted anywhere contributes no columns at all, and the
# table would then fail on a column that does not exist. Fill it with "-".
want    <- c("ANC_cell", "ANC_p_txt", "ANC_BH_txt",
             "HFS_cell", "HFS_p_txt", "HFS_BH_txt")
missing <- setdiff(want, names(wide))

if (length(missing) > 0) {
  cat("\nNothing fitted for:",
      str_flatten_comma(unique(str_remove(missing, "_.*"))),
      "- shown as '-'.\n")
  wide[missing] <- "-"
}

wide <- wide %>%
  mutate(across(all_of(want), ~ replace_na(.x, "-")),
         metric   = factor(metric,   levels = metrics$metric),
         exposure = factor(exposure, levels = exposures$exposure),
         variant  = factor(variant,  levels = variants$variant)) %>%
  arrange(metric, exposure, variant)

word_rows <- wide %>%
  group_split(metric) %>%
  map_dfr(~ bind_rows(
    tibble(row = .x$metric_label[[1]], type = "block"),
    .x %>% transmute(row = row_label, type = "model",
                     ANC_cell, ANC_p_txt, ANC_BH_txt,
                     HFS_cell, HFS_p_txt, HFS_BH_txt))) %>%
  mutate(across(everything(), ~ replace_na(as.character(.x), "")))

is_block <- word_rows$type == "block"

# The rows to put in bold: p < 0.05, in whichever arm's column it sits.
bold_rows <- function(arm) {
  p_num <- word_rows[[str_c(arm, "_p_txt")]] %>%
    str_remove("<") %>%
    as.numeric() %>%
    suppressWarnings()
  which(!is_block & !is.na(p_num) & p_num < 0.05)
}

ft <- word_rows %>%
  select(-type) %>%
  flextable() %>%
  set_caption(str_c(
    "GENOMIC METRIC AS THE OUTCOME, adjusted. The effect of malaria burden ",
    "on each parasite genomic diversity metric, district-year level, ",
    "adjusted for % rainy season and collection year. Each measure of ",
    "burden is one model, with a district random intercept. ANC and HFS")) %>%
  set_header_labels(row = "",
                    ANC_cell = "Effect (95% CI) [n]", ANC_p_txt = "p",
                    ANC_BH_txt = "BH p",
                    HFS_cell = "Effect (95% CI) [n]", HFS_p_txt = "p",
                    HFS_BH_txt = "BH p") %>%
  add_header_row(values = c("", "ANC", "HFS"), colwidths = c(1, 3, 3)) %>%
  padding(padding.top = 1, padding.bottom = 1, part = "all") %>%
  padding(i = which(!is_block), j = 1, padding.left = 15, part = "body") %>%
  bg(i = which(is_block), bg = "#EDEDED", part = "body") %>%
  bold(i = which(is_block), j = 1, part = "body") %>%
  merge_h(i = which(is_block), part = "body") %>%
  align(j = 2:7, align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  font(fontname = "Arial", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  fontsize(size = 8, part = "footer")

ft <- reduce(c("ANC", "HFS"), function(tbl, arm) {
  rows <- bold_rows(arm)
  if (length(rows) == 0) return(tbl)
  bold(tbl, i = rows, j = c(str_c(arm, "_cell"), str_c(arm, "_p_txt")),
       part = "body")
}, .init = ft)

ft <- ft %>%
  add_footer_lines(c(
    str_c("Each row is one model: that block's metric as the outcome, that ",
          "row's measure of burden as the exposure, adjusted for % rainy ",
          "season and collection year. n = district-years. p < 0.05 in ",
          "bold."),
    str_c("The three measures of burden are fitted as three separate ",
          "models, not as three terms in one: annual incidence, monthly ",
          "incidence and RDT prevalence are three readings of the same ",
          "quantity and would be collinear together."),
    str_c("Every model carries a district random intercept, because a ",
          "district contributes both a 2022 and a 2023 row and those are ",
          "not independent observations. In ANC, where there are 14 ",
          "district-years and 9 districts, the intercept is poorly ",
          "identified for the incidence exposures: it narrows rather than ",
          "widens the interval, which cannot legitimately happen for a ",
          "between-district exposure, and it turns the effect into a 2022 ",
          "against 2023 contrast within the five districts sampled twice, ",
          "which the MAD4HatTeR version change makes uninterpretable. A ",
          "very small ANC p-value for incidence is therefore a property of ",
          "the fit. The same models without the random effect are in 7c."),
    str_c("Collection year is a fixed effect in every model because 2022 ",
          "and 2023 were processed with different MAD4HatTeR versions and ",
          "their metrics are not directly comparable."),
    str_c("Age, HIV status, parasite density and sequencing depth are NOT ",
          "adjusted for. They are properties of a woman, and their ",
          "district-year versions are means and percentages that cannot be ",
          "read as individual effects. 7b showed the density association ",
          "was between district-years and not within them. Gravidity is ",
          "handled in its own section: an interaction with % primigravidae, ",
          "and the same models fitted separately within primigravid and ",
          "multigravid women."),
    str_c("Naive COI and eCOI are Gaussian, so the effect is a difference: ",
          "the change in the mean metric per 10-fold of burden, null value ",
          "0. % polyclonal (beta-binomial), He and % related pairs (beta) ",
          "give odds ratios, null value 1. The two scales cannot be ",
          "compared with each other."),
    str_c("BH p: Benjamini-Hochberg across the five metrics, within each ",
          "measure of burden, arm and model variant."),
    str_c("NA\u1d43 not recorded in this arm. NA\u1d47 the metric or a ",
          "variable is empty for every district-year of that arm. ",
          "NA\u1d9c too few district-years, or the model would not ",
          "converge. The exact reason for every NA is in ",
          "obj7d_multivariate.csv, column `skipped`.")
  )) %>%
  theme_booktabs() %>%
  autofit() %>%
  fix_border_issues()

read_docx() %>%
  body_add_flextable(ft) %>%
  print(target = file.path(out_dir, "obj7d_multivariate_ANC_vs_HFS.docx"))

# 6. ANC only: does the effect differ by gravidity? ---------------
# ALL ANC WOMEN TOGETHER. The split into primigravidae and multigravidae was
# tried and dropped: on the real data the primigravid group had 10
# district-years and 203 women, which would not support the models (only 2 of
# 9 converged), and where they did converge the intervals were wider than the
# range of the metric. That is an absence of information in that stratum, not
# a difference between strata, so reporting it would have invited a reader to
# see a contrast that is not there.
#
# What is left is the interaction, burden x % primigravidae, which keeps
# every ANC district-year in one model. It is NOT an interaction with a
# woman's gravidity. % primigravidae is the share of that district-year's
# sample who were in a first pregnancy, so the term asks whether the burden
# effect differs between district-years whose SAMPLE was mostly primigravid
# and those whose sample was not. A district-year's composition is a property
# of recruitment as much as of the population, so a term that reaches
# significance here is a lead and not a finding about first pregnancies.
# Printed only where p < 0.05, as asked; every term is in the CSV.
#
# He and % related pairs could not have been split by gravidity in any case.
# MOIRE and Dcifer are run per district-year, so there is no such thing as
# one woman's He, and splitting them would mean re-running those tools rather
# than re-summing this table.

# (a) the interaction
interaction_models <- expand_grid(metric = metrics$metric,
                                  exposure = exposures$exposure) %>%
  pmap_dfr(function(metric, exposure) {
    mo  <- metrics %>% filter(metric == .env$metric)
    arm <- district_year %>% filter(population == "ANC")
    
    out <- tibble(metric = metric, metric_label = mo$label,
                  exposure = exposure,
                  exposure_label = exposures$exposure_label[
                    exposures$exposure == exposure])
    
    need <- c(str_split_1(mo$need, " "), exposure, adjust_for,
              "pct_primi_10", "district", "year") %>%
      intersect(names(arm))
    d <- arm %>% drop_na(all_of(need))
    
    out <- out %>% mutate(n_district_years = nrow(d))
    
    # An interaction costs a further parameter, so the floor is higher here
    # than the 8 of the main models.
    if (nrow(d) < 10 || !"pct_primi_10" %in% names(d) ||
        n_distinct(d$pct_primi_10) < 2 || !any(duplicated(d$district))) {
      return(out %>% mutate(skipped = "not fitted: too few district-years, or no variation"))
    }
    
    prepared <- prepare_fit_7d(d, mo)
    d        <- prepared$data
    
    rhs <- str_flatten(c(str_c(exposure, " * pct_primi_10"), adjust_for,
                         if (n_distinct(d$year) > 1) "year",
                         "(1 | district)"), " + ")
    
    m <- suppressMessages(suppressWarnings(tryCatch(
      glmmTMB(as.formula(str_c(mo$response, " ~ ", rhs)),
              data = d, family = prepared$family),
      error = function(e) NULL)))
    
    ok <- !is.null(m) && isTRUE(m$sdr$pdHess) &&
      all(is.finite(coef(summary(m))$cond[, "Std. Error"]))
    if (!ok) return(out %>% mutate(skipped = "not fitted: would not converge"))
    
    co <- coef(summary(m))$cond %>%
      as_tibble(rownames = "term") %>%
      rename(beta = Estimate, se = `Std. Error`, p = `Pr(>|z|)`) %>%
      filter(str_detect(term, ":"))
    
    if (nrow(co) == 0) {
      return(out %>% mutate(skipped = "not fitted: interaction not estimable"))
    }
    
    out %>% mutate(term = co$term[[1]], beta = co$beta[[1]],
                   se = co$se[[1]], p = co$p[[1]],
                   skipped = NA_character_)
  })

write_csv(interaction_models, file.path(out_dir, "obj7d_gravidity_interaction.csv"))

significant_interactions <- interaction_models %>%
  filter(is.na(skipped), p < 0.05)

cat("\nANC, burden x % primigravidae interaction.\n")
if (nrow(significant_interactions) == 0) {
  cat(" None reaches p < 0.05, so none is reported. All",
      sum(is.na(interaction_models$p) == FALSE),
      "fitted terms are in obj7d_gravidity_interaction.csv.\n")
} else {
  cat(" Reported because p < 0.05. Remember this is an interaction with the\n",
      "SAMPLE'S COMPOSITION, not with a woman's gravidity:\n")
  significant_interactions %>%
    select(metric_label, exposure_label, n_district_years, term, beta, se, p) %>%
    mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
    print(n = Inf, width = Inf)
}




# 7. Forest plots -------------------------------------------------
# One panel per metric, the three measures of burden down the side, ANC and
# HFS as two colours, and an asterisk on any estimate with p < 0.05. The null
# line is 0 for the Gaussian metrics and 1 on a log axis for the odds ratios,
# which is why each metric gets its own panel instead of one shared axis.
#
# Colours are viridis inferno between 0.15 and 0.75, the same three settings
# as every other objective 2 script, so the arms are the same colour in every
# figure of the manuscript.

pal_option <- "inferno"
pal_begin  <- 0.15
pal_end    <- 0.75

# One asterisk at p < 0.05, two at < 0.01, three at < 0.001. Placed just
# beyond the upper limit so it never sits on top of the interval.
stars_of <- function(p) case_when(is.na(p)  ~ "",
                                  p < 0.001 ~ "***",
                                  p < 0.01  ~ "**",
                                  p < 0.05  ~ "*",
                                  .default  = "")

make_forest <- function(metric_id) {
  mo <- metrics %>% filter(metric == metric_id)
  d  <- models %>%
    filter(metric == metric_id, is.na(skipped)) %>%
    mutate(row = factor(exposure_label,
                        levels = rev(exposures$exposure_label)),
           population = factor(population, levels = c("ANC", "HFS")),
           stars = stars_of(p))
  
  if (nrow(d) == 0) return(NULL)
  
  p <- ggplot(d, aes(estimate, row, colour = population)) +
    geom_vline(xintercept = if (mo$scale == "difference") 0 else 1,
               linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0,
                   position = position_dodge(width = 0.6), linewidth = 0.4) +
    geom_point(position = position_dodge(width = 0.6), size = 2) +
    geom_text(aes(x = upper, label = stars),
              position = position_dodge(width = 0.6),
              hjust = -0.3, vjust = 0.75, size = 3.4, show.legend = FALSE) +
    # limits and drop = FALSE keep the scale identical across panels, so
    # patchwork can collect ONE legend instead of repeating it per panel.
    scale_colour_viridis_d(option = pal_option, begin = pal_begin,
                           end = pal_end, limits = c("ANC", "HFS"),
                           drop = FALSE, name = NULL) +
    # Room on the right for the asterisks, which would otherwise be clipped.
    # One x scale only, chosen by the metric: a log axis for the odds ratios
    # so that 0.5 and 2 sit the same distance from the null line, a linear
    # one for the differences. Adding both would make ggplot replace the
    # first and warn.
    (if (mo$scale == "difference")
      scale_x_continuous(expand = expansion(mult = c(0.05, 0.12)))
     else
       scale_x_log10(expand = expansion(mult = c(0.05, 0.12)))) +
    labs(title = mo$label,
         x = if (mo$scale == "difference") "Difference (95% CI)"
         else "Odds ratio (95% CI)",
         y = NULL) +
    theme_minimal(base_size = 9) +
    theme(panel.grid.major.y = element_blank(),
          plot.title = element_text(face = "bold", size = 9),
          legend.position = "bottom")
  
  p
}

panels <- metrics$metric %>% set_names() %>% map(make_forest) %>% compact()

walk2(panels, names(panels), function(p, id) {
  ggsave(file.path(out_dir, str_c("obj7d_forest_", id, ".png")), p,
         width = 7, height = 2.8, dpi = 300)
})

if (length(panels) > 0) {
  combined <- wrap_plots(panels, ncol = 1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  ggsave(file.path(out_dir, "obj7d_forest_all_metrics.png"), combined,
         width = 7, height = 2.8 * length(panels), dpi = 300,
         limitsize = FALSE)
}


cat("\nDone. In", out_dir, ":\n",
    " obj7d_multivariate_ANC_vs_HFS.docx, obj7d_multivariate.csv\n",
    " obj7d_gravidity_interaction.csv\n",
    " ", length(panels), "forest figures\n")
