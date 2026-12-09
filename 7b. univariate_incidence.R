# Objective 7b, univariate: does parasite genomic diversity track malaria
# burden?
#
# The metric is the OUTCOME. Every candidate variable is run against it, one
# model at a time: the three measures of burden (annual incidence, monthly
# incidence, ANC RDT prevalence), which are the question, and the
# demographic and epidemiological variables, which are the candidates for
# adjustment. A variable that shows no association with a metric here does
# not need adjusting for in that metric's model, and that is the decision
# this table exists to inform. 07c runs it the other way round (burden as
# the outcome); this script does not repeat that.
#
# Univariate means the predictor plus two terms that have to be there:
#   year              2022 and 2023 were processed with different MAD4HatTeR
#                     versions, so the metrics are not comparable between
#                     them. Not a covariate, a necessity.
#   (1 | district)    a district contributes two district-years, which are
#                     not independent. Dropped where the data cannot carry it.
# Nothing else is adjusted for yet. That is the next conversation.
#
# READS   objective2_incidence/obj2_district_year.rds  (07_prep_district_year.R)
# WRITES  into the same folder
#   obj7b_univariate_ANC_vs_HFS.docx   the table
#   obj7b_univariate.csv               every model, fitted or skipped
#   obj7b_predictor_coverage.csv        missing values, and the range covered
#   obj7b_by_year.csv                  the same models within each year
#   obj7b_forest_*.png                 one per metric, plus all five together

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
         related_prop = pct_related / 100)  # on the 0-1 scale

if (!all(c("n_poly", "n_mono") %in% names(district_year))) {
  stop("No n_poly / n_mono in obj2_district_year.rds: % polyclonal needs ",
       "them as its denominator. Re-run 07_prep_district_year.R.",
       call. = FALSE)
}

cat("\nDistrict-years read:\n")
count(district_year, population, year) %>% print()


# 2. The five outcomes and every candidate variable ---------------
# `scale` is how the coefficient is reported. A difference in mean COI and an
# odds ratio must never be read off the same column without a label.

# `need` lists the columns a row must have to be used, space separated, so
# this stays a plain table with no list columns in it.
metrics <- tribble(
  ~metric,       ~label,                                    ~family,        ~response,               ~need,             ~scale,
  "Naive_coi",   "Naive COI (mean)",                        "gaussian",     "Naive_coi",             "Naive_coi",       "difference",
  "eCOI",        "eCOI (mean)",                             "gaussian",     "eCOI",                  "eCOI",            "difference",
  "pct_poly",    "% polyclonal",                            "betabinomial", "cbind(n_poly, n_mono)", "n_poly n_mono",   "odds ratio",
  "He",          "He",                                      "beta",         "He_prop",               "He_prop",         "odds ratio",
  "pct_related", "% related pairs (IBD >= 12.5%, p < 0.05)", "beta",        "related_prop",          "related_prop",    "odds ratio"
)

# EVERY CANDIDATE VARIABLE, not only the measures of burden. Two questions
# are being asked at once and the table answers both:
#   - does diversity track malaria burden? (the three burden rows)
#   - which demographic and epidemiological variables are associated with
#     diversity at all? Those are the candidates for adjustment, and a
#     variable unrelated to the metric here does not need adjusting for.
# Nothing is adjusted in this script. Each row below is its own model.
#
# The burden measures are on log10, so one unit is a 10-fold difference.
# Incidence spans two orders of magnitude across these districts, and an
# untransformed slope would be set by the single highest district. The rest
# are on the scale the unit column names, chosen so one unit is a difference
# worth picturing rather than a statistical abstraction.
#
# `arms` marks the variables that exist in ANC only: gravidity and HIV status
# are not recorded for the HFS children, so those rows are ANC-only by
# design, not by failure.
predictors <- tribble(
  ~predictor,                ~predictor_label,                                  ~group,   ~arms,
  "log10_incidence",         "Annual malaria incidence (per 10-fold)",           "burden", "both",
  "log10_monthly_incidence", "Monthly incidence, months sampled (per 10-fold)",  "burden", "both",
  "log10_prevalence",        "ANC RDT prevalence (per 10-fold)",                 "burden", "both",
  "log10_parasitemia",       "Parasite density, median (per 10-fold)",           "other",  "both",
  "log10_Reads",             "Sequencing reads, median (per 10-fold)",           "other",  "both",
  "age",                     "Age, mean (per year)",                             "other",  "both",
  "pct_rainy_10",            "% rainy season (per 10 points)",                   "other",  "both",
  "pct_primi_10",            "% primigravidae (per 10 points)",                  "other",  "ANC",
  "pct_hiv_10",              "% HIV positive (per 10 points)",                   "other",  "ANC"
)

# Drop a predictor that is not in the table or is empty everywhere. Monthly
# incidence is the usual one, when script 4 ran without the monthly file.
absent <- predictors %>%
  filter(!map_lgl(predictor, ~ .x %in% names(district_year) &&
                    any(!is.na(district_year[[.x]]))))

if (nrow(absent) > 0) {
  message("Not in the district-year table, so skipped: ",
          str_flatten_comma(absent$predictor_label))
  predictors <- predictors %>% filter(!predictor %in% absent$predictor)
}

if (!any(predictors$group == "burden")) {
  stop("None of the three measures of burden is in obj2_district_year.rds. ",
       "Re-run '4. incidence.R' and 07_prep_district_year.R.", call. = FALSE)
}

# 3. What each predictor costs, and the range it covers ------------
# Two things the finished table cannot show you.
#
# dropped_na: a model fitted on 13 of 15 district-years looks exactly like
# one fitted on 15. At least one district-year has no incidence at all.
#
# span_log10: how many 10-fold differences the data actually spans. The
# slope is reported per 10-fold, so where this is well under 1 the number
# reaches past any burden that was observed.

coverage <- predictors %>%
  pmap_dfr(function(predictor, predictor_label, group, arms) {
    district_year %>%
      group_by(population) %>%
      summarise(district_years = n(),
                dropped_na = sum(is.na(.data[[predictor]])),
                lowest     = min(.data[[predictor]], na.rm = TRUE),
                highest    = max(.data[[predictor]], na.rm = TRUE),
                .groups = "drop") %>%
      mutate(predictor = predictor, predictor_label = predictor_label,
             group = group, arms = arms, .before = 1)
  }) %>%
  # An ANC-only variable has no HFS range to report, and min() of nothing
  # returns Inf, so those rows are dropped rather than printed as Inf.
  filter(!(arms == "ANC" & population == "HFS"), is.finite(lowest)) %>%
  mutate(span = highest - lowest,
         across(c(lowest, highest, span), ~ round(.x, 2)))

cat("\nMissing values, and the range each variable covers:\n")
print(coverage, n = Inf, width = Inf)
write_csv(coverage, file.path(out_dir, "obj7b_predictor_coverage.csv"))

# For the three burden measures the effect is quoted per 10-fold difference,
# so a span well under 1 on the log10 scale means the number reported reaches
# past any burden that was actually observed. Worth seeing before reading the
# table, not after.
narrow <- coverage %>% filter(group == "burden", span < 1)
if (nrow(narrow) > 0) {
  cat("\nThese span less than one 10-fold difference, so the slope quoted",
      "\nper 10-fold is an extrapolation beyond the observed data:\n")
  narrow %>% select(population, predictor_label, lowest, highest, span) %>%
    print(n = Inf, width = Inf)
}


# 4. Fit one model ------------------------------------------------
# One metric, one predictor, one arm, from the raw district-years to a single
# row of results. Six steps happen before anything is estimated, and each one
# can stop the model: when it does, the row comes back with the reason in
# `skipped` and no numbers in it, so a model that could not be fitted is
# never mistaken for one that found nothing.
#
# STEP 1  Restrict to complete cases.
#   A model can only use a district-year that has every variable it needs:
#   the metric (for % polyclonal, both n_poly and n_mono), the predictor, and
#   district and year for the structural terms. Any district-year missing one
#   of these is dropped for THIS model only, so the n differs legitimately
#   between rows of the table and is printed in every cell.
#
# STEP 2  Require at least 5 district-years.
#   Below that the model has nothing to estimate from: with the predictor, a
#   year effect and a district intercept there is essentially no residual
#   information left. The cut-off is arbitrary but it has to be somewhere,
#   and 5 is where the standard errors stop meaning anything.
#
# STEP 3  Require the predictor to vary.
#   A slope cannot be estimated against a constant. This catches the case
#   where an arm has one district-year's worth of burden repeated, which is
#   not a failure of the model but an absence of contrast in the data.
#
# STEP 4  Choose the distribution from what the metric IS.
#   Naive COI and eCOI are means of counts, roughly continuous and unbounded
#   in practice, so Gaussian with an identity link: the coefficient is a
#   difference in the metric's own units.
#   % polyclonal is a count out of a denominator we actually have (polyclonal
#   infections out of infections with a call), so beta-binomial, which models
#   that denominator and allows more spread between district-years than a
#   binomial would.
#   He and % related pairs are proportions with no natural denominator, so
#   beta regression. Beta is undefined at exactly 0 and exactly 1, which do
#   occur here (a district-year with no related pairs). Ordered beta handles
#   those values directly and is used where glmmTMB provides it; otherwise
#   the 0s and 1s are pulled just inside the interval by the standard
#   transformation of Smithson & Verkuilen (2006). Which of the two was used
#   is recorded in `model`.
#   Beta and beta-binomial use a logit link, so their coefficients are odds
#   ratios and must not be read as changes in percentage points.
#
# STEP 5  Keep only the structural terms the data can carry.
#   Year goes in whenever the subset has both 2022 and 2023; it cannot when a
#   subset has one year, which is the case in the per-year check of section 7.
#   The district random intercept goes in only when some district appears
#   more than once, since with every district appearing once there is no
#   within-district variation for it to describe and it is not identifiable.
#   What was actually fitted is recorded in `model`, so a row fitted without
#   the district intercept is never read as the same analysis as one with it.
#
# STEP 6  Fit, and check the fit is real before believing it.
#   A model is accepted only if the optimiser reached a positive-definite
#   Hessian and every standard error is finite. Beta and beta-binomial models
#   on this few district-years can fail to separate the district variance
#   from the distribution's own dispersion parameter, and then the standard
#   errors come back as NaN while the point estimates still look reasonable.
#   Where that happens the model is refitted without the district intercept,
#   which is a weaker but honest analysis, and `model` says so. If that fails
#   too, or the predictor's coefficient is not estimable, the row is skipped
#   rather than reported.

# Does the installed glmmTMB offer ordered beta? See step 4.
has_ordbeta <- "ordbeta" %in% getNamespaceExports("glmmTMB")

fit_one <- function(population, metric, predictor, data = district_year) {
  mo  <- metrics   %>% filter(metric   == .env$metric)
  px  <- predictors %>% filter(predictor == .env$predictor)
  arm <- data %>% filter(population == .env$population)
  
  out <- tibble(population = population, metric = metric,
                metric_label = mo$label, predictor = predictor,
                predictor_label = px$predictor_label,
                family = mo$family, effect_scale = mo$scale,
                group = px$group)
  
  # STEP 1: complete cases on everything this particular model needs.
  # A variable that exists in ANC only is not a failed HFS model, so it is
  # not run there at all and the cell is left empty with a footnote.
  if (px$arms == "ANC" && population != "ANC") {
    return(out %>% mutate(n_district_years = 0L, n_districts = 0L,
                          skipped = "not recorded in this arm"))
  }
  
  need <- c(str_split_1(mo$need, " "), predictor, "district", "year")
  d    <- arm %>% drop_na(all_of(need))
  
  out <- out %>% mutate(n_district_years = nrow(d),
                        n_districts = n_distinct(d$district))
  
  # STEP 2: enough district-years to estimate anything.
  # The message says WHY, not just that it stopped: "fewer than 5
  # district-years" on an arm of fifteen is baffling until you know that one
  # entirely empty column removes every row. Where that is what happened, the
  # column is named.
  if (nrow(d) < 5) {
    empty <- need %>% keep(~ nrow(arm) > 0 && all(is.na(arm[[.x]])))
    return(out %>% mutate(skipped = str_c(
      "not fitted: fewer than 5 district-years (", nrow(d), " of ", nrow(arm),
      " usable",
      if (length(empty) > 0)
        str_c("; nothing at all in ", str_flatten_comma(empty)) else "", ")")))
  }
  
  # STEP 3: the predictor has to vary, or there is no slope to estimate.
  if (n_distinct(d[[predictor]]) < 2) {
    return(out %>% mutate(
      skipped = str_c("not fitted: ", predictor, " is one value in this arm")))
  }
  
  # STEP 4: the distribution, chosen by what the metric is. See the note
  # above for why each one. The beta branch also handles exact 0s and 1s.
  fam <- switch(
    mo$family,
    gaussian     = gaussian(),
    betabinomial = betabinomial(),
    beta = if (any(d[[mo$response]] <= 0 | d[[mo$response]] >= 1, na.rm = TRUE)) {
      if (has_ordbeta) {
        glmmTMB::ordbeta()
      } else {
        n <- sum(!is.na(d[[mo$response]]))
        d <- d %>% mutate(across(all_of(mo$response),
                                 ~ (.x * (n - 1) + 0.5) / n))
        beta_family()
      }
    } else {
      beta_family()
    })
  
  # STEP 5: the structural terms, kept only where they are identifiable.
  # Year needs two years present; the district intercept needs at least one
  # district appearing more than once.
  two_years <- n_distinct(d$year) > 1
  repeats   <- any(duplicated(d$district))
  
  fit <- function(with_district) {
    rhs <- str_flatten(c(predictor,
                         if (two_years) "factor(year)",
                         if (with_district) "(1 | district)"), " + ")
    suppressMessages(suppressWarnings(tryCatch(
      glmmTMB(as.formula(str_c(mo$response, " ~ ", rhs)),
              data = d, family = fam),
      error = function(e) NULL)))
  }
  
  # STEP 6: a fit counts only if the optimiser reached a positive-definite
  # Hessian AND every standard error is finite. Either one failing means the
  # estimates cannot be interpreted, however reasonable they look.
  usable <- function(m) {
    !is.null(m) && isTRUE(m$sdr$pdHess) &&
      all(is.finite(coef(summary(m))$cond[, "Std. Error"]))
  }
  
  m    <- fit(repeats)
  note <- str_c(mo$family,
                if (two_years) " + year" else " (one year)",
                if (repeats) " + (1 | district)" else " (no district intercept)")
  
  # The documented fallback: where the district variance and the
  # distribution's dispersion parameter cannot be separated, refit without
  # the district intercept. Weaker, but honest, and `model` records it.
  if (!usable(m) && repeats) {
    m2 <- fit(FALSE)
    if (usable(m2)) {
      m    <- m2
      note <- str_c(mo$family, " + year, district intercept dropped ",
                    "(would not converge with it)")
    }
  }
  
  if (is.null(m)) return(out %>% mutate(skipped = "not fitted: no convergence"))
  
  # The one place this script touches a base-R object: glmmTMB's coefficient
  # matrix, turned straight into a tibble.
  co <- coef(summary(m))$cond %>%
    as_tibble(rownames = "term") %>%
    rename(beta = Estimate, se = `Std. Error`, p = `Pr(>|z|)`) %>%
    filter(term == predictor)
  
  if (nrow(co) == 0 || !is.finite(co$beta) || !is.finite(co$se)) {
    return(out %>% mutate(model = note,
                          skipped = "not fitted: predictor not estimable"))
  }
  
  # Gaussian is an identity link, so the coefficient IS the effect, in the
  # metric's own units. Beta and beta-binomial are logit, so exp(beta) is an
  # odds ratio and is not a change in percentage points.
  on_scale <- if (mo$scale == "difference") identity else exp
  
  out %>%
    mutate(model    = note,
           beta     = co$beta, se = co$se, p = co$p,
           estimate = on_scale(co$beta),
           lower    = on_scale(co$beta - 1.96 * co$se),
           upper    = on_scale(co$beta + 1.96 * co$se),
           effect_ci = sprintf(if (mo$scale == "difference")
             "%.3f (%.3f to %.3f)" else "%.2f (%.2f to %.2f)",
             estimate, lower, upper),
           significant = !is.na(p) & p < 0.05,
           skipped  = NA_character_)
}


# 5. Fit everything -----------------------------------------------

models <- expand_grid(population = c("ANC", "HFS"),
                      metric     = metrics$metric,
                      predictor   = predictors$predictor) %>%
  pmap_dfr(fit_one) %>%
  # Benjamini-Hochberg across the five metrics within one measure of burden
  # and one arm: that is the family of tests the objective asks, and the set
  # a reader scans together.
  #
  # The demographic and epidemiological variables are NOT adjusted. They are
  # a screen to decide what to adjust for later, and screening is meant to be
  # generous: a variable with p = 0.04 that BH would push to 0.2 is still a
  # variable worth considering as a confounder. Their BH column is empty, so
  # nobody reads an adjusted p-value that was never computed.
  group_by(population, predictor) %>%
  mutate(p_BH = if (group[[1]] != "burden" || all(is.na(p))) NA_real_
         else p.adjust(p, method = "BH")) %>%
  ungroup()

write_csv(models, file.path(out_dir, "obj7b_univariate.csv"))

if (all(!is.na(models$skipped))) {
  stop("Not one model fitted. The `skipped` column of\n  ",
       file.path(out_dir, "obj7b_univariate.csv"), "\nsays why for each.",
       call. = FALSE)
}

cat("\nFitted", sum(is.na(models$skipped)), "of", nrow(models), "models.\n")

models %>%
  filter(is.na(skipped)) %>%
  mutate(across(c(estimate, lower, upper), ~ round(.x, 3)),
         across(c(p, p_BH), ~ signif(.x, 2))) %>%
  select(predictor_label, metric_label, population, n_district_years,
         estimate, lower, upper, p, p_BH, model) %>%
  print(n = Inf, width = Inf)

if (any(!is.na(models$skipped))) {
  cat("\nNot fitted, and why:\n")
  models %>% filter(!is.na(skipped)) %>%
    count(population, predictor_label, skipped) %>% print(n = Inf, width = Inf)
}


# 6. The table ----------------------------------------------------
# One shaded block per METRIC, with every candidate variable listed inside
# it: the three measures of burden first, then the demographic and
# epidemiological ones. That way one block answers both questions at once -
# does this metric track burden, and what else is it associated with - which
# is the comparison the adjustment decision needs.
#
# A model that could not be fitted shows "NA" and a footnote marker rather
# than its reason, which was too long for a cell. The reason for every one of
# them is in obj7b_univariate.csv, under `skipped`.

fmt_p <- function(p) case_when(is.na(p)  ~ "-",
                               p < 0.001 ~ "<0.001",
                               .default  = formatC(p, digits = 2, format = "g"))

# Three reasons a cell can be empty, each with its own marker, because they
# mean completely different things to a reader.
mark_of <- function(skipped) {
  case_when(is.na(skipped)                       ~ NA_character_,
            skipped == "not recorded in this arm" ~ "NA\u1d43",   # a
            str_detect(skipped, "nothing at all") ~ "NA\u1d47",   # b
            .default                              = "NA\u1d9c")   # c
}

wide <- models %>%
  mutate(cell = if_else(is.na(skipped),
                        str_c(effect_ci, " [", n_district_years, "]"),
                        mark_of(skipped)),
         p_txt  = if_else(is.na(skipped), fmt_p(p), "-"),
         BH_txt = if_else(is.na(skipped), fmt_p(p_BH), "-")) %>%
  select(predictor, predictor_label, group, metric, metric_label, population,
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
         metric    = factor(metric,    levels = metrics$metric),
         predictor = factor(predictor, levels = predictors$predictor)) %>%
  arrange(metric, predictor)

word_rows <- wide %>%
  group_split(metric) %>%
  map_dfr(~ bind_rows(
    tibble(row = .x$metric_label[[1]], type = "block"),
    .x %>% transmute(row = predictor_label, type = "metric",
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
    "GENOMIC METRIC AS THE OUTCOME, univariate. Each parasite genomic ",
    "diversity metric against every candidate variable, one model at a ",
    "time, district-year level. ANC and HFS")) %>%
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
    str_c("Each row is one model: that block's metric as the outcome and ",
          "that row's variable as the only independent variable. ",
          "n = district-years. p < 0.05 in bold."),
    str_c("The first three rows of every block are the measures of malaria ",
          "burden, which is the question of the objective. The rest are the ",
          "demographic and epidemiological variables, reported so that the ",
          "decision on what to adjust for rests on their association with ",
          "the metric rather than on assumption."),
    str_c("Univariate: the variable, the collection year as a fixed effect, ",
          "and a district random intercept where the data support one. Year ",
          "is there because 2022 and 2023 were processed with different ",
          "MAD4HatTeR versions and are not comparable; the district ",
          "intercept because a district contributes two district-years."),
    str_c("Naive COI and eCOI are Gaussian, so the effect is a difference: ",
          "the change in the mean metric per unit of the variable, null ",
          "value 0. % polyclonal (beta-binomial), He and % related pairs ",
          "(beta) give odds ratios, null value 1. The two scales cannot be ",
          "compared with each other."),
    str_c("BH p: Benjamini-Hochberg across the five metrics, within each ",
          "measure of burden and arm. The demographic and epidemiological ",
          "variables are deliberately NOT adjusted: they are a screen for ",
          "confounding, where a borderline association is still worth ",
          "considering, so their BH column is empty."),
    str_c("Burden is quoted per 10-fold difference. Where an arm spans less ",
          "than one 10-fold difference that reaches past the data; the ",
          "observed range of every variable is in ",
          "obj7b_predictor_coverage.csv."),
    str_c("NA\u1d43 not recorded in this arm: gravidity and HIV status are ",
          "collected in ANC only, and Dcifer was not run on the HFS ",
          "samples, so % related pairs is ANC only. NA\u1d47 the metric or ",
          "the variable is empty for every district-year of that arm. ",
          "NA\u1d9c too few district-years, or the model would not ",
          "converge. The exact reason for every NA is in ",
          "obj7b_univariate.csv, column `skipped`.")
  )) %>%
  theme_booktabs() %>%
  autofit() %>%
  fix_border_issues()

read_docx() %>%
  body_add_flextable(ft) %>%
  print(target = file.path(out_dir, "obj7b_univariate_ANC_vs_HFS.docx"))


# 7. The same models within each year -----------------------------
# Pooled over both years, the slope can be driven by what changed in a
# district BETWEEN 2022 and 2023 - which is exactly the MAD4HatTeR version
# change we cannot interpret. Each year on its own removes that path: a real
# association should still show, in the same direction, within one year.
# A check, not a result, so it stays out of the table above. Half the
# district-years each, so read the direction and the size, not the p-value.

by_year <- expand_grid(year       = sort(unique(district_year$year)),
                       population = c("ANC", "HFS"),
                       metric     = metrics$metric,
                       predictor   = predictors$predictor) %>%
  pmap_dfr(function(year, population, metric, predictor) {
    fit_one(population, metric, predictor,
            data = district_year %>% filter(year == .env$year)) %>%
      mutate(year = year, .before = 1)
  })

write_csv(by_year, file.path(out_dir, "obj7b_by_year.csv"))

# A skipped row carries none of the result columns, so with nothing fitted
# `estimate` does not exist at all.
fitted_by_year <- by_year %>% filter(is.na(skipped))
if (!"estimate" %in% names(fitted_by_year)) fitted_by_year <- fitted_by_year[0, ]

cat("\nWithin each year separately:\n")
if (nrow(fitted_by_year) == 0) {
  cat("  none fitted - one year has too few district-years. See",
      "obj7b_by_year.csv.\n")
} else {
  fitted_by_year %>%
    mutate(across(c(estimate, lower, upper), ~ round(.x, 3)),
           p = signif(p, 2)) %>%
    select(year, predictor_label, metric_label, population, n_district_years,
           estimate, lower, upper, p) %>%
    print(n = Inf, width = Inf)
}

# Every significant pooled result, beside the same model within each year. A
# pooled effect that vanishes in both years is a between-year difference.
pooled_sig <- models %>% filter(is.na(skipped), significant)

if (nrow(pooled_sig) > 0 && nrow(fitted_by_year) > 0) {
  cat("\nThe significant pooled results, beside each year on its own:\n")
  pooled_sig %>%
    select(population, metric, predictor, metric_label, predictor_label,
           pooled = estimate) %>%
    left_join(fitted_by_year %>%
                select(year, population, metric, predictor,
                       this_year = estimate, this_year_p = p),
              by = c("population", "metric", "predictor"),
              relationship = "one-to-many") %>%
    mutate(across(c(pooled, this_year), ~ round(.x, 3)),
           this_year_p = signif(this_year_p, 2)) %>%
    print(n = Inf, width = Inf)
}


# 8. Forest plots -------------------------------------------------
# One panel per metric, one row per candidate variable, ANC and HFS dodged.
# The burden rows sit at the top of each panel, in the order of `predictors`.
# Units differ between rows (per 10-fold, per year, per 10 points), so read
# each row against the null line rather than comparing their lengths.

dodge <- position_dodge(width = 0.55)

forest_data <- models %>%
  filter(is.na(skipped), !is.na(estimate)) %>%
  mutate(row  = factor(predictor_label, levels = rev(predictors$predictor_label)),
         sig  = !is.na(p) & p < 0.05,
         star = if_else(sig, "*", ""))

make_forest <- function(this_metric) {
  d <- forest_data %>% filter(metric == this_metric)
  if (nrow(d) == 0) return(NULL)
  
  mo    <- metrics %>% filter(metric == this_metric)
  is_or <- mo$scale == "odds ratio"
  
  p <- ggplot(d, aes(x = estimate, y = row, colour = population)) +
    geom_vline(xintercept = if (is_or) 1 else 0,
               linetype = "dashed", colour = "grey40") +
    # One geom for the point and its interval: an errorbar of height 0 has
    # nothing for position_dodge to work with, so a separate point layer ends
    # up offset from its own bar.
    geom_pointrange(aes(xmin = lower, xmax = upper, shape = sig),
                    orientation = "y", linewidth = 0.6, size = 0.5,
                    fatten = 4, position = dodge) +
    geom_text(aes(x = upper, label = star), position = dodge,
              hjust = -0.4, size = 4, fontface = "bold", show.legend = FALSE) +
    # drop = FALSE on both scales, so every panel declares the same shapes
    # and the same two arms whether or not it has them. Without it the
    # relatedness panel, which is ANC only, builds different scales from the
    # rest and the combined figure ends up with four legends instead of two.
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                       limits = c(TRUE, FALSE), breaks = c(TRUE, FALSE),
                       labels = c("p < 0.05", "p >= 0.05"),
                       drop = FALSE, name = NULL) +
    scale_colour_viridis_d(option = "inferno", begin = 0.15, end = 0.75,
                           name = "Sample set",
                           limits = c("ANC", "HFS"), drop = FALSE) +
    labs(x = if (is_or) "Odds ratio per 10-fold burden (95% CI), log scale"
         else "Change in the metric per 10-fold burden (95% CI)",
         y = NULL, title = mo$label) +
    theme_classic() +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 11),
          panel.grid.major.y = element_line(colour = "grey92"))
  
  if (is_or) p <- p + scale_x_log10()
  
  suppressWarnings(suppressMessages(ggsave(
    file.path(out_dir, str_c("obj7b_forest_", this_metric, ".png")),
    p, width = 8, height = max(3, 1.1 * n_distinct(d$row) + 1.8),
    dpi = 600, bg = "white")))
  p
}

plots <- map(metrics$metric, make_forest) %>% compact()

if (length(plots) > 1) {
  all_five <- wrap_plots(plots, ncol = 2) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title = "Parasite genomic diversity by malaria burden, ANC and HFS",
      subtitle = str_c("Each panel is a separate univariate model with that ",
                       "metric as the outcome; filled point = p < 0.05"),
      theme = theme(plot.title = element_text(face = "bold", size = 13))) &
    theme(legend.position = "bottom")
  
  suppressWarnings(suppressMessages(ggsave(
    file.path(out_dir, "obj7b_forest_all_metrics.png"), all_five,
    width = 14, height = 9, dpi = 600, bg = "white")))
}

# 9. Is parasite density standing in for something else? ---------
# The univariate table shows higher parasite density going with LOWER naive
# COI and eCOI, which is the opposite of the measurement story: a denser
# infection should make minor clones easier to call, not harder. Three
# explanations fit that direction and they have different consequences, so
# the next two sections try to separate them.
#
#   (a) ecological confounding. The variable here is the district-year's
#       MEDIAN density. District-years whose women are younger and less
#       immune carry higher densities and fewer superinfections, so the
#       association would really be about host immunity, and adjusting for
#       density would remove biology rather than an artefact.
#   (b) within-host biology. One clone expanding unchecked reaches a high
#       density; several competing clones often do not. Then it is real.
#   (c) read competition. Depth per sample is finite, so a dominant clone in
#       a dense infection takes most of the reads and the minor ones fall
#       under the calling threshold. What matters is a clone's SHARE of
#       reads, not the absolute parasitaemia.
#
# This section tests (a): if median density is strongly correlated with age,
# gravidity, season or reads across district-years, it is not a clean
# measurement covariate. Spearman, because fifteen points and one outlying
# district should not set the answer.

companions <- c("log10_parasitemia", "log10_Reads", "age", "pct_rainy_10",
                "pct_primi_10", "pct_hiv_10", "Naive_coi", "eCOI")
companions <- companions[companions %in% names(district_year)]

density_company <- district_year %>%
  group_by(population) %>%
  group_modify(function(d, key) {
    expand_grid(x = "log10_parasitemia",
                y = setdiff(companions, "log10_parasitemia")) %>%
      pmap_dfr(function(x, y) {
        ok <- !is.na(d[[x]]) & !is.na(d[[y]])
        if (sum(ok) < 4) return(tibble(y = y, n = sum(ok), rho = NA_real_,
                                       p = NA_real_))
        ct <- suppressWarnings(cor.test(d[[x]][ok], d[[y]][ok],
                                        method = "spearman"))
        tibble(y = y, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
      })
  }) %>%
  ungroup() %>%
  mutate(rho = round(rho, 2), p = signif(p, 2))

cat("\nWhat median parasite density travels with, across district-years.",
    "\nA strong correlation with age or gravidity means density is partly",
    "\nstanding in for host immunity, not measuring sequencing quality:\n")
print(density_company, n = Inf, width = Inf)
write_csv(density_company, file.path(out_dir, "obj7b_density_companions.csv"))

# And the picture, because at fifteen points one district-year can carry the
# whole slope and no correlation coefficient will tell you that.
density_plot_data <- district_year %>%
  select(population, district, year, log10_parasitemia,
         any_of(c("Naive_coi", "eCOI"))) %>%
  pivot_longer(any_of(c("Naive_coi", "eCOI")),
               names_to = "metric", values_to = "value") %>%
  drop_na(log10_parasitemia, value) %>%
  mutate(metric = recode(metric, Naive_coi = "Naive COI (mean)",
                         eCOI = "eCOI (mean)"))

if (nrow(density_plot_data) > 0) {
  p_density <- ggplot(density_plot_data,
                      aes(x = log10_parasitemia, y = value,
                          colour = population)) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.5,
                formula = y ~ x) +
    geom_point(size = 2) +
    geom_text(aes(label = str_c(district, " ", year)), size = 2.4,
              hjust = -0.12, vjust = 0.4, show.legend = FALSE) +
    facet_grid(metric ~ population, scales = "free_y") +
    scale_colour_viridis_d(option = "inferno", begin = 0.15, end = 0.75,
                           name = "Sample set") +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.22))) +
    labs(x = "Median parasite density of the district-year (log10)",
         y = NULL,
         title = "Parasite density against mean COI, one point per district-year",
         subtitle = str_c("Labelled so a single district-year carrying the ",
                          "slope is visible")) +
    theme_classic() +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 11))
  
  suppressWarnings(suppressMessages(ggsave(
    file.path(out_dir, "obj7b_density_vs_coi.png"), p_density,
    width = 10, height = 7, dpi = 600, bg = "white")))
}


# 10. The same question at the level of the woman -----------------
# Tests (b) and (c) against (a). Here the row IS the woman, so her own
# parasite density and her own read count are used, and a district-year
# random intercept absorbs everything the district-year shares - including
# its transmission, its age structure and its sequencing run. What is left is
# the within-district-year association, which is the individual-level
# question.
#
# If density still goes with lower COI here, it is happening inside the
# infection: within-host biology or read competition, and a measurement
# problem worth taking seriously. If it disappears, the district-year
# association was ecological and density should not be a covariate.
#
# Only the three per-woman metrics can be done this way. He and % related
# pairs are district-year quantities by construction: there is no such thing
# as one woman's He, so they are absent here by design, not by failure.

samples_file <- file.path(out_dir, "obj2_samples.rds")

if (!file.exists(samples_file)) {
  message("obj2_samples.rds is not in ", out_dir,
          ": the sample-level check is skipped. Re-run 07_prep_district_year.R.")
} else {
  
  samples <- readRDS(samples_file) %>%
    mutate(dy = str_c(district, "_", year),
           # Polyclonal is recorded as a Yes/No label; make it the 0/1 a
           # binomial model needs, and leave anything else missing.
           polyclonal = if ("polyclonal_infection" %in% names(.))
             case_when(polyclonal_infection == "Yes" ~ 1,
                       polyclonal_infection == "No"  ~ 0,
                       .default = NA_real_) else NA_real_)
  
  # eCOI may be carried under its moire name in older versions of the
  # sample file; use whichever of the two is present.
  if (!"eCOI" %in% names(samples) && "post_effective_coi_med" %in% names(samples)) {
    samples <- samples %>% mutate(eCOI = post_effective_coi_med)
  }
  
  # Each categorical variable is given the reference level the comparison is
  # meant to be against, because R would otherwise take whichever level comes
  # first alphabetically. That matters most for HIV: "Indeterminado" sorts
  # before "Negativo", so without this the whole table would be read against
  # the indeterminate women. Matching is on the start of the recorded label,
  # so it survives the Portuguese spellings, and a level that is not found
  # simply leaves the ordering alone.
  ref_first <- function(x, pattern) {
    x <- as.factor(x)
    hit <- str_subset(levels(x), regex(pattern, ignore_case = TRUE))
    if (length(hit) == 0) x else fct_relevel(x, hit[1])
  }
  
  samples <- samples %>%
    mutate(across(any_of("hiv_result"), ~ ref_first(.x, "^negat")),
           across(any_of("season"),     ~ ref_first(.x, "^(dry|sec)")),
           across(any_of("gravidity"),  ~ ref_first(.x, "^multi")))
  
  # The woman's own candidate variables. HIV keeps its three recorded results
  # as three levels: an indeterminate result is not a negative one, and
  # dropping those women would lose them from the analysis entirely.
  sample_vars <- tribble(
    ~variable,           ~label,
    "log10_parasitemia", "Parasite density (per 10-fold)",
    "log10_Reads",       "Sequencing reads (per 10-fold)",
    "age",               "Age (per year)",
    "season",            "Season (rainy vs dry)",
    "hiv_result",        "HIV result (positive / indeterminate vs negative)",
    "gravidity",         "Gravidity"
  ) %>%
    filter(variable %in% names(samples))
  
  sample_metrics <- tribble(
    ~metric,      ~label,              ~family,
    "Naive_coi",  "Naive COI",         "gaussian",
    "eCOI",       "eCOI",              "gaussian",
    "polyclonal", "Polyclonal (yes/no)", "binomial"
  ) %>%
    filter(metric %in% names(samples))
  
  fit_sample <- function(population, metric, variable) {
    mm  <- sample_metrics %>% filter(metric   == .env$metric)
    vv  <- sample_vars    %>% filter(variable == .env$variable)
    
    d <- samples %>%
      filter(population == .env$population) %>%
      drop_na(all_of(c(metric, variable, "dy")))
    
    out <- tibble(population = population, metric = metric,
                  metric_label = mm$label, variable = variable,
                  variable_label = vv$label, n_women = nrow(d),
                  n_district_years = n_distinct(d$dy))
    
    # A categorical variable needs at least two levels present, a continuous
    # one needs to vary, and the random intercept needs more than one group.
    if (nrow(d) < 20 || n_distinct(d[[variable]]) < 2 || n_distinct(d$dy) < 2) {
      return(out %>% mutate(skipped = "not fitted: too few women, or no variation"))
    }
    
    fam <- if (mm$family == "binomial") binomial() else gaussian()
    m <- suppressMessages(suppressWarnings(tryCatch(
      glmmTMB(as.formula(str_c(metric, " ~ ", variable, " + (1 | dy)")),
              data = d, family = fam),
      error = function(e) NULL)))
    
    if (is.null(m) || !isTRUE(m$sdr$pdHess)) {
      return(out %>% mutate(skipped = "not fitted: no convergence"))
    }
    
    # Every level of a categorical variable, not only the first, so an
    # indeterminate HIV result can be seen rather than assumed.
    coef(summary(m))$cond %>%
      as_tibble(rownames = "term") %>%
      rename(beta = Estimate, se = `Std. Error`, p = `Pr(>|z|)`) %>%
      filter(term != "(Intercept)") %>%
      transmute(term,
                beta, se, p,
                estimate = if (mm$family == "binomial") exp(beta) else beta,
                lower = if (mm$family == "binomial") exp(beta - 1.96 * se)
                else beta - 1.96 * se,
                upper = if (mm$family == "binomial") exp(beta + 1.96 * se)
                else beta + 1.96 * se,
                scale = if (mm$family == "binomial") "odds ratio" else "difference") %>%
      bind_cols(out %>% select(-any_of("term")), .) %>%
      mutate(skipped = NA_character_)
  }
  
  sample_level <- expand_grid(population = c("ANC", "HFS"),
                              metric     = sample_metrics$metric,
                              variable   = sample_vars$variable) %>%
    pmap_dfr(fit_sample)
  
  write_csv(sample_level, file.path(out_dir, "obj7b_sample_level.csv"))
  
  cat("\nAt the level of the woman, with a district-year random intercept.",
      "\nThis is the WITHIN district-year association: everything the",
      "\ndistrict-year shares is absorbed by the intercept.\n")
  
  if (any(is.na(sample_level$skipped))) {
    sample_level %>%
      filter(is.na(skipped)) %>%
      mutate(across(c(estimate, lower, upper), ~ round(.x, 3)),
             p = signif(p, 2)) %>%
      select(population, metric_label, variable_label, term, n_women,
             n_district_years, estimate, lower, upper, p, scale) %>%
      print(n = Inf, width = Inf)
  } else {
    cat("  nothing fitted; see obj7b_sample_level.csv.\n")
  }
  
  # The comparison that answers the question, side by side.
  if (any(is.na(sample_level$skipped))) {
    cat("\nParasite density: between district-years, and within them.",
        "\nA district-year association that is absent within district-years",
        "\nwas ecological, and density should not be a covariate:\n")
    
    between <- models %>%
      filter(predictor == "log10_parasitemia", is.na(skipped),
             metric %in% c("Naive_coi", "eCOI", "pct_poly")) %>%
      transmute(population, metric,
                between_dy = round(estimate, 3), between_p = signif(p, 2))
    
    within <- sample_level %>%
      filter(variable == "log10_parasitemia", is.na(skipped)) %>%
      transmute(population,
                metric = recode(metric, polyclonal = "pct_poly"),
                within_dy = round(estimate, 3), within_p = signif(p, 2))
    
    full_join(between, within, by = c("population", "metric")) %>%
      print(n = Inf, width = Inf)
  }
  
}


cat("\nDone. In", out_dir, ":\n",
    " obj7b_univariate_ANC_vs_HFS.docx, obj7b_univariate.csv\n",
    " obj7b_predictor_coverage.csv, obj7b_by_year.csv\n",
    " obj7b_density_companions.csv, obj7b_density_vs_coi.png\n",
    " obj7b_sample_level.csv\n",
    " ", length(plots), "forest figures\n")
