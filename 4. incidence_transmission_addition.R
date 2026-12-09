# Add malaria incidence to BOTH population databases, ANC and HFS
#
# Incidence is reported per district and year for all of Mozambique, so this
# is a many-to-one LOOKUP: nothing is calculated here, each sample takes the
# incidence of its district and the year it was collected, and the monthly
# figure for the month it was collected in.
#
# WHY BOTH ARMS ARE DONE IN ONE SCRIPT (Helena, 7/12/2026)
# ANC and HFS have to carry the SAME incidence numbers, or objective 1 is
# comparing two arms measured against different denominators. The one thing
# worse than not attaching incidence is attaching it twice from two copies of
# this code: the day someone fixes a district name in one script and not the
# other, the two arms silently disagree and nothing warns you. So the Excel
# files are read once, the district names are reconciled once against BOTH
# databases, and one function attaches everything to each arm in turn.
#
# WHAT THE INCIDENCE NUMBER IS (read this before interpreting it)
#   It comes ready-made in df_incidencia_n3_anual_distrito.xlsx, which holds
#   Annual_Cases_N3, Population and N3_Annual_Incidence_per_1000 per district
#   and year. Section 2c checks that the third column really is the first
#   divided by the second times 1000, so the arithmetic is verified here
#   rather than assumed.
#   It is routine surveillance: confirmed malaria cases reported by health
#   facilities over the district population. So it measures reported clinical
#   malaria burden, not infection prevalence, and it moves with care-seeking
#   and testing rates as well as with transmission. What the "N3" adjustment
#   is must come from whoever produced the file; this script does not know
#   and does not guess.
#
# WHERE THIS SITS IN THE CHAIN
#   3  naive COI                  -> ANC_coi.rds
#   4  this script                -> ANC_final.rds AND HFS_with_incidence.rds
#   5  harmonisation HFS dataset  -> objective1_genomics/HFS_harmonised.rds
#
# This script is data prep for EVERY objective, so both of its outputs go in
# the main folder: the incidence it attaches serves objectives 1 and 2 alike,
# and nothing here is filtered to the districts the two populations share.
# Script 5 is objective 1, and it does filter, which is why it writes into
# objective1_genomics/.
#
# The order matters and it is not what the numbers suggest at first glance.
# Script 5 reads ANC_final.rds, which THIS script writes, so script 5 comes
# after it. That is why the HFS arm here reads the RAW HFS_final.csv and not
# script 5's output: the other way round would be a circle.
#
# WHAT SCRIPT 5 HAS TO CHANGE, now that incidence is attached here:
#   - read HFS_with_incidence.rds instead of HFS_final.csv
#   - delete its sections 4, 5 and 5b (the district key, the annual join and
#     the monthly join): the columns are already on the data
#   - set min_women to the same number as 2c, which is 25, not 20
#
# It reads both databases and writes DIFFERENT files. Never read and write
# the same file in one script: if the input already carried the incidence
# columns the join would add them a second time and dplyr would rename the
# pair to .x and .y. It is also why the HFS output is called
# HFS_with_incidence.rds: HFS_final.csv is the RAW HFS file, and a .rds
# beside it with the same stem would be an accident waiting to happen.
#
#   NOTE FOR 07_prep_district_year.R: if this script is the one attaching
#   HFS incidence, the HFS file to read is HFS_with_incidence.rds. See the
#   WHICH SCRIPT OWNS THE HFS INCIDENCE note below first.
#
# Both outputs carry the same seven incidence columns:
#   annual_cases, pop_total, incidence_1000, transmission_intensity,
#   month, monthly_cases, monthly_incidence_1000
# `pop_total` is the district population. It is NOT called `population`,
# because in the HFS database that name holds the arm label.

library(tidyverse)
library(readxl)
library(stringi)     # for stri_trans_general, to strip accents from names


# 1. Settings -----------------------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

# The two incidence files. Both are the N3 source.
inc_path     <- file.path(directory, "df_incidencia_n3_anual_distrito.xlsx")
monthly_path <- file.path(directory, "df_incidencia_n3_distrito_mensual.xlsx")

# The two databases, and what each one's district, year and month columns are
# called. The column names are written here rather than assumed, so that
# adapting to a renamed HFS column is one line in this block and not a hunt
# through the script.
#
# `month` may be left as NA, in which case it is derived from the date column
# named in `date`. ANC already has a month column from 0a / 0b.
arms <- list(
  ANC = list(
    in_file  = file.path(directory, "ANC_coi.rds"),
    out_file = file.path(directory, "ANC_final.rds"),
    district = "district",
    year     = "year",
    month    = "month",
    date     = NA_character_,
    date_format = NA_character_,
    # ANC is already in ANC names and already has season and
    # polyclonal_infection, from 0a / 0b and 2c
    rename_to_anc = character(0),
    derive        = FALSE,
    label         = "ANC"
  ),
  HFS = list(
    # THE RAW HFS FILE, not HFS_harmonised.rds. Script 5 reads ANC_final.rds,
    # which this script writes, so script 5 runs AFTER this one: taking its
    # output as an input here would be a circle. So incidence goes on at the
    # raw stage and script 5 carries the columns through.
    in_file  = file.path(directory, "HFS_final.csv"),
    # the MAIN folder, not objective1_genomics/. This script is data prep for
    # every objective: the incidence it attaches is used by objective 1 and
    # objective 2 alike, and nothing here is filtered to the districts the
    # two populations share. Only script 5, which is objective 1 and does
    # filter, writes into objective1_genomics/.
    # NEVER as HFS_final.anything: that is the raw file's name.
    out_file = file.path(directory, "HFS_with_incidence.rds"),
    district = "district",     # lower case in the raw file; the key handles it
    year     = "year",
    month    = NA_character_,  # the raw file has no month column
    date     = "date",         # so it is derived from the date
    date_format = "%m/%d/%Y",
    # the raw HFS file uses its own column names, so they are put into the
    # ANC ones here. New name on the left, HFS name on the right.
    rename_to_anc = c(SampleID  = "sample_id",
                      NIDA      = "nida",
                      Naive_coi = "naive_coi",
                      meanHe    = "mean_he"),
    # season and polyclonal_infection are built with the same rules as ANC
    derive = TRUE,
    label  = "HFS"
  )
)

# the months counted as rainy, the same list as 0a / 0b
# THE DISTRICT NAME RULE. The same three lines as `norm_district` in 0a, 0b,
# 2a and 2b. It is defined here, with the settings, because section 1c needs
# it before section 2b is reached.
#
# It is used on RAW files only: the incidence file in section 2b, and HFS in
# section 1c. It is NOT used on ANC, which arrives with `district_key` on it
# from 0a and 0b. The one thing this script knows and no other does is the
# lookup in section 3b, the districts the incidence file spells differently.
norm_district <- function(x) {
  x %>%
    as.character() %>%
    stri_trans_general("Latin-ASCII") %>%   # Chokwe <- Chokwe with accents
    str_to_lower() %>%
    str_squish()
}

rainy_months <- c(11, 12, 1, 2, 3, 4)

# WHO cut-offs on annual incidence per 1000
cut_low  <- 250               # low    <= 250
cut_high <- 500               # high   >= 500; medium is in between


# 1b. Read whichever databases are there --------------------------
# A missing database is reported and skipped, not fatal: the ANC side must
# still run when HFS has not been built yet, and the other way round.

db <- list()

for (nm in names(arms)) {
  f <- arms[[nm]]$in_file
  if (file.exists(f)) {
    # the ANC side is an rds, the raw HFS file is a csv
    db[[nm]] <- if (str_detect(f, "\\.csv$")) read_csv(f, show_col_types = FALSE)
    else readRDS(f)
    cat("\n", nm, ": ", nrow(db[[nm]]), " rows from ", basename(f), "\n",
        sep = "")
  } else {
    message("\n", nm, ": ", basename(f), " not found, so this arm is ",
            "skipped.\n  Expected at: ", f)
    # what IS there with that name in it, so a renamed file is easy to spot
    near <- list.files(dirname(f), pattern = nm, ignore.case = TRUE)
    if (length(near) > 0)
      message("  Files in ", dirname(f), " with \"", nm,
              "\" in the name: ", paste(head(near, 10), collapse = ", "))
  }
}

if (length(db) == 0)
  stop("Neither database was found. Run '3. naive COI.R' and ",
       "'5. harmonisation HFS dataset.R' first, or correct the paths in the ",
       "settings block above.")

# 1c. Put both arms into the same shape ---------------------------
# Done here, at read time, so that everything below (the district
# reconciliation, the joins, the printouts) sees one set of column names.
#
# WHY THIS IS IN SCRIPT 4 AND NOT SCRIPT 5 (Helena, 7/12/2026)
# This script is data prep for every objective, so the work that BOTH
# objectives need belongs here: the ANC column names, the district spelling,
# the month, the season, the polyclonal call. What stays in script 5 is the
# objective-1-only part: matching ANC and HFS on their common district-years
# and the inclusion rule that follows from it.
#
# district and province are title-cased IN THE SAVED OUTPUT, not only in the
# matching key. HFS writes "cuamba" and ANC writes "Cuamba", and a model that
# stacks the two arms would otherwise treat them as two different districts.

harmonise <- function(d, nm) {
  
  a <- arms[[nm]]
  
  # the ANC names. any_of(), so a column the file does not have is skipped
  # instead of stopping the script.
  if (length(a$rename_to_anc) > 0) {
    present <- a$rename_to_anc[a$rename_to_anc %in% names(d)]
    absent  <- setdiff(a$rename_to_anc, names(d))
    if (length(absent) > 0)
      message(nm, ": these columns were not in the file, so they were not ",
              "renamed: ", paste(absent, collapse = ", "))
    d <- d %>% rename(any_of(present))
    cat(nm, ": renamed ", length(present), " column(s) to the ANC names\n",
        sep = "")
  }
  
  # the district spelling, in the data and not just in the key. Case only:
  # the accents are dealt with in section 1c2, which makes one spelling per
  # district_key across both arms.
  d <- d %>%
    mutate(across(any_of(c("province", "district")),
                  ~ str_to_title(str_squish(as.character(.x)))))
  
  # the month, from its own column or derived from the date
  if (!is.na(a$month) && a$month %in% names(d)) {
    d <- d %>% mutate(month = suppressWarnings(as.integer(.data[[a$month]])))
  } else if (!is.na(a$date) && a$date %in% names(d)) {
    cat(nm, ": deriving `month` from ", a$date, " with format ",
        a$date_format, "\n", sep = "")
    d <- d %>%
      mutate(month = as.integer(format(
        as.Date(as.character(.data[[a$date]]), format = a$date_format), "%m")))
    n_bad <- sum(is.na(d$month))
    if (n_bad > 0) {
      cat("  dates that did not parse:", n_bad, "of", nrow(d), "\n")
      print(head(unique(as.character(d[[a$date]])[is.na(d$month)]), 5))
      message(nm, ": ", n_bad, " dates did not parse with \"", a$date_format,
              "\", so those rows get no MONTHLY incidence. Correct ",
              "date_format in the settings block.")
    }
  } else {
    d <- d %>% mutate(month = NA_integer_)
    message(nm, " has neither a month nor a date column, so it gets the ",
            "ANNUAL incidence only.")
  }
  
  # season and the polyclonal call, with the same rules as ANC, and only
  # where they are not already there
  if (a$derive) {
    if (!"season" %in% names(d))
      d <- d %>% mutate(season = if_else(month %in% rainy_months,
                                         "rainy", "dry"))
    if (!"polyclonal_infection" %in% names(d) &&
        "prob_polyclonal" %in% names(d))
      d <- d %>% mutate(polyclonal_infection =
                          if_else(prob_polyclonal > 0.5, "Yes", "No"))
  }
  
  # THE DISTRICT KEY, built here ONLY if the arm does not already carry one.
  # ANC arrives with `district_key` on it: 0a and 0b put it there and 2c
  # carried it through, so rebuilding it here would be a second copy of the
  # same rule and could disagree with the one the He and relatedness joins
  # already used. HFS arrives raw from its csv and has no key, so it gets one
  # here, by the same three lines.
  if (!"district_key" %in% names(d)) {
    cat(nm, ": no district_key on the file, building one here\n", sep = "")
    d <- d %>% mutate(district_key = norm_district(.data[[a$district]]))
  } else {
    cat(nm, ": district_key already on the file, left alone\n", sep = "")
  }
  
  # which arm each row came from, so the two can be stacked later. Only set
  # when the column is not already there, so nothing of the arm's own is
  # overwritten.
  if (!"population" %in% names(d))
    d <- d %>% mutate(population = a$label)
  
  d
}

cat("\n")
db <- imap(db, ~ harmonise(.x, .y))


# 1c2. One spelling per district, across both arms ----------------
# Title case alone does not do this. Accents are written inconsistently
# between our files, so "Angonia" and "Ang\u00f3nia" survive str_to_title() as
# two different strings while being the same district, with the same
# district_key. Anything that then groups by `district` splits that
# district-year in two and averages half its samples in each half.
#
# That is not hypothetical: it is what made 07_prep_district_year.R fail on
# 8/12/2026, where its district-year table grouped by `district` as well as
# by the key.
#
# So the name is made canonical HERE, once, for both arms together: every row
# with the same district_key gets the same spelling, the one that occurs most
# often across the two arms. district_key is untouched, and so is any other
# column.

all_names <- map_dfr(names(db), ~ db[[.x]] %>%
                       transmute(district_key,
                                 district = .data[[arms[[.x]]$district]]))

canon <- all_names %>%
  count(district_key, district, name = "n_rows") %>%
  # most frequent spelling first, then alphabetical so the choice is the same
  # every run and does not depend on the row order of the files
  arrange(district_key, desc(n_rows), district) %>%
  group_by(district_key) %>%
  slice(1) %>%
  ungroup() %>%
  select(district_key, district_canon = district)

multi <- all_names %>%
  distinct(district_key, district) %>%
  count(district_key) %>%
  filter(n > 1)

if (nrow(multi) > 0) {
  cat("\nDistricts written more than one way. All rows of each will now use",
      "\nthe spelling in district_canon:\n")
  all_names %>%
    count(district_key, district, name = "n_rows") %>%
    semi_join(multi, by = "district_key") %>%
    left_join(canon, by = "district_key") %>%
    arrange(district_key, desc(n_rows)) %>%
    print(n = Inf)
} else {
  cat("\nEvery district is written one way in both arms already.\n")
}

db <- imap(db, function(d, nm) {
  col <- arms[[nm]]$district
  d %>%
    left_join(canon, by = "district_key") %>%
    mutate("{col}" := coalesce(district_canon, .data[[col]])) %>%
    select(-district_canon)
})

# after this, one district_key is one spelling, so grouping by either gives
# the same district-years
check_canon <- map_dfr(names(db), ~ db[[.x]] %>%
                         distinct(district_key,
                                  district = .data[[arms[[.x]]$district]])) %>%
  distinct() %>%
  count(district_key) %>%
  filter(n > 1)

if (nrow(check_canon) > 0) {
  print(check_canon, n = Inf)
  stop("A district_key still has more than one spelling after the rename.")
}
cat("One spelling per district in both arms:",
    n_distinct(canon$district_key), "districts\n")


# 1d. The columns each arm needs ----------------------------------
for (nm in names(db)) {
  a <- arms[[nm]]
  need <- c(a$district, a$year)
  miss <- setdiff(need, names(db[[nm]]))
  if (length(miss) > 0)
    stop(nm, " has no column called: ", paste(miss, collapse = ", "),
         "\nIts columns are: ", paste(names(db[[nm]]), collapse = ", "),
         "\nCorrect the names in the settings block above.")
  
  # section 1c guarantees a `month` column exists; this says how usable it is
  n_no_month <- sum(is.na(db[[nm]]$month))
  cat(nm, ": rows with no month (they get the annual incidence only): ",
      n_no_month, " of ", nrow(db[[nm]]), "\n", sep = "")
}

cat("\nArms to process:", paste(names(db), collapse = ", "), "\n")


# 2. Read the annual incidence file -------------------------------
if (!file.exists(inc_path))
  stop("The annual incidence file is not at:\n  ", inc_path)

incidence <- read_excel(inc_path)

cat("\nColumns in the annual incidence file:\n"); print(names(incidence))
cat("\nYears covered:", paste(range(incidence$Ano), collapse = " to "), "\n")
cat("Districts in the file:", n_distinct(incidence$Distrito), "\n")
print(head(incidence, 3))

# the columns this script needs, named rather than guessed by pattern
inc_needed <- c("Distrito", "Ano", "Annual_Cases_N3", "Population",
                "N3_Annual_Incidence_per_1000")
inc_missing <- setdiff(inc_needed, names(incidence))
if (length(inc_missing) > 0)
  stop("The annual incidence file is missing: ",
       paste(inc_missing, collapse = ", "),
       "\nIts columns are: ", paste(names(incidence), collapse = ", "))


# 2b. The matching key -------------------------------------------
# The incidence file is lower case ("ancuabe"), our databases are title case
# ("Chemba"), and Mozambican district names carry accents that are written
# inconsistently between sources. So everything is matched on a normalised
# key: lower case, accents stripped, spaces squeezed. The key is only for
# matching; the original names in every table stay untouched.
#
# The same three lines as `norm_district` in 0a, 0b, 2a and 2b. It is here
# because the INCIDENCE FILE is a raw file and nothing has cleaned its names
# yet. It is NOT used on our own databases: ANC brings `district_key` with
# it, and section 1c gives HFS one. The only thing in the chain that this
# script knows and no other does is the lookup in section 3b, the districts
# the incidence file spells differently.

incidence_key <- incidence %>%
  transmute(
    key_inc        = norm_district(Distrito),
    year           = as.integer(Ano),
    annual_cases   = Annual_Cases_N3,
    # NOT `population`: in the HFS database `population` is the ARM label
    # ("HFS" / "ANC"), so writing the district population into a column of
    # that name would overwrite it with a number and nothing would warn you.
    # `pop_total` is the name script 5 already uses for this.
    pop_total      = Population,
    incidence_1000 = N3_Annual_Incidence_per_1000
  )

# one row per district-year? More than one and the joins would duplicate rows
dup_inc <- incidence_key %>% count(key_inc, year) %>% filter(n > 1)
if (nrow(dup_inc) > 0) {
  print(head(dup_inc, 10))
  stop("The incidence file has more than one row for a district-year.")
}


# 2c. Is the incidence column cases / population x 1000? ----------
# The file gives the rate ready-made, and everything downstream treats it as
# cases per 1000 people per year. Recomputing it from the other two columns
# says whether that is what it is. If it is not, the denominator behind the
# column is something else and the number cannot be described as it is here.

recomputed <- 1000 * as.numeric(incidence_key$annual_cases) /
  as.numeric(incidence_key$pop_total)
gap <- max(abs(recomputed - as.numeric(incidence_key$incidence_1000)),
           na.rm = TRUE)

cat("\nLargest gap between N3_Annual_Incidence_per_1000 and",
    "Annual_Cases_N3 / Population x 1000:", signif(gap, 4), "per 1000\n")

if (!is.na(gap) && gap > 0.01) {
  message("The incidence column is NOT cases / population x 1000. Find out ",
          "which denominator or adjustment the file used before describing ",
          "these numbers in the manuscript.")
  incidence_key %>%
    mutate(recomputed = round(recomputed, 2),
           difference = round(recomputed - incidence_1000, 2)) %>%
    arrange(desc(abs(difference))) %>%
    slice_head(n = 10) %>%
    print(width = Inf)
} else {
  cat("Confirmed: the incidence is the annual N3 case count divided by the",
      "district population, times 1000.\n")
}


# 3. Reconcile the district names, across BOTH arms ---------------
# Done once, against every district of every arm and year, so the lookup is
# complete for both databases and cannot be fixed for one and not the other.
# A district that appears in only one year or only one arm is still checked.

inc_districts <- incidence %>%
  distinct(Provincia, Distrito) %>%
  mutate(key = norm_district(Distrito))

# `key` is the district_key each arm already carries after section 1c, not a
# name cleaned again here.
our_districts <- map_dfr(names(db), function(nm) {
  a <- arms[[nm]]
  db[[nm]] %>%
    transmute(arm      = nm,
              district = as.character(.data[[a$district]]),
              key      = district_key) %>%
    distinct()
})

cat("\nDistricts per arm:\n")
our_districts %>% count(arm) %>% print()

cat("\nDistricts NOT found in the incidence file, on the normalised key:\n")
our_districts %>% filter(!key %in% inc_districts$key) %>% print(n = Inf)

# for reference: how bad is it without normalising at all?
cat("\nFor reference, the same comparison with the raw names:\n")
setdiff(our_districts$district, incidence$Distrito) %>% unique() %>% print()


# 3b. Districts genuinely named differently -----------------------
# Most districts match on the normalised key. The exception found so far is
# Manjacaze, which the incidence file calls Mandlakazi: same district in
# Gaza, two spellings of the same name (the Portuguese and the Changana one).
# Everything else is case and accents, which norm_district() handles.
#
# Written as a lookup rather than edited in the Excel file, so the change is
# visible and reproducible. HFS covers districts ANC does not, so if a name
# turns up below, add a line here: OUR spelling on the left, the
# incidence-file spelling on the right, both normalised (lower case, no
# accents).

district_lookup <- c(
  "manjacaze" = "mandlakazi",   # ANC spelling -> incidence file spelling
  "lalaua"    = "lalalua"       # HFS spelling -> incidence file spelling
)

our_districts <- our_districts %>%
  mutate(key_inc = coalesce(district_lookup[key], key))

# This stops rather than prints: an unmatched district means a whole
# district-year silently carries no incidence at all, in whichever arm it is.
unmatched <- our_districts %>% filter(!key_inc %in% inc_districts$key)
if (nrow(unmatched) > 0) {
  print(unmatched, n = Inf)
  cat("\nThe incidence file spells its districts like this",
      "(first 40, for comparison):\n")
  print(sort(unique(inc_districts$key))[1:40])
  stop(nrow(unmatched), " district(s) are not in the incidence file under ",
       "any spelling. Add them to district_lookup above.")
}
cat("\nEvery district of every arm is matched in the incidence file.\n")

# a district name can repeat across provinces in Mozambique, so each of ours
# must match exactly one row
dup_name <- inc_districts %>%
  filter(key %in% our_districts$key_inc) %>%
  count(key) %>%
  filter(n > 1)
if (nrow(dup_name) > 0) {
  print(dup_name, n = Inf)
  stop("A district of ours matches more than one row of the incidence file, ",
       "so the join would duplicate rows. The province has to go into the ",
       "key as well.")
}


# 3c. Does the incidence file cover every district-YEAR? ----------
# Section 3b checks that every DISTRICT of ours exists in the incidence file.
# That is not enough: the file can cover a district in 2022 and not in 2023,
# and that district-year then gets NA incidence while 3b reports nothing
# wrong. Those rows used to go into the models carrying NA with nobody
# looking, which is what 07_prep_district_year.R started catching on
# 8/12/2026.
#
# So the coverage is checked per district-year here, and REPORTED rather than
# stopped: a missing district-year is the incidence file's coverage, not a
# fault in the join, and NA is the honest value for it. What must not happen
# is for it to be invisible.

our_dy <- map_dfr(names(db), function(nm) {
  a <- arms[[nm]]
  db[[nm]] %>%
    distinct(district = .data[[a$district]], district_key,
             year = as.integer(.data[[a$year]])) %>%
    mutate(arm = nm)
}) %>%
  mutate(key_inc = coalesce(district_lookup[district_key], district_key))

dy_no_incidence <- our_dy %>%
  anti_join(incidence_key %>% distinct(key_inc, year),
            by = c("key_inc", "year")) %>%
  arrange(arm, district, year)

cat("\nDistrict-years of ours that the incidence file does not cover:\n")

if (nrow(dy_no_incidence) == 0) {
  cat("  none: every district-year of both arms has an incidence.\n")
} else {
  dy_no_incidence %>%
    select(arm, district, year) %>%
    print(n = Inf)
  
  write_csv(dy_no_incidence,
            file.path(directory, "district_years_without_incidence.csv"))
  
  cat("\nWhich years the incidence file holds for each of those districts,",
      "\nso it is clear whether the district or only the year is missing:\n")
  incidence_key %>%
    semi_join(dy_no_incidence %>% distinct(key_inc), by = "key_inc") %>%
    distinct(key_inc, year) %>%
    arrange(key_inc, year) %>%
    print(n = Inf)
  
  message(nrow(dy_no_incidence), " district-year(s) have no incidence. They ",
          "are KEPT with NA, which every incidence analysis then skips. ",
          "Written to district_years_without_incidence.csv. If one of them ",
          "should have a figure, it is missing from the incidence file and ",
          "has to come from the malaria programme, not from this script.")
}


# 4. Read the monthly incidence file ------------------------------
# Same N3 source as the annual file, one row per district and MONTH. Joining
# on the month each sample was collected matches the parasites to the
# transmission that produced them, instead of to a calendar-year average half
# of which came after the sample was taken.
#
# WHICH CASE COLUMN: the file carries both raw and N3-adjusted cases, and the
# annual file above is the N3 one, so the N3 monthly columns are the ones
# used here. The raw figure is carried alongside, unused by default.
#
# If the file is not there, monthly_key stays NULL and both arms get NA
# monthly columns, so every monthly analysis downstream skips itself.

monthly_key <- NULL

if (!file.exists(monthly_path)) {
  
  message("No monthly incidence file at:\n  ", monthly_path,
          "\nBoth arms will get NA monthly columns.")
  
} else {
  
  monthly_raw <- read_excel(monthly_path)
  cat("\nMonthly incidence file found, columns:\n"); print(names(monthly_raw))
  
  # Named, not matched by pattern: a pattern like "cas" would find
  # Raw_Monthly_Cases before N3_Monthly_Cases and silently use the wrong one.
  needed <- c("Distrito", "Ano", "Mes", "N3_Monthly_Cases",
              "N3_Monthly_Incidence_per_1000")
  missing <- setdiff(needed, names(monthly_raw))
  if (length(missing) > 0)
    stop("The monthly file is missing: ", paste(missing, collapse = ", "),
         "\nIts columns are: ", paste(names(monthly_raw), collapse = ", "))
  
  monthly_key <- monthly_raw %>%
    transmute(
      key_inc = norm_district(Distrito),
      year    = as.integer(Ano),
      # Mes may be 1-12 or a month name; both are handled
      month      = suppressWarnings(as.integer(Mes)),
      month_name = as.character(Mes),
      monthly_cases          = as.numeric(N3_Monthly_Cases),
      monthly_incidence_1000 = as.numeric(N3_Monthly_Incidence_per_1000),
      monthly_incidence_raw_1000 =
        if ("Raw_Monthly_Incidence_per_1000" %in% names(monthly_raw))
          as.numeric(.data[["Raw_Monthly_Incidence_per_1000"]]) else NA_real_
    ) %>%
    # Portuguese month abbreviations, since that is the language of the file
    mutate(month = if_else(
      is.na(month),
      match(str_to_lower(str_sub(stri_trans_general(month_name,
                                                    "Latin-ASCII"), 1, 3)),
            c("jan", "fev", "mar", "abr", "mai", "jun",
              "jul", "ago", "set", "out", "nov", "dez")),
      month)) %>%
    select(-month_name)
  
  # the same arithmetic check as section 2c, on the monthly file
  if ("Population" %in% names(monthly_raw)) {
    recomputed_m <- 1000 * as.numeric(monthly_raw$N3_Monthly_Cases) /
      as.numeric(monthly_raw$Population)
    gap_m <- max(abs(recomputed_m - monthly_key$monthly_incidence_1000),
                 na.rm = TRUE)
    cat("\nLargest gap between the monthly incidence column and",
        "cases / population x 1000:", signif(gap_m, 4), "per 1000\n")
    if (!is.na(gap_m) && gap_m > 0.01)
      message("N3_Monthly_Incidence_per_1000 is not N3_Monthly_Cases / ",
              "Population x 1000. Check which denominator the file used ",
              "before reporting these numbers.")
  }
  
  if (any(is.na(monthly_key$month)))
    stop("Some values of Mes could not be read as 1-12.")
  
  dup <- monthly_key %>% count(key_inc, year, month) %>% filter(n > 1)
  if (nrow(dup) > 0) {
    print(head(dup, 10))
    stop("More than one row per district-month in the monthly file.")
  }
  
  # the months must add up to the annual figure: both are N3
  annual_check <- monthly_key %>%
    group_by(key_inc, year) %>%
    summarise(months = n(), sum_monthly = sum(monthly_cases, na.rm = TRUE),
              .groups = "drop") %>%
    inner_join(incidence_key %>% select(key_inc, year, annual_cases),
               by = c("key_inc", "year")) %>%
    mutate(ratio = sum_monthly / annual_cases)
  
  cat("\nSum of the months against the annual figure (should be ~1):\n")
  print(summary(annual_check$ratio))
  off <- annual_check %>% filter(abs(ratio - 1) > 0.1)
  if (nrow(off) > 0) {
    print(off, n = Inf)
    message("Monthly and annual disagree for some district-years. Decide ",
            "which one the manuscript reports.")
  }
}


# 5. One function, applied to each arm ----------------------------
# Everything above is shared. This is the only place a database is changed,
# so ANC and HFS cannot drift apart: whatever is wrong here is wrong
# identically for both, which is far easier to find than a difference.
#
# It does four things, in order:
#   builds the matching key from the arm's own district column
#   joins the annual incidence and derives transmission_intensity
#   joins the monthly incidence on district, year and month
#   prints the checks and asserts the row count never changed

attach_incidence <- function(d, nm) {
  
  a <- arms[[nm]]
  
  cat("\n\n================ ", nm, " ================\n", sep = "")
  
  n_before <- nrow(d)
  
  # the arm's columns put under standard names for the joins. The originals
  # are untouched: `year` and `month` are only overwritten when the arm calls
  # them something else, and `key_inc` is removed again before saving.
  d <- d %>%
    mutate(year = as.integer(.data[[a$year]]))
  
  # `month` was built in section 1c, for both arms alike.
  
  # dropped first, so re-running this script replaces the columns instead of
  # duplicating them as .x / .y
  d <- d %>%
    select(-any_of(c("annual_cases", "pop_total", "incidence_1000",
                     "transmission_intensity", "key_inc", "monthly_cases",
                     "monthly_incidence_1000",
                     "monthly_incidence_raw_1000"))) %>%
    mutate(key_inc = {
      # district_key is already on the rows; only the incidence file's own
      # spellings are applied here
      k <- district_key
      coalesce(district_lookup[k], k)
    })
  
  # ---- the annual join
  d <- d %>%
    left_join(incidence_key, by = c("key_inc", "year"),
              relationship = "many-to-one")
  
  stopifnot(nrow(d) == n_before)
  cat("Rows before and after the annual join:", n_before, nrow(d), "\n")
  
  cat("\nRows with no annual incidence, per year (should be 0):\n")
  d %>% group_by(year) %>%
    summarise(n = n(), no_incidence = sum(is.na(incidence_1000)),
              .groups = "drop") %>%
    print(width = Inf)
  
  if (any(is.na(d$incidence_1000))) {
    cat("\nThe district-years with no incidence:\n")
    d %>% filter(is.na(incidence_1000)) %>%
      count(.data[[a$district]], year) %>% print(n = Inf)
    message("Some rows of ", nm, " have no incidence. They are kept with NA ",
            "rather than dropped, but the models will exclude them, so find ",
            "out why first.")
  }
  
  cat("\nYears in", nm, "that the incidence file does not cover:\n")
  print(setdiff(unique(d$year), unique(incidence_key$year)))
  
  # ---- transmission intensity
  # Underscore, not hyphen: a hyphen in a column name needs backticks
  # everywhere. A factor with the levels in order, so tables and plots come
  # out low to high instead of alphabetically.
  d <- d %>%
    mutate(transmission_intensity = case_when(
      incidence_1000 <= cut_low  ~ "low",
      incidence_1000 <  cut_high ~ "medium",
      incidence_1000 >= cut_high ~ "high"
    ) %>% factor(levels = c("low", "medium", "high")))
  
  cat("\nRows per transmission class and year:\n")
  d %>% count(year, transmission_intensity) %>% print(n = Inf)
  
  cat("\nEach district-year's incidence and class:\n")
  d %>%
    distinct(district = .data[[a$district]], year, incidence_1000,
             transmission_intensity) %>%
    arrange(district, year) %>%
    print(n = Inf)
  
  # a district that changed class between the two years: its transmission
  # intensity is not a fixed property, and any model that treats it as one is
  # mixing the two years
  cat("\nTransmission class by district and year, side by side:\n")
  d %>%
    distinct(district = .data[[a$district]], year, transmission_intensity) %>%
    pivot_wider(names_from = year, values_from = transmission_intensity,
                names_prefix = "ti_") %>%
    print(n = Inf)
  
  # any district sitting right on a cut-off, where the class is arbitrary
  cat("\nDistrict-years within 25 per 1000 of a cut-off, where the class is",
      "arbitrary:\n")
  d %>%
    distinct(district = .data[[a$district]], year, incidence_1000) %>%
    filter(between(incidence_1000, cut_low - 25, cut_low + 25) |
             between(incidence_1000, cut_high - 25, cut_high + 25)) %>%
    print(n = Inf)
  
  # ---- the monthly join
  if (is.null(monthly_key)) {
    d <- d %>% mutate(monthly_cases = NA_real_,
                      monthly_incidence_1000 = NA_real_,
                      monthly_incidence_raw_1000 = NA_real_)
  } else if (all(is.na(d$month))) {
    message(nm, " has no usable month, so its monthly columns are NA.")
    d <- d %>% mutate(monthly_cases = NA_real_,
                      monthly_incidence_1000 = NA_real_,
                      monthly_incidence_raw_1000 = NA_real_)
  } else {
    n_before_m <- nrow(d)
    d <- d %>%
      left_join(monthly_key, by = c("key_inc", "year", "month"),
                relationship = "many-to-one")
    stopifnot(nrow(d) == n_before_m)
    
    cat("\nRows with no monthly incidence:",
        sum(is.na(d$monthly_incidence_1000)), "of", nrow(d), "\n")
    
    cat("\nMonthly against annual, per district-year:\n")
    d %>%
      group_by(year, district = .data[[a$district]]) %>%
      summarise(n = n(), months_sampled = n_distinct(month),
                no_monthly = sum(is.na(monthly_incidence_1000)),
                median_monthly_inc = median(monthly_incidence_1000,
                                            na.rm = TRUE),
                annual_inc = first(incidence_1000), .groups = "drop") %>%
      arrange(year, district) %>%
      print(n = Inf, width = Inf)
  }
  
  # the matching key was only ever for joining, so it does not go in the
  # output
  d <- d %>% select(-any_of("key_inc"))
  
  stopifnot(nrow(d) == n_before)
  
  # every column 07_prep_district_year.R expects must now be present on both
  # arms, so a rename upstream is caught here and not three scripts later
  must_have <- c("annual_cases", "pop_total", "incidence_1000",
                 "transmission_intensity", "month", "monthly_cases",
                 "monthly_incidence_1000")
  lacking <- setdiff(must_have, names(d))
  if (length(lacking) > 0)
    stop(nm, " came out without: ", paste(lacking, collapse = ", "),
         ". 07_prep_district_year.R needs all of them on both arms.")
  
  cat("\n", nm, " done: ", nrow(d), " rows, ",
      d %>% distinct(.data[[a$district]], year) %>% nrow(),
      " district-years.\n", sep = "")
  
  d
}

out <- imap(db, ~ attach_incidence(.x, .y))


# 6. Save ---------------------------------------------------------
# One file per arm with every year in it, plus one per year so anything that
# still expects a single year keeps working. The per-year files are written
# in a loop, so the set of files always matches the years in the data and no
# year gets an rds without a csv.
#
# ANC_final.rds            from ANC_coi.rds
# HFS_with_incidence.rds   from HFS_final.csv
# Both in the main folder: this is prep for every objective, unfiltered.

cat("\n\n================ saving ================\n")

for (nm in names(out)) {
  d  <- out[[nm]]
  rds <- arms[[nm]]$out_file
  stem <- str_remove(rds, "\\.rds$")
  
  saveRDS(d, rds)
  write_csv(d, paste0(stem, ".csv"))
  cat("\nSaved", basename(rds), ":", nrow(d), "rows\n")
  
  for (y in sort(unique(d$year))) {
    one_year <- d %>% filter(year == y)
    cat("  ", basename(stem), "_", y, ": ", nrow(one_year), " rows\n",
        sep = "")
    saveRDS(one_year,   paste0(stem, "_", y, ".rds"))
    write_csv(one_year, paste0(stem, "_", y, ".csv"))
  }
}

# WHICH ARMS ACTUALLY RAN. Said last and said plainly, because a run that
# quietly did ANC only looks exactly like a successful run otherwise, and the
# whole point of this script is that both arms get the same numbers.
skipped <- setdiff(names(arms), names(out))

cat("\nArms processed:", paste(names(out), collapse = ", "), "\n")
if (length(skipped) > 0) {
  message("ARM(S) NOT PROCESSED: ", paste(skipped, collapse = ", "),
          ". Their database was not found, so they carry NO incidence and ",
          "any ANC/HFS comparison downstream is using stale or missing ",
          "numbers. Check the paths in the settings block.")
} else {
  cat("Both arms carry the same incidence columns, from the same lookup,",
      "with the same district reconciliation.\n")
}
cat("07_prep_district_year.R should read ANC_final.rds and,",
    "if this script owns the HFS incidence, HFS_with_incidence.rds.\n")
