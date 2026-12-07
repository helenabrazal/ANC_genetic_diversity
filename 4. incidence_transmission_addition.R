# Add malaria incidence to the ANC database, 2022 and 2023
#
# Incidence is reported per district and year for all of Mozambique, so this
# is a many-to-one LOOKUP: nothing is calculated here, each woman simply
# takes the incidence of her district and the year she was sampled. Section 6b
# does the same with MONTHLY incidence, by district, year and the month the
# sample was collected in.
#
# WHAT THE INCIDENCE NUMBER IS (read this before interpreting it)
#   It comes ready-made in df_incidencia_n3_anual_distrito.xlsx, which holds
#   Annual_Cases_N3, Population and N3_Annual_Incidence_per_1000 per district
#   and year. Section 5b checks that the third column really is the first
#   divided by the second times 1000, so the arithmetic is verified here
#   rather than assumed.
#   It is routine surveillance: confirmed malaria cases reported by health
#   facilities over the district population. So it measures reported clinical
#   malaria burden, not infection prevalence, and it moves with care-seeking
#   and testing rates as well as with transmission. What the "N3" adjustment
#   is must come from whoever produced the file; this script does not know and
#   does not guess.
#
# WHERE THIS SITS IN THE CHAIN
#   2c  main data prep  -> ANC_merged.rds
#   3   naive COI       -> ANC_coi.rds
#   4   this script     -> ANC_final.rds
# It reads ANC_coi.rds and writes a DIFFERENT file. Never read and write the
# same file in one script: if the input already carried the incidence columns
# the join below would add them a second time and dplyr would rename the pair
# to .x and .y.

library(tidyverse)
library(readxl)
library(stringi)     # for stri_trans_general, to strip accents from names


# 1. Directory and input data -------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

coi_file <- file.path(directory, "ANC_coi.rds")
if (!file.exists(coi_file))
  stop("ANC_coi.rds not found. Run '3. naive COI.R' first.")

# Named for what it IS at this point: the file script 3 wrote. It becomes
# ANC_final at the moment incidence is attached, in section 5, and not
# before, so the name in front of you is always true. (It was called
# ANC22_merged before, left over from the single-year version, although it
# holds both years and is not the merged file.)
ANC_coi <- readRDS(coi_file)

# both years must be in here
cat("\nWomen per year:\n"); count(ANC_coi, year) %>% print()

# the monthly join in 6b needs this column, so its absence is caught now
if (!"month" %in% names(ANC_coi))
  stop("No `month` column: it is created in 0a / 0b from the visit date and ",
       "section 6b joins the monthly incidence on it.")


# 2. Read the incidence file --------------------------------------
inc_path <- file.path(directory, "df_incidencia_n3_anual_distrito.xlsx")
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


# 3. Do the district names match? ---------------------------------
# They almost certainly do not as they are: incidence is lower case
# ("ancuabe"), our metadata is title case ("Chemba"), and Mozambican district
# names carry accents that are written inconsistently between sources.
#
# So we compare on a normalised key: lower case, accents stripped, spaces
# squeezed. The key is only for matching; the original names stay untouched.

norm_name <- function(x) {
  x %>%
    as.character() %>%
    stri_trans_general("Latin-ASCII") %>%   # Chokwe <- Chókwè
    str_to_lower() %>%
    str_squish()
}

# every district of every year, so a district that only appears in one year
# is still checked
our_districts <- ANC_coi %>%
  distinct(province, district) %>%
  mutate(key = norm_name(district))

inc_districts <- incidence %>%
  distinct(Provincia, Distrito) %>%
  mutate(key = norm_name(Distrito))

cat("\nOur districts NOT found in the incidence file, on the normalised key:\n")
our_districts %>% filter(!key %in% inc_districts$key) %>% print(n = Inf)

# the raw comparison, for reference: how bad is it without normalising?
cat("\nFor reference, the same thing without normalising at all:\n")
setdiff(ANC_coi$district, incidence$Distrito) %>% unique() %>% print()

cat("\nThe district-years we need:\n")
ANC_coi %>% distinct(district, year) %>% arrange(district, year) %>%
  print(n = Inf)

# a district name can repeat across provinces in Mozambique, so check that
# our districts match exactly one row each
cat("\nOur districts matching MORE than one row of the incidence file",
    "(must be empty, or the join would duplicate women):\n")
inc_districts %>%
  filter(key %in% our_districts$key) %>%
  count(key) %>%
  filter(n > 1) %>%
  print(n = Inf)


# 4. One district is genuinely named differently ------------------
# Most of our districts match on the normalised key. The exception is
# Manjacaze, which the incidence file calls Mandlakazi: same district in Gaza,
# two spellings of the same name (the Portuguese and the Changana one).
# Everything else is just case and accents, which norm_name() handles.
#
# Written as a lookup rather than edited in the Excel file, so the change is
# visible and reproducible. Add a line here if more turn up.
#
# The lookup maps OUR spelling to THEIRS, so it is applied to our side only.

district_lookup <- c(
  "manjacaze" = "mandlakazi"
)

our_districts <- our_districts %>%
  mutate(key_inc = coalesce(district_lookup[key], key))

# now every district must be found, and this one stops rather than prints:
# an unmatched district means a whole district-year would silently carry no
# incidence at all
unmatched <- our_districts %>% filter(!key_inc %in% inc_districts$key)
if (nrow(unmatched) > 0) {
  print(unmatched, n = Inf)
  stop("These districts are not in the incidence file under any spelling. ",
       "Add the right name to district_lookup above.")
}
cat("\nEvery district of ours is matched in the incidence file.\n")


# 5. Join incidence by district and year --------------------------
# Many women to one incidence value: each woman takes the figure for her
# district and the year she was sampled.

incidence_key <- incidence %>%
  transmute(
    key_inc        = norm_name(Distrito),
    year           = as.integer(Ano),
    annual_cases   = Annual_Cases_N3,
    population     = Population,
    incidence_1000 = N3_Annual_Incidence_per_1000
  )

# one row per district-year? More than one and the join would duplicate women
dup_inc <- incidence_key %>% count(key_inc, year) %>% filter(n > 1)
if (nrow(dup_inc) > 0) {
  print(head(dup_inc, 10))
  stop("The incidence file has more than one row for a district-year.")
}


# 5b. Is the incidence column cases / population x 1000? ----------
# The file gives the rate ready-made, and everything downstream treats it as
# cases per 1000 people per year. Recomputing it from the other two columns
# says whether that is what it is. If it is not, the denominator behind the
# column is something else and the number cannot be described as it is here.

recomputed <- 1000 * as.numeric(incidence_key$annual_cases) /
  as.numeric(incidence_key$population)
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

# `year` comes from 0a / 0b and is used as it is: the join is by district AND
# year, so the same code works for 2022, for 2023, or for both years stacked
# in one table. Nothing here assumes a single year.

n_before <- nrow(ANC_coi)

# THIS is where ANC_coi becomes ANC_final: the incidence columns are what
# the two names differ by.
ANC_final <- ANC_coi %>%
  # dropped first, so re-running this script replaces the columns instead of
  # duplicating them as .x / .y
  select(-any_of(c("annual_cases", "population", "incidence_1000",
                   "transmission_intensity", "key_inc"))) %>%
  mutate(
    key_inc = {
      k <- norm_name(district)
      coalesce(district_lookup[k], k)
    }
  ) %>%
  left_join(incidence_key, by = c("key_inc", "year"),
            relationship = "many-to-one")

# checks. The row count must be identical: a left_join never loses a woman,
# and a gain would mean the incidence file holds a district-year twice.
stopifnot(nrow(ANC_final) == n_before)
cat("\nRows before and after the join:", n_before, nrow(ANC_final), "\n")

cat("\nWomen with no incidence, per year (should be 0):\n")
ANC_final %>% group_by(year) %>%
  summarise(n = n(), no_incidence = sum(is.na(incidence_1000)),
            .groups = "drop") %>%
  print(width = Inf)

if (any(is.na(ANC_final$incidence_1000))) {
  cat("\nThe district-years with no incidence:\n")
  ANC_final %>% filter(is.na(incidence_1000)) %>%
    count(district, year) %>% print(n = Inf)
  message("Some women have no incidence. They are kept with NA rather than ",
          "dropped, but the models will exclude them, so find out why first.")
}

# every district-year present, with the figure it found
cat("\nThe annual incidence attached to each district-year:\n")
ANC_final %>%
  count(district, year, incidence_1000) %>%
  arrange(year, district) %>%
  print(n = Inf)

# does the incidence file cover every year we have samples for?
cat("\nYears we have samples for but the incidence file does not cover:\n")
setdiff(unique(ANC_final$year), unique(incidence_key$year)) %>% print()


# 6. Transmission intensity ---------------------------------------
# WHO cut-offs on annual incidence per 1000:
#   low    <= 250
#   medium  > 250 and < 500
#   high   >= 500
# Underscore, not hyphen: a hyphen in a column name needs backticks
# everywhere. A factor with the levels in order, so tables and plots come out
# low to high instead of alphabetically.

ANC_final <- ANC_final %>%
  mutate(transmission_intensity = case_when(
    incidence_1000 <= 250 ~ "low",
    incidence_1000 <  500 ~ "medium",
    incidence_1000 >= 500 ~ "high"
  ) %>% factor(levels = c("low", "medium", "high")))

# checks
cat("\nWomen per transmission class and year:\n")
count(ANC_final, year, transmission_intensity) %>% print(n = Inf)

cat("\nEach district-year's incidence and class:\n")
ANC_final %>%
  distinct(district, year, incidence_1000, transmission_intensity) %>%
  arrange(district, year) %>%
  print(n = Inf)

# a district that changed class between the two years: its transmission
# intensity is not a fixed property, and any model that treats it as one is
# mixing the two years
cat("\nTransmission class by district and year, side by side:\n")
ANC_final %>%
  distinct(district, year, transmission_intensity) %>%
  pivot_wider(names_from = year, values_from = transmission_intensity,
              names_prefix = "ti_") %>%
  print(n = Inf)

# any district sitting right on a cut-off, where the class is arbitrary
cat("\nDistrict-years within 25 per 1000 of a cut-off, where the class is",
    "arbitrary:\n")
ANC_final %>%
  distinct(district, year, incidence_1000) %>%
  filter(between(incidence_1000, 225, 275) |
           between(incidence_1000, 475, 525)) %>%
  print(n = Inf)

# HOW MANY DISTINCT VALUES THE ANALYSIS ACTUALLY HAS
# Incidence is a district-year property, so however many women carry it, an
# association between incidence and a genetic metric rests on the number of
# district-years, not on the number of women. This is the real sample size
# for objective 2 and it belongs in the methods.
cat("\nDistinct district-years carrying an incidence value:",
    ANC_final %>% filter(!is.na(incidence_1000)) %>%
      distinct(district, year) %>% nrow(),
    "\n")


# 6b. Monthly incidence ----------------------------------------
# df_incidencia_n3_distrito_mensual.xlsx is the same N3 source as the annual
# file, one row per district and MONTH. The join is by district, year AND the
# month the sample was collected, so each woman takes the incidence of the
# month she was actually sampled in. That is the point of monthly data: it
# matches the parasites to the transmission that produced them instead of to
# a calendar-year average, half of which came after her sample was taken.
#
# WHICH CASE COLUMN: the file carries both raw and N3-adjusted cases, and the
# annual file used above is the N3 one, so the N3 monthly columns are the ones
# used here. The raw figure is carried alongside, unused by default.
#
# If the file is not there the columns are created as NA and every monthly
# analysis downstream skips itself.

monthly_path <- file.path(directory, "df_incidencia_n3_distrito_mensual.xlsx")

ANC_final <- ANC_final %>%
  select(-any_of(c("monthly_cases", "monthly_incidence_1000",
                   "monthly_incidence_raw_1000")))

if (!file.exists(monthly_path)) {
  
  message("No monthly incidence file at:\n  ", monthly_path,
          "\nMonthly columns created as NA.")
  ANC_final <- ANC_final %>%
    mutate(monthly_cases = NA_real_, monthly_incidence_1000 = NA_real_,
           monthly_incidence_raw_1000 = NA_real_)
  
} else {
  
  monthly_raw <- read_excel(monthly_path)
  cat("\nMonthly incidence file found, columns:\n"); print(names(monthly_raw))
  
  # Named, not matched by pattern: a pattern like "cas" would find
  # Raw_Monthly_Cases before N3_Monthly_Cases and silently use the wrong one.
  needed <- c("Distrito", "Ano", "Mes", "N3_Monthly_Cases",
              "N3_Monthly_Incidence_per_1000")
  missing <- setdiff(needed, names(monthly_raw))
  if (length(missing) > 0) {
    stop("The monthly file is missing: ", paste(missing, collapse = ", "),
         "\nIts columns are: ", paste(names(monthly_raw), collapse = ", "))
  }
  
  monthly_key <- monthly_raw %>%
    transmute(
      key_inc = {
        k <- norm_name(Distrito)
        coalesce(district_lookup[k], k)
      },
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
  
  # The file gives the incidence already. Recomputing it from the two columns
  # must give the same number: if it does not, the population column is not
  # the denominator behind it. Same check as section 5b, on the monthly file.
  if ("Population" %in% names(monthly_raw)) {
    recomputed_m <- 1000 * as.numeric(monthly_raw$N3_Monthly_Cases) /
      as.numeric(monthly_raw$Population)
    gap_m <- max(abs(recomputed_m - monthly_key$monthly_incidence_1000),
                 na.rm = TRUE)
    cat("\nLargest gap between the monthly incidence column and",
        "cases / population x 1000:", signif(gap_m, 4), "per 1000\n")
    if (!is.na(gap_m) && gap_m > 0.01) {
      message("N3_Monthly_Incidence_per_1000 is not N3_Monthly_Cases / ",
              "Population x 1000. Check which denominator the file used ",
              "before reporting these numbers.")
    }
  }
  
  if (any(is.na(monthly_key$month))) {
    stop("Some values of Mes could not be read as 1-12.")
  }
  
  dup <- monthly_key %>% count(key_inc, year, month) %>% filter(n > 1)
  if (nrow(dup) > 0) {
    print(head(dup, 10))
    stop("More than one row per district-month in the monthly file.")
  }
  
  n_before_m <- nrow(ANC_final)
  
  ANC_final <- ANC_final %>%
    left_join(monthly_key, by = c("key_inc", "year", "month"),
              relationship = "many-to-one")
  
  stopifnot(nrow(ANC_final) == n_before_m)
  
  cat("\nWomen with no monthly incidence:",
      sum(is.na(ANC_final$monthly_incidence_1000)), "of", nrow(ANC_final),
      "\n")
  
  cat("\nMonthly against annual, per district-year:\n")
  ANC_final %>%
    group_by(year, district) %>%
    summarise(n = n(), months_sampled = n_distinct(month),
              no_monthly = sum(is.na(monthly_incidence_1000)),
              median_monthly_inc = median(monthly_incidence_1000,
                                          na.rm = TRUE),
              annual_inc = first(incidence_1000), .groups = "drop") %>%
    arrange(year, district) %>%
    print(n = Inf, width = Inf)
  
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


# 7. Save ---------------------------------------------------------
# One file with both years, and one per year so anything that still expects a
# single year keeps working. The per-year files are written in a loop, same
# convention as 2c and 3: the set of files always matches the years in the
# data and no year gets an rds without a csv.

# the matching key was only ever for joining, so it does not go in the output
ANC_final <- ANC_final %>% select(-any_of("key_inc"))

saveRDS(ANC_final, file.path(directory, "ANC_final.rds"))
write_csv(ANC_final, file.path(directory, "ANC_final.csv"))

for (y in sort(unique(ANC_final$year))) {
  one_year <- ANC_final %>% filter(year == y)
  cat("Saved ANC_final_", y, ": ", nrow(one_year), " women\n", sep = "")
  saveRDS(one_year,   file.path(directory, paste0("ANC_final_", y, ".rds")))
  write_csv(one_year, file.path(directory, paste0("ANC_final_", y, ".csv")))
}

cat("\nDone. ANC_final.rds is the analysis database:", nrow(ANC_final),
    "women,", ANC_final %>% distinct(district, year) %>% nrow(),
    "district-years.\n")
