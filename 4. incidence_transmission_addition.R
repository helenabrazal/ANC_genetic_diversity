# Add annual malaria incidence to the ANC 2022 database
# Incidence is reported per district and year for all of Mozambique, so this
# is a many-to-one lookup: each sample takes the incidence of its district
# and the year it was collected.

library(tidyverse)
library(readxl)


# 1. Directory and input data -------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

# Runs on its own: reads what 03_naive_COI.R saved, and writes a DIFFERENT
# file (ANC22_final). Never read and write the same file in one script: if the
# input already carried the incidence columns, the join below would add them a
# second time and dplyr would rename the pair to .x and .y.
ANC22_merged <- readRDS(file.path(directory, "ANC22_coi.rds"))


# 2. Read the incidence file --------------------------------------
incidence <- read_excel(file.path(directory, "df_incidencia_n3_anual_distrito.xlsx"))

names(incidence)
range(incidence$Ano)                 # does it cover 2022?
n_distinct(incidence$Distrito)       # all districts of Mozambique
head(incidence, 3)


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
    stringi::stri_trans_general("Latin-ASCII") %>%  # Chókwè -> Chokwe
    str_to_lower() %>%
    str_squish()
}

our_districts <- ANC22_merged %>%
  distinct(province, district) %>%
  mutate(key = norm_name(district))

inc_districts <- incidence %>%
  distinct(Provincia, Distrito) %>%
  mutate(key = norm_name(Distrito))

# which of our 11 districts are NOT found in the incidence file?
our_districts %>%
  filter(!key %in% inc_districts$key)

# the raw comparison, for reference: how bad is it without normalising?
setdiff(ANC22_merged$district, incidence$Distrito) %>% unique()

# a district name can repeat across provinces in Mozambique, so check that
# our districts match exactly one row each
inc_districts %>%
  filter(key %in% our_districts$key) %>%
  count(key) %>%
  filter(n > 1)


# 4. One district is genuinely named differently ------------------
# 10 of our 11 districts match on the normalised key. The exception is
# Manjacaze, which the incidence file calls Mandlakazi: same district in Gaza,
# two spellings of the same name (the Portuguese and the Changana one).
# Everything else is just case and accents, which norm_name() handles.
#
# Written as a lookup rather than edited in the Excel file, so the change is
# visible and reproducible. Add a line here if more turn up in 2023.

district_lookup <- c(
  "manjacaze" = "mandlakazi"
)

our_districts <- our_districts %>%
  mutate(key_inc = coalesce(district_lookup[key], key))

# now every district must be found
our_districts %>% filter(!key_inc %in% inc_districts$key)


# 5. Join incidence by district and year --------------------------
# Many samples to one incidence value: each sample takes the figure for its
# district and the year it was collected.

incidence_key <- incidence %>%
  transmute(
    key_inc        = norm_name(Distrito),
    year           = as.integer(Ano),
    annual_cases   = Annual_Cases_N3,
    population     = Population,
    incidence_1000 = N3_Annual_Incidence_per_1000
  )

# one row per district-year?
incidence_key %>% count(key_inc, year) %>% filter(n > 1)

# `year` comes from 00_metadata_prep.R and is used as it is: the join is by
# district AND year, so the same code works for 2022, for 2023, or for both
# years stacked in one table. Nothing here assumes a single year.

n_before <- nrow(ANC22_merged)

ANC22_merged <- ANC22_merged %>%
  # drop these if a previous run already added them, so re-running this
  # script replaces the columns instead of duplicating them as .x / .y
  select(-any_of(c("annual_cases", "population", "incidence_1000",
                   "transmission_intensity", "key_inc"))) %>%
  mutate(
    key_inc = {
      k <- norm_name(district)
      coalesce(district_lookup[k], k)
    }
  ) %>%
  left_join(incidence_key, by = c("key_inc", "year"))

# checks
n_before
nrow(ANC22_merged)                                 # must be identical
count(ANC22_merged, year)                          # which years are in here
sum(is.na(ANC22_merged$incidence_1000))            # should be 0

# every district-year present must have found its incidence
ANC22_merged %>%
  count(district, year, incidence_1000) %>%
  arrange(year, district)

# does the incidence file cover every year we have samples for?
setdiff(unique(ANC22_merged$year), unique(incidence_key$year))


# 6. Transmission intensity ---------------------------------------
# WHO cut-offs on annual incidence per 1000:
#   low    <= 250
#   medium  > 250 and < 500
#   high   >= 500
# Underscore, not hyphen: a hyphen in a column name needs backticks everywhere.
# A factor with the levels in order, so tables and plots come out low to high
# instead of alphabetically.

ANC22_merged <- ANC22_merged %>%
  mutate(transmission_intensity = case_when(
    incidence_1000 <= 250 ~ "low",
    incidence_1000 <  500 ~ "medium",
    incidence_1000 >= 500 ~ "high"
  ) %>% factor(levels = c("low", "medium", "high")))

# checks
count(ANC22_merged, transmission_intensity)
ANC22_merged %>%
  distinct(district, incidence_1000, transmission_intensity) %>%
  arrange(incidence_1000)

# any district sitting right on a cut-off, where the class is arbitrary
ANC22_merged %>%
  distinct(district, incidence_1000) %>%
  filter(between(incidence_1000, 225, 275) | between(incidence_1000, 475, 525))


# 7. Save ---------------------------------------------------------
saveRDS(ANC22_merged, file.path(directory, "ANC22_final.rds"))
write_csv(ANC22_merged, file.path(directory, "ANC22_final.csv"))
