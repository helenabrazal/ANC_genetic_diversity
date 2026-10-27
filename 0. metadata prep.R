# Build one clean metadata table for ANC 2022
# Runs before 01_leer_ANC2022.R. Output: one row per sequenced sample, with
# the sequencing id, the NIDA, and the epidemiological variables, taken from
# the master database rather than from several partial files.

library(tidyverse)
library(readxl)


# 1. Directory ----------------------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"


# 2. Read ---------------------------------------------------------
# The master database. Change the line to match the real file:
#   .xlsx -> read_excel()          .csv -> read_csv()
#   .txt comma-separated -> read_csv()   tab-separated -> read_tsv()

master <- read_csv(file.path(directory, "GenMoz_Master_ANC.csv"))

# The sequencing metadata we already know: 487 rows, SampleID + NIDA + date,
# province, district, post_admin, location, us, Run_number, record_id, COI.
ANC22_metadata <- read_csv(file.path(directory, "ANC2022_metadata.txt"))


# 3. Look at the master -------------------------------------------
# What is in it, at what level, and whether its key is unique.

dim(master)
names(master)
head(master, 3)


# 4. Do the NIDAs match? ------------------------------------------
# The NIDA is a number with one decimal in both files. Comparing numbers
# directly is unreliable, so both sides become text with one decimal.
# Only this direction matters: every sequenced sample needs a record in the
# master. Master rows with no sequencing are the rest of the study and are
# expected.

key_meta   <- sprintf("%.1f", ANC22_metadata$NIDA)
key_master <- sprintf("%.1f", master$nida_sample)   # adjust the column name

# how many of our 487 are in the master
sum(key_meta %in% key_master)
length(key_meta)

# the ones that are not
ANC22_metadata %>%
  filter(!sprintf("%.1f", NIDA) %in% key_master) %>%
  select(SampleID, NIDA, district)

# of the ones that DO match, how many appear more than once in the master
dupes_in_master <- master %>%
  mutate(key = sprintf("%.1f", nida_sample)) %>%
  filter(key %in% key_meta) %>%
  count(key) %>%
  filter(n > 1)

nrow(dupes_in_master)      # NIDAs of our samples duplicated in the master
sum(dupes_in_master$n)     # rows they account for

# Result: 487 of 487 found, 0 duplicated. nida_sample is the key to use;
# the plain `nida` column is the one that repeats in the other epi file.


# 5. Year, season and ANC prevalence, on the whole master ---------
# Dates are month/day/year (1/13/2025). Season: rainy November-April,
# dry May-October.

master <- master %>%
  mutate(
    date_parsed = as.Date(date, format = "%m/%d/%Y"),
    year        = as.integer(format(date_parsed, "%Y")),
    month       = as.integer(format(date_parsed, "%m")),
    season      = if_else(month %in% c(11, 12, 1, 2, 3, 4), "rainy", "dry")
  )

# dates that failed to parse would silently become NA year and season
sum(is.na(master$date_parsed))
count(master, year)

# RDT prevalence per district and year, over every woman in the master, not
# only the sequenced ones. Denominator: tests with a Positivo/Negativo result;
# n_tested is kept so it is visible how many women each figure rests on.

prevalence_dy <- master %>%
  filter(tdr_result %in% c("Positivo", "Negativo"), !is.na(year)) %>%
  group_by(district, year) %>%
  summarise(
    n_tested   = n(),
    n_positive = sum(tdr_result == "Positivo"),
    prevalence = 100 * n_positive / n_tested,   # percent, 0-100
    .groups = "drop"
  )

prevalence_dy %>% arrange(district, year) %>% print(n = Inf)


# 6. Build the clean metadata -------------------------------------
# One row per sequenced sample. Location and date stay as they are in the
# sequencing metadata; only the epidemiological variables come from the
# master, so no column is taken from two places.
#
# PROPOSED selection - trim it to what the analysis plan needs.

# One row per sequenced sample. Individual variables come from the master by
# nida_sample; year and season are derived from the sample's own date; the
# ANC prevalence of its district-year is attached by district and year.
# Location and date stay as they are in the sequencing metadata, so no column
# is taken from two places and nothing is renamed to .x / .y.

# gravidity: many_preg is the number of PREVIOUS pregnancies, so 0 means this
# is the first one. NA stays NA rather than being counted as multigravid.

epi_from_master <- master %>%
  mutate(
    nida_key  = sprintf("%.1f", nida_sample),
    hiv_result = if_else(str_detect(hiv_result, "^Indetermin"),
                         NA_character_, hiv_result),
    gravidity = case_when(
      is.na(many_preg) ~ NA_character_,
      many_preg == 0   ~ "primigravidae",
      many_preg >  0   ~ "multigravidae"
    ) %>% factor(levels = c("primigravidae", "multigravidae"))
  ) %>%
  select(nida_key, hiv_result, tdr_result, age, many_preg, gravidity)

# must be one row per key
sum(duplicated(epi_from_master$nida_key))

# district spelling must agree between the two files, or prevalence joins to NA
setdiff(ANC22_metadata$district, master$district)

ANC22_metadata_clean <- ANC22_metadata %>%
  mutate(
    nida_key    = sprintf("%.1f", NIDA),
    date_parsed = as.Date(date, format = "%m/%d/%Y"),
    year        = as.integer(format(date_parsed, "%Y")),
    month       = as.integer(format(date_parsed, "%m")),
    season      = if_else(month %in% c(11, 12, 1, 2, 3, 4), "rainy", "dry")
  ) %>%
  left_join(epi_from_master, by = "nida_key") %>%
  left_join(prevalence_dy, by = c("district", "year"))

# checks
nrow(ANC22_metadata_clean)        # must be 487
count(ANC22_metadata_clean, year, season)

ANC22_metadata_clean %>%
  summarise(across(c(hiv_result, tdr_result, age, many_preg, gravidity,
                     season, prevalence),
                   ~ sum(is.na(.x)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "n_missing") %>%
  mutate(pct_missing = round(100 * n_missing / 487, 1)) %>%
  arrange(desc(n_missing))

# one prevalence per district, with the number of women behind it
ANC22_metadata_clean %>%
  count(district, year, n_tested, prevalence)

saveRDS(ANC22_metadata_clean, file.path(directory, "ANC22_metadata_clean.rds"))


# 7. Parasitaemia -------------------------------------------------
# Parasitaemia is not in the master, so it still comes from this file. Its key
# is `nida`, which is NOT the cleaned nida_sample, so check coverage and
# uniqueness before joining anything.
# Latin1: the file writes "Não" as "N\xe3o" when read as UTF-8.

parasit <- read_csv(file.path(directory, "ANC_parasitemia_epi.csv"),
                    locale = locale(encoding = "Latin1"))

key_par <- sprintf("%.1f", parasit$nida)

# do all 487 have a row here?
sum(key_meta %in% key_par)
length(key_meta)

# the ones that do not
ANC22_metadata %>%
  filter(!sprintf("%.1f", NIDA) %in% key_par) %>%
  select(SampleID, NIDA, district)

# of ours, how many are duplicated in this file
parasit %>%
  mutate(key = sprintf("%.1f", nida)) %>%
  filter(key %in% key_meta) %>%
  count(key) %>%
  filter(n > 1)

# having a row is not the same as having a value: how many of ours have the
# row but parasitemia empty
parasit %>%
  mutate(key = sprintf("%.1f", nida)) %>%
  filter(key %in% key_meta) %>%
  summarise(n_rows = n(), n_missing_parasitemia = sum(is.na(parasitemia)))

# Findings (27/10/2026):
#   483 of 487 have a parasitaemia row, and none of those rows is empty.
#   4 have none, under any of the master's NIDA columns (nida, nida_true,
#     cnida): they were simply not quantified.
#   2 NIDAs appear 4 times each, but the four rows are IDENTICAL (same value,
#     same operator), so they are repeated records, not conflicting ones.


# 8. Add parasitaemia to the clean metadata -----------------------
# distinct() collapses the repeated rows. It is safe here only because the
# repeats carry the same value: the check below fails loudly if that ever
# stops being true in a future version of the file.

parasit_clean <- parasit %>%
  mutate(nida_key = sprintf("%.1f", nida)) %>%
  select(nida_key, parasitemia) %>%
  distinct()

# a NIDA left with two different values would survive distinct(), so test it
sum(duplicated(parasit_clean$nida_key))      # must be 0

ANC22_metadata_clean <- ANC22_metadata_clean %>%
  left_join(parasit_clean, by = "nida_key")

# checks
nrow(ANC22_metadata_clean)                      # must still be 487
sum(!is.na(ANC22_metadata_clean$parasitemia))   # expect 483

ANC22_metadata_clean %>%
  filter(is.na(parasitemia)) %>%
  select(SampleID, NIDA, district)

summary(ANC22_metadata_clean$parasitemia)

saveRDS(ANC22_metadata_clean, file.path(directory, "ANC22_metadata_clean.rds"))
