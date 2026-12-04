# 0a. Metadata prep, ANC 2022
# ---------------------------------------------------------------------------
# FIRST script of the pipeline. Nothing runs before it.
#
# What it does: builds ONE clean metadata table for the ANC 2022 sequenced
# samples, one row per sequenced sample, with the sequencing id, the NIDA and
# the epidemiological variables. The epidemiological variables are taken from
# the master database rather than from several partial files, so no variable
# ever comes from two places.
#
# Inputs (all in `directory`):
#   GenMoz_Master_ANC.csv     the master database, one row per woman enrolled
#   ANC2022_metadata.txt      the sequencing metadata, one row per sequenced
#                             sample (SampleID, NIDA, date, province,
#                             district, post_admin, location, us, Run_number,
#                             record_id, COI)
#   ANC_parasitemia_epi.csv   parasitaemia, which is not in the master
#
# Output:
#   ANC22_metadata_clean.rds  the only output. It is read later by the
#                             script that attaches the metadata to the
#                             genotyping data; the exact name of that script
#                             is filled in when we go through it, so the
#                             chain is written down rather than assumed.
#                             This script reads nothing that a later script
#                             writes, so it can always be run first.
#
# Rules this script follows, like every script of the pipeline:
#   - no row of the sequencing metadata is ever dropped. Every join is a
#     left_join FROM the sequencing metadata, so a sample with no master
#     record keeps its row and gets NA, which means "not recorded" and never
#     zero;
#   - every check prints a labelled line, and the checks that must hold stop
#     the script instead of letting a wrong number travel on;
#   - the file is saved once, at the end, when it is complete.

library(tidyverse)
library(readxl)


# 1. Directory and settings ------------------------------------------------

directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

# the rainy season in southern Mozambique, used for the season variable
rainy_months <- c(11, 12, 1, 2, 3, 4)

# the date format in both files: month/day/year, as in 1/13/2025
date_format <- "%m/%d/%Y"

# the NIDA is a number with one decimal in all three files. Comparing numbers
# directly is unreliable (1234567.0 is not always identical to 1234567),
# so one helper turns it into text with exactly one decimal and that text is
# the only join key used anywhere below.
nida_key_of <- function(x) sprintf("%.1f", as.numeric(x))

# A number with MORE than one decimal would be rounded by that helper, and
# two women could then collide (1910289.45 and 1910289.44 both become
# "1910289.4"). It has never happened in these files, and this is the check
# that says so each run instead of assuming it.
assert_one_decimal <- function(x, where) {
  v <- suppressWarnings(as.numeric(x))
  lost <- which(!is.na(v) & abs(v - round(v, 1)) > 1e-9)
  cat("NIDAs with more than one decimal in", where, ":", length(lost), "\n")
  if (length(lost) > 0) {
    print(head(unique(v[lost]), 20))
    stop("A NIDA in ", where, " has more than one decimal, so the key would ",
         "round it and two women could collide.")
  }
}


# 2. Read ------------------------------------------------------------------
# If a file ever changes format: .xlsx -> read_excel(), .csv -> read_csv(),
# tab-separated .txt -> read_tsv().

master <- read_csv(file.path(directory, "GenMoz_Master_ANC.csv"),
                   show_col_types = FALSE)

ANC22_metadata <- read_csv(file.path(directory, "ANC2022_metadata.txt"),
                           show_col_types = FALSE)

n_expected <- nrow(ANC22_metadata)   # every count below is checked against
# this, never against a number typed in

cat("Master database:        ", nrow(master), "rows,",
    ncol(master), "columns\n")
cat("Sequencing metadata:    ", n_expected, "rows,",
    ncol(ANC22_metadata), "columns\n\n")

cat("Columns in the master:\n")
print(names(master))

assert_one_decimal(master$nida_sample, "the master")
assert_one_decimal(ANC22_metadata$NIDA, "the sequencing metadata")


# 3. The columns this script depends on ------------------------------------
# Named once, and checked once, so a renamed column fails here with a clear
# message instead of producing silent NA twenty lines later.

master_needs <- c("nida_sample", "date", "district", "tdr_result",
                  "hiv_result", "age", "many_preg")

missing_cols <- setdiff(master_needs, names(master))

if (length(missing_cols) > 0)
  stop("The master is missing these columns: ",
       paste(missing_cols, collapse = ", "),
       ". Check their names in the printed list above and update ",
       "`master_needs` and section 6.")

cat("\nAll the columns this script needs are in the master.\n")


# 4. Does every sequenced sample have a master record? ---------------------
# Only this direction matters. Master rows with no sequencing are the rest of
# the study and are expected, so they are not reported.

key_meta   <- nida_key_of(ANC22_metadata$NIDA)
key_master <- nida_key_of(master$nida_sample)

cat("\nSequenced samples found in the master:",
    sum(key_meta %in% key_master), "of", n_expected, "\n")

cat("\nSequenced samples with NO master record (they keep their row and get",
    "NA for the epidemiological variables):\n")
ANC22_metadata %>%
  filter(!nida_key_of(NIDA) %in% key_master) %>%
  select(SampleID, NIDA, district) %>%
  print(n = Inf)

# a NIDA appearing twice in the master would duplicate rows in the join, so
# it has to be zero before anything is joined
dupes_in_master <- master %>%
  mutate(nida_key = nida_key_of(nida_sample)) %>%
  filter(nida_key %in% key_meta) %>%
  count(nida_key) %>%
  filter(n > 1)

cat("\nNIDAs of our samples that appear more than once in the master:",
    nrow(dupes_in_master), "\n")

if (nrow(dupes_in_master) > 0) {
  print(dupes_in_master, n = Inf)
  stop("A duplicated NIDA in the master would duplicate rows in the join. ",
       "Resolve it in the master before continuing.")
}

# the sequencing metadata itself must be one row per sample
dupes_in_meta <- ANC22_metadata %>% count(SampleID) %>% filter(n > 1)

cat("SampleIDs appearing twice in the sequencing metadata:",
    nrow(dupes_in_meta), "\n")
if (nrow(dupes_in_meta) > 0) stop("The sequencing metadata is not one row ",
                                  "per sample.")


# 5. ANC prevalence per district-year, from the WHOLE master ---------------
# This is a district-year level variable, so it is computed over every woman
# in the master and not only over the sequenced ones.
# Denominator: the women with a Positivo / Negativo RDT result. n_tested is
# kept so it is always visible how many women each percentage rests on.

master <- master %>%
  mutate(date_parsed = as.Date(date, format = date_format),
         year        = as.integer(format(date_parsed, "%Y")),
         month       = as.integer(format(date_parsed, "%m")),
         season      = if_else(month %in% rainy_months, "rainy", "dry"))

cat("\nMaster dates that could not be parsed (these lose year and season):",
    sum(is.na(master$date_parsed)), "\n")

cat("\nMaster rows per year:\n")
master %>% count(year) %>% print(n = Inf)

prevalence_dy <- master %>%
  filter(tdr_result %in% c("Positivo", "Negativo"), !is.na(year)) %>%
  group_by(district, year) %>%
  summarise(n_tested   = n(),
            n_positive = sum(tdr_result == "Positivo"),
            prevalence = 100 * n_positive / n_tested,   # percent, 0 to 100
            .groups = "drop")

cat("\nRDT prevalence per district and year, over the whole master:\n")
prevalence_dy %>%
  arrange(district, year) %>%
  mutate(prevalence = round(prevalence, 1)) %>%
  print(n = Inf)

# the prevalence is joined by district AND year, so the district spelling has
# to agree between the two files or the join silently gives NA
spelling_gap <- setdiff(unique(ANC22_metadata$district),
                        unique(master$district))

cat("\nDistricts written differently in the two files (must be none, or the",
    "prevalence joins to NA):\n")
print(spelling_gap)

if (length(spelling_gap) > 0)
  warning("These districts will get no prevalence: ",
          paste(spelling_gap, collapse = ", "))


# 6. The individual-level epidemiological variables ------------------------
# One row per NIDA, taken from the master. Only the epidemiological variables
# are taken here: location and date stay as they are in the sequencing
# metadata, so no column arrives from two places and nothing is renamed to
# .x / .y.
#
# hiv_result is kept EXACTLY as the master writes it, "Indeterminado"
# included: it is a real result category here and nothing is recoded, so the
# decision of what to do with it is taken in the analysis and not hidden in
# the prep. Its counts are printed below.
# gravidity: many_preg is the number of PREVIOUS pregnancies, so 0 means this
# is the first one. NA stays NA and is never counted as multigravid.

epi_from_master <- master %>%
  mutate(nida_key   = nida_key_of(nida_sample),
         gravidity  = case_when(is.na(many_preg) ~ NA_character_,
                                many_preg == 0   ~ "primigravidae",
                                many_preg >  0   ~ "multigravidae") %>%
           factor(levels = c("primigravidae", "multigravidae"))) %>%
  select(nida_key, hiv_result, tdr_result, age, many_preg, gravidity)

cat("\nDuplicated keys in the epidemiological table (must be 0):",
    sum(duplicated(epi_from_master$nida_key)), "\n")

cat("\nHIV result, as the master writes it (nothing is recoded):\n")
epi_from_master %>% count(hiv_result) %>% print(n = Inf)


# 7. Parasitaemia ----------------------------------------------------------
# Parasitaemia is not in the master, so it comes from its own file. Its key is
# `nida`, which is NOT the cleaned nida_sample, so coverage and uniqueness are
# checked before anything is joined.
# Latin1: this file writes "Nao" with a tilde, which read as UTF-8 comes out
# as "N\xe3o".
#
# What was found on 27/10/2026, and what the checks below confirm each run:
#   483 of 487 samples have a parasitaemia row, and none of those rows is
#     empty;
#   4 have none under any of the master's NIDA columns (nida, nida_true,
#     cnida): they were simply not quantified;
#   2 NIDAs appear 4 times each, but the four rows are IDENTICAL (same value,
#     same operator), so they are repeated records and not conflicting ones.

parasit <- read_csv(file.path(directory, "ANC_parasitemia_epi.csv"),
                    locale = locale(encoding = "Latin1"),
                    show_col_types = FALSE)

key_par <- nida_key_of(parasit$nida)

cat("\nSequenced samples with a parasitaemia row:",
    sum(key_meta %in% key_par), "of", n_expected, "\n")

cat("\nSequenced samples with no parasitaemia row (they keep their row and",
    "get NA):\n")
ANC22_metadata %>%
  filter(!nida_key_of(NIDA) %in% key_par) %>%
  select(SampleID, NIDA, district) %>%
  print(n = Inf)

cat("\nOf our samples, the rows present and the values missing among them:\n")
parasit %>%
  mutate(nida_key = nida_key_of(nida)) %>%
  filter(nida_key %in% key_meta) %>%
  summarise(n_rows = n(),
            n_keys = n_distinct(nida_key),
            n_missing_value = sum(is.na(parasitemia))) %>%
  print(width = Inf)

# distinct() collapses the repeated rows. That is only safe while the repeats
# carry the same value, so the check after it stops the script if a NIDA ever
# arrives with two different parasitaemias.
parasit_clean <- parasit %>%
  mutate(nida_key = nida_key_of(nida)) %>%
  select(nida_key, parasitemia) %>%
  distinct()

cat("Keys left with two DIFFERENT parasitaemia values (must be 0):",
    sum(duplicated(parasit_clean$nida_key)), "\n")

if (any(duplicated(parasit_clean$nida_key)))
  stop("A NIDA carries two different parasitaemia values. Pick the right ",
       "one in the source file; the script will not choose for you.")


# 8. Build the clean metadata ---------------------------------------------
# One row per sequenced sample. Three left_joins FROM the sequencing
# metadata, so the row count cannot change:
#   1. the individual epidemiological variables, by NIDA;
#   2. the district-year ANC prevalence, by district and year;
#   3. parasitaemia, by NIDA.
# Year and season are derived from the sample's own date, not from the
# master's, so they describe when THIS sample was collected.

ANC22_metadata_clean <- ANC22_metadata %>%
  mutate(nida_key    = nida_key_of(NIDA),
         date_parsed = as.Date(date, format = date_format),
         year        = as.integer(format(date_parsed, "%Y")),
         month       = as.integer(format(date_parsed, "%m")),
         season      = if_else(month %in% rainy_months, "rainy", "dry")) %>%
  left_join(epi_from_master, by = "nida_key") %>%
  left_join(prevalence_dy,   by = c("district", "year")) %>%
  left_join(parasit_clean,   by = "nida_key")


# 9. Final checks ----------------------------------------------------------

cat("\nRows after the three joins:", nrow(ANC22_metadata_clean),
    "(must be", n_expected, ")\n")

if (nrow(ANC22_metadata_clean) != n_expected)
  stop("The joins changed the number of rows, which means a key is not ",
       "unique on one side. Nothing is saved.")

cat("\nSamples per year and season:\n")
ANC22_metadata_clean %>% count(year, season) %>% print(n = Inf)

cat("\nMissing values, variable by variable:\n")
ANC22_metadata_clean %>%
  summarise(across(c(hiv_result, tdr_result, age, many_preg, gravidity,
                     season, prevalence, parasitemia),
                   ~ sum(is.na(.x)))) %>%
  pivot_longer(everything(), names_to = "variable",
               values_to = "n_missing") %>%
  mutate(pct_missing = round(100 * n_missing / n_expected, 1)) %>%
  arrange(desc(n_missing)) %>%
  print(n = Inf)

cat("\nThe prevalence attached to each district-year, and how many women it",
    "rests on:\n")
ANC22_metadata_clean %>%
  count(district, year, n_tested, prevalence) %>%
  mutate(prevalence = round(prevalence, 1)) %>%
  print(n = Inf)

cat("\nParasitaemia:\n")
print(summary(ANC22_metadata_clean$parasitemia))


# 10. Save -----------------------------------------------------------------
# Saved once, here, complete, after every check has passed.

saveRDS(ANC22_metadata_clean,
        file.path(directory, "ANC22_metadata_clean.rds"))

cat("\nDone. ANC22_metadata_clean.rds written:",
    nrow(ANC22_metadata_clean), "rows,",
    ncol(ANC22_metadata_clean), "columns.\n")
