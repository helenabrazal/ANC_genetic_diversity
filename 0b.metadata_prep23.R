# 0b. Metadata prep, ANC 2023
# ---------------------------------------------------------------------------
# Runs AFTER "0a. metadata prep 2022.R", because the last section compares the
# two years column by column and that needs 0a's output on disk.
#
# What it does: builds one clean metadata table for the ANC 2023 sequenced
# samples, with the SAME columns and the same names as ANC22_metadata_clean,
# so that the next script can stack the two years with bind_rows() and treat
# them identically.
#
# THE DIFFERENCE WITH 2022. For 2022 there is a sequencing metadata file
# (ANC2022_metadata.txt) with SampleID, NIDA, date, province, district,
# post_admin, location and us already together. For 2023 there is no such
# file, so the list of sequenced samples has to come from the genotyping
# output and everything else from the master, by NIDA.
# If a 2023 sequencing metadata file ever appears, sections 2, 3 and 9 of this
# script disappear and it becomes as short as 0a.
#
# THE KEY, and why it matters here more than anywhere else. A 2023 sample is
# named 1910289.4: seven digits, then a decimal that is part of the NIDA and
# tells two women apart. Truncating to seven digits throws that away and
# merges two different women, so the FULL NIDA (seven digits and one decimal)
# is the key everywhere, and the seven-digit version is kept only to measure
# what the truncation would have cost and for the one join where nothing else
# exists (the run number, section 9).
#
# Inputs (all in `directory`):
#   Moire_output_2023/*COI_Results.txt       which samples were sequenced,
#                                            and their district, from the
#                                            file name
#   allele_data_filtered_Run*_ANC2023*.txt   only to recover Run_number
#   GenMoz_Master_ANC.csv                    the epidemiological variables
#   ANC_parasitemia_epi.csv                  parasitaemia
#   ANC22_metadata_clean.rds                 written by 0a, used in section 11
#                                            only, to check the two years
#                                            have the same shape
#
# Output:
#   ANC23_metadata_clean.rds
#
# Same rules as 0a: no sequenced sample is ever dropped (every join is a
# left_join FROM the sample list), every check prints a labelled line, the
# checks that must hold stop the script, and the file is saved once at the
# end.

library(tidyverse)


# 1. Directories and settings ----------------------------------------------

directory <- "G:/My Drive/codigos/ANC_genetic_diversity"
moire_dir <- file.path(directory, "Moire_output_2023")

master_file  <- file.path(directory, "GenMoz_Master_ANC.csv")
parasit_file <- file.path(directory, "ANC_parasitemia_epi.csv")
m22_file     <- file.path(directory, "ANC22_metadata_clean.rds")

# the per-run genotyping files, used only to recover Run_number
allele_dir     <- directory
allele_pattern <- "^allele_data_filtered_Run\\d+_ANC2023.*\\.txt$"

# the same two settings as 0a, written the same way so the two years cannot
# drift apart
rainy_months <- c(11, 12, 1, 2, 3, 4)
date_format  <- "%m/%d/%Y"

# THE KEY: seven digits and one decimal, as text. From a number (the master)
# and from a sample name (the MOIRE output), by two helpers that always give
# the same string for the same woman.
nida_key_num  <- function(x) sprintf("%.1f", as.numeric(x))

# A number with MORE than one decimal would be rounded by nida_key_num(), and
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
nida_key_text <- function(x) {
  id <- str_remove(as.character(x), "^N")        # some names start with N
  full  <- str_extract(id, "^\\d+\\.\\d")        # 1910289.4, the usual case
  plain <- str_extract(id, "^\\d+")              # 1938748-2_S49_L001
  # a name with no digits at all stays NA, rather than becoming the text
  # "NA" that sprintf() would produce and that no check would catch
  case_when(!is.na(full)  ~ full,
            !is.na(plain) ~ nida_key_num(plain),
            TRUE          ~ NA_character_)
}
# the seven-digit version, for the run join and for the damage check only
nida7_of <- function(key) str_remove(key, "\\..*$")

# If the master carries the sequencing id, the bridge between sample and woman
# is READ rather than rebuilt. Name that column here; set it to NA to force
# the NIDA route.
sample_id_col <- "SampleID"

# the master's own column names. Left side = the name we want, as in 2022.
# Right side = the name in the master. Edit the right side if section 4 says
# a column is missing.
master_cols <- c(nida_sample = "nida_sample",
                 date        = "date",
                 province    = "province",
                 district    = "district",
                 post_admin  = "post_admin",
                 location    = "location",
                 us          = "us")

# used as they are, with no renaming
master_epi <- c("tdr_result", "hiv_result", "age", "many_preg")


# 2. Which samples were sequenced in 2023 ----------------------------------
# The MOIRE output is one file per district and the sample id is inside it, so
# the sample list AND the district both come from there, the district from the
# file name.
#
# sample_id is forced to text. Read as a number, 1910289.4 is a double and
# 1910289.0 prints as "1910289" with the decimal gone, which is exactly the
# information we cannot afford to lose.

coi_files <- list.files(moire_dir, pattern = "COI_Results\\.txt$",
                        full.names = TRUE)

cat("MOIRE 2023 files found:", length(coi_files), "\n")
print(basename(coi_files))

if (length(coi_files) == 0)
  stop("No COI_Results files in ", moire_dir)

seq_2023 <- read_tsv(coi_files, id = "file", show_col_types = FALSE,
                     col_types = cols(sample_id = col_character(),
                                      .default = col_guess())) %>%
  mutate(sample_chr = as.character(sample_id),
         district_moire = basename(file) %>%
           str_remove("^allele_table_") %>%
           str_remove("^allele_data_") %>%
           str_remove("_?filtered_?COI_Results\\.txt$") %>%
           str_remove("_filtered$"),
         # In 2022 the ids look like 1936109_3_S33_L001 and MOIRE adds a ".0"
         # that has to go. In 2023 they look like 1910289.4, where the decimal
         # is part of the NIDA and must stay. So the ".0" is removed only from
         # an id in the 2022 shape, the one carrying the sequencing suffix.
         SampleID = if_else(str_detect(sample_chr, "_S\\d+|_L001"),
                            str_remove(sample_chr, "\\.0$"),
                            sample_chr)) %>%
  distinct(SampleID, district_moire)

cat("\nSequenced samples in 2023:", nrow(seq_2023), "\n")

cat("\nDistricts, from the MOIRE file names:\n")
seq_2023 %>% count(district_moire) %>% print(n = Inf)

# one row per sample, or every count below is wrong
dup_samples <- seq_2023 %>% count(SampleID) %>% filter(n > 1)
cat("\nSampleIDs appearing in two MOIRE files:", nrow(dup_samples), "\n")
if (nrow(dup_samples) > 0) {
  print(dup_samples, n = Inf)
  stop("The same sample is in two district files. Decide which district it ",
       "belongs to before continuing.")
}


# 3. The NIDA of each sample -----------------------------------------------
# This is the weak point of the script, so it is checked rather than trusted.

seq_2023 <- seq_2023 %>%
  mutate(nida_key = nida_key_text(SampleID),
         nida7    = nida7_of(nida_key),
         visit    = str_extract(str_remove(SampleID, "^N"),
                                "(?<=^\\d{7}-)\\d+"))

cat("\nSamples whose name gives no NIDA at all:",
    sum(is.na(seq_2023$nida_key)), "\n")
if (any(is.na(seq_2023$nida_key)))
  seq_2023 %>% filter(is.na(nida_key)) %>%
  select(SampleID, district_moire) %>% print(n = Inf)

dup_key <- seq_2023 %>% filter(!is.na(nida_key)) %>%
  count(nida_key) %>% filter(n > 1)

cat("\nFull NIDAs shared by two samples (must be 0):", nrow(dup_key), "\n")
if (nrow(dup_key) > 0) print(dup_key, n = Inf)

cat("Seven-digit keys shared by two samples, i.e. what truncating the NIDA",
    "would have merged:",
    seq_2023 %>% count(nida7) %>% filter(n > 1) %>% nrow(), "\n")


# 4. The master ------------------------------------------------------------

master <- read_csv(master_file, show_col_types = FALSE)

cat("\nMaster database:", nrow(master), "rows,", ncol(master), "columns\n")

missing_cols <- setdiff(c(master_cols, master_epi), names(master))

if (length(missing_cols) > 0)
  stop("These columns are not in the master: ",
       str_c(missing_cols, collapse = ", "),
       ". Edit master_cols / master_epi at the top. The master has: ",
       str_c(names(master), collapse = ", "))

cat("All the columns this script needs are in the master.\n")

assert_one_decimal(master[[master_cols[["nida_sample"]]]], "the master")

master <- master %>%
  mutate(nida_key = nida_key_num(.data[[master_cols[["nida_sample"]]]]),
         nida7    = nida7_of(nida_key))

cat("\n2023 samples found in the master, on the full NIDA:",
    sum(seq_2023$nida_key %in% master$nida_key), "of", nrow(seq_2023), "\n")

cat("\nThe ones that are NOT (they keep their row and get NA):\n")
seq_2023 %>% filter(!nida_key %in% master$nida_key) %>%
  select(SampleID, district_moire) %>% print(n = Inf)

# on the full key each sample should match exactly one master row; more would
# mean the master holds the same woman twice
dupes <- master %>% filter(nida_key %in% seq_2023$nida_key) %>%
  count(nida_key) %>% filter(n > 1)

cat("\n2023 samples matching more than one master row, full NIDA:",
    nrow(dupes), "\n")
if (nrow(dupes) > 0) print(dupes, n = Inf)

cat("On the seven-digit key it would have been:",
    master %>% filter(nida7 %in% seq_2023$nida7) %>%
      count(nida7) %>% filter(n > 1) %>% nrow(), "\n")


# 5. Does the master carry the sequencing id? ------------------------------
# If it does, the bridge between sample and woman is not rebuilt here: it is
# read, and the MOIRE list only checks that the two sides agree.

use_master_ids <- !is.na(sample_id_col) && sample_id_col %in% names(master)

if (use_master_ids) {
  cat("\nUsing", sample_id_col, "from the master as SampleID, so no NIDA",
      "guessing is involved in the main join.\n")
  
  master <- master %>% mutate(SampleID = .data[[sample_id_col]])
  
  cat("\n2023 samples in MOIRE but not in the master:\n")
  seq_2023 %>% filter(!SampleID %in% master$SampleID) %>%
    select(SampleID, district_moire) %>% print(n = Inf)
  
  cat("Master rows with a SampleID that are not in the 2023 MOIRE output:",
      sum(!is.na(master$SampleID) & !master$SampleID %in% seq_2023$SampleID),
      "(sequenced but not estimated, or not sequenced at all)\n")
} else {
  cat("\nNo", sample_id_col, "column in the master, so SampleID and the NIDA",
      "come from the sample names in the MOIRE output.\n")
}


# 6. Year, season and ANC prevalence per district-year ---------------------
# Exactly as in 0a, from the same master, so the two years produce the same
# numbers.

master <- master %>%
  mutate(date_parsed = as.Date(.data[[master_cols[["date"]]]],
                               format = date_format),
         year   = as.integer(format(date_parsed, "%Y")),
         month  = as.integer(format(date_parsed, "%m")),
         season = if_else(month %in% rainy_months, "rainy", "dry"))

cat("\nMaster dates that could not be parsed:",
    sum(is.na(master$date_parsed)), "\n")

cat("\nMaster rows per year:\n")
master %>% count(year) %>% print(n = Inf)

prevalence_dy <- master %>%
  filter(tdr_result %in% c("Positivo", "Negativo"), !is.na(year)) %>%
  group_by(district = .data[[master_cols[["district"]]]], year) %>%
  summarise(n_tested   = n(),
            n_positive = sum(tdr_result == "Positivo"),
            prevalence = 100 * n_positive / n_tested,
            .groups = "drop")

cat("\nRDT prevalence per district and year, over the whole master:\n")
prevalence_dy %>% arrange(district, year) %>%
  mutate(prevalence = round(prevalence, 1)) %>% print(n = Inf)


# 7. The epidemiological variables, with the 2022 names -------------------
# hiv_result is kept EXACTLY as the master writes it, "Indeterminado"
# included, as in 0a: nothing is recoded here, so the decision of what to do
# with it is taken in the analysis. Its counts are printed below.
# gravidity: many_preg is the number of PREVIOUS pregnancies, so 0 means this
# is the first one. NA stays NA and is never counted as multigravid.

epi_from_master <- master %>%
  mutate(gravidity  = case_when(is.na(many_preg) ~ NA_character_,
                                many_preg == 0   ~ "primigravidae",
                                many_preg >  0   ~ "multigravidae") %>%
           factor(levels = c("primigravidae", "multigravidae"))) %>%
  select(any_of(c("SampleID", "record_id")),
         nida_key, nida7,
         all_of(master_epi), gravidity,
         date_parsed, year, month, season,
         NIDA       = all_of(master_cols[["nida_sample"]]),
         date       = all_of(master_cols[["date"]]),
         province   = all_of(master_cols[["province"]]),
         district   = all_of(master_cols[["district"]]),
         post_admin = all_of(master_cols[["post_admin"]]),
         location   = all_of(master_cols[["location"]]),
         us         = all_of(master_cols[["us"]])) %>%
  distinct()

cat("\nDuplicated full keys in the epidemiological table (must be 0):",
    sum(duplicated(epi_from_master$nida_key)), "\n")
cat("Same on the seven-digit key, for comparison:",
    sum(duplicated(epi_from_master$nida7)), "\n")

cat("\nHIV result, as the master writes it (nothing is recoded):\n")
epi_from_master %>% count(hiv_result) %>% print(n = Inf)


# 8. Build the clean metadata ---------------------------------------------
# left_join FROM the sample list, so every sequenced sample is kept and one
# with no master record shows NA instead of disappearing. The join key is the
# sequencing id when the master has it, the full NIDA otherwise.

join_by_id <- if (use_master_ids) "SampleID" else "nida_key"

cat("\nJoining the master on:", join_by_id, "\n")

ANC23_metadata_clean <- seq_2023 %>%
  left_join(epi_from_master %>% select(-nida7), by = join_by_id) %>%
  left_join(prevalence_dy, by = c("district", "year"))

cat("Rows:", nrow(seq_2023), "->", nrow(ANC23_metadata_clean),
    "(must be identical; more means one sample matched two master rows)\n")

if (nrow(ANC23_metadata_clean) != nrow(seq_2023))
  stop("The join changed the number of rows: the master key is not unique. ",
       "Nothing is saved.")

# the district now comes from the master, so it has to agree with the one in
# the MOIRE file name
cat("\nSamples where the MOIRE district and the master district disagree:\n")
ANC23_metadata_clean %>%
  filter(!is.na(district), district_moire != district) %>%
  count(district_moire, district) %>% print(n = Inf)

cat("\nSamples per year, from the master's date (all should be 2023):\n")
ANC23_metadata_clean %>% count(year) %>% print(n = Inf)


# 9. Parasitaemia ---------------------------------------------------------
# The same file as 2022, keyed on `nida`, which is not the cleaned
# nida_sample, so coverage and uniqueness are checked before anything is
# joined. Joined on the FULL NIDA: on seven digits a 2023 sample can match a
# different woman from another year and be given her parasitaemia.
# Latin1: this file writes "Nao" with a tilde, which read as UTF-8 comes out
# as "N\xe3o".

parasit <- read_csv(parasit_file, locale = locale(encoding = "Latin1"),
                    show_col_types = FALSE) %>%
  mutate(nida_key = nida_key_num(nida),
         nida7    = nida7_of(nida_key))

cat("\n2023 samples with a parasitaemia row, full NIDA:",
    sum(ANC23_metadata_clean$nida_key %in% parasit$nida_key), "of",
    nrow(ANC23_metadata_clean), "\n")
cat("On the seven-digit key it would have looked like:",
    sum(ANC23_metadata_clean$nida7 %in% parasit$nida7),
    "- the difference is spurious matches, not extra data.\n")

cat("\nOf ours, rows found and values missing among them:\n")
parasit %>% filter(nida_key %in% ANC23_metadata_clean$nida_key) %>%
  summarise(n_rows = n(), n_keys = n_distinct(nida_key),
            n_missing_value = sum(is.na(parasitemia))) %>%
  print(width = Inf)

parasit_clean <- parasit %>% select(nida_key, parasitemia) %>% distinct()

cat("Full NIDAs left with two DIFFERENT parasitaemia values (must be 0):",
    sum(duplicated(parasit_clean$nida_key)), "\n")

# as in 0a, the script stops rather than choosing a value or quietly leaving
# the column empty
if (any(duplicated(parasit_clean$nida_key)))
  stop("A NIDA carries two different parasitaemia values. Pick the right one ",
       "in the source file; the script will not choose for you.")

ANC23_metadata_clean <- ANC23_metadata_clean %>%
  left_join(parasit_clean, by = "nida_key")

cat("With a parasitaemia value:",
    sum(!is.na(ANC23_metadata_clean$parasitemia)), "of",
    nrow(ANC23_metadata_clean), "\n")
print(summary(ANC23_metadata_clean$parasitemia))


# 10. Run_number ----------------------------------------------------------
# The run is not in the master: it is in the NAME of the genotyping file the
# sample was sequenced in. Those files name a sample as N1938748-2_S49_L001,
# with no decimal, so this is the ONE join that has to go through the
# seven-digit key. Section 3 already showed whether any two 2023 samples share
# those seven digits; if they do, the run would be attached to the wrong woman,
# so here it stops.

allele_files <- list.files(allele_dir, pattern = allele_pattern,
                           full.names = TRUE)

cat("\nPer-run genotyping files found:", length(allele_files), "\n")
print(basename(allele_files))

if (length(allele_files) == 0) {
  message("No per-run genotyping files matching ", allele_pattern, " in ",
          allele_dir, ". Run_number is left NA; adjust allele_pattern if ",
          "they are named differently.")
  ANC23_metadata_clean <- ANC23_metadata_clean %>%
    mutate(Run_number = NA_character_)
} else {
  collisions <- seq_2023 %>% count(nida7) %>% filter(n > 1)
  if (nrow(collisions) > 0) {
    print(collisions, n = Inf)
    stop("Two 2023 samples share the same seven digits, so the run cannot be ",
         "attached by that key without risking the wrong woman.")
  }
  
  runs_2023 <- map_dfr(allele_files, function(f) {
    sep <- if (str_detect(readLines(f, n = 1, warn = FALSE), "\t")) "\t" else ","
    read_delim(f, delim = sep, show_col_types = FALSE, progress = FALSE) %>%
      rename_with(~ if_else(.x %in% c("SampleID", "sample_name"),
                            "seq_name", .x)) %>%
      distinct(seq_name) %>%
      mutate(Run_number = str_extract(basename(f), "Run\\d+"))
  }) %>%
    # controls are not women and have no NIDA
    filter(!str_detect(seq_name, regex("neg|undetermined|3D7|Dd2|HB3",
                                       ignore_case = TRUE))) %>%
    mutate(nida7 = str_extract(str_remove(seq_name, "^N"), "^\\d{7}")) %>%
    filter(!is.na(nida7)) %>%
    distinct(nida7, Run_number)
  
  cat("\nNIDAs sequenced on more than one run:\n")
  runs_2023 %>% count(nida7) %>% filter(n > 1) %>% print(n = Inf)
  
  # one row per NIDA: a repeat becomes "Run3, Run5" rather than duplicating
  # the woman
  runs_one <- runs_2023 %>%
    group_by(nida7) %>%
    summarise(Run_number = str_c(sort(unique(Run_number)), collapse = ", "),
              .groups = "drop")
  
  before <- nrow(ANC23_metadata_clean)
  
  ANC23_metadata_clean <- ANC23_metadata_clean %>%
    left_join(runs_one, by = "nida7")
  
  cat("Rows:", before, "->", nrow(ANC23_metadata_clean),
      "(must be identical)\n")
  
  if (nrow(ANC23_metadata_clean) != before)
    stop("The run join duplicated rows. Nothing is saved.")
  
  cat("Samples with no run recovered:",
      sum(is.na(ANC23_metadata_clean$Run_number)), "\n")
  cat("\nSamples per run:\n")
  ANC23_metadata_clean %>% count(Run_number) %>% print(n = Inf)
}


# 11. Same shape as 2022? -------------------------------------------------
# The next script stacks the two years with bind_rows(), which invents a
# column full of NA for anything present in one year and not the other. So
# the difference is printed here, where it can still be fixed.

ANC23_metadata_clean <- ANC23_metadata_clean %>%
  select(-any_of(c("id_clean", "sample_chr"))) %>%
  mutate(year = as.integer(year))

cat("\nMissing values, variable by variable:\n")
ANC23_metadata_clean %>%
  summarise(across(any_of(c("NIDA", "date", "province", "district",
                            "post_admin", "location", "us", "hiv_result",
                            "tdr_result", "age", "many_preg", "gravidity",
                            "season", "prevalence", "parasitemia",
                            "Run_number")),
                   ~ sum(is.na(.x)))) %>%
  pivot_longer(everything(), names_to = "variable",
               values_to = "n_missing") %>%
  mutate(pct_missing = round(100 * n_missing /
                               nrow(ANC23_metadata_clean), 1)) %>%
  arrange(desc(n_missing)) %>%
  print(n = Inf)

if (!file.exists(m22_file))
  stop("ANC22_metadata_clean.rds is not there. Run 0a first: this script ",
       "ends by checking that the two years have the same columns.")

m22 <- readRDS(m22_file)

cat("\nColumns in 2022 but not in 2023:\n")
print(setdiff(names(m22), names(ANC23_metadata_clean)))
cat("\nColumns in 2023 but not in 2022:\n")
print(setdiff(names(ANC23_metadata_clean), names(m22)))

cat("\nColumns in both:", length(intersect(names(m22),
                                           names(ANC23_metadata_clean))),
    "\n")


# 12. Save ----------------------------------------------------------------

saveRDS(ANC23_metadata_clean,
        file.path(directory, "ANC23_metadata_clean.rds"))

cat("\nDone. ANC23_metadata_clean.rds written:",
    nrow(ANC23_metadata_clean), "rows,",
    ncol(ANC23_metadata_clean), "columns.\n")
