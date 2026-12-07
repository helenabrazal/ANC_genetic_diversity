# Script to merge all bioinformatics and epi outcomes into 1 database for ANC
# genomic data. Now for 2022 AND 2023.
#
# Written the same way as the 2022 version: read, check, join, check again, in
# that order and with no functions to jump between. Each year is read in its
# own block, and then the two are stacked with bind_rows() and a `year`
# column. It is more lines than writing it once, but you can read it top to
# bottom and see exactly what happens to each year.

# WHERE THIS SITS IN THE CHAIN. It is the LAST prep script and it reads only
# files that earlier ones wrote, so the whole chain runs once, top to bottom:
#
#   0a. metadata prep 2022.R  ->  ANC22_metadata_clean.rds
#   0b. metadata prep 2023.R  ->  ANC23_metadata_clean.rds
#   0c. locus map.R           ->  locus_map.rds
#   2a. He calculation.R      ->  targets_working_both_years.rds
#                                 targets_top<n>_diverse.rds
#   2b. relatedness.R         ->  IBD_district_year.rds, IBD_per_sample.rds
#   2c. this script           ->  ANC_merged.rds  (+ ANC_merged_all.rds)
#
# Nothing here reads ANC_merged or anything made from it, so there is no
# second pass: run 0a, 0b, 0c, 2a, 2b, then this.
#
# What the joins attach, in order:
#   section 9   meanHe per district-year, over the 30 most diverse loci, with
#               meanHe_top and meanHe_all kept beside it as the sensitivity
#   section 9b  pct_related / pct_related_25 / n_pairs_ibd per district-year
#   section 9b2 the per-woman relatedness (mean_rel, max_rel, degree_pct...)
#   section 9b3 removes the women with no genotypes, since this is an
#               analysis of genetic data
#   section 9c  removes the district-years with fewer than 25 genotyped
#               women, the inclusion rule for every analysis downstream

library(tidyverse)


# 1. Directories --------------------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

moire_dir_2022 <- file.path(directory, "Moire_output_2022")
moire_dir_2023 <- file.path(directory, "Moire_output_2023")


# 2. Read the metadata --------------------------------------------
# Already cleaned and completed: one row per sequenced sample, with year,
# season, gravidity, ANC prevalence and parasitaemia resolved there.
# 2022 comes from "0a. metadata prep 2022.R", 2023 from
# "0b. metadata prep 2023.R". Run those first.

ANC22_metadata <- readRDS(file.path(directory, "ANC22_metadata_clean.rds"))
ANC23_metadata <- readRDS(file.path(directory, "ANC23_metadata_clean.rds"))

# Run_number is stored differently in the two years: a number (5) in 2022 and
# a label ("Run5", or "Run3, Run5" for a sample sequenced twice) in 2023.
# bind_rows() refuses to mix a number with text, so both are written the same
# way here, as "Run5". The year's own file is not touched.

metadata_all <- bind_rows(
  ANC22_metadata %>%
    mutate(batch = 2022L,
           Run_number = if_else(is.na(Run_number), NA_character_,
                                str_c("Run", as.character(Run_number)))),
  ANC23_metadata %>%
    mutate(batch = 2023L,
           Run_number = as.character(Run_number))
)

# check: the runs of each year, written the same way
count(metadata_all, batch, Run_number)

# checks
nrow(ANC22_metadata)
nrow(ANC23_metadata)
count(metadata_all, batch)


# 2b. Is the collection year the same as the sequencing batch? ----
# There are two things that could be called "the year" and they need not be
# the same: the year the SAMPLE WAS COLLECTED, which is `year`, taken from the
# woman's visit date in the master, and the year of the SEQUENCING BATCH,
# which is which MOIRE folder her estimate came from.
#
# This check says whether they ever disagree. If every sample of a batch was
# collected in the same year, there is only ONE year in this database and the
# batch label can be thrown away, which is what happens below. If a batch ever
# mixed collection years, the off-diagonal cells say how many samples, and the
# batch would have to be kept as a separate column.
cat("\nCollection year vs sequencing batch:\n")
count(metadata_all, batch, year) %>% print(n = Inf)

# samples whose collection year is not the year of their batch
mismatch <- metadata_all %>%
  filter(!is.na(year), year != batch)

cat("\nSamples whose collection year is not their batch:", nrow(mismatch), "\n")
mismatch %>% count(batch, year, district) %>% print(n = Inf)

# 487 of 2022 and 431 of 2023, zero mismatches, so the two are the same thing
# here and the batch label goes. From here on there is one year column, `year`,
# and it is the collection year. If this check ever stops coming out clean,
# stop and put the batch back, because then the joins below need it.
stopifnot(nrow(mismatch) == 0)

metadata_all <- metadata_all %>% select(-batch)


# 3. Read the MOIRE output ----------------------------------------
# One file per district. read_tsv takes the whole vector of file paths at once
# and stacks them; id = "file" keeps the path of each one, which is where the
# district name is.
#
# sample_id is forced to text. In 2023 the sample id is the NIDA with its
# decimal (1910289.4), and read as a number the decimal of a NIDA like
# 1910289.0 disappears.

coi_files_2022 <- list.files(moire_dir_2022, pattern = "COI_Results.txt$",
                             full.names = TRUE)
coi_files_2023 <- list.files(moire_dir_2023, pattern = "COI_Results.txt$",
                             full.names = TRUE)

COI_2022 <- read_tsv(coi_files_2022, id = "file",
                     col_types = cols(sample_id = col_character(),
                                      .default = col_guess())) %>%
  mutate(
    year = 2022L,
    # "allele_table_Chemba_filtered_COI_Results.txt" -> "Chemba"
    district = basename(file) %>%
      str_remove("^allele_table_") %>%
      str_remove("_filtered_COI_Results.txt$"),
    # MOIRE writes the 2022 sample id with a ".0" stuck on the end:
    #   MOIRE COI file : 1936109_3_S33_L001.0
    #   allele table   : 1936109_3_S33_L001
    #   metadata       : 1936109_3_S33_L001
    # Same sample, but for R these are different strings, so without removing
    # the suffix a join on sample id matches NOTHING and fails silently.
    SampleID = str_remove(sample_id, "\\.0$")
  )

COI_2023 <- read_tsv(coi_files_2023, id = "file",
                     col_types = cols(sample_id = col_character(),
                                      .default = col_guess())) %>%
  mutate(
    year = 2023L,
    district = basename(file) %>%
      str_remove("^allele_table_") %>%
      str_remove("_filtered_COI_Results.txt$"),
    # In 2023 the id is the NIDA itself, 1910289.4, and that decimal is part
    # of the NIDA. Nothing is removed here.
    SampleID = sample_id
  )

COI_all <- bind_rows(COI_2022, COI_2023)

# Any other MOIRE column we want carried into the database goes here, and is
# taken only if the output actually has it. post_relatedness_med is MOIRE's
# WITHIN-host relatedness: how related the strains inside ONE infection are,
# which is per sample and so can be compared between ANC and HFS. It is not
# the same quantity as pct_related from Dcifer, which is BETWEEN hosts and
# lives at district-year level.
moire_extra <- c("post_relatedness_med")

cat("\nExtra MOIRE columns requested:", paste(moire_extra, collapse = ", "),
    "\nof those, present in the output:",
    paste(intersect(moire_extra, names(COI_all)), collapse = ", "), "\n")
if (!all(moire_extra %in% names(COI_all)))
  message("Not in the MOIRE output: ",
          paste(setdiff(moire_extra, names(COI_all)), collapse = ", "),
          ". They are skipped, and the scripts that use them skip too.")

# checks
count(COI_all, year)
COI_all %>% distinct(year, district) %>% arrange(year, district) %>%
  print(n = Inf)

# a district that came out empty, or still with "filtered" in the name, means
# the file names of that year are not what the str_remove() above expects
COI_all %>% filter(district == "" | str_detect(district, "filtered")) %>%
  distinct(year, file)


# 4. Read the MOIRE He --------------------------------------------
# One row per LOCUS, not per sample. There is no sample id in these files: He
# is a population-level statistic, so it cannot be joined by sample and gets
# averaged per district below.

he_files_2022 <- list.files(moire_dir_2022, pattern = "He_Results.txt$",
                            full.names = TRUE)
he_files_2023 <- list.files(moire_dir_2023, pattern = "He_Results.txt$",
                            full.names = TRUE)

He_2022 <- read_tsv(he_files_2022, id = "file") %>%
  mutate(year = 2022L,
         district = basename(file) %>%
           str_remove("^allele_table_") %>%
           str_remove("_filtered_He_Results.txt$"))

He_2023 <- read_tsv(he_files_2023, id = "file") %>%
  mutate(year = 2023L,
         district = basename(file) %>%
           str_remove("^allele_table_") %>%
           str_remove("_filtered_He_Results.txt$"))

He_all <- bind_rows(He_2022, He_2023)

count(He_all, year)


# 5. Mean He per district and year --------------------------------
# One value per district and year, averaging post_stat_med over all loci.
# MOIRE was run on one file per district per year, so this is the grouping its
# output comes in, and section 2b showed that is also the collection year.
# n_loci is how many loci went into each mean: a district with far fewer loci
# than the others has a mean that is not comparable.

# The He files hold EVERY locus MOIRE was given, diversity and resistance
# together: 232 loci in 2022 and 238 in 2023, of which only 165 are diversity.
# The resistance amplicons are deliberately low-diversity, so leaving them in
# drags the mean He down by about 0.08. The mean is therefore taken over the
# diversity loci only, using the map from "0c. locus map.R". Run that first.
locus_map <- readRDS(file.path(directory, "locus_map.rds"))

He_all <- He_all %>%
  left_join(locus_map %>% select(target, locus = locus_2022), by = "locus") %>%
  rename(target_22 = target) %>%
  left_join(locus_map %>% select(target, locus = locus_2023), by = "locus") %>%
  mutate(target = coalesce(target_22, target)) %>%
  select(-target_22)

# check: how many loci of each year are diversity loci
He_all %>% count(year, is_diversity = !is.na(target))

# And of those 165, seven failed in 2022: He of essentially zero, meaning
# MOIRE saw a single allele, against 0.36 to 0.57 in 2023. A failed amplicon
# is not low diversity, so those seven are dropped from BOTH years, leaving
# 158. "0c. locus map.R" works out which they are and saves the list.
# Dropping them removes most of what was left of the between-year gap:
#   all 232/238 loci      0.449 vs 0.500
#   165 diversity loci    0.491 vs 0.518
#   158 working loci      0.506 vs 0.521   <- what is used here
good_targets <- readRDS(file.path(directory, "targets_working_both_years.rds"))

# WHICH LOCI THE DATABASE He IS BUILT ON (Helena, 7/12/2026)
# The headline He is the mean over the n_top MOST DIVERSE loci, not over all
# of them. The reason is dilution: a locus that is near-monomorphic
# everywhere adds a value close to zero to every district's mean, so it pulls
# all the districts towards each other and shrinks the very differences the
# analysis is about. With the subset the districts sit higher and the
# differences between them are not diluted. The narrower the subset, the
# stronger both effects: with 10 loci the He is higher than with 30, and it
# rests on 10 numbers per district-year, so check n_loci_top in the printout
# below before trusting a district-year's value.
#
# The subset cannot bias the comparison between districts, because the loci
# are ranked on their median He across ALL populations, never within one.
# "2a. He calculation.R" does that ranking and saves the list.
#
# meanHe_all is kept beside it, over the 158 loci that worked in both years,
# as the sensitivity: the two rank the districts the same way (Spearman 0.96
# to 0.99, no district moving more than one place), so any analysis can be
# repeated on it.
# n_top must be the same number as n_top_choice in "2a. He calculation.R",
# because that script names the file after it. It is written here rather than
# buried in a file name so that changing the headline is one line in each
# script and the mismatch is caught instead of guessed.
n_top  <- 10                   # Helena, 7/12/2026 (was 30)
he_set <- "top"                # "top" or "all"; this chooses the headline

top_file <- file.path(directory, paste0("targets_top", n_top, "_diverse.rds"))

if (!file.exists(top_file)) {
  # which lists DO exist, so a mismatch says what to do rather than only
  # that something is missing
  have <- list.files(directory, pattern = "^targets_top\\d+_diverse\\.rds$")
  stop(basename(top_file), " not found. Set n_top here to the same number as ",
       "n_top_choice in '2a. He calculation.R' and run that script first. ",
       if (length(have) > 0)
         paste0("Lists that do exist: ", paste(have, collapse = ", "), ".")
       else "No list of top loci exists yet.")
}

top_targets <- readRDS(top_file)

cat("\nLoci for the headline He:", length(top_targets),
    " loci for the sensitivity:", length(good_targets), "\n")

He_district <- He_all %>%
  filter(!is.na(target), !is.na(post_stat_med)) %>%
  group_by(year, district) %>%
  summarise(
    meanHe_top   = mean(post_stat_med[target %in% top_targets]),
    n_loci_top   = sum(target %in% top_targets),
    meanHe_all   = mean(post_stat_med[target %in% good_targets]),
    n_loci_all   = sum(target %in% good_targets),
    .groups = "drop"
  ) %>%
  # meanHe is the one every later script uses, so which set it is comes from
  # he_set above and nowhere else
  mutate(meanHe = if (he_set == "top") meanHe_top else meanHe_all,
         n_loci = if (he_set == "top") n_loci_top else n_loci_all)

# checks
cat("\nHe per district-year, both locus sets (meanHe is the", he_set,
    "one):\n")
He_district %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf, width = Inf)

cat("\nDifference the locus set makes (top", n_top, "minus all):\n")
He_district %>%
  summarise(mean_difference = mean(meanHe_top - meanHe_all),
            max_difference  = max(abs(meanHe_top - meanHe_all))) %>%
  mutate(across(everything(), ~ round(.x, 3))) %>% print(width = Inf)

sum(is.na(He_all$post_stat_med))   # loci with no He estimate


# 6. Read the allele tables ---------------------------------------
# 2022 is one combined file. For 2023 the per-district tables that were fed to
# MOIRE have been requested and are not here yet, so that year is read only
# if the file exists. The allele table is needed for the naive COI (script 3)
# and for counting loci per sample; nothing else below uses it.
#
# The allele table is comma-separated despite the .txt extension.

allele_file_2022 <- file.path(directory, "ANC2022_AllRuns_allele_data.txt")
allele_file_2023 <- file.path(directory, "ANC2023_AllRuns_allele_data.txt")

ANC22_allele_tables <- read_csv(allele_file_2022) %>% mutate(year = 2022L)

if (file.exists(allele_file_2023)) {
  # The 2023 table is TAB separated and uses other column names:
  #   sample_name  target_name  asv  pseudocigar_unmasked  asv_masked
  #   pseudocigar_masked  reads  pool  Run
  # They are renamed to the 2022 ones, so that script 3 does not have to know
  # which year it is reading. One row per allele in both, which is what the
  # naive COI counts.
  #
  # AND THE SAMPLE NAME IS WRITTEN DIFFERENTLY AGAIN. Here it is N1910310-5:
  # an N in front, and the NIDA's decimal written as a hyphen. MOIRE calls the
  # same sample 1910310.5. So the N comes off and the hyphen becomes a point,
  # or the join below silently matches nothing.
  ANC23_allele_tables <- read_tsv(allele_file_2023, show_col_types = FALSE) %>%
    rename(SampleID = sample_name, Locus = target_name, Reads = reads) %>%
    mutate(year = 2023L,
           SampleID_file = SampleID,
           SampleID = SampleID_file %>%
             str_remove("^N") %>%
             str_replace("-", "."))
} else {
  message("No 2023 allele table at ", allele_file_2023,
          ". Only 2022 goes into the allele-level file. ",
          "The eCOI, He and polyclonal calls below do not need it.")
  ANC23_allele_tables <- NULL
}

allele_tables <- bind_rows(ANC22_allele_tables, ANC23_allele_tables)

# checks
allele_tables %>% group_by(year) %>%
  summarise(rows = n(), samples = n_distinct(SampleID))

# does the renaming line up with the MOIRE ids? This is the check that catches
# a sample name written in yet another format. Names that do not match are
# printed: the controls and the non-ANC samples are expected to be among them.
allele_tables %>%
  distinct(year, SampleID) %>%
  mutate(in_moire = SampleID %in% COI_all$SampleID) %>%
  count(year, in_moire)

allele_tables %>%
  distinct(year, SampleID) %>%
  filter(!SampleID %in% COI_all$SampleID) %>%
  print(n = 30)


# 6b. The run of each 2023 sample --------------------------------
# The 2023 allele table has a Run column, which is the proper source for the
# plate number: it comes from the bioinformatics output itself, not from
# parsing a file name. 2023 arrived with Run_number empty, so it is filled in
# here. 2022 already has its own and is left alone.

if (!is.null(ANC23_allele_tables) && "Run" %in% names(ANC23_allele_tables)) {
  
  runs_2023 <- ANC23_allele_tables %>%
    distinct(SampleID, Run) %>%
    # written as "Run5" whether the column holds 5 or "Run5"
    mutate(Run = if_else(str_detect(as.character(Run), "^[0-9]+$"),
                         str_c("Run", Run), as.character(Run)))
  
  # a sample sequenced on two runs would otherwise duplicate the row, so the
  # runs are pasted together instead
  runs_2023 <- runs_2023 %>%
    group_by(SampleID) %>%
    summarise(Run_from_file = str_c(sort(unique(Run)), collapse = ", "),
              .groups = "drop")
  
  cat("\n2023 samples sequenced on more than one run:\n")
  runs_2023 %>% filter(str_detect(Run_from_file, ",")) %>% print(n = Inf)
  
  before <- nrow(metadata_all)
  
  metadata_all <- metadata_all %>%
    left_join(runs_2023, by = "SampleID") %>%
    mutate(Run_number = if_else(is.na(Run_number), Run_from_file,
                                Run_number)) %>%
    select(-Run_from_file)
  
  # checks: no row gained, and the runs of both years now filled
  nrow(metadata_all) == before
  count(metadata_all, year, Run_number) %>% print(n = Inf)
}


# 7. Add eCOI to the allele table ---------------------------------
# inner_join keeps only sample ids present in BOTH tables, which drops the
# sequencing controls and the repeat runs that have no MOIRE estimate.
# Joined by year as well as SampleID, so a sample id that exists in both years
# cannot cross over.

allele_coi <- allele_tables %>%
  inner_join(
    COI_all %>% select(year, SampleID, post_effective_coi_med, prob_polyclonal,
                       any_of(moire_extra)),
    by = c("year", "SampleID")
  )

# checks: the join must not change the number of rows (one eCOI per sample,
# so nothing should be duplicated), and the study samples should survive.
nrow(allele_tables)
nrow(allele_coi)
n_distinct(allele_coi$SampleID)
sum(is.na(allele_coi$post_effective_coi_med))   # should be 0

# which samples were dropped for having no eCOI. A whole district in here
# means the district names of that year did not parse.
allele_tables %>%
  anti_join(COI_all, by = c("year", "SampleID")) %>%
  distinct(year, SampleID) %>%
  count(year)

# saved so that script 3 can run on its own
saveRDS(allele_coi, file.path(directory, "ANC_allele_coi.rds"))


# 8. Add eCOI to the metadata -------------------------------------
# One row per sample, which is the level the sample-level analyses need.
# left_join here, not inner_join: we want to KEEP every metadata record and
# see an NA if a sample has no eCOI, rather than lose it without noticing.

# The key is `year` plus SampleID. Section 2b showed that the collection year
# and the sequencing batch are the same thing in this data, so one column does
# both jobs: it says which MOIRE folder the estimate came from, and it is the
# year the results are reported by.

ANC_merged <- metadata_all %>%
  left_join(
    COI_all %>% select(year, SampleID, post_effective_coi_med, prob_polyclonal,
                       any_of(moire_extra)),
    by = c("year", "SampleID")
  )

# checks. nrow must be identical: left_join never loses a woman. The number
# with no eCOI is 0 while MOIRE has been run on everything, but it will NOT be
# 0 once MOIRE is re-run with the contaminated plates left out: those women
# stay in the database with an NA eCOI, which is the point of the left_join.
# An NA here means "not estimated", never "monoclonal".
nrow(metadata_all)
nrow(ANC_merged)                                   # must be identical
sum(is.na(ANC_merged$post_effective_coi_med))      # samples with no eCOI
ANC_merged %>% filter(is.na(post_effective_coi_med)) %>%
  count(year, district)


# 9. Add mean He per district -------------------------------------
# He is a population-level metric, so the same value is attached to every
# sample of a district. Joined by district AND year, not by sample.
#
# One thing to keep in mind if a future batch ever mixes collection years:
# meanHe comes out of MOIRE, which was run on one allele file per district per
# batch, so a He per district-collection-year would not exist in these files
# and could not be made by regrouping. Section 2b checks for exactly that and
# stops the script if it happens. Everything else (eCOI, polyclonal) is per
# sample and regroups freely.

ANC_merged <- ANC_merged %>%
  left_join(He_district %>% select(year, district, meanHe, n_loci,
                                   meanHe_top, meanHe_all),
            by = c("year", "district"))

# checks. Same as above: 0 while every district has He in both years, but a
# district whose samples all came off an excluded plate will have no He and
# its women will carry NA. That is correct behaviour, not a failed join.
sum(is.na(ANC_merged$meanHe))
ANC_merged %>% count(year, district, meanHe) %>% print(n = Inf)


# 9b. % of related pairs per district-year ------------------------
# From "2b. relatedness.R" (Dcifer). pct_related is the percentage of
# infection pairs of that district-year with a relatedness of at least
# 12.5%, which is the cut-off bioinformatics recommended; pct_related_25 is
# the same thing at 25% and is kept as the sensitivity. n_pairs_ibd says how
# many pairs the figure rests on.
#
# Joined by district AND year, like meanHe: it is a population-level number,
# so every woman of a district-year carries the same value, and a
# district-year with no Dcifer run gets NA, which means not estimated and
# never zero.
#
# ORDER: "2b. relatedness.R" runs BEFORE this script and reads nothing that
# this script writes, so both of its files already exist by the time we get
# here and the chain runs once, top to bottom. The file.exists() guard is
# kept only so the script still runs if the Dcifer output is missing
# altogether.

ibd_file <- file.path(directory, "IBD_district_year.rds")

# THE JOIN KEY. This is where the relatedness columns came out NA: the IBD
# side was cleaned (squished and title-cased) and the database side was not,
# so "Chemba" never met "CHEMBA". Both sides now go through the SAME function,
# into a temporary key column that is dropped again afterwards, and the keys
# that exist on only one side are printed before anything is joined.
norm_district <- function(x) str_squish(str_to_title(x))

if (file.exists(ibd_file)) {
  ibd_dy <- readRDS(ibd_file) %>%
    mutate(district_key = norm_district(district),
           year         = as.integer(year)) %>%
    filter(!is.na(year)) %>%
    select(district_key, year, pct_related, pct_related_25, n_pairs_ibd)
  
  ANC_merged <- ANC_merged %>%
    mutate(district_key = norm_district(district),
           year         = as.integer(year))
  
  # what the two sides actually hold, before the join
  cat("\nDistrict-years in IBD_district_year.rds:",
      nrow(distinct(ibd_dy, district_key, year)), "\n")
  cat("District-years in the database:",
      nrow(distinct(ANC_merged, district_key, year)), "\n")
  
  key_ibd <- paste(ibd_dy$district_key, ibd_dy$year)
  key_anc <- paste(ANC_merged$district_key, ANC_merged$year)
  
  cat("\nIn the IBD file but not in the database (no women, or dropped by",
      "the minimum sample size below):\n")
  print(sort(unique(setdiff(key_ibd, key_anc))))
  
  cat("\nIn the database but with no Dcifer run (these women get NA, which",
      "means not estimated and never zero):\n")
  print(sort(unique(setdiff(key_anc, key_ibd))))
  
  n_before <- nrow(ANC_merged)
  
  ANC_merged <- ANC_merged %>%
    # dropped first, so re-running this script replaces the columns instead
    # of duplicating them as .x / .y
    select(-any_of(c("pct_related", "pct_related_25", "n_pairs_ibd"))) %>%
    left_join(ibd_dy, by = c("district_key", "year"))
  
  stopifnot(nrow(ANC_merged) == n_before)
  
  n_with <- sum(!is.na(ANC_merged$pct_related))
  
  cat("\nWomen with a relatedness value:", n_with, "of", nrow(ANC_merged),
      "\n")
  
  if (n_with == 0)
    message("No woman got a relatedness value. The two lists of keys printed ",
            "above do not overlap at all: compare the district spellings and ",
            "the years in them before going further. Nothing else in this ",
            "script can fix that.")
  
  cat("\nThe relatedness attached to each district-year:\n")
  ANC_merged %>%
    count(year, district, pct_related, pct_related_25, n_pairs_ibd) %>%
    print(n = Inf, width = Inf)
  
  ANC_merged <- ANC_merged %>% select(-district_key)
  
} else {
  message("IBD_district_year.rds not found: run '2b. relatedness.R' first. ",
          "The district-year columns are created empty so the rest of this ",
          "script still works.")
  ANC_merged <- ANC_merged %>%
    mutate(pct_related = NA_real_, pct_related_25 = NA_real_,
           n_pairs_ibd = NA_integer_)
}


# 9b2. The per-woman relatedness values ---------------------------
# Also from "2b. relatedness.R": how related each WOMAN is to the others of
# her district-year (her mean and maximum relatedness, and the percentage of
# her comparisons that are related at each cut-off). The district-year
# percentages above are a population-level number; these are per woman.
#
# Joined by the sequencing id, with the 7-digit NIDA as a fallback, the two
# routes counted and the better one used, exactly as the keys are handled in
# "0a. metadata prep 2022.R". A woman with no Dcifer data gets NA, which
# means not estimated and never zero.

ibd_sample_file <- file.path(directory, "IBD_per_sample.rds")

if (file.exists(ibd_sample_file)) {
  nida7_of <- function(x) str_extract(str_remove(as.character(x), "^N"),
                                      "^\\d{7}")
  
  ibd_ps <- readRDS(ibd_sample_file) %>%
    mutate(nida7 = nida7_of(ibd_sample_id)) %>%
    select(-any_of(c("district", "year")))   # both come from the database
  
  # The join below is on the sample id alone, so the id has to identify one
  # woman and one year. The 2022 ids are sequencing names (1936109_3_S33_L001)
  # and the 2023 ids are NIDAs (1910289.4), so they cannot collide, but if a
  # future run ever repeats an id in both years the join would silently give
  # her two rows. Checked rather than assumed.
  dup_ibd <- ibd_ps %>% count(ibd_sample_id) %>% filter(n > 1)
  if (nrow(dup_ibd) > 0) {
    print(dup_ibd)
    stop("A Dcifer sample id appears more than once in IBD_per_sample.rds, ",
         "so it does not identify one woman and the join below would ",
         "duplicate her rows.")
  }
  
  anc_keyed <- ANC_merged %>% mutate(nida7 = nida7_of(SampleID))
  
  n_by_id    <- sum(ibd_ps$ibd_sample_id %in% ANC_merged$SampleID)
  n_by_nida7 <- sum(ibd_ps$nida7 %in% anc_keyed$nida7, na.rm = TRUE)
  
  cat("\nWomen in the Dcifer output:", nrow(ibd_ps), "\n")
  cat("Matching the database on SampleID:", n_by_id, "\n")
  cat("Matching the database on the 7-digit NIDA:", n_by_nida7, "\n")
  cat("Dcifer sample ids, first 5:\n");  print(head(ibd_ps$ibd_sample_id, 5))
  cat("Database SampleIDs, first 5:\n"); print(head(ANC_merged$SampleID, 5))
  
  if (n_by_id == 0 && n_by_nida7 == 0)
    message("No Dcifer sample matches the database on either key. Compare ",
            "the two lists of ids printed above: the per-woman relatedness ",
            "columns will all be NA until the same key exists on both sides.")
  
  n_before <- nrow(ANC_merged)
  ibd_cols <- setdiff(names(ibd_ps), c("ibd_sample_id", "nida7"))
  
  ANC_merged <- ANC_merged %>%
    select(-any_of(ibd_cols)) %>%
    mutate(nida7 = nida7_of(SampleID))
  
  ANC_merged <- if (n_by_id >= n_by_nida7) {
    ANC_merged %>%
      left_join(ibd_ps %>% select(-nida7),
                by = c("SampleID" = "ibd_sample_id"))
  } else {
    ANC_merged %>%
      left_join(ibd_ps %>% select(-ibd_sample_id), by = "nida7")
  }
  
  stopifnot(nrow(ANC_merged) == n_before)
  
  cat("\nJoined on:", if (n_by_id >= n_by_nida7) "SampleID" else
    "the 7-digit NIDA", "\n")
  cat("Women with a per-woman relatedness value:",
      sum(!is.na(ANC_merged$degree_pct)), "of", nrow(ANC_merged), "\n")
  
  ANC_merged <- ANC_merged %>% select(-nida7)
  
} else {
  message("IBD_per_sample.rds not found: run '2b. relatedness.R' first. ",
          "The per-woman relatedness columns are simply absent.")
}



# 9b3. Only the genotyped women go into the database --------------
# This is an analysis of genetic data, so a woman with no genotypes has no
# place in it: she has no He, no eCOI, no polyclonality and no relatedness,
# and she would only sit in the denominator of every genetic summary making
# it look as if those metrics rested on more women than they do.
#
# In 2022 she exists because the base table, ANC2022_metadata.txt, lists
# every sample SENT for sequencing, 487 of them, and only 310 produced MOIRE
# output. In 2023 she does not exist at all, because that base table IS the
# MOIRE output. Removing her here therefore also makes the two years mean the
# same thing, which they do not in the unfiltered table.
#
# Nothing disappears quietly. Every woman, genotyped or not, has just been
# saved to ANC_merged_all.rds below, and the removed women are counted per
# district-year first.
#
# Genotyped is defined by having a MOIRE eCOI. The diagnostic script
# "diagnostics/check who has genomic data.R" verified that the MOIRE and
# Dcifer outputs cover exactly the same 741 women, so this one column is the
# whole of it: there is no woman with one and not the other.

# the completely unfiltered database, before anything is removed, so both
# filters below can always be audited or undone
saveRDS(ANC_merged, file.path(directory, "ANC_merged_all.rds"))

ANC_merged <- ANC_merged %>% mutate(genotyped = !is.na(post_effective_coi_med))

cat("\nGenotyped women per year (what goes into the database):\n")
ANC_merged %>%
  group_by(year) %>%
  summarise(n_women = n(), n_genotyped = sum(genotyped), .groups = "drop") %>%
  mutate(pct = round(100 * n_genotyped / n_women, 1)) %>%
  print(width = Inf)

dropped_women <- ANC_merged %>%
  filter(!genotyped) %>%
  count(province, district, year, name = "n_not_genotyped")

cat("\nWomen with no genotypes, REMOVED, per district-year:\n")
print(dropped_women, n = Inf)
cat("\nTotal removed:", sum(dropped_women$n_not_genotyped), "of",
    nrow(ANC_merged), "\n")

write_csv(dropped_women, file.path(directory, "women_not_genotyped.csv"))

ANC_merged <- ANC_merged %>% filter(genotyped) %>% select(-genotyped)

cat("\nWomen in the database now:", nrow(ANC_merged), "\n")

# from here on every row has genomic data, so the row count of a
# district-year IS its number of genotyped women and the rule below counts
# the right thing
stopifnot(all(!is.na(ANC_merged$post_effective_coi_med)))


# 9c. Minimum number of women per district-year -------------------
# A district-year with fewer than min_women genotyped infections is not a
# sample of that district-year: its He, its % polyclonal and its % related
# pairs are not estimates, and its women cannot be weighed against a
# district-year of eighty. So the whole district-year is removed here, ONCE,
# and every downstream script inherits the rule instead of re-stating it.
#
# Every row here is a genotyped woman (section 9b3), so n_district_year is
# the number of genotyped women and the rule counts what it is meant to.
#
# Nothing disappears quietly. The removed district-years are printed and
# written to district_years_dropped.csv, and ANC_merged_all.rds, saved in
# 9b3, still holds every woman, so the filter can be audited or undone.

min_women <- 25

ANC_merged <- ANC_merged %>%
  group_by(year, district) %>%
  mutate(n_district_year = n()) %>%
  ungroup()

dropped_dy <- ANC_merged %>%
  filter(n_district_year < min_women) %>%
  count(province, district, year, n_district_year)

cat("\nDistrict-years with fewer than", min_women, "women, REMOVED:\n")
print(dropped_dy, n = Inf)
cat("\nWomen removed:", sum(dropped_dy$n), "of", nrow(ANC_merged), "\n")


write_csv(dropped_dy, file.path(directory, "district_years_dropped.csv"))

ANC_merged <- ANC_merged %>% filter(n_district_year >= min_women)

cat("\nAfter the filter:\n")
count(ANC_merged, year) %>% print()
ANC_merged %>% distinct(year, district, n_district_year) %>%
  arrange(district, year) %>% print(n = Inf)


# 10. Polyclonal infection ---------------------------------------
# MOIRE gives prob_polyclonal, the posterior probability that the infection
# has more than one strain. Dichotomised at 0.5. A sample with no estimate
# stays NA: it is unknown, not monoclonal.

ANC_merged <- ANC_merged %>%
  mutate(polyclonal_infection = if_else(prob_polyclonal > 0.5, "Yes", "No"))

# checks, by COLLECTION year: this is the unit the paper reports
count(ANC_merged, year, polyclonal_infection)
ANC_merged %>% count(year, district, polyclonal_infection) %>%
  print(n = Inf)

# district summary by collection year, with n so that a district-year with
# too few women is visible before anything is compared. Magude 2023 and Guro
# 2022 came out at n = 6, which is a sample size, not biology.
district_year <- ANC_merged %>%
  group_by(year, district) %>%
  summarise(
    n            = n(),
    median_eCOI  = median(post_effective_coi_med, na.rm = TRUE),
    pct_poly     = 100 * mean(polyclonal_infection == "Yes", na.rm = TRUE),
    meanHe       = first(meanHe),
    .groups = "drop"
  ) %>%
  arrange(district, year)

print(district_year, n = Inf)

# districts present in only one collection year have no pair and cannot go
# into a between-year comparison
district_year %>%
  count(district) %>%
  filter(n < 2) %>%
  print(n = Inf)

# how many samples sit close to the cut-off, where the call is arbitrary
ANC_merged %>%
  group_by(year) %>%
  summarise(borderline = sum(between(prob_polyclonal, 0.4, 0.6), na.rm = TRUE))


# 11. Save -------------------------------------------------------
# rds keeps column types exactly as they are; csv is for sharing. One file
# with every year in it, and one per year so the scripts that still expect a
# single year keep working.

# ANC_merged is the database: it holds every year, and the name says so by
# not naming a year at all. The per-year files below are the ones that carry
# a year in the name, because those are the ones that hold only one.
years_present <- sort(unique(ANC_merged$year))

cat("\nYears in ANC_merged:", str_c(years_present, collapse = ", "), "\n")

saveRDS(ANC_merged, file.path(directory, "ANC_merged.rds"))
write_csv(ANC_merged, file.path(directory, "ANC_merged.csv"))

# One file per year, named after the year it holds: ANC_merged_2022, not
# ANC22_merged. Written with a loop so that the set of files always matches
# the years in the data, and so a year can never get an rds without a csv.
for (y in years_present) {
  one_year <- ANC_merged %>% filter(year == y)
  cat("Saved ANC_merged_", y, ": ", nrow(one_year), " women\n", sep = "")
  saveRDS(one_year,   file.path(directory, str_c("ANC_merged_", y, ".rds")))
  write_csv(one_year, file.path(directory, str_c("ANC_merged_", y, ".csv")))
}
