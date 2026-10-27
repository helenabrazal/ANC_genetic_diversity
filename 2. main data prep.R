# Script to merge all bioinformatics and epi outcomes into 1 database for ANC genomic data

library(tidyverse)


# 1. Directory ----------------------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"
moire_dir <- file.path(directory, "Moire_output")


# 2. Read files ---------------------------------------------------
# The allele table is comma-separated despite the .txt extension.
# MOIRE outputs are tab-separated, one file per district.

# metadata 2022, already cleaned and completed by 00_metadata_prep.R:
# one row per sequenced sample, with year, season, gravidity, ANC prevalence
# and parasitaemia resolved there. Run 00 first.
ANC22_metadata <- readRDS(file.path(directory, "ANC22_metadata_clean.rds"))

# allele tables 2022
ANC22_allele_tables <- read_csv(file.path(directory, "ANC2022_AllRuns_allele_data.txt"))

# MOIRE eCOI, all districts (one row per sample).
# read_tsv takes the whole vector of file paths at once and stacks them;
# id = "file" keeps the path of each one, which is where the district name is.
coi_files <- list.files(moire_dir, pattern = "COI_Results.txt$", full.names = TRUE)

COI_all <- read_tsv(coi_files, id = "file") %>%
  mutate(
    # "allele_table_Chemba_filtered_COI_Results.txt" -> "Chemba"
    district = basename(file) %>%
      str_remove("^allele_table_") %>%
      str_remove("_filtered_COI_Results.txt$"),
    # MOIRE writes the sample id with a ".0" stuck on the end:
    #   MOIRE COI file : 1936109_3_S33_L001.0
    #   allele table   : 1936109_3_S33_L001
    #   metadata       : 1936109_3_S33_L001
    # Same sample, but for R these are different strings, so without removing
    # the suffix a join on sample id matches NOTHING and fails silently.
    # sample_id is kept as it was; the cleaned id goes in a new column whose
    # name matches the other two files.
    SampleID = str_remove(sample_id, "\\.0$")
  )

# MOIRE He, all districts (one row per LOCUS, not per sample).
# There is no sample id in these files: He is a population-level statistic,
# so it cannot be joined by sample and gets averaged per district below.
he_files <- list.files(moire_dir, pattern = "He_Results.txt$", full.names = TRUE)

He_all <- read_tsv(he_files, id = "file") %>%
  mutate(district = basename(file) %>%
           str_remove("^allele_table_") %>%
           str_remove("_filtered_He_Results.txt$"))


# 3. Mean He per district -----------------------------------------
# One value per district, averaging post_stat_med over all loci. n_loci is
# how many loci went into each mean: a district with far fewer loci than the
# others has a mean that is not comparable.

He_district <- He_all %>%
  group_by(district) %>%
  summarise(
    meanHe = mean(post_stat_med, na.rm = TRUE),
    n_loci = sum(!is.na(post_stat_med))
  )

# checks
He_district
sum(is.na(He_all$post_stat_med))   # loci with no He estimate


# 4. Add eCOI to the allele table ---------------------------------
# inner_join keeps only sample ids present in BOTH tables, which drops the
# sequencing controls and the repeat runs that have no MOIRE estimate.

ANC22_allele_coi <- ANC22_allele_tables %>%
  inner_join(
    COI_all %>% select(SampleID, post_effective_coi_med, prob_polyclonal),
    by = "SampleID"
  )

# checks: the join must not change the number of rows (one eCOI per sample,
# so nothing should be duplicated), and all 487 study samples should survive.
nrow(ANC22_allele_tables)
nrow(ANC22_allele_coi)
n_distinct(ANC22_allele_coi$SampleID)
sum(is.na(ANC22_allele_coi$post_effective_coi_med))   # should be 0

# saved so that script 03 can run on its own
saveRDS(ANC22_allele_coi, file.path(directory, "ANC22_allele_coi.rds"))


# 5. Add eCOI to the metadata -------------------------------------
# One row per sample, which is the level the sample-level analyses need.
# left_join here, not inner_join: we want to KEEP every metadata record and
# see an NA if a sample has no eCOI, rather than lose it without noticing.

ANC22_merged <- ANC22_metadata %>%
  left_join(
    COI_all %>% select(SampleID, post_effective_coi_med, prob_polyclonal),
    by = "SampleID"
  )

# checks
nrow(ANC22_metadata)
nrow(ANC22_merged)                                 # must be identical
sum(is.na(ANC22_merged$post_effective_coi_med))    # samples with no eCOI
ANC22_merged %>% filter(is.na(post_effective_coi_med)) %>% count(district)


# 6. Add mean He per district -------------------------------------
# He is a population-level metric, so the same value is attached to every
# sample of a district. Joined by district, not by sample.

ANC22_merged <- ANC22_merged %>%
  left_join(He_district %>% select(district, meanHe), by = "district")

# checks
sum(is.na(ANC22_merged$meanHe))                    # should be 0
ANC22_merged %>% count(district, meanHe)           # one meanHe per district


# 7. Polyclonal infection ----------------------------------------
# MOIRE gives prob_polyclonal, the posterior probability that the infection
# has more than one strain. Dichotomised at 0.5. A sample with no estimate
# stays NA: it is unknown, not monoclonal.

ANC22_merged <- ANC22_merged %>%
  mutate(polyclonal_infection = if_else(prob_polyclonal > 0.5, "Yes", "No"))

# checks
count(ANC22_merged, polyclonal_infection)
ANC22_merged %>% count(district, polyclonal_infection)

# how many samples sit close to the cut-off, where the call is arbitrary
ANC22_merged %>%
  summarise(borderline = sum(between(prob_polyclonal, 0.4, 0.6), na.rm = TRUE))


# 8. Save --------------------------------------------------------
# rds keeps column types exactly as they are; csv is for sharing.

saveRDS(ANC22_merged, file.path(directory, "ANC22_merged.rds"))
write_csv(ANC22_merged, file.path(directory, "ANC22_merged.csv"))
