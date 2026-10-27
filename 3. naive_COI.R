# Naive COI, ANC 2022
# Adapted from Gloria Matambisso's "Genomic analysis" script (2026-10-20).
# Same logic; only the directory and the data objects are changed, so it runs
# on the tables built in 01_leer_ANC2022.R instead of intermediate csv files.

library(tidyverse)
library(gridExtra)


# 1. Directory and input data -------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

# This script runs on its own: it reads what 01_leer_ANC2022.R saved, so the
# only requirement is that 01 has been run at some point, not in this session.
#   ANC22_allele_coi : allele table joined to the MOIRE output (sample x locus x allele)
#   ANC22_merged     : one row per sample, metadata + eCOI + meanHe + parasitaemia

ANC22_allele_coi <- readRDS(file.path(directory, "ANC22_allele_coi.rds"))
ANC22_merged     <- readRDS(file.path(directory, "ANC22_merged.rds"))


# 2. Keep diversity targets only ----------------------------------
# MAD4HatTeR has a diversity module and resistance modules. Only the
# diversity targets are validated for COI and diversity work: the resistance
# targets sit in low-complexity regions (homopolymers, tandem repeats) and
# produce more false positives. Diversity targets are the ones ending in -1A.

alleles_clean_div <- ANC22_allele_coi %>%
  filter(str_detect(Locus, "-1A$"))

# how much was dropped
n_distinct(ANC22_allele_coi$Locus)
n_distinct(alleles_clean_div$Locus)


# 3. Calculate naive COI ------------------------------------------
# Per sample and locus: number of alleles (n) and total reads.
# Then per sample: naive COI as the 98th percentile of n across loci (not the
# maximum, so one noisy locus does not set the COI), the number of loci with
# at least 100 reads (n100), and total reads.

coi_coverage <- alleles_clean_div %>%
  group_by(SampleID, Locus) %>%
  summarise(n = n(), Reads = sum(Reads), .groups = "drop") %>%
  group_by(SampleID) %>%
  summarise(
    Naive_coi = round(quantile(n, 0.98)),
    n100      = sum(Reads > 100),
    Reads     = sum(Reads)
  )

coi_coverage

write_csv(coi_coverage, file.path(directory, "NAIVE_Coi_2022.csv"))


# 4. Naive COI against sequencing depth ---------------------------
# If COI tracks read depth, depth has to go into the multivariate models as a
# covariate: part of the COI signal would be sequencing, not biology.

g1 <- ggplot(coi_coverage, aes(Reads, Naive_coi)) +
  geom_point(size = 1.2, colour = "#0C4A6E", alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, colour = "#C2410C") +
  scale_x_log10() +
  labs(x = "Total reads (log10 scale)", y = "Naive COI") +
  theme_minimal()

g1

model_log <- lm(Naive_coi ~ log10(Reads), data = coi_coverage)
summary(model_log)
coef(model_log)

# depth against the number of well-covered loci
g2 <- ggplot(coi_coverage, aes(Reads, n100)) +
  geom_point(size = 1.2, colour = "#0C4A6E", alpha = 0.7) +
  scale_x_log10() +
  labs(x = "Total reads (log10 scale)", y = "Loci with >100 reads") +
  theme_minimal()

grid.arrange(grobs = list(g1, g2), nrow = 2, ncol = 1)


# 5. Merge with the metadata --------------------------------------
# left_join on ANC22_merged, so every study sample is kept and a sample with
# no naive COI shows up as NA instead of disappearing.

ANC22_merged <- ANC22_merged %>%
  left_join(coi_coverage, by = "SampleID") %>%
  # the metadata file came with its own COI column of unknown origin. Renamed
  # so nobody picks it up by mistake instead of Naive_coi or the MOIRE eCOI.
  rename(COI_metadata = COI)

# checks
nrow(ANC22_merged)                        # still 487
sum(is.na(ANC22_merged$Naive_coi))
names(ANC22_merged)

# output of this script, input of 04_incidence.R
saveRDS(ANC22_merged, file.path(directory, "ANC22_coi.rds"))
write_csv(ANC22_merged, file.path(directory, "ANC22_coi.csv"))


# 6. Naive COI by province ----------------------------------------

ANC22_merged %>%
  group_by(province) %>%
  summarise(
    n    = sum(!is.na(Naive_coi)),
    mean = mean(Naive_coi, na.rm = TRUE),
    sd   = sd(Naive_coi, na.rm = TRUE)
  )

summary(aov(Naive_coi ~ province, data = ANC22_merged))


# 7. Naive COI against MOIRE eCOI ---------------------------------
# Two estimates of the same quantity. They should agree broadly; where they do
# not is where the statistical model is doing work the naive count cannot.

ggplot(ANC22_merged, aes(Naive_coi, post_effective_coi_med)) +
  geom_point(size = 1.2, colour = "#0C4A6E", alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, colour = "#94A3B8", linetype = "dashed") +
  labs(x = "Naive COI", y = "MOIRE effective COI (median)") +
  theme_minimal()

cor.test(ANC22_merged$Naive_coi, ANC22_merged$post_effective_coi_med,
         method = "spearman")


# 8. Is the metadata "COI" column the same as our naive COI? ------
# COI came with ANC2022_metadata.txt and nobody knows how it was produced.

ANC22_merged %>%
  summarise(
    n_compared = sum(!is.na(COI_metadata) & !is.na(Naive_coi)),
    n_equal    = sum(COI_metadata == Naive_coi, na.rm = TRUE),
    pct_equal  = round(100 * mean(COI_metadata == Naive_coi, na.rm = TRUE), 1),
    max_diff   = max(abs(COI_metadata - Naive_coi), na.rm = TRUE)
  )

# where they disagree
ANC22_merged %>%
  filter(COI_metadata != Naive_coi) %>%
  select(SampleID, district, COI_metadata, Naive_coi,
         post_effective_coi_med, Reads) %>%
  arrange(desc(abs(COI_metadata - Naive_coi)))

ggplot(ANC22_merged, aes(Naive_coi, COI_metadata)) +
  geom_count(colour = "#0C4A6E", alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, colour = "#94A3B8", linetype = "dashed") +
  labs(x = "Naive COI (this script)", y = "COI (from the metadata file)") +
  theme_minimal()