# Naive COI, ANC 2022 and 2023
# Adapted from Gloria Matambisso's "Genomic analysis" script (2026-10-20).
# Same logic as before; what changed is that it now reads the compiled files
# from "2. main data prep.R" and does everything by `year`, the year the
# sample was collected, so 2022 and 2023 are computed separately and compared
# side by side instead of one at a time. There is only one year column: script
# 2 checked that the collection year and the sequencing batch never disagree.

library(tidyverse)
library(gridExtra)


# 1. Directory and input data -------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

# This script runs on its own: it reads what "2. main data prep.R" saved, so
# the only requirement is that script 2 has been run at some point, not in
# this session.
#   ANC_allele_coi : allele table joined to the MOIRE output
#                    (year x sample x locus x allele)
#   ANC_merged     : one row per sample, metadata + eCOI + meanHe + parasitaemia

ANC_allele_coi <- readRDS(file.path(directory, "ANC_allele_coi.rds"))
ANC_merged     <- readRDS(file.path(directory, "ANC_merged.rds"))

# what we have per year before anything is filtered
ANC_allele_coi %>%
  group_by(year) %>%
  summarise(rows = n(), samples = n_distinct(SampleID),
            loci = n_distinct(Locus))

count(ANC_merged, year)


# 2. Keep diversity targets only ----------------------------------
# MAD4HatTeR has a diversity module and resistance modules. Only the
# diversity targets are validated for COI and diversity work: the resistance
# targets sit in low-complexity regions (homopolymers, tandem repeats) and
# produce more false positives. Diversity targets are the ones ending in -1A.

# THE TWO YEARS NAME THE TARGETS DIFFERENTLY, so one rule cannot serve both:
#   2022: D1.1-1A style names, where the diversity targets end in -1A
#   2023: genomic coordinates, Pf3D7_01_v3-0145420-0145630, with no -1A at all
# Applying the -1A rule to 2023 removes every single row of that year, which
# is what emptied the table before.
#
# What 2023 does have is the `pool` column, where the diversity module is
# D1.1. So: use the pool when it is there, and fall back to the -1A rule when
# it is not. str_detect, not ==, because a target can belong to two pools and
# then the value reads "D1.1,R1.2".

alleles_clean_div <- ANC_allele_coi %>%
  mutate(is_diversity = if ("pool" %in% names(ANC_allele_coi))
    if_else(!is.na(pool), str_detect(pool, "D1\\.1"),
            str_detect(Locus, "-1A$"))
    else str_detect(Locus, "-1A$")) %>%
  filter(is_diversity)

# this must not be empty for either year
count(alleles_clean_div, year)

# how much was dropped, by year. The two years must keep a similar number of
# loci: if 2023 keeps far fewer, its target names are written differently and
# the filter is silently throwing away real data.
ANC_allele_coi %>%
  group_by(year) %>%
  summarise(loci_all = n_distinct(Locus))

alleles_clean_div %>%
  group_by(year) %>%
  summarise(loci_diversity = n_distinct(Locus))

# the 2023 table also has a `pool` column, where the diversity module is
# D1.1. If it is there, this is the same filter said more directly, and a
# disagreement with the -1A rule is worth knowing about.
if ("pool" %in% names(ANC_allele_coi)) {
  ANC_allele_coi %>%
    filter(!is.na(pool)) %>%
    mutate(ends_1A = str_detect(Locus, "-1A$")) %>%
    count(year, pool, ends_1A) %>%
    print(n = Inf)
}


# 3. Calculate naive COI ------------------------------------------
# Per sample and locus: number of alleles (n) and total reads.
# Then per sample: naive COI as the 98th percentile of n across loci (not the
# maximum, so one noisy locus does not set the COI), the number of loci with
# at least 100 reads (n100), and total reads.
#
# The year is carried through every group_by, so a sample id that existed in
# both years could never be mixed up.

coi_coverage <- alleles_clean_div %>%
  group_by(year, SampleID, Locus) %>%
  summarise(n = n(), Reads = sum(Reads), .groups = "drop") %>%
  group_by(year, SampleID) %>%
  summarise(
    Naive_coi = round(quantile(n, 0.98)),
    n100      = sum(Reads > 100),
    Reads     = sum(Reads),
    .groups   = "drop"
  )

coi_coverage

# naive COI and coverage side by side, which is the first thing to look at:
# a year with fewer well-covered loci will have a lower naive COI for
# sequencing reasons, not biological ones
coi_coverage %>%
  group_by(year) %>%
  summarise(
    samples   = n(),
    coi_mean  = mean(Naive_coi),
    coi_sd    = sd(Naive_coi),
    n100_med  = median(n100),
    reads_med = median(Reads)
  )

write_csv(coi_coverage, file.path(directory, "NAIVE_Coi_all.csv"))


# 4. Naive COI against sequencing depth ---------------------------
# If COI tracks read depth, depth has to go into the multivariate models as a
# covariate: part of the COI signal would be sequencing, not biology.
# One panel per year, because the two years were sequenced in different
# batches and their depth is not comparable.

g1 <- ggplot(coi_coverage, aes(Reads, Naive_coi)) +
  geom_point(size = 1.2, colour = "#0C4A6E", alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, colour = "#C2410C") +
  facet_wrap(~ year) +
  scale_x_log10() +
  labs(x = "Total reads (log10 scale)", y = "Naive COI") +
  theme_minimal()

g1

# the interaction asks whether the slope of COI on depth is the same in the
# two years. If it is not, depth cannot be adjusted for with one coefficient.
model_log <- lm(Naive_coi ~ log10(Reads) * factor(year), data = coi_coverage)
summary(model_log)

# and the same model within each year, which is easier to report
coi_coverage %>%
  group_split(year) %>%
  walk(function(d) {
    cat("\nYear:", unique(d$year), "\n")
    print(summary(lm(Naive_coi ~ log10(Reads), data = d))$coefficients)
  })

# depth against the number of well-covered loci
g2 <- ggplot(coi_coverage, aes(Reads, n100)) +
  geom_point(size = 1.2, colour = "#0C4A6E", alpha = 0.7) +
  facet_wrap(~ year) +
  scale_x_log10() +
  labs(x = "Total reads (log10 scale)", y = "Loci with >100 reads") +
  theme_minimal()

grid.arrange(grobs = list(g1, g2), nrow = 2, ncol = 1)


# 5. Merge with the metadata --------------------------------------
# left_join on ANC_merged, so every study sample is kept and a sample with no
# naive COI shows up as NA instead of disappearing.
#
# The key is `year` plus SampleID, and both tables carry it.

ANC_coi <- ANC_merged %>%
  left_join(coi_coverage, by = c("year", "SampleID"))

# the metadata file came with its own COI column of unknown origin, in 2022
# only. Renamed so nobody picks it up by mistake instead of Naive_coi or the
# MOIRE eCOI. any_of() so it does not fail if that column is not there.
ANC_coi <- ANC_coi %>% rename(any_of(c(COI_metadata = "COI")))

# checks
nrow(ANC_merged)
nrow(ANC_coi)                              # must be identical
ANC_coi %>% group_by(year) %>%
  summarise(samples = n(), no_naive_coi = sum(is.na(Naive_coi)))

# which samples have metadata but no naive COI. For 2023 this is expected to
# be 0 now that its allele table has arrived; anything else is worth chasing.
ANC_coi %>% filter(is.na(Naive_coi)) %>% count(year, district)

# output of this script, input of "4. incidence.R"
saveRDS(ANC_coi, file.path(directory, "ANC_coi.rds"))
write_csv(ANC_coi, file.path(directory, "ANC_coi.csv"))

# and per year, so the scripts that still read one year keep working
saveRDS(filter(ANC_coi, year == 2022),
        file.path(directory, "ANC22_coi.rds"))
saveRDS(filter(ANC_coi, year == 2023),
        file.path(directory, "ANC23_coi.rds"))
write_csv(filter(ANC_coi, year == 2022),
          file.path(directory, "ANC22_coi.csv"))


# 6. Naive COI by province and collection year --------------------

ANC_coi %>%
  group_by(year, province) %>%
  summarise(
    n    = sum(!is.na(Naive_coi)),
    mean = mean(Naive_coi, na.rm = TRUE),
    sd   = sd(Naive_coi, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print(n = Inf)

# province and year together. The interaction says whether the differences
# between provinces are the same in both years; without it, a year effect
# could be read as a province effect.
# year as a factor, not a number: with two years it makes no difference, but
# if a third year is ever added a numeric year would be fitted as a straight
# line through them instead of as three groups.
summary(aov(Naive_coi ~ province * factor(year), data = ANC_coi))

# and the plain comparison between years
ANC_coi %>%
  group_by(year) %>%
  summarise(n = sum(!is.na(Naive_coi)),
            mean = mean(Naive_coi, na.rm = TRUE),
            sd = sd(Naive_coi, na.rm = TRUE))

# wilcox.test only works with two groups. There are two years now, but a
# third would make it fail, so the years present are printed first and the
# test only runs when there are exactly two. With more it uses Kruskal-Wallis.
cat("\nCollection years present:\n"); print(table(ANC_coi$year))

if (n_distinct(ANC_coi$year[!is.na(ANC_coi$Naive_coi)]) == 2) {
  print(wilcox.test(Naive_coi ~ year, data = ANC_coi))
} else {
  print(kruskal.test(Naive_coi ~ factor(year), data = ANC_coi))
}


# 6b. Naive COI by run -------------------------------------------
# 2022 comes out HIGHER than 2023 (3.79 against 3.01), and before that is
# called a fall in transmission there is a competing explanation: runs 5 and 6
# of 2022 carry Dd2 / 3D7 contamination. Contamination adds alleles that are
# not in the woman, and extra alleles are exactly what the naive COI counts.
#
# This section DROPS NOTHING. It prints the COI of every run so the plates can
# be compared, and that is all. Which samples go into the analysis is decided
# upstream, by which samples MOIRE was run on, not by a filter buried in here.
# When the new MOIRE output (without the contaminated runs) arrives, point
# script 2 at that folder and run this script again: the comparison is then
# between the two sets of output, with no run ever excluded by code.
#
# How to read it: if runs 5 and 6 sit well above the other 2022 runs, the
# between-year difference is partly contamination. If they sit with the rest,
# the 2022 figure is sound.

ANC_coi %>%
  filter(!is.na(Run_number), !is.na(Naive_coi)) %>%
  group_by(year, Run_number) %>%
  summarise(n = n(),
            coi_mean  = mean(Naive_coi),
            coi_med   = median(Naive_coi),
            coi_sd    = sd(Naive_coi),
            reads_med = median(Reads),
            n100_med  = median(n100),
            .groups = "drop") %>%
  print(n = Inf)

# the same thing as a picture, which makes an outlying plate obvious
ANC_coi %>%
  filter(!is.na(Run_number), !is.na(Naive_coi)) %>%
  ggplot(aes(Run_number, Naive_coi)) +
  geom_boxplot(outlier.size = 0.8) +
  facet_wrap(~ year, scales = "free_x") +
  labs(x = "Sequencing run", y = "Naive COI") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# 6c. The ten samples with no naive COI ---------------------------
# They have a MOIRE estimate but no row left after the diversity filter, which
# means every allele they had was at a resistance locus. That is a coverage
# failure, not a missing value to be ignored, so it is worth seeing their
# depth before deciding what to do with them.

ANC_coi %>%
  filter(is.na(Naive_coi)) %>%
  select(year, SampleID, district, Run_number, post_effective_coi_med) %>%
  print(n = Inf)

# how many alleles they have in the unfiltered table, and at which pools
ANC_allele_coi %>%
  semi_join(ANC_coi %>% filter(is.na(Naive_coi)) %>% select(year, SampleID),
            by = c("year", "SampleID")) %>%
  group_by(year, SampleID) %>%
  summarise(rows = n(), loci = n_distinct(Locus), reads = sum(Reads),
            .groups = "drop") %>%
  print(n = Inf)


# 7. Naive COI against MOIRE eCOI ---------------------------------
# Two estimates of the same quantity. They should agree broadly; where they do
# not is where the statistical model is doing work the naive count cannot.

ggplot(ANC_coi, aes(Naive_coi, post_effective_coi_med)) +
  geom_point(size = 1.2, colour = "#0C4A6E", alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, colour = "#94A3B8", linetype = "dashed") +
  facet_wrap(~ year) +
  labs(x = "Naive COI", y = "MOIRE effective COI (median)") +
  theme_minimal()

# one correlation per year: if they agree in one year and not in the other,
# that is a flag on the year, not on the method
ANC_coi %>%
  group_split(year) %>%
  walk(function(d) {
    cat("\nYear:", unique(d$year), "\n")
    print(cor.test(d$Naive_coi, d$post_effective_coi_med, method = "spearman"))
  })


# 8. Is the metadata "COI" column the same as our naive COI? ------
# COI came with ANC2022_metadata.txt and nobody knows how it was produced.
# It exists for 2022 only, so this section is about that year.

if ("COI_metadata" %in% names(ANC_coi)) {
  
  ANC_coi %>%
    filter(!is.na(COI_metadata)) %>%
    group_by(year) %>%
    summarise(
      n_compared = sum(!is.na(COI_metadata) & !is.na(Naive_coi)),
      n_equal    = sum(COI_metadata == Naive_coi, na.rm = TRUE),
      pct_equal  = round(100 * mean(COI_metadata == Naive_coi, na.rm = TRUE), 1),
      max_diff   = max(abs(COI_metadata - Naive_coi), na.rm = TRUE),
      .groups = "drop"
    )
  
  # where they disagree
  ANC_coi %>%
    filter(!is.na(COI_metadata), COI_metadata != Naive_coi) %>%
    select(year, SampleID, district, COI_metadata, Naive_coi,
           post_effective_coi_med, Reads) %>%
    arrange(desc(abs(COI_metadata - Naive_coi))) %>%
    print(n = 30)
  
  ggplot(filter(ANC_coi, !is.na(COI_metadata)),
         aes(Naive_coi, COI_metadata)) +
    geom_count(colour = "#0C4A6E", alpha = 0.7) +
    geom_abline(slope = 1, intercept = 0, colour = "#94A3B8",
                linetype = "dashed") +
    labs(x = "Naive COI (this script)", y = "COI (from the metadata file)") +
    theme_minimal()
  
} else {
  message("No COI column came with the metadata, so there is nothing to ",
          "compare in section 8.")
}
