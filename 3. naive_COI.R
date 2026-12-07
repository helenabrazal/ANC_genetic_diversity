# Naive COI, ANC 2022 and 2023
# Adapted from Gloria Matambisso's "Genomic analysis" script (2026-10-20).
# Same logic as before; what changed is that it now reads the compiled files
# from "2c. main data prep.R" and does everything by `year`, the year the
# sample was collected, so 2022 and 2023 are computed separately and compared
# side by side instead of one at a time. There is only one year column: 2c
# checked that the collection year and the sequencing batch never disagree.
#
# WHERE THIS SITS IN THE CHAIN
#   0a / 0b  metadata prep        -> ANC22/ANC23_metadata_clean.rds
#   0c       locus map            -> locus_map.rds
#   2a       He calculation       -> targets_* lists
#   2b       relatedness          -> IBD_*.rds
#   2c       main data prep       -> ANC_merged.rds, ANC_allele_coi.rds
#   3        this script          -> ANC_coi.rds
# It reads only files that 2c wrote, and writes one file that the next script
# reads, so nothing here depends on a script that runs later.
#
# THE TWO INPUT FILES ARE FILTERED DIFFERENTLY, ON PURPOSE
#   ANC_allele_coi.rds is saved in section 7 of 2c, BEFORE the two filters,
#     so it holds the alleles of every sample that has MOIRE output.
#   ANC_merged.rds is saved at the end of 2c, AFTER them, so it holds only
#     genotyped women in district-years with at least min_women of them.
# That is the right way round: the allele table is the raw material and the
# left_join in section 5 is FROM ANC_merged, so the women this script reports
# on are exactly the women in the analysis database, and the extra samples in
# the allele table are simply not matched. Section 5 counts them.

library(tidyverse)
library(gridExtra)


# 1. Directory and input data -------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

out_dir <- file.path(directory, "COI")
dir.create(out_dir, showWarnings = FALSE)

dpi_out <- 600

# This script runs on its own: it reads what "2c. main data prep.R" saved, so
# the only requirement is that 2c has been run at some point, not in this
# session.
#   ANC_allele_coi : allele table joined to the MOIRE output
#                    (year x sample x locus x allele)
#   ANC_merged     : one row per woman, metadata + eCOI + meanHe + relatedness

allele_file <- file.path(directory, "ANC_allele_coi.rds")
merged_file <- file.path(directory, "ANC_merged.rds")

for (f in c(allele_file, merged_file))
  if (!file.exists(f))
    stop(basename(f), " not found. Run '2c. main data prep.R' first.")

ANC_allele_coi <- readRDS(allele_file)
ANC_merged     <- readRDS(merged_file)

# what we have per year before anything is filtered
cat("\nThe allele table, per year:\n")
ANC_allele_coi %>%
  group_by(year) %>%
  summarise(rows = n(), samples = n_distinct(SampleID),
            loci = n_distinct(Locus), .groups = "drop") %>%
  print(width = Inf)

cat("\nThe database, per year:\n")
count(ANC_merged, year) %>% print()

# the two are filtered differently, as the header explains, so the difference
# is printed rather than left to be discovered
cat("\nSamples in the allele table but not in the database",
    "(dropped by 2c's filters, expected):",
    sum(!unique(ANC_allele_coi$SampleID) %in% ANC_merged$SampleID), "\n")


# 2. Keep diversity targets only ----------------------------------
# MAD4HatTeR has a diversity module and resistance modules. Only the
# diversity targets are validated for COI and diversity work: the resistance
# targets sit in low-complexity regions (homopolymers, tandem repeats) and
# produce more false positives.
#
# THE TWO YEARS NAME THE TARGETS DIFFERENTLY, so no single string rule serves
# both:
#   2022: D1.1-1A style names, where the diversity targets end in -1A
#   2023: genomic coordinates, Pf3D7_01_v3-0145420-0145630, with no -1A
# Applying the -1A rule to 2023 removes every row of that year, which is what
# emptied this table before.
#
# So the filter uses locus_map.rds from "0c. locus map.R", which is the list
# of the 165 diversity targets with BOTH years' names for each one. That is
# the same map 2c uses for He, so the two scripts count the same loci as
# diversity loci, which string rules in two places could not guarantee.
# The old pool / -1A rule is kept below and the two are compared, so a
# disagreement is visible instead of silent.

map_file <- file.path(directory, "locus_map.rds")
if (!file.exists(map_file))
  stop("locus_map.rds not found. Run '0c. locus map.R' first: it is what ",
       "tells this script which loci are diversity loci in each year.")

locus_map <- readRDS(map_file)

# one lookup, both years' names, so a locus is matched whichever year it is in
div_names <- c(locus_map$locus_2022, locus_map$locus_2023) %>% unique() %>%
  na.omit() %>% as.character()

alleles_tagged <- ANC_allele_coi %>%
  mutate(
    in_map = Locus %in% div_names,
    # the old rule, for comparison only: the pool when there is one (a target
    # can be in two pools, so str_detect and not ==) and the -1A suffix when
    # there is not
    old_rule = if ("pool" %in% names(ANC_allele_coi))
      if_else(!is.na(pool), str_detect(pool, "D1\\.1"),
              str_detect(Locus, "-1A$"))
    else str_detect(Locus, "-1A$"))

cat("\nThe locus map against the old pool / -1A rule.",
    "Off-diagonal cells are disagreements:\n")
alleles_tagged %>% count(year, in_map, old_rule) %>% print(n = Inf)

cat("\nLoci the old rule called diversity but the map does not:\n")
alleles_tagged %>% filter(old_rule, !in_map) %>%
  distinct(year, Locus) %>% print(n = 20)

cat("\nLoci the map calls diversity but the old rule did not:\n")
alleles_tagged %>% filter(!old_rule, in_map) %>%
  distinct(year, Locus) %>% print(n = 20)

alleles_clean_div <- alleles_tagged %>% filter(in_map)

# this must not be empty for either year
cat("\nRows kept per year (neither may be 0):\n")
count(alleles_clean_div, year) %>% print()

stopifnot(n_distinct(alleles_clean_div$year) == n_distinct(ANC_allele_coi$year))

# how much was dropped, by year. The two years must keep a similar number of
# loci: if one keeps far fewer, its target names are not what the map holds
# and the filter is throwing away real data.
cat("\nLoci before and after the filter, per year:\n")
ANC_allele_coi %>%
  group_by(year) %>%
  summarise(loci_all = n_distinct(Locus), .groups = "drop") %>%
  left_join(alleles_clean_div %>%
              group_by(year) %>%
              summarise(loci_diversity = n_distinct(Locus), .groups = "drop"),
            by = "year") %>%
  mutate(pct_kept = round(100 * loci_diversity / loci_all, 1)) %>%
  print(width = Inf)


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
    n_loci    = n(),
    n100      = sum(Reads > 100),
    Reads     = sum(Reads),
    .groups   = "drop"
  )

print(coi_coverage)

# naive COI and coverage side by side, which is the first thing to look at:
# a year with fewer well-covered loci will have a lower naive COI for
# sequencing reasons, not biological ones
cat("\nNaive COI and coverage per year:\n")
coi_coverage %>%
  group_by(year) %>%
  summarise(
    samples   = n(),
    coi_mean  = mean(Naive_coi),
    coi_sd    = sd(Naive_coi),
    loci_med  = median(n_loci),
    n100_med  = median(n100),
    reads_med = median(Reads),
    .groups = "drop"
  ) %>%
  print(width = Inf)

write_csv(coi_coverage, file.path(out_dir, "naive_coi_all.csv"))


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

print(g1)

# the interaction asks whether the slope of COI on depth is the same in the
# two years. If it is not, depth cannot be adjusted for with one coefficient.
model_log <- lm(Naive_coi ~ log10(Reads) * factor(year), data = coi_coverage)
print(summary(model_log))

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

# saved at 600 dpi, like every other figure of the project
ggsave(file.path(out_dir, "naive_coi_vs_depth.png"), g1,
       width = 8, height = 4, dpi = dpi_out)
ggsave(file.path(out_dir, "depth_vs_loci_covered.png"), g2,
       width = 8, height = 4, dpi = dpi_out)


# 5. Merge with the metadata --------------------------------------
# left_join ON ANC_merged, so every woman in the database is kept and a woman
# with no naive COI shows up as NA instead of disappearing.
#
# The key is `year` plus SampleID, and both tables carry it.

n_before <- nrow(ANC_merged)

ANC_coi <- ANC_merged %>%
  left_join(coi_coverage, by = c("year", "SampleID"))

stopifnot(nrow(ANC_coi) == n_before)

# the metadata file came with its own COI column of unknown origin, in 2022
# only. Renamed so nobody picks it up by mistake instead of Naive_coi or the
# MOIRE eCOI. any_of() so it does not fail if that column is not there.
ANC_coi <- ANC_coi %>% rename(any_of(c(COI_metadata = "COI")))

# checks
cat("\nRows before and after the join (must be equal):", n_before, nrow(ANC_coi),
    "\n")
cat("\nWomen with no naive COI, per year:\n")
ANC_coi %>% group_by(year) %>%
  summarise(samples = n(), no_naive_coi = sum(is.na(Naive_coi)),
            .groups = "drop") %>%
  print(width = Inf)

# which women have metadata but no naive COI. Every woman in the database has
# MOIRE output by construction (2c section 9b3), so an NA here means she had
# no allele left after the diversity filter, which is a coverage failure.
cat("\nWhere those women are:\n")
ANC_coi %>% filter(is.na(Naive_coi)) %>% count(year, district) %>% print(n = Inf)

# output of this script, input of the next one
saveRDS(ANC_coi, file.path(directory, "ANC_coi.rds"))
write_csv(ANC_coi, file.path(directory, "ANC_coi.csv"))

# and one file per year, named after the year it holds, written in a loop so
# the set of files always matches the years in the data and no year gets an
# rds without a csv. Same convention as "2c. main data prep.R".
for (y in sort(unique(ANC_coi$year))) {
  one_year <- ANC_coi %>% filter(year == y)
  cat("Saved ANC_coi_", y, ": ", nrow(one_year), " women\n", sep = "")
  saveRDS(one_year,   file.path(directory, paste0("ANC_coi_", y, ".rds")))
  write_csv(one_year, file.path(directory, paste0("ANC_coi_", y, ".csv")))
}


# 6. Naive COI by province and collection year --------------------
#
# READ THE BETWEEN-YEAR COMPARISON WITH CARE. The 2022 and 2023 samples were
# processed with different MAD4HatTeR panel versions, which is why the He of
# almost every locus is higher in 2023 (see section 2b of "2a. He
# calculation.R": 144 of 165 loci up, mean difference 0.078, p < 2.2e-16).
# The naive COI counts alleles per locus, so it is at least as sensitive to
# the panel and to read depth as He is. A difference between the years here
# can therefore be the pipeline rather than transmission, and the same is
# true of the Wilcoxon test below. It is printed because it is worth knowing,
# not because it can be reported as a change over time.

cat("\nNaive COI by province and year:\n")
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
# aov assumes normal residuals and the naive COI is a small integer, so this
# is a screen, not the final test; the rank test below is the one to quote.
print(summary(aov(Naive_coi ~ province * factor(year), data = ANC_coi)))

# and the plain comparison between years
cat("\nNaive COI per year:\n")
ANC_coi %>%
  group_by(year) %>%
  summarise(n = sum(!is.na(Naive_coi)),
            mean = mean(Naive_coi, na.rm = TRUE),
            sd = sd(Naive_coi, na.rm = TRUE),
            .groups = "drop") %>%
  print(width = Inf)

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
# If 2022 comes out HIGHER than 2023, there is a competing explanation before
# that is called a fall in transmission: runs 5 and 6 of 2022 carry Dd2 / 3D7
# contamination. Contamination adds alleles that are not in the woman, and
# extra alleles are exactly what the naive COI counts.
#
# This section DROPS NOTHING. It prints the COI of every run so the plates can
# be compared, and that is all. Which samples go into the analysis is decided
# upstream, by which samples MOIRE was run on, not by a filter buried in here.
# When the new MOIRE output (without the contaminated runs) arrives, point
# 2c at that folder and run this script again: the comparison is then between
# the two sets of output, with no run ever excluded by code.
#
# How to read it: if runs 5 and 6 sit well above the other 2022 runs, the
# between-year difference is partly contamination. If they sit with the rest,
# the 2022 figure is sound.

cat("\nNaive COI per sequencing run:\n")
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
  print(n = Inf, width = Inf)

# the same thing as a picture, which makes an outlying plate obvious
g3 <- ANC_coi %>%
  filter(!is.na(Run_number), !is.na(Naive_coi)) %>%
  ggplot(aes(Run_number, Naive_coi)) +
  geom_boxplot(outlier.size = 0.8) +
  facet_wrap(~ year, scales = "free_x") +
  labs(x = "Sequencing run", y = "Naive COI") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(g3)
ggsave(file.path(out_dir, "naive_coi_by_run.png"), g3,
       width = 9, height = 4, dpi = dpi_out)


# 6c. The women with no naive COI --------------------------------
# They have a MOIRE estimate but no row left after the diversity filter, which
# means every allele they had was at a resistance locus. That is a coverage
# failure, not a missing value to be ignored, so it is worth seeing their
# depth before deciding what to do with them. The count is whatever section 5
# reported; it is not written down here, so it cannot go stale.

no_coi <- ANC_coi %>% filter(is.na(Naive_coi))

cat("\nWomen with no naive COI:", nrow(no_coi), "\n")

if (nrow(no_coi) > 0) {
  no_coi %>%
    select(year, SampleID, district, Run_number, post_effective_coi_med) %>%
    print(n = Inf)
  
  # how many alleles they have in the UNFILTERED table, and at which pools:
  # this is what says whether they had no data at all or only resistance data
  cat("\nWhat those women have in the unfiltered allele table:\n")
  ANC_allele_coi %>%
    semi_join(no_coi %>% select(year, SampleID), by = c("year", "SampleID")) %>%
    group_by(year, SampleID) %>%
    summarise(rows = n(), loci = n_distinct(Locus), reads = sum(Reads),
              .groups = "drop") %>%
    print(n = Inf)
}


# 7. Naive COI against MOIRE eCOI ---------------------------------
# Two estimates of the same quantity. They should agree broadly; where they do
# not is where the statistical model is doing work the naive count cannot.

g4 <- ggplot(ANC_coi, aes(Naive_coi, post_effective_coi_med)) +
  geom_point(size = 1.2, colour = "#0C4A6E", alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, colour = "#94A3B8",
              linetype = "dashed") +
  facet_wrap(~ year) +
  labs(x = "Naive COI", y = "MOIRE effective COI (median)") +
  theme_minimal()

print(g4)
ggsave(file.path(out_dir, "naive_coi_vs_moire_ecoi.png"), g4,
       width = 8, height = 4, dpi = dpi_out)

# one correlation per year: if they agree in one year and not in the other,
# that is a flag on the year, not on the method
ANC_coi %>%
  group_split(year) %>%
  walk(function(d) {
    cat("\nYear:", unique(d$year), "\n")
    print(suppressWarnings(
      cor.test(d$Naive_coi, d$post_effective_coi_med, method = "spearman")))
  })


# 8. Is the metadata "COI" column the same as our naive COI? ------
# COI came with ANC2022_metadata.txt and nobody knows how it was produced.
# It exists for 2022 only, so this section is about that year.

if ("COI_metadata" %in% names(ANC_coi)) {
  
  cat("\nThe metadata COI against the naive COI:\n")
  ANC_coi %>%
    filter(!is.na(COI_metadata)) %>%
    group_by(year) %>%
    summarise(
      n_compared = sum(!is.na(COI_metadata) & !is.na(Naive_coi)),
      n_equal    = sum(COI_metadata == Naive_coi, na.rm = TRUE),
      pct_equal  = round(100 * mean(COI_metadata == Naive_coi, na.rm = TRUE), 1),
      max_diff   = max(abs(COI_metadata - Naive_coi), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    print(width = Inf)
  
  # where they disagree
  cat("\nWhere they disagree:\n")
  ANC_coi %>%
    filter(!is.na(COI_metadata), COI_metadata != Naive_coi) %>%
    select(year, SampleID, district, COI_metadata, Naive_coi,
           post_effective_coi_med, Reads) %>%
    arrange(desc(abs(COI_metadata - Naive_coi))) %>%
    print(n = 30)
  
  g5 <- ggplot(filter(ANC_coi, !is.na(COI_metadata)),
               aes(Naive_coi, COI_metadata)) +
    geom_count(colour = "#0C4A6E", alpha = 0.7) +
    geom_abline(slope = 1, intercept = 0, colour = "#94A3B8",
                linetype = "dashed") +
    labs(x = "Naive COI (this script)", y = "COI (from the metadata file)") +
    theme_minimal()
  
  print(g5)
  ggsave(file.path(out_dir, "naive_coi_vs_metadata_coi.png"), g5,
         width = 5, height = 4, dpi = dpi_out)
  
} else {
  message("No COI column came with the metadata, so there is nothing to ",
          "compare in section 8.")
}


cat("\nDone. ANC_coi.rds is the file the next script reads.",
    "Figures and the per-sample table are in COI/.\n")
