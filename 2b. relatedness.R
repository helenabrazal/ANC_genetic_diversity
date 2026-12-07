# Related pairs from the Dcifer output (data preparation)
# Runs after "2a. He calculation.R" and before "2c. main data prep.R".
# This is a prep script, not an analysis: it turns the pair-level Dcifer
# output into one row per woman and one row per district-year, and reports
# the district summaries. It does NOT touch the database: the main data prep
# reads its two output files and does the joining, so nothing here depends on
# a script that runs later. Anything that models relatedness comes later.
# One number per district: the percentage of infection PAIRS that are related,
# at the cut-off bioinformatics recommended (12.5%) and at the conventional
# one (25%), so the two patterns can be compared.
#
# A pair is RELATED when its relatedness is at or above the cut-off AND its
# p value is below 0.05, i.e. Dcifer rejects a relatedness of zero for it.
# Both conditions live in one place: `is_related()` in section 1.
#
# Reading btwn_host_rel: 0 = unrelated, 0.125 = cousins / quarter siblings,
# 0.25 = half siblings, 0.5 = siblings, 1 = clonal.
#
# TWO LIMITATIONS, both from how the runs were done, both stated here so they
# are not forgotten in the writing up:
#
# 1. The allele frequencies were estimated SEPARATELY WITHIN EACH DISTRICT
#    (confirmed by bioinformatics). Dcifer takes the population allele
#    frequencies from whatever sample set it is given, so each district's
#    relatedness is on its own scale and a between-district comparison is
#    approximate. It is reported, because it is what we have, but the methods
#    have to say so. A single pooled re-run is the only clean fix.
# 2. Dcifer was run per district, so pairs that span two districts do not
#    exist and the relatedness matrix is block diagonal. The permutation test
#    of Brokhattingen et al. 2024 cannot be reproduced: permuting district
#    labels would only relabel the same within-district blocks.
#
# WHY THE CI IS BOOTSTRAPPED OVER WOMEN, NOT OVER PAIRS
# A district of n women gives n(n-1)/2 pairs, and each woman appears in n-1 of
# them, so the pairs are not independent. A binomial CI on the pairs would be
# several times too narrow. Instead the WOMEN are resampled with replacement
# and the percentage recomputed over the pairs among them, which respects the
# dependence. The same reason is why every test below is run on the per-woman
# summaries of section 5 and never on the pair rows.
#
# Inputs:
#   Dcifer_output_2022/allele_table_<district>_filtered_Dcifer_IBD_Results.txt
#   Dcifer_output_2023/ (same shape; a missing folder is skipped, and the
#   year of every file comes from the folder name)
#   and nothing else. This script reads no file that a later script writes,
#   which is why it can sit here, before the database is built.
# Outputs, in IBD/ unless said otherwise:
#   IBD_district_year.rds/.csv (main folder)  one row per district-year,
#                                      read by "2. main data prep.R"
#   IBD_per_sample.rds (main folder)   one row per woman, keyed by her
#                                      Dcifer sample id, joined into the
#                                      database by "2c. main data prep.R"
#   ibd_pairs_all.csv                  every pair, with its district and year
#   ibd_cutoff_by_district_year.csv/.docx  THE table: % of related pairs per
#                                      district-year at both cut-offs, with
#                                      the test of the two proportions,
#                                      p < 0.05 bold
#   ibd_cutoff_across_district_years.csv   one chi-square per cut-off over
#                                      the district-year x related table
#   ibd_related_pairs_district.csv     the fuller descriptive numbers
#   ibd_district_tests.csv             the per-woman comparisons
#   ibd_per_sample.csv                 one row per woman
#   ibd_cutoff_agreement.csv           12.5% vs 25%, district by district
#   ibd_pct_related_by_district.png    the two cut-offs side by side
#   ibd_relatedness_distribution.png   where the cut-offs fall
#   ibd_degree_by_district.png         per-woman relatedness
#   ibd_cutoff_scatter.png             does the pattern survive the cut-off?

library(tidyverse)
library(flextable)
library(officer)


# 1. Directories and settings -------------------------------------

directory <- "G:/My Drive/codigos/ANC_genetic_diversity"
out_dir   <- file.path(directory, "IBD")
dir.create(out_dir, showWarnings = FALSE)

# One folder per year, and the year is taken FROM THE FOLDER NAME, which is
# the only place it is reliably written. A folder with no year in its name
# still works: its year then falls back to the file name, then to
# ibd_year_override, then to the metadata.
dcifer_dirs <- c(file.path(directory, "Dcifer_output_2022"),
                 file.path(directory, "Dcifer_output_2023"),
                 file.path(directory, "Dcifer_output"))

cat("Dcifer folders:\n")
for (d in dcifer_dirs)
  cat(" ", d, "->", if (dir.exists(d)) "found" else "not found (skipped)", "\n")

dcifer_dirs <- dcifer_dirs[dir.exists(dcifer_dirs)]
stopifnot(length(dcifer_dirs) > 0)

# the cut-offs. cut_main is the one in the headline column, cut_alt the one it
# is compared with; the others are reported beside them.
cut_main <- 0.125
cut_alt  <- 0.25
cut_more <- c(0.5, 0.9)

# THE DEFINITION OF A RELATED PAIR (Helena, 4/12/2026)
# A pair counts as related when BOTH hold:
#   its relatedness is at or above the cut-off, AND
#   its p value is below 0.05, i.e. Dcifer rejects IBD = 0 for that pair.
# The p value matters because a point estimate of 0.2 coming from a pair with
# few informative loci is not evidence of relatedness: the test is what says
# the estimate is distinguishable from zero.
# Set require_sig to FALSE to see the percentages on the estimate alone,
# which is what this script did before.
p_sig       <- 0.05
require_sig <- TRUE

# one definition, used by every count, percentage and bootstrap below
is_related <- function(rel, p, cut) {
  ok <- !is.na(rel) & rel >= cut
  if (require_sig) ok <- ok & !is.na(p) & p < p_sig
  ok
}

# Only needed if the year is in neither the folder name nor the file name.
# With folders called Dcifer_output_2022 / Dcifer_output_2023 this stays NA
# and is never used. If one day the files sit in a folder with no year, set
# this (e.g. 2022L) so the district-year key can still be built.
ibd_year_override <- NA_integer_

n_boot  <- 2000
dpi_out <- 600
set.seed(1)


# 2. Read every file ----------------------------------------------
# One row per pair. The district is in the file name, as in the MOIRE output.

ibd_files <- list.files(dcifer_dirs, pattern = "Dcifer_IBD_Results.txt$",
                        full.names = TRUE)

cat("\nFiles found:", length(ibd_files), "\n")
print(basename(ibd_files))
stopifnot(length(ibd_files) > 0)

pairs_raw <- read_tsv(ibd_files, id = "file", show_col_types = FALSE) %>%
  mutate(
    stem = basename(file) %>%
      str_remove("^allele_table_") %>%
      str_remove("_filtered_Dcifer_IBD_Results.txt$"),
    # a year in the file name is used if it is there; otherwise it comes from
    # the metadata in section 4, never guessed
    year_file   = str_extract(stem, "20\\d{2}"),
    district    = str_remove(stem, "_?20\\d{2}_?") %>% str_trim(),
    folder      = basename(dirname(file)),
    # STEP 1 of resolving the year: the folder name. "Dcifer_output_2022"
    # gives 2022. This is what makes the district-year key work, and it is
    # why all the relatedness columns came out NA before: without a year the
    # key was "Chemba, 2022, 2023", which matches nothing.
    year_folder = str_extract(folder, "20\\d{2}"))

cat("\nPairs per district and folder:\n")
pairs_raw %>% count(folder, district, year_file) %>% print(n = Inf, width = Inf)

cat("\nColumns:\n"); print(names(pairs_raw))


# 3. Checks -------------------------------------------------------
# Nothing is corrected here: a failure means the files are not what we think
# and the numbers below would be wrong.

cat("\nSample ids carrying the MOIRE '.0' suffix (must be 0):\n")
pairs_raw %>%
  summarise(across(c(specimen_name_a, specimen_name_b),
                   ~ sum(str_detect(.x, "\\.0$")))) %>%
  print(width = Inf)

cat("\nIs every pair present exactly once? n samples gives n(n-1)/2 pairs:\n")
pairs_raw %>%
  group_by(district) %>%
  summarise(n_samples = n_distinct(c(specimen_name_a, specimen_name_b)),
            n_pairs = n(), .groups = "drop") %>%
  mutate(pairs_expected = n_samples * (n_samples - 1) / 2,
         complete = n_pairs == pairs_expected) %>%
  print(n = Inf, width = Inf)

cat("\nSelf-comparisons (must be 0):",
    sum(pairs_raw$specimen_name_a == pairs_raw$specimen_name_b), "\n")

cat("\nRelatedness range, missing values, and CIs that do not contain the",
    "estimate:\n")
pairs_raw %>%
  summarise(min_rel = min(btwn_host_rel, na.rm = TRUE),
            max_rel = max(btwn_host_rel, na.rm = TRUE),
            n_missing = sum(is.na(btwn_host_rel)),
            ci_breaks = sum(btwn_host_rel < CI_lower | btwn_host_rel > CI_upper,
                            na.rm = TRUE)) %>%
  print(width = Inf)

# the p of exactly 0.5 at an estimate of exactly 0 is the boundary of the
# parameter space, not a borderline result
cat("\nPairs with relatedness exactly 0, and of those how many have p = 0.5:\n")
pairs_raw %>%
  group_by(district) %>%
  summarise(n_pairs = n(),
            n_zero = sum(btwn_host_rel == 0, na.rm = TRUE),
            n_zero_p05 = sum(btwn_host_rel == 0 & p_value == 0.5, na.rm = TRUE),
            .groups = "drop") %>%
  print(n = Inf, width = Inf)


# 4. The year of each district-year -------------------------------
# This script reads NOTHING that a later script writes, so it can run here,
# before the database exists. The year therefore comes from the file names
# alone, in a fixed order, and the result is printed:
#   1. the folder name      Dcifer_output_2022  -> 2022   (the usual case)
#   2. the file name        ..._2022_Dcifer...  -> 2022
#   3. ibd_year_override    set by hand at the top of this script
# If none of those gives a single year the rows keep year = NA and the script
# says so loudly. There is no metadata fallback any more: taking the year
# from the database would mean reading a file written three scripts later,
# and for a district sampled in both years it gave "2022, 2023", which is not
# a year and matched nothing. That is what made every relatedness column NA.
#
# The district is cleaned with the SAME rule the main data prep uses on its
# own district column, so the two sides of that later join meet.
norm_district <- function(x) str_squish(str_to_title(x))

pairs <- pairs_raw %>%
  mutate(district = norm_district(district),
         year_override = if (is.na(ibd_year_override)) NA_character_
         else as.character(ibd_year_override),
         year_chr = coalesce(year_folder, year_file, year_override),
         # anything that is not a single four-digit year becomes NA rather
         # than silently travelling on as text
         year = suppressWarnings(as.integer(
           if_else(str_detect(year_chr, "^20\\d{2}$"),
                   year_chr, NA_character_))))

cat("\nHow the year of each file was resolved:\n")
pairs %>%
  distinct(folder, district, year_folder, year_file, year_override, year) %>%
  arrange(folder, district) %>%
  print(n = Inf, width = Inf)

if (any(is.na(pairs$year))) {
  message("\nSome files have no single year, so they have no district-year ",
          "key and their relatedness cannot reach the database. Put the year ",
          "in the folder name (Dcifer_output_2022) or set ibd_year_override ",
          "at the top of this script.")
  pairs %>% filter(is.na(year)) %>% distinct(folder, district) %>%
    print(n = Inf)
} else {
  cat("\nEvery file has a single year. Pairs per district-year:\n")
  pairs %>% count(year, district) %>% print(n = Inf)
}

write_csv(pairs %>% select(-file, -stem),
          file.path(out_dir, "ibd_pairs_all.csv"))


# 5. One row per woman --------------------------------------------
# The pair table cannot be joined to the metadata, so each woman is
# summarised over the pairs she appears in. She is specimen_name_a in some
# rows and specimen_name_b in others, so the table is made long first: two
# rows per pair, one from each woman's point of view.
# These per-woman values are what the tests use, because they are independent
# within a district while the pairs are not.

long <- bind_rows(
  pairs %>% transmute(district, year, sample = specimen_name_a,
                      partner = specimen_name_b, rel = btwn_host_rel,
                      p_value),
  pairs %>% transmute(district, year, sample = specimen_name_b,
                      partner = specimen_name_a, rel = btwn_host_rel,
                      p_value))

cat("\nLong rows:", nrow(long), "= twice the pairs:", 2 * nrow(pairs), "\n")

ibd_sample <- long %>%
  group_by(district, year, sample) %>%
  summarise(n_compared   = n(),
            mean_rel     = mean(rel, na.rm = TRUE),
            median_rel   = median(rel, na.rm = TRUE),
            max_rel      = max(rel, na.rm = TRUE),
            n_related    = sum(is_related(rel, p_value, cut_main)),
            degree_pct   = 100 * mean(is_related(rel, p_value, cut_main)),
            n_related_alt = sum(is_related(rel, p_value, cut_alt)),
            degree_pct_alt = 100 * mean(is_related(rel, p_value, cut_alt)),
            .groups = "drop") %>%
  mutate(has_related     = n_related > 0,
         has_related_alt = n_related_alt > 0)

cat("\nn_compared must be the district size minus one, for every woman:\n")
ibd_sample %>%
  group_by(district) %>%
  summarise(n_women = n(), n_compared = paste(sort(unique(n_compared)),
                                              collapse = ", "),
            .groups = "drop") %>%
  print(n = Inf, width = Inf)

# (written in section 5b, with the column renamed for the join)


# 5b. The per-woman file the main data prep reads -----------------
# The join into the database happens in "2c. main data prep.R", where every
# other per-woman variable is attached, not here: this script must not read
# the database it feeds. So the per-woman values are simply saved, keyed by
# the Dcifer sample id, and 2c matches them to its own samples and reports
# how many matched.

ibd_per_sample <- ibd_sample %>%
  rename(ibd_sample_id = sample)

cat("\nPer-woman file for the main data prep:", nrow(ibd_per_sample),
    "women\n")
cat("Sample ids, first 5 (2c has to match these):\n")
print(head(ibd_per_sample$ibd_sample_id, 5))

saveRDS(ibd_per_sample, file.path(directory, "IBD_per_sample.rds"))
write_csv(ibd_per_sample, file.path(out_dir, "ibd_per_sample.csv"))


# 6. The headline: % of related pairs per district ----------------
# The percentage of pairs at or above each cut-off, over ALL pairs with the
# zeros kept, because a relatedness of 0 is an estimate of zero and not a
# missing value. The CI is bootstrapped over WOMEN, for the reason in the
# header.

pct_ci <- function(d, cut) {
  women <- unique(c(d$specimen_name_a, d$specimen_name_b))
  if (length(women) < 4) return(c(NA_real_, NA_real_))
  b <- replicate(n_boot, {
    s  <- sample(women, length(women), replace = TRUE)
    kp <- d %>% filter(specimen_name_a %in% s, specimen_name_b %in% s)
    if (nrow(kp) == 0) NA_real_
    else 100 * mean(is_related(kp$btwn_host_rel, kp$p_value, cut))
  })
  unname(quantile(b, c(0.025, 0.975), na.rm = TRUE))
}

district_tab <- pairs %>%
  group_by(district, year) %>%
  group_modify(function(d, key) {
    ci_main <- pct_ci(d, cut_main)
    ci_alt  <- pct_ci(d, cut_alt)
    extra <- map_dfc(set_names(cut_more, paste0("pct_rel_", cut_more * 100)),
                     ~ 100 * mean(is_related(d$btwn_host_rel, d$p_value, .x)))
    bind_cols(
      tibble(n_women   = n_distinct(c(d$specimen_name_a, d$specimen_name_b)),
             n_pairs   = nrow(d),
             mean_IBD  = mean(d$btwn_host_rel, na.rm = TRUE),
             pct_zero  = 100 * mean(d$btwn_host_rel == 0, na.rm = TRUE),
             pct_main  = 100 * mean(is_related(d$btwn_host_rel, d$p_value,
                                               cut_main)),
             main_low  = ci_main[1],
             main_high = ci_main[2],
             pct_alt   = 100 * mean(is_related(d$btwn_host_rel, d$p_value,
                                               cut_alt)),
             alt_low   = ci_alt[1],
             alt_high  = ci_alt[2],
             pct_sig   = 100 * mean(d$p_value < 0.05, na.rm = TRUE)),
      extra)
  }) %>%
  ungroup() %>%
  arrange(desc(pct_main))

cat("\n% of pairs related, per district (main cut-off", cut_main,
    ", compared with", cut_alt, "):\n")
district_tab %>% mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
  print(n = Inf, width = Inf)

# the overall figure, all districts together
cat("\nOver all districts:\n")
pairs %>%
  summarise(n_pairs = n(),
            mean_IBD = mean(btwn_host_rel, na.rm = TRUE),
            pct_main = 100 * mean(is_related(btwn_host_rel, p_value,
                                             cut_main)),
            pct_alt  = 100 * mean(is_related(btwn_host_rel, p_value,
                                             cut_alt))) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(width = Inf)


# 6b. The district-year file the main data prep reads -------------
# One row per district-year, the same shape as the He summary, so
# "2. main data prep.R" can attach relatedness to every woman of that
# district-year with a left_join by district and year, exactly as it does
# with meanHe.
#
# pct_related is the headline: the percentage of infection pairs in that
# district-year with a relatedness of at least 12.5%. pct_related_25 is kept
# beside it as the sensitivity, and n_pairs says how many pairs the figure
# rests on, which matters: a district-year with 15 pairs has no usable
# estimate and the models must be able to see that.
#
# A district-year with no Dcifer run gets no row here and its women get NA
# after the join, which is correct: not estimated, never zero.

# year is already a single integer (resolved in section 4), so it can be
# carried straight through: it is the second half of the join key.
ibd_district_year <- district_tab %>%
  transmute(district, year,
            n_women_ibd  = n_women,
            n_pairs_ibd  = n_pairs,
            mean_IBD     = mean_IBD,
            pct_related     = pct_main,
            pct_related_low = main_low,
            pct_related_high = main_high,
            pct_related_25  = pct_alt)

if (any(is.na(ibd_district_year$year))) {
  message("\nSome districts have no single year: the Dcifer file names carry ",
          "none and the district exists in both years. Set ibd_year_override ",
          "at the top of this script once bioinformatics confirms which year ",
          "these runs cover. Until then those rows carry year = NA and ",
          "'2. main data prep.R' will not attach them to anybody.")
  cat("\nDistricts with no single year:\n")
  ibd_district_year %>% filter(is.na(year)) %>% pull(district) %>% print()
}

cat("\nThe district-year file for the main data prep:\n")
ibd_district_year %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf, width = Inf)

saveRDS(ibd_district_year, file.path(directory, "IBD_district_year.rds"))
write_csv(ibd_district_year, file.path(directory, "IBD_district_year.csv"))


# 6c. The two cut-offs compared, district-year by district-year ----
# One row per district-year, the percentage of pairs related at 12.5% beside
# the percentage at 25%, and a test of whether those two proportions differ
# in that district-year.
#
# The test: a 2 x 2 table of related / not related by cut-off, chi-square
# without Yates' correction, and Fisher's exact test instead whenever any
# expected count is below 5, which happens in the small district-years. The
# column says which test each row used, so nothing is hidden.
#
# ONE THING THE CAPTION HAS TO SAY: the two columns come from the SAME pairs,
# and every pair related at 25% is also related at 12.5%, so this is not a
# comparison of two independent samples. The chi-square here says how far
# apart the two percentages are relative to the number of pairs; it is the
# test asked for, and it is read as "does lowering the cut-off change the
# picture in this district-year", not as evidence about two groups.

cut_test <- function(k1, k2, n) {
  ct <- matrix(c(k1, n - k1, k2, n - k2), nrow = 2)
  chi <- suppressWarnings(chisq.test(ct, correct = FALSE))
  small <- min(chi$expected) < 5
  tibble(test = if_else(small, "Fisher exact", "Chi-square"),
         chi2 = if_else(small, NA_real_, unname(chi$statistic)),
         p    = if (small) fisher.test(ct)$p.value else chi$p.value)
}

cutoff_tab <- pairs %>%
  group_by(district, year) %>%
  summarise(n_women = n_distinct(c(specimen_name_a, specimen_name_b)),
            n_pairs = sum(!is.na(btwn_host_rel)),
            k_main  = sum(is_related(btwn_host_rel, p_value, cut_main)),
            k_alt   = sum(is_related(btwn_host_rel, p_value, cut_alt)),
            .groups = "drop") %>%
  mutate(pct_main = 100 * k_main / n_pairs,
         pct_alt  = 100 * k_alt  / n_pairs,
         diff_pct = pct_main - pct_alt) %>%
  # the test, row by row
  bind_cols(pmap_dfr(list(.$k_main, .$k_alt, .$n_pairs), cut_test)) %>%
  # the bootstrap CIs already computed in section 6, so they are not redone
  left_join(district_tab %>% select(district, year, main_low, main_high,
                                    alt_low, alt_high),
            by = c("district", "year")) %>%
  arrange(desc(pct_main))

cat("\nThe two cut-offs, per district-year:\n")
cutoff_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf, width = Inf)

# and all district-years pooled, as the last row of the table
cutoff_all <- pairs %>%
  summarise(district = "All district-years", year = NA_integer_,
            n_women = n_distinct(c(specimen_name_a, specimen_name_b)),
            n_pairs = sum(!is.na(btwn_host_rel)),
            k_main  = sum(is_related(btwn_host_rel, p_value, cut_main)),
            k_alt   = sum(is_related(btwn_host_rel, p_value, cut_alt))) %>%
  mutate(pct_main = 100 * k_main / n_pairs,
         pct_alt  = 100 * k_alt  / n_pairs,
         diff_pct = pct_main - pct_alt) %>%
  bind_cols(cut_test(.$k_main, .$k_alt, .$n_pairs))

cat("\nPooled over all district-years:\n")
cutoff_all %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(width = Inf)

# The other question the same table answers: at a fixed cut-off, do the
# district-years differ from each other? That is one chi-square per cut-off
# on the district-year by related / not related table.
across_dy <- function(k, n) {
  ct <- cbind(k, n - k)
  chi <- suppressWarnings(chisq.test(ct))
  tibble(chi2 = unname(chi$statistic), df = unname(chi$parameter),
         p = chi$p.value, expected_min = min(chi$expected))
}

dy_tests <- bind_rows(
  across_dy(cutoff_tab$k_main, cutoff_tab$n_pairs) %>%
    mutate(cutoff = paste0(cut_main * 100, "%"), .before = 1),
  across_dy(cutoff_tab$k_alt, cutoff_tab$n_pairs) %>%
    mutate(cutoff = paste0(cut_alt * 100, "%"), .before = 1))

cat("\nDo the district-years differ at each cut-off?",
    "(chi-square over the district-year x related table;",
    "the pairs are not independent, so this is approximate)\n")
dy_tests %>% mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
  print(width = Inf)

write_csv(cutoff_tab, file.path(out_dir, "ibd_cutoff_by_district_year.csv"))
write_csv(dy_tests, file.path(out_dir, "ibd_cutoff_across_district_years.csv"))



# 7. Does the pattern depend on the cut-off? ---------------------
# The question bioinformatics' recommendation raises: 12.5% catches cousins
# and half siblings, 25% only half siblings and closer. If the districts rank
# the same way under both, the choice is cosmetic and either can be reported.
# If they reorder, the two cut-offs are measuring different things and both
# belong in the paper.

# Ranked WITHIN each year, because a district-year of 2022 and one of 2023
# are not on the same scale: Dcifer used each run's own allele frequencies.
agreement <- district_tab %>%
  select(district, year, n_women, n_pairs, pct_main, pct_alt) %>%
  group_by(year) %>%
  mutate(rank_main = rank(-pct_main),
         rank_alt  = rank(-pct_alt),
         rank_shift = rank_alt - rank_main,
         ratio = pct_main / pct_alt) %>%
  ungroup()

cat("\n12.5% vs 25%, district by district:\n")
agreement %>% mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
  print(n = Inf, width = Inf)

rho <- suppressWarnings(cor.test(agreement$pct_main, agreement$pct_alt,
                                 method = "spearman"))

cat("\nSpearman between the two cut-offs across districts: rho =",
    round(unname(rho$estimate), 3), ", p =", signif(rho$p.value, 3), "\n")
cat("Biggest rank shift:", max(abs(agreement$rank_shift)), "places\n")

write_csv(agreement, file.path(out_dir, "ibd_cutoff_agreement.csv"))

p_scatter <- ggplot(agreement, aes(pct_alt, pct_main)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey80", linetype = "dashed") +
  geom_point(aes(size = n_women), colour = "#0C4A6E", alpha = 0.8) +
  # ggrepel if it is installed, plain labels if not, so the script never
  # fails on a missing package
  {if (requireNamespace("ggrepel", quietly = TRUE))
    ggrepel::geom_text_repel(aes(label = district), size = 3,
                             max.overlaps = 20)
    else geom_text(aes(label = district), size = 3, hjust = -0.15,
                   vjust = -0.4)} +
  labs(x = paste0("% of pairs with relatedness >= ", cut_alt * 100, "%"),
       y = paste0("% of pairs with relatedness >= ", cut_main * 100, "%"),
       size = "Women",
       title = "Does the district pattern survive the cut-off?",
       subtitle = paste0("Spearman rho = ", round(unname(rho$estimate), 3),
                         ", p = ", signif(rho$p.value, 3),
                         "; dashed line = equality")) +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "ibd_cutoff_scatter.png"), p_scatter,
       width = 7.5, height = 6, dpi = dpi_out)


# 8. Comparing districts ------------------------------------------
# On the per-woman summaries only, never on the pairs. Kruskal-Wallis across
# districts, then every pair of districts with a Wilcoxon rank-sum test and
# Benjamini-Hochberg adjustment.
#
# And the caveat that cannot be fixed here: the allele frequencies were
# estimated within each district, so part of any difference between districts
# is the frequency set each run used, not the parasites.

tests <- tibble()

if (n_distinct(ibd_sample$district) >= 2) {
  for (v in c("degree_pct", "degree_pct_alt", "mean_rel")) {
    kt <- kruskal.test(ibd_sample[[v]] ~ factor(ibd_sample$district))
    tests <- bind_rows(tests, tibble(
      outcome = v, comparison = "All districts", n = nrow(ibd_sample),
      statistic = unname(kt$statistic), p = kt$p.value,
      test = "Kruskal-Wallis"))
  }
  
  dists <- sort(unique(ibd_sample$district))
  prs   <- t(combn(dists, 2))
  
  pair_tests <- map_dfr(c("degree_pct", "degree_pct_alt"), function(v) {
    out <- map_dfr(seq_len(nrow(prs)), function(i) {
      a <- prs[i, 1]; b <- prs[i, 2]
      x <- ibd_sample[[v]][ibd_sample$district == a]
      y <- ibd_sample[[v]][ibd_sample$district == b]
      if (length(x) < 3 || length(y) < 3) return(tibble())
      w <- suppressWarnings(wilcox.test(x, y))
      tibble(outcome = v, comparison = paste(a, "vs", b),
             n = length(x) + length(y),
             median_a = median(x), median_b = median(y),
             statistic = unname(w$statistic), p = w$p.value,
             test = "Wilcoxon rank-sum")
    })
    if (nrow(out) == 0) return(out)
    mutate(out, p_adj = p.adjust(p, method = "BH"))
  })
  
  tests <- bind_rows(tests, pair_tests)
}

for (cl in c("median_a", "median_b", "p_adj"))
  if (!cl %in% names(tests)) tests[[cl]] <- NA_real_

cat("\nTests on the per-woman summaries:\n")
tests %>% mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
  print(n = Inf, width = Inf)

write_csv(tests, file.path(out_dir, "ibd_district_tests.csv"))


# 9. Figures ------------------------------------------------------

# one row per district per cut-off, stacked by hand rather than pivoted, so
# it is obvious which column ends up where
# The unit is the district-YEAR, so that is what the figures are labelled by.
# Using the district alone would give two rows the same label for a district
# sampled in both years, and the factor below would fail on duplicate levels.
plot_dat <- bind_rows(
  district_tab %>% transmute(dy = paste(district, year),
                             cutoff = paste0(">= ", cut_main * 100, "%"),
                             pct = pct_main, low = main_low, high = main_high),
  district_tab %>% transmute(dy = paste(district, year),
                             cutoff = paste0(">= ", cut_alt * 100, "%"),
                             pct = pct_alt, low = alt_low, high = alt_high))

ord <- district_tab %>% arrange(pct_main) %>%
  transmute(dy = paste(district, year)) %>% pull(dy)

p_pct <- plot_dat %>%
  mutate(dy = factor(dy, levels = ord)) %>%
  ggplot(aes(pct, dy, colour = cutoff)) +
  geom_errorbarh(aes(xmin = low, xmax = high), height = 0.2, linewidth = 0.5,
                 position = position_dodge(width = 0.5)) +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +
  scale_colour_viridis_d(option = "inferno", begin = 0.2, end = 0.7) +
  labs(x = "% of infection pairs related (bootstrap 95% CI over women)",
       y = NULL, colour = "Relatedness",
       title = "Related pairs per district",
       subtitle = paste("Dcifer, allele frequencies estimated within each",
                        "district: between-district comparison is approximate")) +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "ibd_pct_related_by_district.png"), p_pct,
       width = 9, height = 1 + 0.34 * n_distinct(district_tab$district),
       dpi = dpi_out, limitsize = FALSE)

# where the cut-offs fall: the distribution of the non-zero estimates, since
# the zeros are most of the data and would flatten the picture
p_dist <- pairs %>%
  filter(btwn_host_rel > 0) %>%
  ggplot(aes(btwn_host_rel)) +
  geom_histogram(bins = 60, fill = "#0C4A6E", alpha = 0.85) +
  geom_vline(xintercept = c(cut_main, cut_alt, cut_more),
             colour = "#C2410C", linetype = "dashed") +
  annotate("text", x = c(cut_main, cut_alt, cut_more), y = Inf,
           label = paste0(c(cut_main, cut_alt, cut_more) * 100, "%"),
           vjust = 1.5, hjust = -0.1, size = 3, colour = "#C2410C") +
  labs(x = paste0("Pairwise relatedness (pairs with an estimate above 0; ",
                  "this figure does not apply the p < ", p_sig, " filter)"),
       y = "Pairs",
       title = "Where the cut-offs fall",
       subtitle = paste0(round(100 * mean(pairs$btwn_host_rel == 0,
                                          na.rm = TRUE), 1),
                         "% of all pairs have an estimate of exactly 0 and ",
                         "are not shown")) +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "ibd_relatedness_distribution.png"), p_dist,
       width = 8, height = 5, dpi = dpi_out)

p_degree <- ibd_sample %>%
  mutate(dy = paste(district, year)) %>%
  ggplot(aes(x = reorder(dy, degree_pct, median), y = degree_pct)) +
  geom_boxplot(outlier.size = 0.6, fill = "grey92", colour = "grey35") +
  geom_jitter(width = 0.15, size = 0.4, alpha = 0.3, colour = "#0C4A6E") +
  coord_flip() +
  labs(x = NULL,
       y = paste0("% of her comparisons with relatedness >= ",
                  cut_main * 100, "%"),
       title = "Relatedness per woman, by district",
       subtitle = "one point = one woman; this is the level the tests use") +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "ibd_degree_by_district.png"), p_degree,
       width = 8, height = 1 + 0.34 * n_distinct(ibd_sample$district),
       dpi = dpi_out, limitsize = FALSE)


# 10. The Word table ----------------------------------------------
# ONE table: the percentage of related pairs per district-year at both
# cut-offs, with the test of the two proportions. p < 0.05 in bold, as in
# every other table of this project.
# The descriptive tables of the earlier sections stay as csv only; the
# per-woman test table is not written to Word any more.

p_fmt <- function(x) if_else(is.na(x), NA_character_,
                             if_else(x < 0.001, "<0.001", as.character(signif(x, 3))))

p_columns <- function(df) names(df)[str_detect(names(df),
                                               "(^|[ _])p(_adj)?$")]

bold_p <- function(ft, df, cols = p_columns(df)) {
  for (cl in cols) {
    v   <- str_trim(as.character(df[[cl]]))
    num <- suppressWarnings(as.numeric(str_remove(v, "^[<>=~]+")))
    num[str_starts(v, "<")] <- 0          # "<0.001" is significant
    i   <- which(!is.na(num) & num < 0.05)
    cat("bold p < 0.05 in '", cl, "': ", length(i), " cell(s)\n", sep = "")
    if (length(i) > 0) {
      ft <- bold(ft, i = i, j = cl, bold = TRUE, part = "body")
      ft <- tryCatch(
        compose(ft, i = i, j = cl,
                value = as_paragraph(as_chunk(v[i],
                                              props = fp_text_default(bold = TRUE))),
                part = "body"),
        error = function(e) ft)
    }
  }
  ft
}

# n (% [95% CI]) in one cell; the CI is the bootstrap over women from
# section 6, and the pooled row has none, so it prints the percentage alone
fmt_n_pct <- function(k, p, lo, hi) {
  if_else(is.na(lo), sprintf("%d (%.1f)", k, p),
          sprintf("%d (%.1f, %.1f-%.1f)", k, p, lo, hi))
}

cutoff_doc <- cutoff_tab %>%
  bind_rows(cutoff_all) %>%          # the pooled row goes last
  transmute(District = district,
            Year = if_else(is.na(year), "All", as.character(year)),
            Women = n_women,
            Pairs = n_pairs,
            !!paste0("Related >= ", cut_main * 100, "%: n (%, 95% CI)") :=
              fmt_n_pct(k_main, pct_main, main_low, main_high),
            !!paste0("Related >= ", cut_alt * 100, "%: n (%, 95% CI)") :=
              fmt_n_pct(k_alt, pct_alt, alt_low, alt_high),
            `Difference (pp)` = sprintf("%.1f", diff_pct),
            Test = test,
            p = p_fmt(p)) %>%
  mutate(across(everything(), ~ replace_na(as.character(.x), "-")))

ft <- flextable(cutoff_doc) %>%
  set_caption(paste0(
    "Percentage of infection pairs related per district-year, at the two ",
    "cut-offs. A pair counts as related when its relatedness is at or ",
    "above the cut-off AND its p value is below ", p_sig, ", that is when ",
    "Dcifer rejects a relatedness of zero for that pair. Each percentage is ",
    "over all pairs of that district-year with the zero estimates kept in ",
    "the denominator, since a relatedness of 0 is an estimate of zero and ",
    "not a missing value. The 95% CI is bootstrapped over women, ",
    "not over pairs, because each woman appears in every pair she is part ",
    "of. p compares the two proportions within the district-year ",
    "(chi-square without continuity correction, Fisher's exact test when ",
    "any expected count is below 5; the column says which). The two ",
    "columns come from the same pairs and every pair related at ",
    cut_alt * 100, "% is also related at ", cut_main * 100,
    "%, so this tests how far apart the two percentages are and not two ",
    "independent groups. Across district-years at a fixed cut-off: ",
    "p = ", p_fmt(dy_tests$p[1]), " at ", cut_main * 100, "% and p = ",
    p_fmt(dy_tests$p[2]), " at ", cut_alt * 100,
    "%. Dcifer was run separately per district, so the allele frequencies ",
    "come from each district's own samples and the comparison between ",
    "districts is approximate; pairs spanning two districts do not exist, ",
    "so the permutation test of Brokhattingen et al. 2024 cannot be ",
    "reproduced. p < 0.05 in bold.")) %>%
  theme_booktabs() %>%
  fontsize(size = 9, part = "all") %>%
  autofit() %>%
  set_table_properties(layout = "fixed")

ft <- bold_p(ft, cutoff_doc)
print(ft)
save_as_docx(ft, path = file.path(out_dir, "ibd_cutoff_by_district_year.docx"),
             pr_section = prop_section(
               page_size = page_size(orient = "landscape")))

write_csv(district_tab, file.path(out_dir, "ibd_related_pairs_district.csv"))


cat("\nDone. Two files for the main data prep:",
    "IBD_district_year.rds (one row per district-year) and",
    "IBD_per_sample.rds (one row per woman).",
    "The table is ibd_cutoff_by_district_year.csv/.docx and the fuller",
    "descriptive numbers are in ibd_related_pairs_district.csv.\n")
