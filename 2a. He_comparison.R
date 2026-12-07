# He across the diversity loci: look before averaging
# Runs after "1. locus names standardization.R" and before
# "2. main data prep.R". It changes nothing downstream: the He that goes into
# the database is still the mean of post_stat_med, exactly as script 2
# computes it. What this script adds is the three steps we agreed:
#
#   1. See how He is distributed ACROSS the diversity loci, in each population
#      (a population here is the sample set MOIRE was run on, i.e. one
#      district in one year).
#   2. See whether some loci are far more variable than others (He towards 1)
#      or effectively monomorphic (He towards 0).
#   3. Take the mean of post_stat_med per population, and TEST whether the
#      populations differ, instead of reporting the means side by side with no
#      p value.
#
# Section 4b adds the locus-subset question. The comparison paper summarises
# diversity over its 30 most diverse loci, but no count is copied here: 4b
# finds the cut-offs OUR curve suggests (its knee, the fixed He thresholds,
# the biggest single drop between consecutive loci) and scans every subset
# size, so the number is read off our data and the examples in that paper are
# only a reference point. Step 3 is then reported on both the full set and
# the chosen subset.
#
# Why the test has to be paired. Every population is measured at the SAME
# loci, so the per-locus He values of two districts are matched pairs, not two
# independent samples. The locus itself is the biggest source of variation
# (some amplicons are diverse everywhere), and pairing removes it. An
# unpaired test on these numbers mostly measures the loci, not the districts.
#
# Section 2b is the between-year question, which used to sit in the locus map
# script: is the 2022 versus 2023 difference biology or the pipeline version?
# It belongs here, because it needs the He VALUES and works locus by locus,
# and because this way ONE script decides which loci are usable.
#
# Inputs:
#   Moire_output_2022/*He_Results.txt, Moire_output_2023/*He_Results.txt
#   locus_map.rds   (from "0c. locus map.R")
# Outputs, in He_diagnostics/ unless said otherwise:
#   he_per_locus_both_years.csv      one row per locus: its He in each year
#   he_year_comparison.png           the same locus in both years, 600 dpi
#   he_compare_shared_loci.csv       district means on all loci vs shared loci
#   targets_working_both_years.rds   (main folder) the loci usable in both
#                                    years, read by "2. main data prep.R"
#   he_per_locus_population.csv      one row per locus x population
#   he_per_population.csv            one row per population: mean He + CI
#   he_per_locus_summary.csv         one row per locus, across populations,
#                                    with in_top saying whether it is in the
#                                    most-diverse subset
#   he_locus_subset_scan.csv         how the means and the year comparison
#                                    move with the number of loci used
#   he_locus_cutoff_choice.png       the ranked curve with the candidate cuts
#   he_subset_scan.png               population means as the subset grows
#   he_sensitivity_locus_set.csv/.docx  He per district AND per province, on
#                                    all loci and on each subset size
#                                    (sens_sizes: 10, 30, 50, 80), with the rank
#                                    on each
#   he_sensitivity_locus_set_agreement.csv  each subset against the full
#                                    panel: Spearman, largest He difference,
#                                    largest rank shift, how many units
#                                    reordered
#   he_sensitivity_locus_set.png     mean He against subset size, one line
#                                    per district or province
#   he_population_tests.csv/.docx    the comparisons, p < 0.05 in bold
#   he_by_population.png             step 1, the distribution per population
#   he_locus_ranked.png              step 2, the loci ranked by He
#   he_locus_heatmap.png             step 2, locus x population
#   he_mean_by_population.png        step 3, the means with their CI

library(tidyverse)
library(flextable)
library(officer)


# 1. Directory and input data -------------------------------------

directory <- "G:/My Drive/codigos/ANC_genetic_diversity"
out_dir   <- file.path(directory, "He_diagnostics")
dir.create(out_dir, showWarnings = FALSE)

moire_dir_2022 <- file.path(directory, "Moire_output_2022")
moire_dir_2023 <- file.path(directory, "Moire_output_2023")

locus_map <- readRDS(file.path(directory, "locus_map.rds"))

# A locus with He below this is not a locus with low diversity: it is a locus
# where MOIRE saw a single allele, so the amplicon failed or was dropped by
# that year's pipeline. Section 2b uses it to decide which loci are usable,
# and writes that list for the rest of the project.
he_dead <- 0.05

# TRUE = only the loci that worked in BOTH years, which section 2b derives
# below (and which script 2 then uses).
# FALSE = all diversity loci, which lets the dead 2022 amplicons back in.
use_working_only <- TRUE

# Which loci the headline He is computed on. No number is hardcoded: section
# 4b works the cut-off out from our own curve and this setting only says WHICH
# RULE to follow.
#   "knee"   the knee of our ranked He curve: where the curve stops falling
#            slowly and starts falling fast (the default, chosen by the data)
#   "he0.5"  every locus whose mean He is at least 0.5, and likewise
#            "he0.4", "he0.3", "he0.2"
#   a number a fixed count, e.g. 30 to follow the published analysis
#
# Set to 10 (Helena, 7/12/2026). The published analysis used 30; section 4b
# says whether 10 falls at a natural break in our own curve or in the middle
# of a smooth run, and the scan below shows what would change at other
# counts. To go back to the paper's number, change this one line to 30.
n_top_choice <- 10

dpi_out <- 600


# 2. Read the per-locus He ----------------------------------------
# One row per locus per district, in each year's folder. The district is in
# the file name, the same way script 2 reads it.

read_he <- function(dir_path, yr) {
  f <- list.files(dir_path, pattern = "He_Results.txt$", full.names = TRUE)
  if (!length(f)) stop("No He_Results files in ", dir_path)
  read_tsv(f, id = "file", show_col_types = FALSE) %>%
    mutate(year = yr,
           district = basename(file) %>%
             str_remove("^allele_table_") %>%
             str_remove("_filtered_He_Results.txt$"))
}

He_raw <- bind_rows(read_he(moire_dir_2022, 2022L),
                    read_he(moire_dir_2023, 2023L))

# the shared locus key, so the two years' names refer to the same amplicon
He_all <- He_raw %>%
  left_join(locus_map %>% select(target, locus = locus_2022), by = "locus") %>%
  rename(target_22 = target) %>%
  left_join(locus_map %>% select(target, locus = locus_2023), by = "locus") %>%
  mutate(target = coalesce(target_22, target)) %>%
  select(-target_22)

cat("\nLoci per year, diversity or not:\n")
He_all %>% count(year, is_diversity = !is.na(target)) %>% print(n = Inf)

# 2b. Is the 2022 vs 2023 difference biology or the pipeline? ----
# Moved here from the locus map script, because it needs the He values.
#
# Every diversity locus is measured in both years, so its He in 2022 can be
# put next to its He in 2023 and the difference taken WITHIN the locus. That
# removes the locus itself, which is the biggest source of variation, from the
# comparison.
#
# How to read it: a biological change in diversity moves some loci up and
# others down, so the differences scatter around their mean. A pipeline that
# calls more alleles moves nearly EVERY locus in the same direction. So the
# number to look at is not the mean difference, it is the PROPORTION of loci
# that moved up: around 50% is noise, above roughly 80% is systematic and the
# pipeline version is then the obvious candidate.

# post_stat_med is already MOIRE's posterior MEDIAN He for that locus in that
# district, so the summary across districts is the MEAN of those medians: the
# He of this project, the same quantity script 2 puts in the database.
he_year <- He_all %>%
  filter(!is.na(target), !is.na(post_stat_med)) %>%
  group_by(target, year) %>%
  summarise(He = mean(post_stat_med), .groups = "drop") %>%
  pivot_wider(names_from = year, values_from = He, names_prefix = "He_") %>%
  filter(!is.na(He_2022), !is.na(He_2023)) %>%
  mutate(diff = He_2023 - He_2022)

cat("\nLoci measured in both years:", nrow(he_year), "\n")
cat("mean difference (2023 - 2022):", round(mean(he_year$diff), 4), "\n")
cat("loci that went UP in 2023:", sum(he_year$diff > 0), "of", nrow(he_year),
    paste0("(", round(100 * mean(he_year$diff > 0)), "%)"), "\n")

cat("\nPaired tests on all loci measured in both years:\n")
print(t.test(he_year$He_2023, he_year$He_2022, paired = TRUE))
print(suppressWarnings(wilcox.test(he_year$He_2023, he_year$He_2022,
                                   paired = TRUE)))

# the dead loci: He of essentially zero in one year against a normal value in
# the other. That is a failed amplicon, not low diversity, and it is what
# drags a yearly mean down.
cat("\nLoci effectively dead (He <", he_dead, ") in each year:\n")
he_year %>%
  summarise(dead_2022 = sum(He_2022 < he_dead),
            dead_2023 = sum(He_2023 < he_dead),
            dead_both = sum(He_2022 < he_dead & He_2023 < he_dead)) %>%
  print(width = Inf)

cat("\nThe dead ones, listed so they can be looked at one by one:\n")
he_year %>% filter(He_2022 < he_dead | He_2023 < he_dead) %>%
  arrange(He_2022) %>% print(n = Inf)

cat("\nThe 10 loci that disagree most between the years:\n")
he_year %>% arrange(desc(abs(diff))) %>% slice_head(n = 10) %>% print()

# the same paired test with the dead loci taken out of BOTH years. This is the
# comparison to report: loci that worked in both years, and no locus kept in
# one year that failed in the other.
he_ok <- he_year %>% filter(He_2022 >= he_dead, He_2023 >= he_dead)

cat("\nLoci working in both years:", nrow(he_ok), "of", nrow(he_year), "\n")
cat("mean He 2022:", round(mean(he_ok$He_2022), 3),
    " mean He 2023:", round(mean(he_ok$He_2023), 3), "\n")
cat("loci up in 2023:", sum(he_ok$diff > 0), "of", nrow(he_ok),
    paste0("(", round(100 * mean(he_ok$diff > 0)), "%)"), "\n")

cat("\nPaired tests on the loci working in both years:\n")
print(t.test(he_ok$He_2023, he_ok$He_2022, paired = TRUE))
print(suppressWarnings(wilcox.test(he_ok$He_2023, he_ok$He_2022,
                                   paired = TRUE)))

# each point is one locus. Points on the dashed line mean the two years agree;
# a cloud sitting above it means 2023 is higher almost everywhere, which is
# the systematic shift.
p_year_scatter <- ggplot(he_year, aes(He_2022, He_2023)) +
  geom_point(aes(colour = He_2022 < he_dead | He_2023 < he_dead),
             size = 1.2, alpha = 0.75) +
  geom_abline(slope = 1, intercept = 0, colour = "#94A3B8",
              linetype = "dashed") +
  scale_colour_manual(values = c(`FALSE` = "#0C4A6E", `TRUE` = "#C2410C"),
                      labels = c("worked in both years",
                                 paste0("He < ", he_dead, " in one year")),
                      name = NULL) +
  coord_equal() +
  labs(x = "He 2022", y = "He 2023",
       title = "The same locus, both years",
       subtitle = paste0(sum(he_year$diff > 0), " of ", nrow(he_year),
                         " loci higher in 2023")) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "he_year_comparison.png"), p_year_scatter,
       width = 6.5, height = 6.5, dpi = dpi_out)

write_csv(he_year, file.path(out_dir, "he_per_locus_both_years.csv"))

# THE DECISION this section exists to make, written where the whole project
# can read it: the loci usable in both years.
working_targets <- he_ok$target

saveRDS(working_targets,
        file.path(directory, "targets_working_both_years.rds"))

cat("\ntargets_working_both_years.rds written:", length(working_targets),
    "loci\n")

# district means on all loci next to district means on the working loci, so
# the size of the panel effect is visible
he_compare <- He_all %>%
  filter(!is.na(target), !is.na(post_stat_med)) %>%
  group_by(year, district) %>%
  summarise(n_loci_all     = n(),
            meanHe_all     = mean(post_stat_med),
            n_loci_working = sum(target %in% working_targets),
            meanHe_working = mean(post_stat_med[target %in%
                                                  working_targets]),
            .groups = "drop") %>%
  mutate(difference = meanHe_working - meanHe_all)

cat("\nAll diversity loci vs the loci working in both years:\n")
he_compare %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf, width = Inf)

write_csv(he_compare, file.path(out_dir, "he_compare_shared_loci.csv"))


# 2c. The data everything below uses ------------------------------

he <- He_all %>%
  filter(!is.na(target), !is.na(post_stat_med)) %>%
  { if (use_working_only) filter(., target %in% working_targets) else . } %>%
  # the population: one district in one year, which is what MOIRE was run on
  mutate(population = paste(district, year)) %>%
  select(population, district, year, target, locus, He = post_stat_med)

cat("\nPopulations and loci:\n")
he %>%
  group_by(population) %>%
  summarise(n_loci = n_distinct(target), .groups = "drop") %>%
  print(n = Inf)

write_csv(he, file.path(out_dir, "he_per_locus_population.csv"))


# 3. STEP 1: how is He distributed across the loci? ---------------
# One box per population, with the loci as the points inside it. Ordered by
# median He so the populations can be read off left to right. This is the
# plot that says whether a mean is a fair summary at all: a tight box means
# the loci agree, a box spread from 0 to 1 means the mean is sitting in the
# middle of a very wide distribution.

pop_order <- he %>%
  group_by(population) %>%
  summarise(med = median(He), .groups = "drop") %>%
  arrange(med) %>%
  pull(population)

he <- he %>% mutate(population = factor(population, levels = pop_order))

p_box <- ggplot(he, aes(population, He)) +
  geom_boxplot(outlier.shape = NA, fill = "grey92", colour = "grey35") +
  geom_jitter(width = 0.18, size = 0.5, alpha = 0.35, colour = "#0C4A6E") +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.2,
               fill = "#C2410C", colour = "#C2410C") +
  coord_flip() +
  labs(x = NULL, y = "He per locus (MOIRE post_stat_med)",
       title = "He across the diversity loci, by population",
       subtitle = paste0("one point = one locus; the line in the box is ",
                         "the median, which is the summary used, and the ",
                         "diamond is the mean for comparison")) +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "he_by_population.png"), p_box,
       width = 9, height = 1 + 0.32 * n_distinct(he$population),
       dpi = dpi_out, limitsize = FALSE)

# and the same information as a density, which shows the shape rather than
# the quartiles: one curve per year, all populations of that year together
p_dens <- ggplot(he, aes(He, colour = factor(year), fill = factor(year))) +
  geom_density(alpha = 0.15, linewidth = 0.7) +
  labs(x = "He per locus", y = "Density", colour = "Year", fill = "Year",
       title = "Shape of the per-locus He distribution") +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "he_density_by_year.png"), p_dens,
       width = 7, height = 4.5, dpi = dpi_out)

cat("\nPer-locus He within each population (is the mean a fair summary?):\n")
he %>%
  group_by(population) %>%
  summarise(n_loci = n(), mean = mean(He), median = median(He),
            sd = sd(He), min = min(He), max = max(He),
            iqr = IQR(He), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf, width = Inf)


# 4. STEP 2: which loci are more variable than others? ------------
# Now the other way round: one row per LOCUS, summarised over the
# populations. A locus with He near 1 is highly polymorphic everywhere; one
# near 0 is effectively monomorphic and contributes nothing but drags the
# mean down. `sd_between` is how much that locus moves BETWEEN populations,
# which is what a diversity comparison actually rests on: a locus that is
# 0.9 everywhere cannot separate two districts.

locus_summary <- he %>%
  group_by(target) %>%
  summarise(n_pop      = n(),
            median_He  = median(He),
            mean_He    = mean(He),
            iqr_He     = IQR(He),
            min_He     = min(He),
            max_He     = max(He),
            range_He   = max(He) - min(He),
            sd_between = sd(He),
            .groups = "drop") %>%
  # ranked on the MEDIAN across populations, not the mean: a locus that
  # failed in one district would drag its mean down and push it out of the
  # subset, although it is perfectly diverse everywhere else
  arrange(desc(median_He), desc(mean_He)) %>%
  mutate(rank = row_number(),
         band = case_when(median_He >= 0.8 ~ "high (>= 0.8)",
                          median_He >= 0.5 ~ "moderate (0.5-0.8)",
                          median_He >= 0.1 ~ "low (0.1-0.5)",
                          TRUE             ~ "near-monomorphic (< 0.1)"))

cat("\nLoci per diversity band:\n")
locus_summary %>% count(band) %>% print(n = Inf)

cat("\nThe 15 most diverse loci:\n")
locus_summary %>% slice_head(n = 15) %>%
  select(target, median_He, mean_He, min_He, max_He, sd_between) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf, width = Inf)

cat("\nThe 15 least diverse loci:\n")
locus_summary %>% slice_tail(n = 15) %>%
  select(target, median_He, mean_He, min_He, max_He, sd_between) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf, width = Inf)

cat("\nThe 15 loci that vary most BETWEEN populations:\n")
locus_summary %>% arrange(desc(sd_between)) %>% slice_head(n = 15) %>%
  select(target, median_He, mean_He, min_He, max_He, sd_between) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf, width = Inf)

write_csv(locus_summary, file.path(out_dir, "he_per_locus_summary.csv"))

# every locus ranked, with the range it covers across populations
p_rank <- locus_summary %>%
  ggplot(aes(x = rank, y = median_He)) +
  geom_linerange(aes(ymin = min_He, ymax = max_He), colour = "grey75",
                 linewidth = 0.4) +
  geom_point(aes(colour = band), size = 0.9) +
  scale_colour_viridis_d(option = "inferno", begin = 0.15, end = 0.8) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Locus, ranked by median He across populations", y = "He",
       colour = NULL,
       title = "Every diversity locus, ranked",
       subtitle = "point = median across populations, line = min to max") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "he_locus_ranked.png"), p_rank,
       width = 9, height = 5, dpi = dpi_out)

# locus x population, so a locus that failed in ONE population is visible as
# a single pale cell rather than being hidden inside a mean
p_heat <- he %>%
  mutate(target = factor(target, levels = locus_summary$target)) %>%
  ggplot(aes(population, target, fill = He)) +
  geom_tile() +
  scale_fill_viridis_c(option = "inferno", limits = c(0, 1)) +
  labs(x = NULL, y = "Locus (ranked by median He)", fill = "He",
       title = "He per locus and population") +
  theme_minimal(base_size = 9) +
  theme(axis.text.y = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())

ggsave(file.path(out_dir, "he_locus_heatmap.png"), p_heat,
       width = 2 + 0.28 * n_distinct(he$population), height = 7,
       dpi = dpi_out, limitsize = FALSE)


# 4b. How many loci? ---------------------------------------------
# The comparison paper summarises diversity over the 30 MOST DIVERSE loci
# rather than over all of them, and the reason is section 4: a locus that is
# near-monomorphic everywhere adds a number close to zero to every
# population's mean and so only dilutes the differences between them.
#
# But 30 is their number, from their panel and their populations. If our own
# curve breaks after 25, or stays flat until 50, then 30 is arbitrary here.
# So the cut-off is chosen from our data and the choice is shown:
#
#   a) the ranked curve, with the candidate cut-offs drawn on it;
#   b) the "knee" of that curve, found as the rank furthest from the straight
#      line joining the first and the last locus, which is where the curve
#      stops falling slowly and starts falling fast;
#   c) how many loci clear fixed He thresholds (0.5, 0.4, 0.3), which is the
#      other defensible rule and does not depend on a count at all;
#   d) the mean He per population recomputed for each subset size, so it is
#      visible whether the ranking of the populations, and the between-year
#      difference, actually depend on where the line is drawn.
#
# The ranking uses the mean He ACROSS ALL POPULATIONS, never one population's
# own He. Ranking within a population and then comparing populations on those
# loci would select the loci that happen to be diverse in that population and
# guarantee the difference.

# b) the knee of the curve
curve <- locus_summary %>% arrange(rank) %>%
  transmute(rank, He = median_He)

x <- curve$rank; y <- curve$He
x1 <- x[1]; y1 <- y[1]; x2 <- x[length(x)]; y2 <- y[length(y)]
# perpendicular distance of each point from the line through the two ends
dist_line <- abs((y2 - y1) * x - (x2 - x1) * y + (x2 * y1 - y2 * x1)) /
  sqrt((y2 - y1)^2 + (x2 - x1)^2)
knee <- curve$rank[which.max(dist_line)]

cat("\nKnee of the ranked He curve: locus", knee,
    "(median He there:", round(curve$He[curve$rank == knee], 3), ")\n")

# c) fixed thresholds, the count-free alternative. This is the table that
# answers "why not 25 instead of 30": if the loci above 0.5 stop at 25 and
# the next one is at 0.12, the data has already drawn the line.
thresholds <- tibble(threshold = c(0.5, 0.4, 0.3, 0.2, 0.1)) %>%
  mutate(n_loci   = map_int(threshold, ~ sum(locus_summary$median_He >= .x)),
         next_He  = map_dbl(threshold, function(t) {
           nxt <- locus_summary$median_He[locus_summary$median_He < t]
           if (length(nxt) == 0) NA_real_ else max(nxt)
         }),
         gap = map_dbl(threshold, function(t) {
           inn <- locus_summary$median_He[locus_summary$median_He >= t]
           out <- locus_summary$median_He[locus_summary$median_He <  t]
           if (!length(inn) || !length(out)) NA_real_ else min(inn) - max(out)
         }))

cat("\nLoci clearing each He threshold (gap = how far the next locus down",
    "sits below the last one in):\n")
thresholds %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf)

# and the biggest single step anywhere in the ranked curve, which is the other
# way of finding a natural break
steps <- curve %>%
  mutate(drop = lag(He) - He) %>%
  filter(!is.na(drop)) %>%
  arrange(desc(drop))

cat("\nThe 10 biggest drops between consecutive loci (a big drop at rank k",
    "means k is a natural cut):\n")
steps %>% slice_head(n = 10) %>%
  transmute(cut_after = rank - 1, He_before = He + drop,
            He_after = He, drop) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf)

# the candidate cut-offs, all of them read off the data
candidates <- c(knee = knee,
                setNames(thresholds$n_loci, paste0("He>=", thresholds$threshold)),
                `biggest drop` = steps$rank[1] - 1)
candidates <- candidates[candidates >= 5 & candidates <= nrow(locus_summary)]
candidates <- candidates[!duplicated(candidates)]

cat("\nCandidate cut-offs from the data:\n")
print(candidates)

# the rule chosen at the top, turned into a number
n_top <- {
  if (is.numeric(n_top_choice)) {
    as.integer(n_top_choice)
  } else if (identical(n_top_choice, "knee")) {
    knee
  } else if (str_starts(n_top_choice, "he")) {
    sum(locus_summary$median_He >= as.numeric(str_remove(n_top_choice, "^he")))
  } else {
    stop("n_top_choice must be a number, \"knee\", or \"he0.5\"-style")
  }
}

cat("\nRule:", as.character(n_top_choice), "-> using the", n_top,
    "most diverse loci\n")

# Does the chosen number sit in a sensible place in OUR curve? These three
# lines are the check: the He of the last locus kept, the He of the first one
# dropped, and how far apart the two are. A big gap means the cut falls at a
# natural break; a gap of 0.01 means it falls in the middle of a smooth run
# of loci and a nearby number would do just as well, which is exactly what
# the scan below then shows.
he_in   <- locus_summary$median_He[n_top]
he_out  <- if_else(n_top < nrow(locus_summary),
                   locus_summary$median_He[min(n_top + 1, nrow(locus_summary))],
                   NA_real_)

cat("\nAt the cut: last locus kept He =", round(he_in, 3),
    ", first locus dropped He =", round(he_out, 3),
    ", gap =", round(he_in - he_out, 3), "\n")
cat("Nearest candidate the data itself suggests:",
    paste(names(candidates), unname(candidates), sep = " = ",
          collapse = ", "), "\n")

# the ranked curve with the candidates on it
p_choice <- curve %>%
  ggplot(aes(rank, He)) +
  geom_line(colour = "grey40") +
  geom_point(size = 0.8, colour = "#0C4A6E") +
  geom_vline(data = tibble(x = unname(candidates),
                           lab = paste0(names(candidates), ": ",
                                        unname(candidates))),
             aes(xintercept = x), linetype = "dashed", colour = "#C2410C",
             linewidth = 0.4) +
  geom_text(data = tibble(x = unname(candidates),
                          lab = paste0(names(candidates), ": ",
                                       unname(candidates))),
            aes(x = x, y = 0.98, label = lab), angle = 90, hjust = 1,
            vjust = -0.3, size = 2.8, colour = "#C2410C") +
  geom_vline(xintercept = n_top, colour = "#1D4ED8", linewidth = 0.7) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey55") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Locus, ranked by median He across populations",
       y = "Median He across populations",
       title = "Where to cut the locus list",
       subtitle = paste0("dashed = every candidate the data suggests, solid ",
                         "blue = the one in use (", n_top, "), grey = He 0.5")) +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "he_locus_cutoff_choice.png"), p_choice,
       width = 8, height = 5, dpi = dpi_out)

# d) does the answer depend on the cut-off?
top_targets_n <- function(n) locus_summary %>% slice_head(n = n) %>% pull(target)

n_all      <- nrow(locus_summary)
grid_sizes <- sort(unique(c(seq(5, n_all, by = 5), unname(candidates),
                            n_top, n_all)))
grid_sizes <- grid_sizes[grid_sizes >= 5 & grid_sizes <= nrow(locus_summary)]

subset_scan <- map_dfr(grid_sizes, function(n) {
  tg <- top_targets_n(n)
  d  <- he %>% filter(target %in% tg)
  
  pm <- d %>% group_by(population, year) %>%
    summarise(medianHe = median(He), .groups = "drop")
  
  # 2022 vs 2023 on this subset, paired by locus
  yw <- d %>% group_by(target, year) %>%
    summarise(He = median(He), .groups = "drop") %>%
    pivot_wider(names_from = year, values_from = He, names_prefix = "y") %>%
    drop_na()
  
  p_year <- if (nrow(yw) >= 5)
    suppressWarnings(wilcox.test(yw$y2022, yw$y2023, paired = TRUE))$p.value
  else NA_real_
  
  tibble(n_loci_used  = n,
         min_He_in_set = min(locus_summary$median_He[locus_summary$target %in% tg]),
         median_overall = median(d$He),
         mean_overall   = mean(d$He),
         sd_between_pop = sd(pm$medianHe),
         range_between_pop = max(pm$medianHe) - min(pm$medianHe),
         top_population = as.character(pm$population[which.max(pm$medianHe)]),
         p_year = p_year)
})

cat("\nHow the answer moves with the number of loci:\n")
subset_scan %>% mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
  print(n = Inf, width = Inf)

write_csv(subset_scan, file.path(out_dir, "he_locus_subset_scan.csv"))
write_csv(thresholds, file.path(out_dir, "he_locus_thresholds.csv"))

# the population means as the subset grows: flat lines mean the choice does
# not matter, crossing lines mean it does
scan_pop <- map_dfr(grid_sizes, function(n) {
  he %>% filter(target %in% top_targets_n(n)) %>%
    group_by(population, year) %>%
    summarise(medianHe = median(He), .groups = "drop") %>%
    mutate(n_loci_used = n)
})

p_scan <- ggplot(scan_pop, aes(n_loci_used, medianHe, group = population,
                               colour = factor(year))) +
  geom_line(alpha = 0.7) +
  geom_point(size = 0.8) +
  geom_vline(xintercept = n_top, linetype = "dashed", colour = "#C2410C") +
  scale_colour_viridis_d(option = "inferno", begin = 0.2, end = 0.7) +
  labs(x = "Number of most diverse loci used", y = "Median He",
       colour = "Year",
       title = "Does the choice of locus subset change the picture?",
       subtitle = "one line per population; dashed = the subset size in use") +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "he_subset_scan.png"), p_scan,
       width = 8, height = 5, dpi = dpi_out)

# the subset actually used from here on
top_targets <- top_targets_n(n_top)

cat("\nUsing the", n_top, "most diverse loci. Lowest median He in that set:",
    round(min(locus_summary$median_He[locus_summary$target %in% top_targets]), 3),
    "\n")

saveRDS(top_targets, file.path(directory,
                               paste0("targets_top", n_top, "_diverse.rds")))

locus_summary %>%
  mutate(in_top = target %in% top_targets) %>%
  write_csv(file.path(out_dir, "he_per_locus_summary.csv"))


# 5. STEP 3: He per population ------------------------------------
# One value per population, summarising the per-locus He of sections 2 to 4b.
# The median over the loci is the headline, the mean is kept beside it, and
# the CI is bootstrapped over loci.
#
# Everything from here on is computed TWICE, on the full diversity set and on
# the n_top most diverse loci, so the two can be read side by side and the
# locus choice is never hidden.

locus_sets <- list(all = sort(unique(he$target)))
locus_sets[[paste0("top", n_top)]] <- top_targets

set_label <- c(all = paste(length(locus_sets$all), "diversity loci"))
set_label[paste0("top", n_top)] <- paste(n_top, "most diverse loci")

# The headline summary is the MEDIAN over the loci, with the mean kept
# beside it so the two can be compared. The median is the right summary
# here: the per-locus He distribution is skewed and has a tail of
# near-monomorphic loci, and a median is not dragged by them.
#
# The CI is bootstrapped over loci (resampling the loci, 2000 times, and
# taking the 2.5th and 97.5th percentiles of the median), because a median
# has no simple standard error. It is the spread over loci, not MOIRE's own
# uncertainty per locus and not sampling error over women.

set.seed(1)
n_boot <- 2000

boot_ci <- function(x, fun = median, reps = n_boot) {
  if (length(x) < 3) return(c(NA_real_, NA_real_))
  b <- replicate(reps, fun(sample(x, length(x), replace = TRUE)))
  unname(quantile(b, c(0.025, 0.975), na.rm = TRUE))
}

pop_summary <- function(d) {
  d %>%
    group_by(population, district, year) %>%
    summarise(n_loci   = n(),
              medianHe = median(He),
              iqr      = IQR(He),
              q25      = unname(quantile(He, 0.25)),
              q75      = unname(quantile(He, 0.75)),
              meanHe   = mean(He),
              sd       = sd(He),
              # one bootstrap per population, so the two bounds come from
              # the same resamples
              ci       = list(boot_ci(He)),
              .groups  = "drop") %>%
    mutate(lower = map_dbl(ci, 1), upper = map_dbl(ci, 2)) %>%
    select(-ci) %>%
    arrange(desc(medianHe))
}

he_pop <- imap_dfr(locus_sets,
                   ~ pop_summary(filter(he, target %in% .x)) %>%
                     mutate(locus_set = unname(set_label[.y])))

cat("\nHe per population (median over loci, mean beside it), on each",
    "locus set:\n")
he_pop %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  arrange(locus_set, desc(medianHe)) %>%
  print(n = Inf, width = Inf)

# the two side by side, which is the comparison that justifies the choice
cat("\nFull set vs subset, median He per population:\n")
he_pop %>%
  select(population, locus_set, medianHe) %>%
  pivot_wider(names_from = locus_set, values_from = medianHe) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  print(n = Inf, width = Inf)

write_csv(he_pop, file.path(out_dir, "he_per_population.csv"))

p_mean <- he_pop %>%
  mutate(population = factor(as.character(population),
                             levels = rev(unique(as.character(
                               he_pop$population[order(he_pop$medianHe,
                                                       decreasing = TRUE)]))))) %>%
  ggplot(aes(medianHe, population, colour = factor(year))) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25,
                 linewidth = 0.5) +
  geom_point(size = 2) +
  facet_wrap(~ locus_set) +
  scale_colour_viridis_d(option = "inferno", begin = 0.2, end = 0.7) +
  labs(x = "Median He over the loci (bootstrap 95% CI across loci)",
       y = NULL, colour = "Year",
       title = "Median He per population") +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "he_mean_by_population.png"), p_mean,
       width = 11, height = 1 + 0.32 * n_distinct(he_pop$population),
       dpi = dpi_out, limitsize = FALSE)


# 5b. SENSITIVITY: how many of the most diverse loci? --------------
# The question: does it matter whether He is summarised over every diversity
# locus or only over the most diverse ones, and if it does, where does it
# stop mattering? So the same table is built for several subset sizes at
# once, not just the paper's 30.
#
# He here is the MEAN of post_stat_med, which is already MOIRE's posterior
# median per locus, so this is the same quantity the database carries.
#
# What to read: `difference` says how much the subset moves the VALUE, and
# the rank shift says whether it moves the ORDER of the districts, which is
# what the analysis rests on. A subset that changes the value but not the
# order is cosmetic. The size to report is the smallest one whose ranking
# still agrees with the full set, and 30 is only the paper's choice.
#
# The loci are ranked by their median He across ALL populations, never within
# one, so the selection cannot manufacture a difference between districts.
#
# The province comes from the metadata written by 0a and 0b, because the
# MOIRE output only knows the district.

# the headline count is compared against larger subsets and against every
# locus, so the sensitivity spans the whole range rather than only big sets
sens_sizes <- c(10, 30, 50, 80)
sens_sizes <- sort(unique(sens_sizes[sens_sizes < n_distinct(he$target)]))

meta_files <- file.path(directory, c("ANC22_metadata_clean.rds",
                                     "ANC23_metadata_clean.rds"))

if (all(file.exists(meta_files))) {
  
  # Only the three columns needed are taken from each year, BEFORE binding
  # them. Binding the whole tables fails, because a column can have a
  # different type in the two years (Run_number is a number in 2022 and text
  # like "Run3, Run5" in 2023), and nothing here needs those columns anyway.
  district_province <- map_dfr(meta_files, function(f) {
    readRDS(f) %>%
      transmute(district = str_squish(str_to_title(as.character(district))),
                province = str_squish(str_to_title(as.character(province))),
                year     = as.integer(year))
  }) %>%
    filter(!is.na(district), !is.na(province)) %>%
    distinct()
  
  # a district must sit in ONE province, or the province rows would double
  # count it
  dup_prov <- district_province %>% distinct(district, province) %>%
    count(district) %>% filter(n > 1)
  
  cat("\nDistricts assigned to more than one province (must be 0):",
      nrow(dup_prov), "\n")
  if (nrow(dup_prov) > 0) print(dup_prov, n = Inf)
  
  he_prov <- he %>%
    mutate(district = str_squish(str_to_title(as.character(district))),
           year = as.integer(year)) %>%
    left_join(district_province %>% distinct(district, province),
              by = "district")
  
  cat("\nLoci rows with no province (the district name does not match the",
      "metadata):", sum(is.na(he_prov$province)), "\n")
  if (any(is.na(he_prov$province)))
    he_prov %>% filter(is.na(province)) %>% distinct(district) %>%
    print(n = Inf)
  
  # the locus sets compared: all of them, then each subset size
  sens_sets <- c(list(all = sort(unique(he$target))),
                 set_names(map(sens_sizes, top_targets_n),
                           paste0("top", sens_sizes)))
  
  sens_labels <- c(all = paste0("All ", n_distinct(he$target)),
                   set_names(paste0("Top ", sens_sizes),
                             paste0("top", sens_sizes)))
  
  cat("\nLocus sets compared:", paste(unname(sens_labels), collapse = ", "),
      "\n")
  
  # one summary, used for every level and every locus set
  he_by <- function(d, unit, tg) {
    d %>%
      filter(target %in% tg) %>%
      group_by(unit_name = .data[[unit]], year) %>%
      summarise(n_loci = n_distinct(target),
                meanHe = mean(He),
                .groups = "drop") %>%
      mutate(level = unit, .before = 1)
  }
  
  sens <- imap_dfr(sens_sets, function(tg, nm) {
    bind_rows(he_by(he_prov, "district", tg),
              he_by(filter(he_prov, !is.na(province)), "province", tg)) %>%
      mutate(set_id = nm, locus_set = unname(sens_labels[nm]))
  }) %>%
    # ranked WITHIN level, year and locus set: 2022 and 2023 went through
    # different pipeline versions and are not comparable
    group_by(level, year, set_id) %>%
    mutate(rank = rank(-meanHe)) %>%
    ungroup()
  
  # every subset against the full set, unit by unit
  sens_base <- sens %>%
    filter(set_id == "all") %>%
    select(level, unit_name, year, meanHe_all = meanHe, rank_all = rank)
  
  sens_vs_all <- sens %>%
    filter(set_id != "all") %>%
    left_join(sens_base, by = c("level", "unit_name", "year")) %>%
    mutate(difference = meanHe - meanHe_all,
           rank_shift = rank - rank_all)
  
  cat("\nHe by district and province, on each locus set:\n")
  sens %>% arrange(level, year, set_id, desc(meanHe)) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
    print(n = Inf, width = Inf)
  
  # THE ANSWER to "is 30 enough": one row per locus set, level and year
  sens_agree <- sens_vs_all %>%
    group_by(level, year, locus_set) %>%
    summarise(n_units         = n(),
              n_loci          = max(n_loci),
              rho             = if (n() >= 3)
                suppressWarnings(cor(meanHe, meanHe_all,
                                     method = "spearman"))
              else NA_real_,
              mean_difference = mean(difference),
              max_difference  = max(abs(difference)),
              max_rank_shift  = max(abs(rank_shift)),
              units_reordered = sum(rank_shift != 0),
              # WHICH units move, not just how many: a swap in the middle of
              # the ranking matters much less than one at the top
              which_reordered = paste(unit_name[rank_shift != 0],
                                      collapse = ", "),
              .groups = "drop") %>%
    arrange(level, year, n_loci)
  
  cat("\nEach subset against ALL loci. rho = 1 and max_rank_shift = 0 means",
      "the subset tells the same story as the full panel:\n")
  sens_agree %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
    print(n = Inf, width = Inf)
  
  write_csv(sens, file.path(out_dir, "he_sensitivity_locus_set.csv"))
  write_csv(sens_agree,
            file.path(out_dir, "he_sensitivity_locus_set_agreement.csv"))
  
  # the same thing as a picture: one line per unit, He against subset size
  p_sens <- sens %>%
    mutate(n_in_set = n_loci) %>%
    ggplot(aes(n_in_set, meanHe, group = unit_name, colour = factor(year))) +
    geom_line(alpha = 0.7) +
    geom_point(size = 0.9) +
    facet_wrap(~ str_to_title(level)) +
    scale_colour_viridis_d(option = "inferno", begin = 0.2, end = 0.7) +
    labs(x = "Number of most diverse loci used", y = "Mean He",
         colour = "Year",
         title = "Does the number of loci change the picture?",
         subtitle = "one line per district or province") +
    theme_minimal(base_size = 11)
  
  ggsave(file.path(out_dir, "he_sensitivity_locus_set.png"), p_sens,
         width = 9, height = 5, dpi = dpi_out)
  
} else {
  message("ANC22_metadata_clean.rds / ANC23_metadata_clean.rds not found, ",
          "so the province rows cannot be built. Run 0a and 0b first.")
  sens <- tibble(); sens_agree <- tibble()
}


# 6. STEP 3b: do the populations differ? -------------------------
# Three tests, all PAIRED BY LOCUS, because every population is measured at
# the same loci:
#
#   Friedman        all populations at once, locus as the block. The overall
#                   question: is any population different from the others?
#                   Non-parametric, so the skew of He does not matter.
#   Paired Wilcoxon every pair of populations, one difference per locus,
#                   p adjusted with Benjamini-Hochberg over the pairs.
#   Year            2022 vs 2023, pairing each locus with itself.
#
# Friedman needs a complete block design, so only the loci measured in EVERY
# population go in; the number used is printed and reported in the table.

run_tests <- function(d) {
  wide <- d %>%
    select(target, population, He) %>%
    pivot_wider(names_from = population, values_from = He)
  
  complete_loci <- wide %>% drop_na()
  pops <- as.character(sort(unique(d$population)))
  
  out <- tibble()
  
  if (nrow(complete_loci) >= 3 && length(pops) >= 2) {
    fr <- friedman.test(as.matrix(complete_loci[, -1]))
    out <- bind_rows(out, tibble(
      comparison = "All populations (Friedman, locus as block)",
      n_loci = nrow(complete_loci), statistic = unname(fr$statistic),
      p = fr$p.value, test = "Friedman"))
  }
  
  if (length(pops) >= 2) {
    prs <- t(combn(pops, 2))
    pair_tests <- map_dfr(seq_len(nrow(prs)), function(i) {
      a <- prs[i, 1]; b <- prs[i, 2]
      dd <- wide %>% select(target, all_of(c(a, b))) %>% drop_na()
      if (nrow(dd) < 5) return(tibble())
      x <- dd[[a]]; y <- dd[[b]]
      w <- suppressWarnings(wilcox.test(x, y, paired = TRUE))
      tibble(comparison = paste(a, "vs", b), n_loci = nrow(dd),
             mean_a = median(x), mean_b = median(y),
             difference = median(y - x), loci_up = sum(y > x),
             statistic = unname(w$statistic), p = w$p.value,
             test = "Paired Wilcoxon")
    })
    if (nrow(pair_tests) > 0)
      out <- bind_rows(out, mutate(pair_tests,
                                   p_adj = p.adjust(p, method = "BH")))
  }
  
  year_wide <- d %>%
    group_by(target, year) %>%
    summarise(He = median(He), .groups = "drop") %>%
    pivot_wider(names_from = year, values_from = He, names_prefix = "y") %>%
    drop_na()
  
  if (nrow(year_wide) >= 5 && all(c("y2022", "y2023") %in% names(year_wide))) {
    wy <- suppressWarnings(wilcox.test(year_wide$y2022, year_wide$y2023,
                                       paired = TRUE))
    ty <- t.test(year_wide$y2023, year_wide$y2022, paired = TRUE)
    out <- bind_rows(out, tibble(
      comparison = "2022 vs 2023 (same locus both years)",
      n_loci = nrow(year_wide), mean_a = median(year_wide$y2022),
      mean_b = median(year_wide$y2023),
      difference = median(year_wide$y2023 - year_wide$y2022),
      loci_up = sum(year_wide$y2023 > year_wide$y2022),
      statistic = unname(wy$statistic), p = wy$p.value,
      test = "Paired Wilcoxon"))
    out <- bind_rows(out, tibble(
      comparison = "2022 vs 2023 (same locus both years)",
      n_loci = nrow(year_wide), difference = unname(ty$estimate),
      statistic = unname(ty$statistic), p = ty$p.value, test = "Paired t"))
  }
  
  out
}

tests <- imap_dfr(locus_sets,
                  ~ run_tests(filter(he, target %in% .x)) %>%
                    mutate(locus_set = unname(set_label[.y])))

# a column that no test filled in is created empty, so the table below
# cannot fail on a missing column
for (cl in c("mean_a", "mean_b", "difference", "loci_up", "p_adj"))
  if (!cl %in% names(tests)) tests[[cl]] <- NA_real_

cat("\nTests:\n")
tests %>% mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
  arrange(locus_set, test, comparison) %>%
  print(n = Inf, width = Inf)

write_csv(tests, file.path(out_dir, "he_population_tests.csv"))


# 7. The Word table ----------------------------------------------
# p < 0.05 in bold, as in every other table of this project.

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

tests_tab <- tests %>%
  arrange(locus_set, test, comparison) %>%
  transmute(`Locus set` = locus_set,
            Comparison = comparison,
            Test       = test,
            `Loci`     = n_loci,
            `Median He (first)`  = round(mean_a, 3),
            `Median He (second)` = round(mean_b, 3),
            `Median difference`  = round(difference, 3),
            `Loci higher in second` = loci_up,
            p     = p_fmt(p),
            p_adj = p_fmt(p_adj)) %>%
  mutate(across(everything(), ~ replace_na(as.character(.x), "-")))

ft <- flextable(tests_tab) %>%
  set_caption(paste0(
    "He compared between populations, paired by locus. He per population ",
    "is the MEDIAN of MOIRE's per-locus post_stat_med, over the ",
    if (use_working_only) "loci that worked in both years"
    else "diversity loci",
    " and, separately, over the ", n_top, " most diverse of them (ranked by ",
    "mean He across all populations, never within one). ",
    "Every population is measured at the same loci, so the comparisons ",
    "are paired by locus: the Friedman test asks whether any population ",
    "differs, with the locus as the block, and each pair of populations is ",
    "compared with a paired Wilcoxon test, p adjusted with ",
    "Benjamini-Hochberg across the pairs. p < 0.05 in bold.")) %>%
  theme_booktabs() %>%
  fontsize(size = 8, part = "all") %>%
  autofit() %>%
  set_table_properties(layout = "fixed")

ft <- bold_p(ft, tests_tab)
print(ft)

save_as_docx(ft, path = file.path(out_dir, "he_population_tests.docx"),
             pr_section = prop_section(
               page_size = page_size(orient = "landscape")))

cat("\nDone. he_per_population.csv holds the median and mean He per population on BOTH",
    "locus sets, and he_locus_subset_scan.csv says how much the choice of",
    "subset moves the answer. Nothing downstream changes until script 2 is",
    "pointed at targets_top", n_top, "_diverse.rds.\n")


# 7b. The sensitivity table in Word -------------------------------
# One row per district-year and per province-year, with the mean He and the
# rank on each locus set side by side. Same formatting rules as every other
# table of this project. There is no p column on purpose: the subsets are
# nested and measured on the same samples, so a test between them would not
# mean anything. The sensitivity question is whether the VALUE and the ORDER
# move, which is what the table and its caption say.

if (nrow(sens) > 0) {
  
  sens_doc <- sens %>%
    mutate(locus_set = factor(locus_set, levels = unname(sens_labels))) %>%
    select(level, unit_name, year, locus_set, meanHe, rank) %>%
    mutate(meanHe = round(meanHe, 3)) %>%
    pivot_wider(names_from = locus_set, values_from = c(meanHe, rank),
                names_glue = "{locus_set}: {.value}") %>%
    rename_with(~ str_replace(.x, ": meanHe", " (He)")) %>%
    rename_with(~ str_replace(.x, ": rank", " (rank)")) %>%
    arrange(level, year, .data[[paste0(sens_labels[["all"]], " (rank)")]]) %>%
    rename(Level = level, Unit = unit_name, Year = year) %>%
    mutate(Level = str_to_title(Level)) %>%
    mutate(across(everything(), ~ replace_na(as.character(.x), "-")))
  
  agree_txt <- sens_agree %>%
    mutate(txt = paste0(level, " ", year, ", ", locus_set, ": rho = ",
                        round(rho, 3), ", largest rank shift ",
                        max_rank_shift, ", largest He difference ",
                        round(max_difference, 3))) %>%
    pull(txt) %>% paste(collapse = "; ")
  
  ft_sens <- flextable(sens_doc) %>%
    set_caption(paste0(
      "Sensitivity of He to the number of loci used, by district and by ",
      "province. He is the mean of MOIRE's per-locus post_stat_med, over ",
      "all ", n_distinct(he$target), " diversity loci and over the ",
      paste(sens_sizes, collapse = ", "), " most diverse of them. The loci ",
      "are ranked by their median He across ALL populations, never within ",
      "one, so the selection cannot manufacture a difference between ",
      "districts. Ranks are within each level, year and locus set. ",
      "Agreement with the full panel: ", agree_txt,
      ". The two years were processed with different MAD4HatTeR versions, ",
      "so He is not comparable between 2022 and 2023 and no between-year ",
      "difference should be read from this table.")) %>%
    theme_booktabs() %>%
    fontsize(size = 8, part = "all") %>%
    autofit() %>%
    set_table_properties(layout = "fixed")
  
  print(ft_sens)
  save_as_docx(ft_sens,
               path = file.path(out_dir, "he_sensitivity_locus_set.docx"),
               pr_section = prop_section(
                 page_size = page_size(orient = "landscape")))
  
  cat("\nhe_sensitivity_locus_set.docx written:", nrow(sens_doc), "rows,",
      length(sens_labels), "locus sets\n")
}
