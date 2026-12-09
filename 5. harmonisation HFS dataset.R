# HFS: the ANC prevalence of each district-year, the ANC/HFS matching FLAG,
# and the minimum-sample rule. Reads script 4's HFS output.
#
# THIS IS A COMMON OUTPUT, NOT AN OBJECTIVE 1 ONE (Helena, 7/12/2026)
# Its output goes in the main folder beside ANC_final.rds, because every
# objective reads it: objective 1 compares the two populations, objective 2
# relates each to its own districts' transmission. Nothing here is specific
# to one of them, and nothing here is restricted to the districts the two
# populations share.
#
# WHAT THIS SCRIPT IS NOW, AND WHAT IT USED TO BE (Helena, 7/12/2026)
# It used to do all of the HFS preparation: rename every column to its ANC
# name, build the month, the season and the polyclonal call, attach the
# annual and monthly incidence, then flag and filter. Script 4 now does the
# first three for BOTH arms, in its section 1c, so that ANC and HFS cannot
# end up carrying different numbers from two copies of the same code.
#
# What is left here is the part that is genuinely about comparing the two
# populations, which is objective 1's question and nobody else's:
#   the ANC prevalence of each district-year, READ from the table 0a writes
#   which districts are in one population and not the other
#   the matched_dy flag: does this HFS district-year also have ANC?
#   the minimum genotyped infections per district-year
# So this file is much shorter than it was. That is the point, not a sign
# that something was lost: the renames and the incidence joins did not
# disappear, they moved one step earlier and now serve both arms.
#
# WHERE THIS SITS IN THE CHAIN
#   0a metadata prep 2022 -> ANC_prevalence_dy.rds   (every district-year)
#   4  incidence  -> ANC_final.rds AND HFS_with_incidence.rds   (both arms)
#   5  this script -> HFS_harmonised.rds                         (HFS only)
# It reads script 4's HFS output and writes a DIFFERENT file. It also reads
# ANC_final.rds, which is why it runs after script 4 and not before.
#
# THE MATCHING IS A FLAG AND THERE IS NO WAY TO MAKE IT A FILTER
# Comparing ANC with HFS is only fair where both come from the same district
# in the same year, which is what objective 1 needs. Objective 2 does not
# need it at all: there each population is related to the transmission of
# its own districts, and dropping an HFS district-year because no pregnant
# woman was sampled there only costs precision. So the matching is carried
# as `matched_dy` and applied by the scripts that want it: 6b, 6c and 6e
# filter on it, and the 07 series keeps everything. This script itself never
# drops a district-year for being unmatched, and has no option to.
#
# WHAT READS THIS FILE
#   objective 1: 6b, 6c, 6e, which filter on matched_dy themselves
#   objective 2: 07_prep_district_year.R, which ignores matched_dy and uses
#                every district-year of each population
# Those scripts previously read it from objective1_genomics/. It is now in
# the main folder, so their path needs the folder dropped.
# ANC for objective 2 comes from ANC_final.rds, out of script 4, not from
# here: this script is HFS only.
# Those scripts used to read this file from objective1_genomics/. It is now
# in the main folder, so their path needs that folder dropped.

library(tidyverse)
library(stringi)     # for stri_trans_general, to strip accents from names


# 1. Settings and input data --------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

# The MAIN folder, not objective1_genomics/: this is prepared data that every
# objective reads, so it sits beside ANC_final.rds and the other databases.
# Only a script whose output belongs to one objective writes into that
# objective's folder.
out_dir   <- directory

# The minimum genotyped infections in a district-year, below which the
# district-year is not a sample of that district-year and is removed. 25, the
# same number as section 9c of "2c. main data prep.R" applies to ANC: both
# populations have to be built with the SAME inclusion rule or the
# comparisons are not comparing like with like.
#
# On Helena's district counts (7/12/2026) 20 and 25 give exactly the same
# HFS district-years: every one is either 25 or more, or 13 or fewer, with
# nothing in between. So this number is not a close call on the data as it
# stands.
min_women <- 15

hfs_file <- file.path(directory, "HFS_with_incidence.rds")
anc_file <- file.path(directory, "ANC_final.rds")

if (!file.exists(hfs_file))
  stop("HFS_with_incidence.rds is not in ", directory,
       ".\nRun '4. incidence.R' first: it writes both arms.", call. = FALSE)
if (!file.exists(anc_file))
  stop("ANC_final.rds is not in ", directory,
       ".\nRun '4. incidence.R' first.", call. = FALSE)

# The prevalence of every district-year, computed once in
# "0a. metadata prep 2022.R" over the whole master. This script used to
# recompute it from GenMoz_Master_ANC.csv, which was the third of four copies
# of the same calculation in the chain.
prev_file <- file.path(directory, "ANC_prevalence_dy.rds")

if (!file.exists(prev_file))
  stop("ANC_prevalence_dy.rds is not in ", directory,
       ".\nRun '0a. metadata prep 2022.R' first: it writes the prevalence ",
       "of every district-year in the master.", call. = FALSE)

HFS_inc       <- readRDS(hfs_file)
ANC_final     <- readRDS(anc_file)
prevalence_dy <- readRDS(prev_file)

cat("\nHFS rows from script 4:", nrow(HFS_inc), "\n")
cat("ANC rows from script 4:", nrow(ANC_final), "\n")


# 1b. Did script 4 do its job? ------------------------------------
# Every column below is script 4's work: its section 1c renames the first
# four and derives season and polyclonal_infection, and its incidence
# sections attach the rest. If any is missing, the copy of script 4 that ran
# is an older one, and the right fix is to re-run the current script 4 rather
# than to patch the columns back in here, which is what this script used to
# do and what caused the two arms to drift.

from_script_4 <- c(
  SampleID = "1c, renamed from sample_id",
  NIDA     = "1c, renamed from nida",
  Naive_coi = "1c, renamed from naive_coi",
  meanHe    = "1c, renamed from mean_he",
  month     = "1c, derived from the date",
  season    = "1c, rainy Nov-Apr, same rule as ANC",
  polyclonal_infection = "1c, prob_polyclonal > 0.5, same rule as ANC",
  population = "1c, the arm label",
  incidence_1000 = "the annual incidence join",
  transmission_intensity = "the WHO cut-offs on annual incidence",
  annual_cases = "the annual incidence file",
  pop_total    = "the district population",
  monthly_cases = "the monthly incidence join",
  monthly_incidence_1000 = "the monthly incidence join"
)

lacking <- setdiff(names(from_script_4), names(HFS_inc))

if (length(lacking) > 0) {
  cat("\nMissing from HFS_with_incidence.rds:\n")
  walk(lacking, ~ cat("  ", .x, "  <- ", from_script_4[[.x]], "\n", sep = ""))
  cat("\nIts columns are:\n"); print(names(HFS_inc))
  stop(length(lacking), " column(s) that script 4 is supposed to create are ",
       "not there. Re-run the current 'scripts/clean/4. incidence.R' (the ",
       "one with section 1c) and then this script.", call. = FALSE)
}
cat("\nEvery column script 4 is responsible for is present.\n")

# district spelling, which 1c title-cases on both arms. Lower case here means
# an older script 4 again, and it matters: "chemba" and "Chemba" stack as two
# different districts.
if (any(HFS_inc$district != str_to_title(HFS_inc$district), na.rm = TRUE)) {
  print(head(unique(HFS_inc$district), 10))
  message("The HFS districts are not title case, so they will not stack ",
          "with ANC. Re-run the current script 4.")
}


# 2. The district key ---------------------------------------------
# NOT BUILT HERE any more. `district_key` is on both arms by the time they
# reach this script: 0a and 0b put it on ANC, and section 1c of
# "4. incidence.R" puts it on HFS. This script used to hold its own copy of
# the rule AND its own copy of the incidence-file lookup, so a district added
# in script 4 and not here would have gone unmatched in silence.
#
# `key_inc`, the incidence-file spelling, is script 4's business and is not
# needed here: nothing in this script joins the incidence file.

has_key <- tibble(arm   = c("HFS_with_incidence.rds", "ANC_final.rds"),
                  found = c("district_key" %in% names(HFS_inc),
                            "district_key" %in% names(ANC_final)))

if (any(!has_key$found)) {
  print(has_key)
  stop("A file has no district_key column. Re-run '4. incidence.R': its ",
       "section 1c puts the key on both arms.", call. = FALSE)
}

HFS_sel  <- HFS_inc
n_before <- nrow(HFS_sel)

cat("\nDistricts in HFS, on the key:", n_distinct(HFS_sel$district_key), "\n")
cat("Districts in ANC, on the key:",
    n_distinct(ANC_final$district_key), "\n")


# 3. The ANC prevalence of each district-year ---------------------
# % RDT positive among ALL women in the ANC master with a Positivo/Negativo
# result, per district and year.
#
# ATTACHED TO HFS ON PURPOSE, and it is the PREGNANT WOMEN's prevalence, not
# the children's. It is the transmission of the district-year, used as a
# shared exposure for both arms. It is NOT the HFS arm's own positivity rate,
# and it must never be used as a per-arm outcome: compared between arms it
# would be the ANC number on both sides. The children's own positivity is not
# computed anywhere in this chain.

# Read, not recomputed. The table 0a writes holds district_key, year,
# n_tested, n_positive, prevalence and the primigravid and multigravid
# counts, for every district-year of every year in the master, so this join
# also reaches the HFS district-years where no ANC woman was sequenced and
# which are therefore absent from ANC_final.
#
# `district` is dropped from it: HFS keeps its own spelling of the name, and
# only the key is used to meet the master.
prevalence_dy <- prevalence_dy %>% select(-any_of("district"))

cat("\nPrevalence table read from ANC_prevalence_dy.rds:",
    nrow(prevalence_dy), "district-years\n")

HFS_sel <- HFS_sel %>%
  select(-any_of(c("n_tested", "n_positive", "prevalence"))) %>%
  left_join(prevalence_dy, by = c("district_key", "year"),
            relationship = "many-to-one")

stopifnot(nrow(HFS_sel) == n_before)

cat("\nHFS district-years with no ANC prevalence (no ANC women tested",
    "there that year):\n")
HFS_sel %>% filter(is.na(prevalence)) %>%
  count(province, district, year) %>% print(n = Inf)


# 4. Which districts are in one population and not the other ------
# Compared on the normalised key, by district AND year, so a district
# sampled in 2022 only is not counted as shared in 2023.

anc_dy <- ANC_final %>%
  count(district_key, year, name = "n_ANC")

hfs_dy <- HFS_sel %>%
  count(province, district_key, year, name = "n_HFS")

districts_compared <- full_join(hfs_dy, anc_dy,
                                by = c("district_key", "year")) %>%
  mutate(n_HFS = replace_na(n_HFS, 0),
         n_ANC = replace_na(n_ANC, 0),
         in_which = case_when(n_HFS > 0 & n_ANC > 0 ~ "both",
                              n_HFS > 0             ~ "HFS only",
                              TRUE                  ~ "ANC only")) %>%
  arrange(year, in_which, district_key)

districts_compared %>% print(n = Inf)
cat("\nDistrict-years by which population has them:\n")
count(districts_compared, year, in_which) %>% print()

write_csv(districts_compared, file.path(out_dir, "districts_ANC_vs_HFS.csv"))


# 5. The matched_dy flag ------------------------------------------
# A FLAG, and there is no switch to turn it into a filter. Every district of
# every year stays in the output, whether or not the other population has it.
#
# Why: comparing ANC with HFS is only fair where both come from the same
# district in the same year, which is objective 1's problem, and 6b, 6c and
# 6e solve it by filtering on this column themselves. Objective 2 relates
# each population to the transmission of its OWN districts, so dropping an
# HFS district-year because no pregnant woman was sampled there would only
# throw away data. One table, every district, and the scripts that need the
# restriction apply it.

both_dy <- districts_compared %>%
  filter(in_which == "both") %>%
  select(district_key, year) %>%
  mutate(matched_dy = TRUE)

HFS_matched <- HFS_sel %>%
  left_join(both_dy, by = c("district_key", "year"),
            relationship = "many-to-one") %>%
  mutate(matched_dy = replace_na(matched_dy, FALSE))

stopifnot(nrow(HFS_matched) == n_before)

cat("\nHFS samples by whether their district-year also has ANC:\n")
count(HFS_matched, year, matched_dy) %>% print(n = Inf)

cat("\nNo district-year is removed for being unmatched: they are KEPT and",
    "flagged.\n6b, 6c and 6e filter on matched_dy themselves; the 07 series",
    "uses every district.\n")

cat("\nHFS district-years with no ANC counterpart, which are kept:\n")
HFS_sel %>%
  anti_join(both_dy, by = c("district_key", "year")) %>%
  count(province, district, year, name = "n_unmatched") %>%
  print(n = Inf)


# 6. The minimum genotyped infections per district-year -----------
# The same rule 2c applies to ANC, applied here to HFS. Nothing disappears
# quietly: what goes is printed and written out, and `n_district_year` stays
# on every row that is kept, so an analysis can weight by it or restrict
# further without going back to the prep.
#
# THE NUMBER IS IN TWO PLACES AND IN ONLY TWO (Helena, 8/12/2026): section 9c
# of 2c for ANC, and here for HFS. They are two different databases, each
# filtered once in the script that builds it. 07_prep_district_year.R used to
# apply it a third time, which made it the only copy that bound: lowering it
# in 2c changed nothing downstream and the ANC associations looked as though
# they had vanished. It filters nothing now. If you change this number,
# change 2c's too.
#
# What the old comment here said about belt and braces was wrong: a rule
# applied in three places is not a safety net, it is three chances to
# disagree, and the last one to run wins.

HFS_matched <- HFS_matched %>%
  group_by(district_key, year) %>%
  mutate(n_district_year = n()) %>%
  ungroup()

dropped_hfs <- HFS_matched %>%
  filter(n_district_year < min_women) %>%
  count(province, district, year, n_district_year)

cat("\nHFS district-years with fewer than", min_women,
    "genotyped infections, REMOVED:\n")
print(dropped_hfs, n = Inf)
cat("\nChildren removed:", sum(dropped_hfs$n), "of", nrow(HFS_matched), "\n")

write_csv(dropped_hfs, file.path(out_dir, "HFS_district_years_dropped.csv"))

HFS_matched <- HFS_matched %>% filter(n_district_year >= min_women)

cat("\nAfter the filter:\n")
count(HFS_matched, year) %>% print()
HFS_matched %>% distinct(district, year, n_district_year) %>%
  arrange(district, year) %>% print(n = Inf)

# Removing an HFS district-year can leave its ANC counterpart without one, so
# the matching is no longer symmetric after the filter. 6b, 6c and 6e restrict
# to the district-years present in both populations, so they handle it, but
# the size of it is worth seeing here.
cat("\nANC district-years left with no HFS counterpart after the filter:\n")
anc_dy %>%
  anti_join(HFS_matched %>% distinct(district_key, year),
            by = c("district_key", "year")) %>%
  print(n = Inf)


# 7. Save ---------------------------------------------------------
# The ANC column names and order, so ANC and HFS can be stacked with
# bind_rows(). Everything here came from script 4 except prevalence,
# n_tested, n_positive, matched_dy and n_district_year, which are this
# script's own work.

HFS_harmonised <- HFS_matched %>%
  select(SampleID, NIDA, population,
         # district_key MUST be here. It is the identity of a district-year
         # for every script downstream, which join on it rather than on the
         # spelling. Left out of this list on 8/12/2026, it reached
         # 07_prep_district_year.R as NA on all 2,687 HFS rows, so every HFS
         # district collapsed into one group carrying 17 different
         # incidences, and the first thing that grouped by it stopped.
         province, district, district_key, us, year, month, season,
         age, parasitemia,
         # the incidence variables and the denominators the count models of
         # objective 2 need, all attached by script 4
         incidence_1000, transmission_intensity, annual_cases, pop_total,
         monthly_cases, monthly_incidence_1000,
         any_of("monthly_incidence_raw_1000"),
         # this script's own columns
         prevalence, n_tested, n_positive,
         Naive_coi, post_effective_coi_med, prob_polyclonal,
         polyclonal_infection, meanHe, Reads,
         # MOIRE's within-host relatedness, per sample, only if the file has
         # it. NOT the same thing as Dcifer's pct_related, which is between
         # hosts and lives at district-year level. There is no Dcifer run on
         # HFS, so HFS has no pct_related at all and never will until there
         # is one.
         any_of("post_relatedness_med"),
         # carried so the inclusion rule and the matching are visible
         # downstream and nobody has to recompute them
         n_district_year, matched_dy)

# the select() above is an explicit list, so a column that is not named in it
# is dropped silently. These are the ones every script downstream joins or
# groups on, so their absence is an error here and not a surprise later.
must_keep <- c("SampleID", "district", "district_key", "year",
               "incidence_1000", "prevalence", "n_district_year")
lost <- setdiff(must_keep, names(HFS_harmonised))

if (length(lost) > 0)
  stop("These columns are not in the saved table and everything downstream ",
       "needs them: ", str_flatten(lost, collapse = ", "),
       ". Add them to the select() above.", call. = FALSE)

cat("\nEvery column the downstream scripts need is on the table.\n")

cat("\nWithin-host relatedness (post_relatedness_med) present:",
    "post_relatedness_med" %in% names(HFS_harmonised), "\n")

cat("\nFinal HFS table:", nrow(HFS_harmonised), "children,",
    HFS_harmonised %>% distinct(district, year) %>% nrow(), "district-years,",
    n_distinct(HFS_harmonised$district), "districts\n")

count(HFS_harmonised, year, district) %>% print(n = Inf)

saveRDS(HFS_harmonised, file.path(out_dir, "HFS_harmonised.rds"))
write_csv(HFS_harmonised, file.path(out_dir, "HFS_harmonised.csv"))

cat("\nDone. HFS_harmonised.rds is THE HFS table, in the main folder,",
    "with every district of every year in it.\n")
cat("matched_dy marks the district-years ANC also has. It is a column, not",
    "a filter: 6b, 6c and 6e apply it, the 07 series ignores it.\n")
cat("ANC comes from ANC_final.rds, out of script 4: this script is HFS",
    "only.\n")
