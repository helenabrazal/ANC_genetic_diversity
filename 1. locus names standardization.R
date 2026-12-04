# ================================================================
# 0c. Locus map: 2022 names <-> 2023 names
# ----------------------------------------------------------------
# WHY THIS EXISTS
# The two years name the same amplicons differently, because they were run
# with different versions of the MAD4HatTeR pipeline:
#
#   2022 (old)   Pf3D7_01_v3-145388-145662-1A    full amplicon with primers,
#                                                diversity marked by "-1A"
#   2023 (new)   Pf3D7_01_v3-0145420-0145630     inner region only, padded to
#                                                7 digits, diversity marked by
#                                                the pool column "D1.1"
#
# EPPIcenter publish the official conversion table, so nothing has to be
# guessed from the coordinates:
#   mad4hatter/panel_information/D1.1/target_id_conversion_table.tsv
# Two columns, new_name and old_name, 170 rows: 165 P. falciparum diversity
# targets plus 5 species-identification targets (knowlesi, malariae, ovale,
# vivax), which are not P. falciparum and do not belong in the diversity set.
#
# This is only needed for anything compared PER LOCUS between years: He,
# Dcifer / IBD, allele frequencies. Anything per sample (naive COI, eCOI,
# polyclonal) just counts alleles within a woman and does not care.
#
# WHERE IT SITS IN THE PIPELINE
# It is a lookup table, so it runs EARLY: it needs only the conversion table
# and the names of the loci each year measured, and it never changes once
# built. Everything that compares loci between years then reads its output.
#
# It does NOT analyse He. It opens the He files for one reason only: those
# files have one row per locus, so they are the cleanest list of which
# amplicons MOIRE actually used in each year. The He VALUES are never touched
# here. The 2022 versus 2023 He comparison, the paired tests per locus and the
# dead-locus decision live in "1b. He across loci.R", which owns He.
#
# OUTPUT: locus_map.rds / .csv, one row per diversity amplicon, with a shared
# key `target`.
# ================================================================

library(tidyverse)

directory <- "G:/My Drive/codigos/ANC_genetic_diversity"

moire_dir_2022 <- file.path(directory, "Moire_output_2022")
moire_dir_2023 <- file.path(directory, "Moire_output_2023")

# the conversion table: a local copy if it is there, otherwise downloaded
conv_file <- file.path(directory, "target_id_conversion_table.tsv")
conv_url  <- paste0("https://raw.githubusercontent.com/EPPIcenter/mad4hatter/",
                    "develop/panel_information/D1.1/",
                    "target_id_conversion_table.tsv")


# 1. The conversion table -----------------------------------------

if (!file.exists(conv_file)) {
  download.file(conv_url, conv_file)
}

conv <- read_tsv(conv_file, show_col_types = FALSE)

# checks: 170 rows, two columns, no duplicated name on either side
cat("Conversion table rows:", nrow(conv), "\n")
cat("Columns:", paste(names(conv), collapse = ", "), "\n")
cat("Duplicated old names (must be 0):", sum(duplicated(conv$old_name)), "\n")
cat("Duplicated new names (must be 0):", sum(duplicated(conv$new_name)), "\n")

# the suffix of the old names says which pool each target belonged to.
# 1A is the diversity pool. 1AB are the species-ID targets, on non-falciparum
# chromosomes (PKNH, PmUG01, PocGH01, PvP01). There is no 1B in here at all,
# which is the answer to whether a "-1B" locus is a diversity locus: it is not.
cat("\nTargets by pool suffix and chromosome:\n")
conv %>%
  mutate(suffix = str_extract(old_name, "[^-]+$"),
         chrom  = str_remove(old_name, "-\\d+-\\d+-[^-]+$")) %>%
  count(suffix, falciparum = str_detect(chrom, "^Pf3D7")) %>%
  print(n = Inf)


# 2. The two lists of loci we actually have -----------------------
# Taken from the He files, because those have one row per locus and so list
# every locus MOIRE used in each year. Only the NAMES are read here.

he_files_2022 <- list.files(moire_dir_2022, pattern = "He_Results.txt$",
                            full.names = TRUE)
he_files_2023 <- list.files(moire_dir_2023, pattern = "He_Results.txt$",
                            full.names = TRUE)

cat("\nHe files found, 2022:", length(he_files_2022),
    " 2023:", length(he_files_2023), "\n")

if (length(he_files_2022) == 0 || length(he_files_2023) == 0)
  stop("He_Results files are missing for one of the years, so the coverage ",
       "checks below cannot be done.")

names_2022 <- read_tsv(he_files_2022, show_col_types = FALSE) %>%
  pull(locus) %>% unique()
names_2023 <- read_tsv(he_files_2023, show_col_types = FALSE) %>%
  pull(locus) %>% unique()

cat("Loci measured in 2022:", length(names_2022), "\n")
cat("Loci measured in 2023:", length(names_2023), "\n")


# 3. The map ------------------------------------------------------
# `target` is the shared key. The 2022 name is used as the canonical one, so
# that the scripts already written for 2022 keep reading the same strings.

locus_map <- conv %>%
  transmute(
    target     = old_name,
    locus_2022 = old_name,
    locus_2023 = new_name,
    chrom      = str_remove(old_name, "-\\d+-\\d+-[^-]+$"),
    pool_old   = str_extract(old_name, "[^-]+$")
  ) %>%
  # only the diversity pool. The table also holds 5 species-identification
  # targets, suffix 1AB: four on non-falciparum chromosomes and ONE on a
  # falciparum chromosome, which an "is it Pf3D7" filter would let through.
  # Filtering on the pool instead keeps exactly the 165 diversity targets.
  filter(pool_old == "1A")

cat("\nDiversity targets in the map:", nrow(locus_map), "\n")
print(head(locus_map, 5))


# 4. Checks: does the table actually cover our data? --------------
# These are the numbers that say whether the two years are comparable.

cat("\n2022 loci in the conversion table:",
    sum(names_2022 %in% locus_map$locus_2022), "of", length(names_2022), "\n")
cat("2023 loci in the conversion table:",
    sum(names_2023 %in% locus_map$locus_2023), "of", length(names_2023), "\n")

# the loci of each year that the table does not know about. A locus here is
# either from another pool (resistance) or from a panel version the table does
# not cover, and it cannot go into a between-year comparison.
cat("\n2022 loci NOT in the table:\n")
setdiff(names_2022, locus_map$locus_2022) %>% print()

cat("\n2023 loci NOT in the table:\n")
setdiff(names_2023, locus_map$locus_2023) %>% print()

# AND THE NUMBER THAT MATTERS: the loci present in BOTH years. Only these can
# be used for a He comparison between years that is about parasites rather
# than about which amplicons each run happened to measure.
shared <- locus_map %>%
  filter(locus_2022 %in% names_2022, locus_2023 %in% names_2023)

cat("\nLoci measured in BOTH years:", nrow(shared), "\n")
cat("only in 2022:", sum(!names_2022 %in% shared$locus_2022), "\n")
cat("only in 2023:", sum(!names_2023 %in% shared$locus_2023), "\n")

# a sanity check on the coordinates, independent of the table: the new window
# should sit inside the old one, with primer-length offsets on each side
# (roughly 15 to 40 bases). Anything else means a row of the table is not what
# we think it is.
offsets <- locus_map %>%
  mutate(
    start_22 = as.integer(str_match(locus_2022, "-(\\d+)-\\d+-[^-]+$")[, 2]),
    end_22   = as.integer(str_match(locus_2022, "-\\d+-(\\d+)-[^-]+$")[, 2]),
    start_23 = as.integer(str_match(locus_2023, "-0*(\\d+)-0*\\d+$")[, 2]),
    end_23   = as.integer(str_match(locus_2023, "-0*\\d+-0*(\\d+)$")[, 2]),
    left     = start_23 - start_22,
    right    = end_22 - end_23
  )

cat("\nLeft offset (new start - old start):\n");  print(summary(offsets$left))
cat("Right offset (old end - new end):\n");       print(summary(offsets$right))

cat("\nRows where the new window is NOT inside the old one:\n")
offsets %>% filter(left < 0 | right < 0) %>%
  select(locus_2022, locus_2023, left, right) %>% print(n = Inf)


# 5. Save ---------------------------------------------------------
# `shared` is saved beside the map, because "measured in both years" is a
# property of our data and not of the conversion table, and every between-year
# comparison needs it.

locus_map <- locus_map %>%
  mutate(in_2022 = locus_2022 %in% names_2022,
         in_2023 = locus_2023 %in% names_2023,
         in_both = in_2022 & in_2023)

cat("\nThe saved map, by which years measured the locus:\n")
locus_map %>% count(in_2022, in_2023, in_both) %>% print(n = Inf)

saveRDS(locus_map, file.path(directory, "locus_map.rds"))
write_csv(locus_map, file.path(directory, "locus_map.csv"))

cat("\nDone. locus_map.rds written:", nrow(locus_map), "diversity targets,",
    sum(locus_map$in_both), "measured in both years.\n")


# 6. How to use the map elsewhere ----------------------------------
# Add `target` to any per-locus table and then the years can be stacked:
#
#   tab_2022 %>% left_join(locus_map %>% select(target, Locus = locus_2022),
#                          by = "Locus")
#   tab_2023 %>% left_join(locus_map %>% select(target, Locus = locus_2023),
#                          by = "Locus")
#
# and `filter(in_both)` keeps only the loci both years measured.
#
# This matters for Dcifer / IBD too: it compares samples locus by locus, so
# the two years have to be reduced to the shared targets before any pooled
# run, or the pairs are being compared on different sets of markers.
#
# WHAT USED TO BE HERE AND MOVED TO "1b. He across loci.R"
#   - He per district and year on all loci versus shared loci only;
#   - the paired test per locus between the years (t-test and Wilcoxon) and
#     the 2022 versus 2023 scatter;
#   - the dead-locus decision (He of essentially zero in one year, which is a
#     failed amplicon and not low diversity) and the list of loci working in
#     both years.
# They are results, not preparation, they need the He values rather than the
# locus names, and keeping them with the rest of the He work means there is
# one script deciding which loci count and one definition of the summary.
