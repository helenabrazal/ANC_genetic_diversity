# He per locus, by district -----------------------------------------------
# Exploratory plot before averaging He over loci: does every locus behave
# the same way across districts, or are some loci driving the district mean?

library(ggplot2)


# 1. Directory ----------------------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"
moire_dir <- file.path(directory, "Moire_output")


# 2. Read all He files --------------------------------------------
# One file per district, tab-separated. District is only in the file name.

he_files <- list.files(moire_dir, pattern = "He_Results.txt$", full.names = TRUE)

He_all <- do.call(rbind, lapply(he_files, function(f) {
  d <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
  d$district <- sub("^allele_table_(.*)_filtered_He_Results.txt$", "\\1", basename(f))
  d
}))

# checks
length(he_files)                        # number of districts
table(He_all$district)                  # loci per district
summary(He_all$post_stat_med)


# 2b. Chromosome from the locus name ------------------------------
# "Pf3D7_01_v3-145388-145662-1A" -> chromosome 01, start position 145388.
He_all$chrom <- sub("^Pf3D7_([0-9]+)_v3.*$", "\\1", He_all$locus)
He_all$pos   <- as.numeric(sub("^Pf3D7_[0-9]+_v3-([0-9]+).*$", "\\1", He_all$locus))


# 3. Order loci -----------------------------------------------------
# Loci are ordered by their mean He across all districts, so the same
# position on the x axis means the same locus in every facet and a locus
# that behaves differently in one district stands out.
# To use genome order instead, replace the two lines below with:
#   He_all$locus <- factor(He_all$locus, levels = sort(unique(He_all$locus)))

locus_order <- tapply(He_all$post_stat_med, He_all$locus, mean, na.rm = TRUE)
He_all$locus <- factor(He_all$locus, levels = names(sort(locus_order)))

# district mean, drawn as a reference line in each facet
district_mean <- aggregate(post_stat_med ~ district, data = He_all, FUN = mean)


# 4. Plot: one facet per district -----------------------------------
# Loci run top to bottom, in the SAME order in every facet, so a given
# height is the same locus everywhere. Labels are dropped (229 loci).

n_districts <- length(unique(He_all$district))
n_col <- 6

p <- ggplot(He_all, aes(x = post_stat_med, y = locus)) +
  geom_vline(data = district_mean, aes(xintercept = post_stat_med),
             colour = "#C2410C", linewidth = 0.4) +
  geom_point(size = 0.4, colour = "#1F2937", alpha = 0.7) +
  facet_wrap(~ district, ncol = n_col) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(
    title = "Expected heterozygosity per locus, by district",
    subtitle = "One point per locus, same locus order in every panel. Orange line is the district mean.",
    x = "He (post_stat_med)",
    y = "Locus (ordered by mean He across districts)"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    strip.text = element_text(face = "bold")
  )

p

ggsave(file.path(directory, "He_per_locus_by_district.png"), p,
       width = 2.2 * n_col,
       height = 2.6 * ceiling(n_districts / n_col),
       dpi = 200, limitsize = FALSE)


# 4b. Plot: all districts in one panel ------------------------------
# With this many districts the facets get small. Same information as a
# heatmap: loci top to bottom, districts left to right. A locus that is
# diverse everywhere is a dark row; a district that is diverse across the
# board is a dark column.

p2 <- ggplot(He_all, aes(x = district, y = locus, fill = post_stat_med)) +
  geom_tile() +
  scale_fill_gradient(low = "#F1F5F9", high = "#0C4A6E",
                      limits = c(0, 1), name = "He") +
  labs(
    title = "Expected heterozygosity per locus and district",
    x = NULL,
    y = "Locus (ordered by mean He across districts)"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

p2

ggsave(file.path(directory, "He_heatmap_locus_district.png"), p2,
       width = 2 + 0.18 * n_districts, height = 10, dpi = 200,
       limitsize = FALSE)


# 4c. Difference from the locus average -----------------------------
# The absolute He values are all middling, so the heatmap above looks flat.
# This one shows each locus MINUS its own average across districts, which is
# what we actually want to see: blue = more diverse than that locus usually
# is, orange = less. Grey means the district is at that locus's average.

locus_mean <- tapply(He_all$post_stat_med, He_all$locus, mean, na.rm = TRUE)
He_all$He_diff <- He_all$post_stat_med - locus_mean[as.character(He_all$locus)]

lim <- max(abs(He_all$He_diff), na.rm = TRUE)

p3 <- ggplot(He_all, aes(x = district, y = locus, fill = He_diff)) +
  geom_tile() +
  scale_fill_gradient2(low = "#B45309", mid = "#F3F4F6", high = "#0C4A6E",
                       midpoint = 0, limits = c(-lim, lim),
                       name = "He minus\nlocus average") +
  labs(
    title = "How each locus departs from its own average, by district",
    x = NULL,
    y = "Locus (ordered by mean He across districts)"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

p3

ggsave(file.path(directory, "He_diff_locus_district.png"), p3,
       width = 2 + 0.18 * n_districts, height = 10, dpi = 200,
       limitsize = FALSE)


# 4d. One row per locus, grouped by chromosome ----------------------
# Each locus gets its mean across districts and the range it covers. This is
# the plot to read if the question is "which loci are diverse and which are
# not", rather than "which districts differ".

locus_summary <- data.frame(
  locus = names(locus_mean),
  He_mean = as.numeric(locus_mean)
)
rng <- aggregate(post_stat_med ~ locus, data = He_all,
                 FUN = function(x) c(lo = min(x), hi = max(x)))
locus_summary$He_min <- rng$post_stat_med[, "lo"]
locus_summary$He_max <- rng$post_stat_med[, "hi"]
locus_summary$chrom  <- sub("^Pf3D7_([0-9]+)_v3.*$", "\\1",
                            locus_summary$locus)
locus_summary$locus_short <- sub("^Pf3D7_[0-9]+_v3-", "", locus_summary$locus)
locus_summary <- locus_summary[order(locus_summary$He_mean), ]
locus_summary$locus_short <- factor(locus_summary$locus_short,
                                    levels = locus_summary$locus_short)

p4 <- ggplot(locus_summary, aes(x = He_mean, y = locus_short)) +
  geom_segment(aes(x = He_min, xend = He_max, yend = locus_short),
               colour = "#CBD5E1", linewidth = 1.5) +
  geom_point(size = 1.2, colour = "#0C4A6E") +
  facet_wrap(~ chrom, scales = "free_y", ncol = 4) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(
    title = "He per locus: average and range across districts",
    subtitle = "Dot is the mean across districts, grey bar is the range. Panels are chromosomes.",
    x = "He (post_stat_med)",
    y = NULL
  ) +
  theme_minimal(base_size = 7) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    strip.text = element_text(face = "bold")
  )

p4

ggsave(file.path(directory, "He_per_locus_ranked.png"), p4,
       width = 12, height = 16, dpi = 200, limitsize = FALSE)


# 5. Which loci are least consistent across districts ---------------
# The other half of the question: a locus with a wide spread across
# districts is one the district mean is sensitive to.

locus_spread <- aggregate(post_stat_med ~ locus, data = He_all,
                          FUN = function(x) c(mean = mean(x), sd = sd(x)))
locus_spread <- do.call(data.frame, locus_spread)
names(locus_spread) <- c("locus", "He_mean", "He_sd")
head(locus_spread[order(-locus_spread$He_sd), ], 10)
