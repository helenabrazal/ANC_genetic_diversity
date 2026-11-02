# Objective 1: put HFS in the same shape as ANC, so the two can be stacked
# and compared. Every HFS column is renamed to its ANC name, incidence and
# ANC prevalence are added exactly as for ANC, and everything else is dropped.

library(tidyverse)
library(readxl)


# 1. Directory and input data -------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"
out_dir   <- file.path(directory, "objective1_genomics")
dir.create(out_dir, showWarnings = FALSE)

# Runs on its own: reads the raw HFS file, the ANC final database (only to
# compare districts), the incidence file used in 04 and the ANC master used
# in 00 (for prevalence). Writes only into objective1_genomics/.
HFS_final   <- read_csv(file.path(directory, "HFS_final.csv"))
ANC22_final <- readRDS(file.path(directory, "ANC22_final.rds"))
incidence   <- read_excel(file.path(directory, "df_incidencia_n3_anual_distrito.xlsx"))
master      <- read_csv(file.path(directory, "GenMoz_Master_ANC.csv"))


# 2. First look at HFS --------------------------------------------
# Things that decide how some columns are built. Paste this output back.

count(HFS_final, study, survey, year)          # which years / surveys are here?
count(HFS_final, exclusion_duplicates)         # 1 = exclude?
summary(HFS_final$age)                         # years or months?
head(HFS_final$date)                           # date format
head(HFS_final$sample_id)                      # same format as ANC SampleID?
n_distinct(HFS_final$nida) == nrow(HFS_final)  # one row per sample?

# He: is mean_he one value per district-year, like meanHe in ANC?
HFS_final %>% count(district, year, mean_he) %>% print(n = Inf)

# If exclusion_duplicates marks the repeats to drop, uncomment this line
# (and check the value that means "exclude"):
# HFS_final <- HFS_final %>% filter(exclusion_duplicates == 0)


# 3. Keep only the ANC-equivalent columns, with ANC names ---------
#   ANC name                 HFS column
#   SampleID                 sample_id
#   NIDA                     nida
#   date, year               date, year
#   province, district, us   province, district, us
#   age                      age            (children: check units above)
#   parasitemia              parasitemia
#   Naive_coi                naive_coi      (MOIRE's naive COI, not our 98th
#                                            percentile: see notes, pending)
#   post_effective_coi_med   post_effective_coi_med
#   prob_polyclonal          prob_polyclonal
#   meanHe                   mean_he
#   Reads                    Reads
# Built here, not copied:
#   season                   from the date, same rule as ANC (rainy Nov-Apr)
#   polyclonal_infection     prob_polyclonal > 0.5, same rule as ANC
#   population               "HFS", to stack with ANC later
# The incidence columns that came with HFS (N1, adjusted, prov, us) are NOT
# kept: incidence is re-attached below from the same N3 file as ANC.

HFS_sel <- HFS_final %>%
  select(
    SampleID = sample_id,
    NIDA     = nida,
    date, year, province, district, us,
    age, parasitemia,
    Naive_coi = naive_coi,
    post_effective_coi_med, prob_polyclonal,
    meanHe = mean_he,
    Reads
  ) %>%
  mutate(
    # HFS writes names in lower case ("nampula"), ANC in title case
    # ("Nampula"). Without this, the pooled models treat them as two
    # different provinces.
    province = str_to_title(province),
    district = str_to_title(district),
    month  = as.integer(format(as.Date(date, format = "%m/%d/%Y"), "%m")),
    season = if_else(month %in% c(11, 12, 1, 2, 3, 4), "rainy", "dry"),
    polyclonal_infection = if_else(prob_polyclonal > 0.5, "Yes", "No"),
    population = "HFS"
  )

# checks
dim(HFS_sel)
sum(is.na(HFS_sel$month))     # > 0 means the date is in another format:
# look at head(HFS_final$date) and change "%m/%d/%Y"
count(HFS_sel, year, season)
count(HFS_sel, polyclonal_infection)


# 4. District key -------------------------------------------------
# Same normalised key as in 04_incidence.R: lower case, no accents, spaces
# squeezed, plus the one district written differently in the incidence file.
# Everything below (incidence, prevalence, comparison with ANC) joins on it.

norm_name <- function(x) {
  x %>%
    as.character() %>%
    stringi::stri_trans_general("Latin-ASCII") %>%
    str_to_lower() %>%
    str_squish()
}

district_lookup <- c(
  "manjacaze" = "mandlakazi",
  "lalaua"    = "lalalua"      # HFS spelling -> incidence file spelling
)

make_key <- function(district) {
  k <- norm_name(district)
  coalesce(district_lookup[k], k)
}

HFS_sel <- HFS_sel %>% mutate(key_inc = make_key(district))


# 5. Incidence, same file and same way as ANC ---------------------

incidence_key <- incidence %>%
  transmute(
    key_inc        = norm_name(Distrito),
    year           = as.integer(Ano),
    incidence_1000 = N3_Annual_Incidence_per_1000
  )

# HFS districts not found in the incidence file: add them to district_lookup
HFS_sel %>%
  distinct(district, key_inc) %>%
  filter(!key_inc %in% incidence_key$key_inc)

n_before <- nrow(HFS_sel)

HFS_sel <- HFS_sel %>%
  left_join(incidence_key, by = c("key_inc", "year")) %>%
  mutate(transmission_intensity = case_when(
    incidence_1000 <= 250 ~ "low",
    incidence_1000 <  500 ~ "medium",
    incidence_1000 >= 500 ~ "high"
  ) %>% factor(levels = c("low", "medium", "high")))

# checks
nrow(HFS_sel) == n_before                       # TRUE: no rows duplicated
sum(is.na(HFS_sel$incidence_1000))              # should be 0
count(HFS_sel, transmission_intensity)


# 6. ANC prevalence of each district-year -------------------------
# Same calculation as 00_metadata_prep.R: % RDT positive among all women in
# the ANC master with a Positivo/Negativo result, per district and year.
# Recomputed here from the master, not taken from ANC22_final, because HFS may
# have district-years with no sequenced ANC sample (and so absent from
# ANC22_final) but with ANC women tested.

prevalence_dy <- master %>%
  mutate(year = as.integer(format(as.Date(date, format = "%m/%d/%Y"), "%Y"))) %>%
  filter(tdr_result %in% c("Positivo", "Negativo"), !is.na(year)) %>%
  mutate(key_inc = make_key(district)) %>%
  group_by(key_inc, year) %>%
  summarise(
    n_tested   = n(),
    n_positive = sum(tdr_result == "Positivo"),
    prevalence = 100 * n_positive / n_tested,
    .groups = "drop"
  )

HFS_sel <- HFS_sel %>%
  left_join(prevalence_dy, by = c("key_inc", "year"))

# checks
nrow(HFS_sel) == n_before
# HFS district-years with no ANC prevalence (no ANC data there that year)
HFS_sel %>%
  filter(is.na(prevalence)) %>%
  count(province, district, year)


# 7. Which districts are in one population and not the other -----
# Compared on the normalised key, by year.

anc_dy <- ANC22_final %>%
  mutate(key_inc = make_key(district)) %>%
  count(key_inc, year, name = "n_ANC")

hfs_dy <- HFS_sel %>%
  count(province, key_inc, year, name = "n_HFS")

districts_compared <- full_join(hfs_dy, anc_dy, by = c("key_inc", "year")) %>%
  mutate(
    n_HFS = replace_na(n_HFS, 0),
    n_ANC = replace_na(n_ANC, 0),
    in_which = case_when(
      n_HFS > 0 & n_ANC > 0 ~ "both",
      n_HFS > 0             ~ "HFS only",
      TRUE                  ~ "ANC only"
    )
  ) %>%
  arrange(year, in_which, key_inc)

districts_compared %>% print(n = Inf)
count(districts_compared, year, in_which)

write_csv(districts_compared, file.path(out_dir, "districts_ANC_vs_HFS.csv"))


# 8. Keep only HFS district-years that also have ANC ---------------
# For a fair comparison both populations must come from the same places and
# the same year. Matched by district AND year: an HFS sample from a district
# that has ANC in 2022 but was collected in 2023 is also dropped, until the
# ANC 2023 data are added.

both_dy <- districts_compared %>%
  filter(in_which == "both") %>%
  select(key_inc, year)

HFS_matched <- HFS_sel %>%
  semi_join(both_dy, by = c("key_inc", "year"))

# checks: how much is lost, and where
nrow(HFS_sel)
nrow(HFS_matched)
HFS_sel %>%
  anti_join(both_dy, by = c("key_inc", "year")) %>%
  count(province, district, year, name = "n_removed") %>%
  print(n = Inf)
count(HFS_matched, district, year)


# 9. Final HFS table and save -------------------------------------
# Same column names and order as ANC, so the two can be stacked with
# bind_rows() in the next step.

HFS_harmonised <- HFS_matched %>%
  select(SampleID, NIDA, population,
         province, district, us, year, season,
         age, parasitemia, incidence_1000, transmission_intensity,
         prevalence, n_tested,
         Naive_coi, post_effective_coi_med, prob_polyclonal,
         polyclonal_infection, meanHe, Reads)

dim(HFS_harmonised)
summary(HFS_harmonised)

saveRDS(HFS_harmonised, file.path(out_dir, "HFS_harmonised.rds"))
