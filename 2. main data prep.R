# Script to merge all bioinformatics and epi outcomes into 1 database for ANC genomic data

# 1. Directory ----------------------------------------------------
directory <- "G:/My Drive/codigos/ANC_genetic_diversity"


# 2. Read files ---------------------------------------------------
# Both files are comma-separated despite the .txt extension.

# metadata 2022
ANC22_metadata <- read.csv(
  file.path(directory, "ANC2022_metadata.txt"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# allele tables 2022
ANC22_allele_tables <- read.csv(
  file.path(directory, "ANC2022_AllRuns_allele_data.txt"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

