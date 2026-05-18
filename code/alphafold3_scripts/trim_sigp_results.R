library(tidyverse)

# load sigp6 results from batches of 1000 online at https://services.healthtech.dtu.dk/services/SignalP-6.0/
all_dfs <- list.files('../proteomes/uniprot_cimex/cimex_1000/sigp6.0', recursive = TRUE, full.names = TRUE, pattern = '*.txt$') %>%
  map_df(~read_delim(., skip = 1)) %>%
  janitor::clean_names(.) %>%
  mutate(accession = str_split(number_id, "_") %>% map_chr(`[`, 2))

# subset proteins containing predicted signal peptide
sigp_results <- all_dfs %>% filter(prediction == "SP")

# load phobius output online at https://phobius.sbc.su.se/
phobius_cimex <- read.delim("../proteomes/uniprot_cimex/phobius_output_02-07-2024_tb.txt", header = F, sep = "") %>%
  dplyr::rename(ID = V1, TM = V2, SP = V3, PREDICTION = V4) %>%
  mutate(accession = str_split(ID, "\\|") %>% map_chr(`[`, 2))

# subset proteins containing predicted signal peptide
phobius_results <- phobius_cimex %>% filter(SP == "Y")

# combine results
signal_peps <- c(sigp_results$accession, phobius_results$accession) %>% unique()
#write_rds(signal_peps, "output/cimex_signal_peps_combined.rds")

# combine results from sigp/phobius to trim signal peptides from the fasta
signalp_trim <- all_dfs %>%
  filter(prediction == "SP") %>%
  mutate(cleavage = str_extract(cs_position, "(?<=-)[0-9]+") |> as.integer()) %>%
  select(accession, cleavage)

phobius_trim <- phobius_cimex %>%
  filter(SP == "Y") %>%
  mutate(cleavage = str_extract(PREDICTION, "(?<=c)[0-9]+") |> as.integer()) %>%
  select(accession, cleavage)

# combine
cleavage_table <- bind_rows(
  phobius_trim %>% mutate(source = "phobius"),
  signalp_trim %>% mutate(source = "signalp")) %>%
  arrange(accession, desc(source)) %>%
  distinct(accession, .keep_all = TRUE) %>%
  select(accession, cleavage)

#write.table(cleavage_table, file = "../proteomes/uniprot_cimex/signalpep_cleavage_sites.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cleavage_table <- read_tsv("../proteomes/uniprot_cimex/signalpep_cleavage_sites.tsv")

library(Biostrings)
library(readr)

# named vector for fast lookup
cleavage_vec <- setNames(cleavage_table$cleavage, cleavage_table$accession)

# read fasta
cimex_fasta <- readAAStringSet("../proteomes/work/clean/Cimex_singleline.fasta") # this is Cimex_lectularius.fasta but with cleaned headers

# trim sequences
faa_trimmed <- cimex_fasta

for (acc in names(cimex_fasta)) {
  if (acc %in% names(cleavage_vec)) {
    faa_trimmed[[acc]] <- subseq(
      cimex_fasta[[acc]],
      start = cleavage_vec[[acc]] + 1
    )
  }
}

# check sequences are shorter
data.frame(
  accession = names(cimex_fasta),
  before = width(cimex_fasta),
  after  = width(faa_trimmed)
) %>%
  filter(before != after)

# check if cleavage site is longer than sequence
bad <- cleavage_table$accession[
  cleavage_table$cleavage >= width(cimex_fasta[cleavage_table$accession])
]
if (length(bad) > 0) {
  warning("Cleavage site beyond sequence length: ", paste(bad, collapse = ", "))
}

# write trimmed fasta
#writeXStringSet(faa_trimmed, "../proteomes/uniprot_cimex/cimex_no_signal_peptide.fasta")
