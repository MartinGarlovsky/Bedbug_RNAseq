library(tximport)

# > Tissue specificity data ####
# For the tissue-specific expression analysis, we combined unmated samples from the
# heads and gonads and unmated mesospermalege and lower reproductive tract samples
# and ran the nf-core/rnaseq pipeline to quantify gene expression with respect to library
# size accounting for different sequencing depths between samples.

quant_dir <- "sex_bias/collected_quant_files"

# List all quant.sf files
files <- list.files(quant_dir, pattern = "_quant.sf$", full.names = TRUE)

# Extract sample names from filenames
sample_names <- sub("_quant.sf$", "", basename(files))

# Name the files vector with sample names (required by tximport)
names(files) <- sample_names

# Read in transcript-to-gene mapping
tx2gene <- read_tsv("sex_bias/NF_OUT/star_salmon/tx2gene.tsv", col_names = c("TXNAME", "GENEID"))

# Import with tximport
txi_sb <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "no")

# write data
#write_csv(x = data.frame(txi_sb$counts) %>% rownames_to_column(var = "gene_id"), file = "data/sb_count_matrix.csv")


# > Postmating response data ####
quant_pmr <- "postmating_response/collected_quant_files"

# List all quant.sf files
files_pmr <- list.files(quant_pmr, pattern = "_quant.sf$", full.names = TRUE)

# Extract sample names (removing the _quant.sf suffix)
file_names_pmr <- basename(files_pmr)
sample_pmr <- sub("_quant.sf$", "", file_names_pmr)

# Extract structured information: NA-timepoint-organ-replicate
sample_info_pmr <- str_match(sample_pmr, "^[0-9]+-([^-]+)-([^-]+)-([^-]+)$")
# Columns: [,2] = timepoint, [,3] = organ, [,4] = replicate

# Create a metadata data.frame
metadata_pmr <- data.frame(
  file = files_pmr,
  sample = sample_pmr,
  timepoint = sample_info_pmr[, 2],
  org = sample_info_pmr[, 3],
  replicate = as.integer(sample_info_pmr[, 4]),
  stringsAsFactors = FALSE
)

# Define custom timepoint order
timepoint_order <- c("v", "0h", "3h", "6h", "24h")
metadata_pmr$timepoint <- factor(metadata_pmr$timepoint, levels = timepoint_order)

# Sort by organ, then timepoint, then replicate
metadata_pmr <- metadata_pmr %>%
  arrange(org, timepoint, replicate) %>%
  mutate(tp = as.numeric(gsub("h", "", x = timepoint)),
         tp = case_when(timepoint == "v" ~ 0,
                        timepoint == "0h" ~ 0.5,
                        TRUE ~ tp),
         grp = paste(org, tp, sep = "_"))

#write_rds(x = metadata_pmr, file = "data/metadata_pmr.rds")


# Create named vector of file paths ordered by sample
files_ordered <- metadata_pmr$file
names(files_ordered) <- metadata_pmr$sample

# Load tx2gene mapping (edit path as needed)
tx2gene_pmr <- read_tsv("postmating_response/NF_OUT/star_salmon/tx2gene.tsv", col_names = c("TXNAME", "GENEID"))

# Run tximport
txi_pmr <- tximport(files_ordered, type = "salmon", tx2gene = tx2gene_pmr)
# write data
#write_rds(x = txi_pmr, file = "data/txi_pmr.rds")
