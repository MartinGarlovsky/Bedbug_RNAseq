library(tidyverse)
library(edgeR)
library(DESeq2)
library(ComplexHeatmap)
library(UpSetR)
library(eulerr)

options(stringsAsFactors = FALSE)

library(conflicted)
select <- dplyr::select
filter <- dplyr::filter
count <- dplyr::count

# DAVID uniprot ID to entrez_geneID
uniprot2entrez <- read.delim("data/DAVID2entrez_geneID.txt") %>%
  mutate(gene_id = paste0("LOC", To)) %>%
  dplyr::rename(accession = From)

# load combied signal peptide results from Phobius/sigP for the entire bedbug proteome
signal_peps <- read_rds("data/cimex_signal_peps_combined.rds") %>%
  as_tibble() %>% dplyr::rename(Protein = "value") %>%
  left_join(uniprot2entrez %>% dplyr::select(gene_id, accession), by = c("Protein" = "accession"))


# # > Importing data ####
sb_count_matrix <- read_csv("data/sb_count_matrix.csv")
head(sb_count_matrix)
str(sb_count_matrix)
dim(sb_count_matrix)

# filter genes with less than 20 reads
sb_data <- sb_count_matrix[which(rowSums(sb_count_matrix[, 3:ncol(sb_count_matrix)]) >= 20), ] %>%
  mutate(across(where(is.numeric), ~ round(.x)))

### Design matrix
# Adding a column "condition" with the sample information
sb_Info <- data.frame(samp_info = colnames(sb_data)[-c(1)]) %>%
  separate(samp_info, into = c("sex", "org"), remove = FALSE) %>%
  separate(org, into = c("org", "REP"), sep = "(?<=.)", extra = "drop")

# filter > 5 cpm in 3 or more replicates
dim(sb_data)

Keep.sb <- rowSums(cpm(sb_data[, -1]) >= 5) >= 3
sb.Filtered <- sb_data[Keep.sb, ]
dim(sb.Filtered)

sb_cts <- as.matrix(sb.Filtered[, -1]) %>% as.data.frame() #%>% dplyr::select(contains("Female"))
rownames(sb_cts) <- sb.Filtered$gene_id

# define groups for DE
sb_groups <- factor(sb_Info$org)
sb_design <- model.matrix( ~ 0 + sb_groups)
colnames(sb_design) <- levels(sb_groups)
rownames(sb_design) <- sb_Info$samp_info

# create DGElist and fit model
dgeList <- DGEList(counts = sb_cts, group = sb_groups, genes = rownames(sb_cts))

### Filter out genes with low expression
keep <- filterByExpr(dgeList)
dgeList <- dgeList[keep, , keep.lib.sizes=FALSE]
dim(dgeList)

### Next, we need to normalize by first calculating normalization factors
dgeList <- calcNormFactors(dgeList)
dgeList <- estimateCommonDisp(dgeList)
dgeList <- estimateTagwiseDisp(dgeList)
dgeList_fit <- glmFit(dgeList, sb_design)

#### Diagnostic plots
# dispersion stats
broom::tidy(summary(dgeList$tagwise.dispersion))

par(mfrow=c(2,2))
# Biological coefficient of variation
plotBCV(dgeList)
# mean-variance trend
virginoom = voom(dgeList, sb_design, plot=TRUE)
# QQ-plot
g <- gof(dgeList_fit)
z <- zscoreGamma(g$gof.statistics,shape=g$df/2,scale=2)
qqnorm(z); qqline(z, col = 4,lwd=1,lty=1)
# log2 transformed and normalize boxplot of counts across samples
boxplot(virginoom$E, xlab="", ylab="Log2 counts per million",las=2,main="Voom transformed logCPM")
abline(h=median(virginoom$E),col="blue")
par(mfrow=c(1,1))


pheatmap(
  mat               = cor(log10(sb_cts + 1), method='pearson', use='pairwise.complete.obs'),
  #  color             = viridis::viridis(10),
  border_color      = NA,
  show_colnames     = TRUE,
  show_rownames     = TRUE,
  fontsize          = 12
)


# >> PCA ####
cpm_dat <- data.frame(gene_id = sb.Filtered$gene_id,
                      cpm(sb.Filtered[, -1], log = TRUE))

most_var_sb <- cpm_dat %>%
  dplyr::select(-gene_id, -starts_with("Male")) %>%
  #dplyr::select(-gene_id) %>%
  mutate(vars = apply(., 1, var)) %>%
  slice_max(vars, n = 500)

pca_sb <- prcomp(t(as.matrix(most_var_sb[, 1:ncol(most_var_sb)-1])), center = TRUE, scale. = TRUE)
#summary(pca_sb)
#plot(pca_sb)

PCA_sb <- as.data.frame(pca_sb$x)[, 1:3] %>%
  rownames_to_column() %>%
  separate(rowname, into = c("sex", "org"), remove = FALSE) %>%
  separate(org, into = c("org", "REP"), sep = "(?<=.)", extra = "drop")

# Plot for figure
PCA_tissues_plot <- PCA_sb %>%
  ggplot(aes(x = PC1, y = PC2, colour = org)) +
  geom_point(alpha = .7, size = 5, aes(shape = sex)) +
  labs(x = paste0('PC1 (', 100*round(summary(pca_sb)$importance[2, 1], 3), '%)'),
       y = paste0('PC2 (', 100*round(summary(pca_sb)$importance[2, 2], 3), '%)')) +
  scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 5)) +
  theme_bw() +
  theme(legend.position = "",
        legend.title = element_blank(),
        legend.text.align = 0,
        legend.text = element_text(size = 12),
        legend.background = element_blank(),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12)) +
  #ggrepel::geom_text_repel(aes(label = org), colour = 'black', max.overlaps = 20) +
  #ggsave('plots/tissue_specificity/PCA_tissues_12.pdf', height = 2.4, width = 2.5, dpi = 600, useDingbats = FALSE)
  NULL

PCA_tissues_plot

# >> Heatmap ####

sb_top_anno <- HeatmapAnnotation(sex = sb_Info$sex,
                                 org = sb_Info$org,
                                 col = list(sex = c('Female' = "red",
                                                    'Male' = "blue"),
                                                    org = setNames(MetBrewer::met.brewer("Johnson", 5),
                                                           unique(sb_Info$org))))

#pdf('plots/tissue_specificity/female_tissue_heatmap.pdf', height = 5, width = 3.5)
Heatmap(pheatmap:::scale_rows(cpm_dat %>% dplyr::select(-gene_id)),
        #col = viridis::inferno(25),
        heatmap_legend_param = list(title = "log2(CPM + 1)",
                                    title_position = "leftcenter-rot"),
        # left_annotation = left_anno,
        # right_annotation = right_anno,
        top_annotation = sb_top_anno,
        show_row_names = FALSE,
        show_row_dend = FALSE,
        show_column_names = FALSE,
        # column_split = 3,
        column_gap = unit(0, "mm"),
        row_title = NULL,
        column_title = NULL,
        use_raster = FALSE)
#dev.off()

# > Calculate Tau ####
#Function require a vector with expression of one gene in different tissues.
#If expression for one tissue is not known, gene specificity for this gene is NA
#Minimum 2 tissues
# tau function
fTau <- function(x)
{
  if(all(!is.na(x)))
  {
    if(min(x, na.rm=TRUE) >= 0)
    {
      if(max(x)!=0)
      {
        x <- (1-(x/max(x)))
        res <- sum(x, na.rm=TRUE)
        res <- res/(length(x)-1)
      } else {
        res <- 0
      }
    } else {
      res <- NA
      #print("Expression values have to be positive!")
    }
  } else {
    res <- NA
    #print("No data for this gene avalable.")
  }
  return(res)
}


# load TPMs and filter low expressed genes
sb_tpm <- read_tsv("sex_bias/NF_OUT/star_salmon/salmon.merged.gene_tpm.tsv") %>%
  select(-gene_name) %>%
  filter(gene_id %in% sb.Filtered$gene_id)

# filter genes expressed with ≥ 1 TPM
expressed_all <- sb_tpm %>%
  pivot_longer(cols = 2:ncol(.)) %>%
  group_by(gene_id) %>%
  summarise(mn = mean(value, na.rm = TRUE)) %>%
  filter(mn >= 1)

# summarise mean TPMs per tissue, averaging male/female heads
all_tpm <- sb_tpm %>%
  # filter to include only genes expressed 1 ≥ TPM
  filter(gene_id %in% expressed_all$gene_id) %>%
  #dplyr::select(gene_id, contains("Female")) %>%
  pivot_longer(cols = 2:ncol(.)) %>%
  mutate(grp = str_sub(name, end = -2),
         grp = if_else(grepl("H", x = grp), "H", grp)) %>%
  group_by(gene_id, grp) %>%
  summarise(mn = mean(value, na.rm = TRUE)) %>%
  pivot_wider(names_from = grp, values_from = mn) #%>% mutate(across(everything(), ~replace_na(.x, 0)))

# get genes expressed >= 1 TPM for GO analysis
expressed_msl <- all_tpm$gene_id[all_tpm$Female_M >= 1]
#write_rds(expressed_msl, "output/tissue_specificity/expressed_msl.rds")
expressed_lrt <- all_tpm$gene_id[all_tpm$Female_L >= 1]
#write_rds(expressed_lrt, "output/tissue_specificity/expressed_lrt.rds")
expressed_head <- all_tpm$gene_id[all_tpm$H >= 1]
#write_rds(expressed_head, "output/tissue_specificity/expressed_head.rds")


# calculate tau
all_tpm_tau <- data.frame(all_tpm,
                          TAU = apply(all_tpm[, -1], 1, fTau))

#hist(all_tpm_tau$TAU, breaks = 50)

# identify tissue with highest tau for each gene to specify tissue biased genes
all_tissue_spec <- all_tpm_tau %>%
  pivot_longer(cols = 2:c(ncol(.)-1)) %>%
  group_by(gene_id) %>%
  dplyr::slice(which.max(value)) %>%
  ungroup() %>%
  dplyr::rename(bias = name) %>%
  #filter(gene_id %in% norm_female$gene_id) %>%
  mutate(tau2 = if_else(TAU < 0.85, NA, TAU),
         #tau.7 = if_else(TAU < 0.7, NA, TAU),
         bias = ifelse(is.na(tau2) == FALSE, str_sub(bias, start = -1), NA),
         sigp = ifelse(gene_id %in% signal_peps$gene_id, "sigp", NA)) %>%
  left_join(uniprot2entrez %>%
              dplyr::select(gene_id, accession, To), by = c("gene_id")) %>%
  distinct(gene_id, .keep_all = TRUE)

# count tissue-biased genes
all_tissue_spec %>% count(bias)
# save tissue specific gene list
# all_tissue_spec %>% write_csv("output/tissue_specificity/tau_genes.csv")

# write LRT and MSL signal peptide proteins for AF3
# all_tissue_spec %>% filter(sigp == "sigp", bias == "M") %>% distinct(accession) %>% write_csv("output/rna_seq_results/tissue_specificity/msl_sigp.csv")
# all_tissue_spec %>% filter(is.na(sigp) == FALSE, bias == "L") %>% distinct(accession) %>% write_csv("output/rna_seq_results/tissue_specificity/lrt_sigp.csv")


# expression of tissue-specific genes as a fraction of total expressed in that tissue
all_tissue_spec %>% count(bias) %>%
  left_join(all_tpm %>%
              pivot_longer(cols = 2:ncol(.)) %>%
              filter(value >= 1) %>%
              ungroup() %>%
              mutate(name = str_sub(name, start = -1)) %>%
              count(name),
            by = c("bias" = "name")) %>%
  drop_na(bias) %>%

  ggplot(aes(x = bias, y = n.y)) +
  #geom_col(position = "fill") +
  #geom_col(aes(y = n.x/n.y, fill = bias)) +
  geom_col() +
  geom_col(aes(y = n.x, fill = bias)) +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)) +
  scale_x_discrete(labels = c("Head", "LRT", "MSL", "Ovary", "Testes")) +
  labs(x = "Tissue", y = "No. genes expressed") +
  theme_bw() +
  theme(legend.position = "") +
  geom_text(aes(y = -300, label = paste0(n.x, '/', n.y)),
            size = 3, colour = "black") +
  #ggsave('plots/tissue_specificity/all_expressed.pdf', height = 4, width = 4.4, dpi = 600, useDingbats = FALSE)
  NULL

# plot total numbers w/o signal peptide sequence
all_tissue_spec %>%
  filter(TAU >= 0.85) %>%
  dplyr::count(bias, sigp) %>%
  ggplot(aes(x = bias, y = n, fill = sigp)) +
  geom_col() +
  #scale_fill_manual(values = Hiroshige.pal) +
  #theme(legend.position = "") +
  NULL

# plot as a proportion
all_tissue_spec %>%
  filter(TAU >= 0.85) %>%
  dplyr::count(bias, sigp) %>%
  ggplot(aes(x = bias, y = n, fill = sigp)) +
  geom_col(position = "fill") +
  #scale_fill_manual(values = Hiroshige.pal) +
  #theme(legend.position = "") +
  NULL

# recalculate tau grouping LRT and MSL
msl_lrt_comb <- sb_tpm %>% filter(gene_id %in% expressed_all$gene_id) %>%
  pivot_longer(cols = 2:19) %>%
  mutate(grp = str_sub(name, end = -2),
         grp = if_else(grepl("H", x = grp), "H", grp),
         grp = if_else(grp == "Female_L" | grp == "Female_M", "FRT", grp)) %>%
  group_by(gene_id, grp) %>%
  summarise(mn = mean(value, na.rm = TRUE)) %>%
  pivot_wider(names_from = grp, values_from = mn)
colnames(msl_lrt_comb) <- c("gene_id", "F", "O", "H", "T")

tau_msl_lrt_comb <- data.frame(msl_lrt_comb,
                               TAU = apply(msl_lrt_comb[, -1], 1, fTau))

tissue_spec_comb <- tau_msl_lrt_comb %>% pivot_longer(cols = 2:5) %>%
  group_by(gene_id) %>%
  dplyr::slice(which.max(value)) %>%
  ungroup() %>%
  dplyr::rename(bias = name) %>%
  mutate(tau2 = if_else(TAU < 0.85, NA, TAU),
         tau.7 = if_else(TAU < 0.7, NA, TAU),
         bias = ifelse(is.na(tau2) == FALSE, bias, NA),
         sigp = ifelse(gene_id %in% signal_peps$gene_id, "sigp", NA))

tissue_spec_comb %>% count(bias)
tissue_spec_comb
#write_rds(tissue_spec_comb, "output/tissue_specificity/tau_lrt_msl_comb_genes.rds")

upset(fromList(list(FRT = na.omit(tissue_spec_comb$gene_id[tissue_spec_comb$bias == "F"]),
                    LRT = na.omit(all_tissue_spec$gene_id[all_tissue_spec$bias == "L"]),
                    MSL = na.omit(all_tissue_spec$gene_id[all_tissue_spec$bias == "M"])#,
                    #DEG = pairwise_all_shrunk$gene_id[pairwise_all_shrunk$padj < 0.05 & abs(pairwise_all_shrunk$log2FoldChange) > 1.5 & pairwise_all_shrunk$timepoint == "0"]
                    )),
      keep.order = TRUE)


upset(fromList(c(list(FRT = na.omit(tissue_spec_comb$gene_id[tissue_spec_comb$bias == "F"])),
                 split(all_tissue_spec$gene_id, all_tissue_spec$bias))),
      keep.order = TRUE, nsets = 6)


ggVennDiagram(list(FRT = na.omit(tissue_spec_comb$gene_id[tissue_spec_comb$bias == "F"]),
                   LRT = na.omit(all_tissue_spec$gene_id[all_tissue_spec$bias == "L"]),
                   MSL = na.omit(all_tissue_spec$gene_id[all_tissue_spec$bias == "M"])),
              label_color = "white")

tau_euler <- plot(euler(c("msl" = 97, "lrt" = 105, "fem" = 75 + 105 + 97,
                          "msl&fem" = 265, "lrt&fem" = 135)),
                  quantities = TRUE,
                  fills = list(fill = c(MetBrewer::met.brewer("Johnson", 5)[3],
                                        MetBrewer::met.brewer("Johnson", 5)[2],
                                        "pink"),
                               alpha = .8))

#pdf('plots/tissue_specificity/fem_tau_overlap.pdf', height = 10, width = 10)
tau_euler
#dev.off()


tissue_spec_comb %>% count(bias) %>%
  left_join(all_tissue_spec %>% count(bias), by = "bias")

all_tissue_spec %>% count(bias) %>%
  left_join(tissue_spec_comb %>% count(bias), by = "bias")

tissue_spec_comb %>% filter(bias != "T") %>%
  filter(TAU >= 0.85) %>%
  dplyr::count(bias) %>%

  ggplot(aes(x = bias, y = n, fill = bias)) +
  geom_col() +
  labs(x = "Tissue", y = "No. genes") +
  theme_bw() +
  theme(legend.position = "",
        legend.title = element_blank(),
        axis.title = element_text(size = 12)) +
  NULL



# > Signal peptides ####

# total number of tissue-specific genes and proportion of all genes
TotalSigs <- all_tissue_spec %>%
  filter(TAU >= 0.85) %>%
  dplyr::count(bias, name = "N") %>%
  # proportion of all proteins containing a signal peptide
  mutate(pr.total.genes = N/sum(N))

# Number of genes in each tissue with signal peptide - 'observed'
sig.no <- all_tissue_spec %>%
  filter(TAU >= 0.85) %>%
  dplyr::count(bias, sigp, name = "obs_genes") %>% drop_na()

# Calculate observed and expected no. genes in each comparison to do X^2 test
sig_dist <- TotalSigs %>% inner_join(sig.no) %>%
  # Calculate X^2 statistics
  mutate(exp_genes = N * pr.total.genes, # expected no. genes
         obs_exp = obs_genes/exp_genes, # observed / expected no. genes
         X2 = (obs_genes-exp_genes)^2/exp_genes, # calculate X^2 stat
         pval = 1 - (pchisq(X2, df = 1)) # get pvalue
  )

# FDR corrected pval
sig_dist$FDR <- p.adjust(sig_dist$pval, method = 'fdr')
sig_dist <- sig_dist %>%
  mutate(sigLabel = case_when(FDR > 0.05 ~ "",
                              FDR <= 0.05 & FDR > 0.01 ~ "*",
                              FDR <= 0.01 & FDR > 0.001 ~ "**",
                              FDR <= 0.001 ~ "***"),
         across(where(is.double), ~round(.x, 3)))

# plot as over/under- representation
sig_dist %>%
  ggplot(aes(x = bias, y = obs_exp, fill = bias)) +
  geom_col() +
  geom_hline(yintercept = 1, lty = 2) +
  #scale_fill_viridis_d(option = "H") +
  #scale_fill_manual(values = MetBrewer::met.brewer("Java", 5)) +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)) +
  labs(x = "Tissue", y = "observed/expected\n no. genes") +
  theme(legend.position = "") +
  geom_text(aes(label = sigLabel),
            size = 10, colour = "black") +
  geom_text(aes(y = -0.4, label = paste0(obs_genes, '/', N)),
            size = 5, colour = "black") +
  #ggsave('plots/tissue_specificity/tau_signal_cols2.pdf', height = 4, width = 4.4, dpi = 600, useDingbats = FALSE)
  NULL

# count n genes w/o signal peptide
cnts_sig <- all_tissue_spec %>% filter(bias != "T") %>%
  filter(TAU >= 0.85) %>%
  dplyr::count(bias, sigp)

sigp_plot <- cnts_sig %>%
  ggplot(aes(x = bias, y = n, fill = bias)) +
  geom_col() +
  geom_col(data = cnts_sig %>% filter(is.na(sigp) == TRUE), fill = "white", alpha = .5) +
  #scale_fill_manual(values = Hiroshige.pal) +
  scale_x_discrete(labels = c("Head", "LRT", "MSL", "Ovary")) +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)) +
  labs(x = "Tissue", y = "No. genes") +
  theme_bw() +
  theme(#legend.position = "",
        legend.title = element_blank(),
        axis.title = element_text(size = 12)) +
  geom_text(data = sig_dist %>% filter(bias != "T"),
            aes(y = N, label = sigLabel),
            size = 5, colour = "black") +
  geom_text(data = sig_dist %>% filter(bias != "T"),
            aes(y = -20, label = paste0(obs_genes, '/', N)),
            size = 3, colour = "black") +
  #ggsave('plots/tissue_specificity/tau_signal_cols.pdf', height = 4, width = 4.4, dpi = 600, useDingbats = FALSE)
  NULL

sigp_plot


# > Evolutionary dynamics ####

# >> Chromosomal distribution ####

chm_locs <- read_csv("data/blast_chm_locations.csv")

level_order <- c("chm_1", "chm_2", "chm_3", "chm_4", "chm_5", "chm_6",
                 "chm_7", "chm_8", "chm_9", "chm_10", "chm_11", "chm_12",
                 "chm_13", "chm_X1", "chm_X2")

# total number of genes on each chrm and as a proportion of total
TotalGeneNumber <- chm_locs %>%
  filter(gene_id %in% all_tissue_spec$gene_id) %>%
  count(chm, name = "N") %>%
  mutate(pr.total.genes = N/sum(N))

# number of genes in data on each chromosome (N observed)
gene.no <- all_tissue_spec %>%
  #filter(bias == "T") %>%
  filter(gene_id %in% all_tissue_spec$gene_id) %>%
  left_join(chm_locs, by = "gene_id") %>%
  distinct(gene_id, .keep_all = TRUE)%>%
  drop_na(bias) %>%
  group_by(chm, bias) %>%
  summarise(obs_genes = n())

# plot total number of tissue-biased genes on each chrm
gene.no %>%
  ggplot(aes(x = factor(chm, level = level_order), y = obs_genes, fill = bias)) +
  geom_col(position = "dodge")

# count number of tissue biased genes to calculate expected
obs_N <- all_tissue_spec %>% count(bias)

# Calculate observed and expected no. genes in each comparison on each chromosome to do X^2 test
chm_dist <- gene.no %>%
  left_join(obs_N) %>%
  inner_join(TotalGeneNumber) %>%
  # Calculate X^2 statistics
  mutate(exp_genes = round(n * pr.total.genes), # expected no. genes
         obs_exp = obs_genes/exp_genes, # observed / expected no. genes
         X2 = (obs_genes-exp_genes)^2/exp_genes, # calculate X^2 stat
         pval = 1 - (pchisq(X2, df = 1)) # get pvalue
  )

# FDR corrected pval
chm_dist$FDR <- p.adjust(chm_dist$pval, method = 'fdr')
chm_dist <- chm_dist %>%
  mutate(sigLabel = case_when(FDR > 0.05 ~ "",
                              FDR <= 0.05 & FDR > 0.01 ~ "*",
                              FDR <= 0.01 & FDR > 0.001 ~ "**",
                              FDR <= 0.001 ~ "***"),
         across(where(is.double), ~round(.x, 3)))

# plot all over-/under- representation on each chrm
chm_dist %>% #filter(bias %in% c("L", "M", "H")) %>%
  ggplot(aes(x = factor(chm, level = level_order), y = obs_exp, fill = bias)) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 1, lty = 2) +
  labs(x = "Chromosome", y = "observed/expected\n no. genes") +
  #theme(legend.position = "") +
  geom_text(aes(label = sigLabel), position = position_dodge(width = .9),
            size = 5, colour = "black") +
  geom_text(aes(y = obs_exp - 0.05, label = obs_genes),
            position = position_dodge(width = .9),
            size = 3, colour = "black") +
  #facet_wrap(~chr, scales = "free_x") +
  #ggsave('plots/tissue_specificity/chrm_dist_fem.pdf', height = 4, width = 14, dpi = 600, useDingbats = FALSE)
  NULL



# >> evolutionary rates ####
one_ratio <- read.csv('data/codeml_model0_full_results.csv') %>%
  # filter dS < 2...
  filter(dS < 2) %>%
  # filter S x dS <= 1
  mutate(S.dS = S * dS) %>%
  filter(S.dS >= 1) %>%
  left_join(uniprot2entrez, by = c("GeneID" = "gene_id")) %>%
  # bin evo rates - each bin contains same number of genes - higher bin = higher rate
  mutate(bin = ntile(omega, 10)) %>%
  left_join(all_tissue_spec, by = c("GeneID" = "gene_id", "accession", "To")) %>%
  distinct(GeneID, .keep_all = TRUE)


# genomewide average dN/dS
one_ratio %>%
  left_join(all_tissue_spec, by = c("GeneID" = "gene_id")) %>%
  distinct(GeneID, .keep_all = TRUE) %>%
  drop_na(omega) %>%
  #group_by(bias) %>%
  summarise(N = n(),
            mn = mean(omega, na.rm = TRUE),
            se = sd(omega, na.rm = TRUE)/sqrt(N))


# tissue specific means ####
fb_mns <- one_ratio %>%
  drop_na(omega) %>%
  group_by(bias) %>%
  summarise(N = n(),
            mn = mean(omega, na.rm = TRUE),
            se = sd(omega, na.rm = TRUE)/sqrt(N)) %>%
  mutate(bias = if_else(is.na(bias) == TRUE, "all", bias))

# plot rates
one_ratio %>%
  ggplot(aes(x = bias, y = omega)) +
  geom_jitter(alpha = 0.5) +
  geom_hline(yintercept = mean(one_ratio$omega), lty = 2) +
  theme_bw() +
  theme(legend.position = "") +
  NULL


# K-W tests
tissue_rates <- do.call(bind_rows, lapply(c('H', 'L', 'M', 'O', 'T'), function(x) {
  one_ratio %>%
    mutate(bias = if_else(grepl(x, bias), x, 'other')) %>%
    do(fit = broom::tidy(wilcox.test(omega ~ bias, data = .))) %>%
    unnest(fit) %>%
    mutate(bias_letter = x)
}))

tissue_rates$FDR <- p.adjust(tissue_rates$p.value, method = 'fdr')

tissue_rates %>%
  mutate(pval = ifelse(FDR < 0.001, '< 0.001', round(p.value, 3)),
         sigLabel = case_when(FDR < 0.001 ~ "***",
                              FDR < 0.01 ~ "**",
                              FDR < 0.05 ~ "*",
                              TRUE ~ ''))

# pairwise tests
broom::tidy(pairwise.wilcox.test(x = one_ratio$omega, g = one_ratio$bias, p.adjust.method = "fdr")) %>%
  mutate(p.value = ifelse(p.value < 0.001, '< 0.001', round(p.value, 3)))


# plot the results
tissue_rates_mns <- one_ratio %>%
  drop_na(omega) %>%
  group_by(bias) %>%
  summarise(N = n(),
            mn = mean(omega, na.rm = TRUE),
            se = sd(omega, na.rm = TRUE)/sqrt(N)) %>%
  drop_na() %>%
  filter(bias != "T") %>%

  # plot
  ggplot(aes(x = bias, y = mn, colour = bias)) +
  geom_rect(aes(ymin = 0.1688327 - 0.001918253, ymax = 0.1688327 + 0.001918253,
                xmin = -Inf, xmax = Inf),
            fill = 'grey', colour = NA, alpha = 0.1) +
  geom_hline(yintercept = 0.1688327, lty = 2, alpha = 0.5) +
  geom_errorbar(aes(ymin = mn - se, ymax = mn + se), width = .25, lwd = 1.2) +
  geom_point(size = 4, pch = 21, stroke = 2, fill = "white") +
  labs(x = "Tissue", y = "dN/dS") +
  scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 4)) +
  scale_x_discrete(labels = c("Head", "LRT", "MSL", "Ovary")) +
  theme_bw() +
  theme(legend.position = "",
        axis.title = element_text(size = 12)) +
  geom_text(aes(y = 0.16, label = N),
            position = position_dodge(width = .9),
            size = 3, colour = "black") +
  geom_text(aes(y = mn + se + .0025, label = c("", "**", "**", "*")),
            size = 5, colour = "black") +
  annotate("text", x = 2, y = 0.245, label = "Some text") +
  scale_y_continuous(
    labels = scales::number_format(accuracy = 0.01)) +
  #ggsave('plots/tissue_specificity/fem_rates.pdf', height = 4, width = 4, dpi = 600, useDingbats = FALSE)
  NULL
tissue_rates_mns



# > Dmel orthologs ----------------------------------------------------------

# import orthologs from Orthofinder results
hogs_long <- read_tsv('../proteomes/OrthoFinder/Results_27-Jun-2025/Phylogenetic_Hierarchical_Orthogroups/N0.tsv') %>%
  pivot_longer(cols = 4:12) %>%
  separate_rows(value, sep = ", ") %>%
  drop_na(value) %>%
  dplyr::rename(Protein = value, species = name)

flybase2uniprot <- read_tsv("data/FlyBase/FlyBaseAllGenes_2_Uniprot_2025_05_07.tsv") %>%
  mutate(gene_name = gsub("Dmel\\\\", "", x = gsub(" .*", "", x = `Gene Names`))) %>%
  dplyr::rename(FBgn = From, Accession = Entry) %>%
  left_join(hogs_long %>%
              filter(species == "Drosophila") %>%
              dplyr::select(HOG, Protein),
            by = c("Accession" = "Protein"))

cim2mel <- hogs_long %>% filter(species == "Cimex") %>%
  left_join(hogs_long %>% filter(species == "Drosophila"),
            by = "HOG", suffix = c("_Clec", "_Dmel")) %>%
  select(-starts_with("species")) %>%
  # # annotate whether the Dmel ortholog is found in DmSP3 or Wigby's SFP list
  # mutate(prot = case_when(Protein_Dmel %in% na.omit(wigbySFP$Accession) ~ "SFP",
  #                         Protein_Dmel %in% na.omit(DmSP3$Accession) ~ "DmSP3",
  #                         TRUE ~ NA)) %>%
  distinct(HOG, Protein_Clec, .keep_all = TRUE) %>%
  left_join(flybase2uniprot, by = c("Protein_Dmel" = "Accession", "HOG")) %>%
  #select(HOG:prot, FBgn, gene_name) %>%
  distinct(FBgn, .keep_all = TRUE) #%>% drop_na(prot)


cimex_spec <- cim2mel %>%
  left_join(all_tissue_spec, by = c("Protein_Clec" = "accession")) %>%
  select(Protein_Clec, FBgn, gene_name, bias) %>% drop_na(bias)

cimex_lrt_spec <- cim2mel %>%
  left_join(all_tissue_spec, by = c("Protein_Clec" = "accession")) %>%
  filter(bias == "L") %>%
  select(Protein_Clec, FBgn, gene_name) %>% print(n = Inf)

cimex_all_rt <- list(cimex_lrt_spec$FBgn)
names(cimex_all_rt) <- "cimex_all_rt"

dros_frt <- readxl::read_xlsx("data/McDonough-Goldstein_etal/S1.FRTgenelists.xlsx")
# spr
dros_frt %>% filter(FBgn == "FBgn0029768")

d2 <- base::append(split(dros_frt$FBgn, dros_frt$tissuemax)[-c(3)], cimex_all_rt)

#ggVennDiagram(d2)
upset(fromList(d2))

dros_frt %>%
  filter(#tissuemax != "NotSpec",
    FBgn %in% c(cimex_lrt_spec$FBgn)) %>% print(n = Inf)


cimex2dros_frt <- dros_frt %>% left_join(cimex_spec, by = "FBgn") %>% drop_na()

#write_csv(cimex2dros_frt, "output/tissue_specificity/frt2dmelfrt.csv")


dros_orth_tau <- all_tissue_spec %>%
  left_join(cim2mel, by = c("accession" = "Protein_Clec")) %>%
  distinct(gene_id, .keep_all = TRUE) %>%
  select(accession, gene_id, FBgn, gene_name, bias) %>% drop_na(bias) %>%
  left_join(dros_frt, by = "FBgn") %>%
  drop_na() %>%
  filter(tissuemax != "NotSpec", bias != "T") %>%
  #filter(bias != "H", bias != "O") %>%

  dplyr::count(bias, tissuemax) %>%

  ggplot(aes(x = bias, y = n * 10, fill = tissuemax)) + # mutiply y axis by 10 to line up edges.
  geom_col() +
  #geom_col(position = "fill") +
  scale_fill_manual(values = MetBrewer::met.brewer("Archambault", 5)) +
  scale_x_discrete(labels = c("Head", "LRT", "MSL", "Ovary")) +
  #scale_x_discrete(labels = c("LRT", "MSL")) +
  labs(x = "Tissue", y = "No. genes") +
  theme_bw() +
  theme(legend.title = element_blank(),
        axis.title = element_text(size = 12)) +
  NULL
dros_orth_tau
#ggsave('plots/tissue_specificity/dros_tissue_max.pdf', height = 6, width = 6, dpi = 600, useDingbats = FALSE)



# > Plot fig. 3 ####
cowplot::plot_grid(PCA_tissues_plot,
                   sigp_plot +
                     theme(legend.position = ""),
                   tissue_rates_mns,
                   dros_orth_tau + theme(legend.position = ""),
                   nrow = 2#, labels = c("A)", "B)", "C)", "D)")
                   )
#ggsave('plots/tissue_specificity/tiss_spec2.pdf', height = 6, width = 6, dpi = 600, useDingbats = FALSE)



# >> table of Drosophila genes ####
cimex2dros_frt %>% #filter(bias == "L") %>% print(n = Inf) %>% pull(FBgn) %>% clipr::write_clip()
  select(gene_symbol, bias) %>%
  group_by(bias) %>%
  summarise(gene_symbols = paste(gene_symbol, collapse = ", ")) %>%
  pivot_wider(names_from = bias, values_from = gene_symbols) #%>% write_csv("output/tissue_specificity/frt2dmelfrt_tab.csv")


# >> Sex Peptide Receptor ####
cim2mel %>% filter(FBgn == "FBgn0029768")
uniprot2entrez %>% filter(accession == "A0A8I6STX7")

# not found in TPM data after filtering
all_tissue_spec %>% filter(gene_id == "LOC112128101")
sb_data %>% filter(gene_id == "LOC112128101")

# reload raw TPMs
raw_tpm <- read_tsv("sex_bias/NF_OUT/star_salmon/salmon.merged.gene_tpm.tsv") %>%
  select(-gene_name)

expressed_raw_tpm <- raw_tpm %>%
  pivot_longer(cols = 2:ncol(.)) %>%
  group_by(gene_id) %>%
  summarise(mn = mean(value, na.rm = TRUE)) %>%
  filter(mn >= 1)

raw_tpm %>%
  # filter to include only genes expressed 1 ≥ TPM
  filter(gene_id %in% expressed_raw_tpm$gene_id) %>%
  filter(gene_id == "LOC112128101") %>%
  pivot_longer(cols = 2:19) %>%
  separate(name, into = c("sex", "org"), remove = FALSE) %>%
  separate(org, into = c("org", "REP"), sep = "(?<=.)", extra = "drop") %>%

  ggplot(aes(x = org, y = value, colour = org)) +
  geom_jitter(size = 3) +
  scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 5)) +
  ggtitle("LOC112128101 (SPR-like)") +
  labs(x = "Tissue", y = "TPM") +
  theme_bw() +
  theme(legend.position = "") +
  #ggsave('plots/tissue_specificity/SPR_express.pdf', height = 3, width = 3, dpi = 600, useDingbats = FALSE)
  NULL

raw_tpm %>%
  filter(gene_id == "LOC112128101") %>%
  pivot_longer(cols = 2:19) %>%
  separate(name, into = c("sex", "org"), remove = FALSE) %>%
  separate(org, into = c("org", "REP"), sep = "(?<=.)", extra = "drop") %>%
  group_by(org) %>%
  summarise(mn = mean(value),
            se = sd(value)/sqrt(n())) %>%
  ggplot(aes(x = org, y = mn, fill = org)) +
  geom_errorbar(aes(ymin = mn - se, ymax = mn + se), width = .25) +
  geom_col() +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)) +
  ggtitle("LOC112128101 (SPR-like)") +
  labs(y = "TPM") +
  theme_bw() +
  theme(legend.position = "",
        axis.title.x = element_blank()) +
  NULL




cimex2dros_frt %>% filter(bias == "L") %>% print(n = Inf)
cimex2dros_frt %>% filter(bias == "M") %>% print(n = Inf)


cimex_spec %>% filter(bias == "L" | bias == "M")


raw_tpm %>%
  filter(gene_id %in% c(cim2mel %>%
                          filter(gene_name %in% c(cimex2dros_frt %>% filter(bias == "L") %>% pull(gene_name))) %>%
                          left_join(uniprot2entrez, by = c("Protein_Clec" = "accession")) %>% pull(gene_id))) %>%
  left_join(uniprot2entrez, by = c("gene_id")) %>%
  pivot_longer(cols = 2:19) %>%
  separate(name, into = c("sex", "org"), remove = FALSE) %>%
  separate(org, into = c("org", "REP"), sep = "(?<=.)", extra = "drop") %>%
  group_by(Gene.Name, org) %>%
  summarise(mn = mean(value),
            se = sd(value)/sqrt(n())) %>%
  ggplot(aes(x = org, y = mn, fill = org)) +
  geom_errorbar(aes(ymin = mn - se, ymax = mn + se), width = .25) +
  geom_col() +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)) +
  labs(y = "TPM") +
  facet_wrap(~Gene.Name, scales = "free_y", ncol = 3) +
  theme_bw() +
  theme(legend.position = "",
        axis.title.x = element_blank()) +
  NULL


raw_tpm %>%
  filter(gene_id %in% c("LOC112128101", cim2mel %>%
                          filter(gene_name %in% c(cimex2dros_frt %>% filter(bias == "M") %>% pull(gene_name))) %>%
                          left_join(uniprot2entrez, by = c("Protein_Clec" = "accession")) %>% pull(gene_id))) %>%
  left_join(uniprot2entrez, by = c("gene_id")) %>% #pull(Gene.Name)
  mutate(gene_name = if_else(grepl("uncharacterized", x = Gene.Name),
                             gsub("\\(.*", "", x = Gene.Name),
                             gsub("\\(.*", "", x = Gene.Name))) %>%
  pivot_longer(cols = 2:19) %>%
  separate(name, into = c("sex", "org"), remove = FALSE) %>%
  separate(org, into = c("org", "REP"), sep = "(?<=.)", extra = "drop") %>%
  group_by(gene_name, org) %>%
  summarise(mn = mean(value),
            se = sd(value)/sqrt(n())) %>%

  ggplot(aes(x = org, y = mn, fill = org)) +
  geom_errorbar(aes(ymin = mn - se, ymax = mn + se), width = .25) +
  geom_col() +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)) +
  labs(y = "TPM") +
  facet_wrap(~gene_name, scales = "free_y", ncol = 3) +
  theme_bw() +
  theme(legend.position = "",
        axis.title.x = element_blank()) +
  NULL



# > Expression of "SFPs" in female tissues ####

# list of cimex "sfps"
cimex_sfps <- read_csv("data/male_rt/cimex_secretome.csv") %>%
  left_join(uniprot2entrez, by = c("Protein" = "accession"))


# Wigby et al. 2020 Phil. Trans. B. Dmel SFPs ####
wigbySFP <- read.csv('data/paper_data/dmel_SFPs_wigby_etal2020.csv') %>%
  # only high confidence Sfps
  filter(category == 'highconf') %>%
  left_join(flybase2uniprot %>% dplyr::select(FBgn, Accession, gene_name, HOG))

sfp_expr <- all_tpm %>%
  left_join(uniprot2entrez %>%
              dplyr::select(gene_id, accession, To), by = c("gene_id")) %>%
  distinct(gene_id, .keep_all = TRUE) %>%
  filter(gene_id %in% cimex_sfps$gene_id) %>%
  pivot_longer(cols = 2:6) %>%
  separate(name, into = c("sex", "org")) %>%
  mutate(org = if_else(sex == "H", "H", org)) %>% ungroup() %>%
  filter(value >= 1, org != "T")

# heatmap
md <- all_tpm %>%
  left_join(uniprot2entrez %>%
              dplyr::select(gene_id, accession, To), by = c("gene_id")) %>%
  distinct(gene_id, .keep_all = TRUE) %>%
  inner_join(cimex_sfps %>% select(Protein, gene_id, bias),
             by = c("gene_id")) %>%
  left_join(cim2mel %>% select(Protein_Clec, FBgn, `Gene Names`, gene_name),
            by = c("Protein" = "Protein_Clec")) %>%
  mutate(dmel_sfp = if_else(FBgn %in% wigbySFP$FBgn, "sfp", "not")) %>%
  left_join(all_tissue_spec %>% select(gene_id, bias), by = c("gene_id"), suffix = c("_m", "_f")) %>%
  ungroup() %>%
  drop_na(bias_f) %>%
  distinct(gene_id, .keep_all = TRUE)

# count genes expressed in female tissues with Tau
md %>%
  #group_by(bias_m) %>%
  count(bias_f)

# boxplot annotation
mb <- as.matrix(log2(md[, 2:6] + 1))

# top annotation
sfp_tb_topanno <- HeatmapAnnotation(# boxplot annotation
  `log2(TPM + 1)` = anno_boxplot(mb, height = unit(2, "cm"),
                                 gp = gpar(fill = MetBrewer::met.brewer("Johnson", 5)[c(2, 3, 4, 1, 5)])),
  Tissue = colnames(md)[2:6],
  col = list(Tissue = setNames(MetBrewer::met.brewer("Johnson", 5)[c(2, 3, 4, 1, 5)],
                               unique(gsub("\\..*", "", x = colnames(md)[2:6])))),
  show_legend = FALSE,
  show_annotation_name = TRUE)

sfp_cols <- setNames(MetBrewer::met.brewer("Johnson", 5)[c(4, 5, 3, 1, 2)],
                     unique(na.omit(md$bias_f)))

## rows being labelled
idx <- which(!is.na(md$gene_name))

## gpar per label
label_gp <- gpar(
  fontsize = 5,
  col = sfp_cols[ md$bias_f[idx] ]
)

labs1 <- rowAnnotation(
  Sfp_labs = anno_mark(
    at = idx,
    labels = md$gene_name[idx],
    labels_gp = label_gp
  ),
  title = NULL,
  show_annotation_name = FALSE
)

#pdf('plots/tissue_specificity/sfp_tb_heatmap.pdf', height = 4.5, width = 4.5)
Heatmap(pheatmap:::scale_rows(log2(md[, 2:6] + 1)),
        heatmap_legend_param = list(title = "log2(TPM + 1)",
                                    title_position = "leftcenter-rot"),
        right_annotation = labs1,
        top_annotation = sfp_tb_topanno,
        show_row_names = FALSE,
        show_row_dend = FALSE,
        show_column_names = FALSE,
        show_column_dend = FALSE,
        column_order = c("H", "Female_L", "Female_M", "Female_O", "Male_T"),
        column_gap = unit(0, "mm"),
        row_title = NULL,
        column_title = NULL)
#dev.off()

