library(tidyverse)
library(edgeR)
library(DESeq2)
library(ComplexHeatmap)
library(UpSetR)
library(eulerr)
library(ggVennDiagram)
library(factoextra)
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

# load tissue specific genes
all_tissue_spec <- read_csv("output/postmating_female_response/tau_genes.csv")


# > Importing data ####
txi <- read_rds("data/txi_pmr.rds")
metadata_pmr <- read_rds("data/metadata_pmr.rds")

# DEseq2 ------------------------------------------------------------------
dds <- DESeqDataSetFromTximport(txi, metadata_pmr,
                                design = ~ timepoint + org + timepoint:org)

dds <- DESeq(dds)
resTC <- results(dds)

vsd <- vst(dds, blind = FALSE)
rld <- rlog(dds, blind = FALSE)

# normalised counts
norm_deseq <- assay(rld) %>% as.data.frame() %>%
  rownames_to_column(var = 'gene_id')
colnames(norm_deseq) <- sub("^[0-9]+-", "", x = colnames(norm_deseq))
colnames(norm_deseq) <- gsub("-", ".", x = colnames(norm_deseq))

# long format
norm_long <- norm_deseq %>%
  pivot_longer(cols = 2:29) %>%
  left_join(metadata_pmr %>% select(-file) %>%
              mutate(samp_info = paste(timepoint, org, replicate, sep = ".")),
            by = c("name" = "samp_info")) %>%
  mutate(org.gene = paste(org, gene_id, sep = "-"))

mn_expr <- norm_long %>%
  mutate(grp = paste(timepoint, org, sep = ".")) %>%
  group_by(gene_id, grp) %>%
  mutate(mn_expr = mean(value)) %>%
  ungroup() %>%
  distinct(gene_id, grp, .keep_all = TRUE) %>%
  select(gene_id, timepoint, org, tp, grp, org.gene, mn_expr)

DESeq2::plotMA(dds)
plotDispEsts(dds)

# sample correlations
pheatmap(
  mat               = cor(norm_deseq[, -1], method='pearson', use='pairwise.complete.obs'),
  #  color             = viridis::viridis(10),
  border_color      = NA,
  show_colnames     = TRUE,
  show_rownames     = TRUE,
  fontsize          = 12
)

# joint PCA
most_var_all <- norm_deseq[, -1] %>%
  mutate(vars = apply(., 1, var)) %>%
  slice_max(vars, n = 500)

pca_all <- prcomp(t(as.matrix(most_var_all[, -29])), center = TRUE, scale. = FALSE)
#summary(pca_all)

PCA_all <- as.data.frame(pca_all$x)[, 1:3] %>%
  rownames_to_column() %>%
  separate(rowname, into = c("time", "org", "REP"), remove = FALSE) %>%
  #separate(org, into = c("org", "REP"), sep = "(?<=.)", extra = "drop") %>%
  mutate(t2 = as.numeric(gsub("h", "", x = time)),
         t3 = ifelse(is.na(t2), -1, t2),
         time = fct_relevel(time, "v", "0h", "3h", "6h", "24h"))

rbind(as.matrix(PCA_all[, c(5, 6)]),
      as.matrix(PCA_all[, c(5, 7)]),
      as.matrix(PCA_all[, c(6, 7)])) %>%
  bind_cols(time = rep(PCA_all$time, 3),
            org = rep(PCA_all$org, 3),
            REP = rep(PCA_all$REP, 3),
            pc = rep(c(paste0('PC1 (',100*round(summary(pca_all)$importance[2, 1], 3), '%) vs. PC2 (',
                              100*round(summary(pca_all)$importance[2, 2], 3), '%)'),
                       paste0('PC1 (',100*round(summary(pca_all)$importance[2, 1], 3), '%) vs. PC3 (',
                              100*round(summary(pca_all)$importance[2, 3], 3), '%)'),
                       paste0('PC2 (',100*round(summary(pca_all)$importance[2, 2], 3), '%) vs. PC3 (',
                              100*round(summary(pca_all)$importance[2, 3], 3), '%)')),
                     each = 28)) %>%
  ggplot(aes(x = PC1, y = PC2, colour = time, shape = org, alpha = .5)) +
  geom_point(size = 8, alpha = .7) +
  scale_colour_viridis_d() +
  scale_fill_viridis_d() +
  scale_shape_manual(values = c(15:18)) +
  facet_wrap(~pc) +
  theme_bw() +
  theme(legend.title = element_blank(),
        legend.text = element_text(size = 12, hjust = 0),
        legend.background = element_blank(),
        axis.text = element_text(size = 10),
        axis.title = element_blank(),
        strip.text = element_text(size = 15)) +
  NULL


# Separate PCAs for each organ

## MSL
most_var_msl <- norm_deseq %>% dplyr::select(contains("MSL")) %>%
  mutate(vars = apply(., 1, var)) %>%
  slice_max(vars, n = 500)

pca_msl <- prcomp(t(as.matrix(most_var_msl[, -15])), center = TRUE, scale. = FALSE)
#summary(pca_msl)

PCA_msl <- as.data.frame(pca_msl$x)[, 1:3] %>%
  rownames_to_column() %>%
  separate(rowname, into = c("time", "org", "REP"), remove = FALSE) %>%
  #separate(org, into = c("org", "REP"), sep = "(?<=.)", extra = "drop") %>%
  mutate(t2 = as.numeric(gsub("h", "", x = time)),
         t3 = ifelse(is.na(t2), -1, t2),
         time = fct_relevel(time, "v", "0h", "3h", "6h", "24h"))

rbind(as.matrix(PCA_msl[, c(5, 6)]),
      as.matrix(PCA_msl[, c(5, 7)]),
      as.matrix(PCA_msl[, c(6, 7)])) %>%
  bind_cols(time = rep(PCA_msl$time, 3),
            org = rep(PCA_msl$org, 3),
            REP = rep(PCA_msl$REP, 3),
            pc = rep(c(paste0('PC1 (',100*round(summary(pca_msl)$importance[2, 1], 3), '%) vs. PC2 (',
                              100*round(summary(pca_msl)$importance[2, 2], 3), '%)'),
                       paste0('PC1 (',100*round(summary(pca_msl)$importance[2, 1], 3), '%) vs. PC3 (',
                              100*round(summary(pca_msl)$importance[2, 3], 3), '%)'),
                       paste0('PC2 (',100*round(summary(pca_msl)$importance[2, 2], 3), '%) vs. PC3 (',
                              100*round(summary(pca_msl)$importance[2, 3], 3), '%)')),
                     each = 14)) %>%
  ggplot(aes(x = PC1, y = PC2, colour = time, shape = REP, alpha = .5)) +
  geom_point(size = 8, alpha = .7) +
  scale_colour_viridis_d() +
  scale_fill_viridis_d() +
  scale_shape_manual(values = c(15:18)) +
  facet_wrap(~pc) +
  theme_bw() +
  theme(legend.title = element_blank(),
        legend.text = element_text(size = 12, hjust = 0),
        legend.background = element_blank(),
        axis.text = element_text(size = 10),
        axis.title = element_blank(),
        strip.text = element_text(size = 15)) +
  NULL

# Plot for figure
PCA_msl_plot <- PCA_msl %>%
  ggplot(aes(x = PC1, y = PC2, colour = time)) +
  # ggforce::geom_mark_ellipse(aes(fill = time, color = time),
  #                            label.buffer = unit(4, 'mm')) +
  geom_point(size = 3, alpha = .5) +
  scale_colour_viridis_d() +
  scale_fill_viridis_d() +
  labs(x = paste0('PC1 (', 100*round(summary(pca_msl)$importance[2, 1], 3), '%)'),
       y = paste0('PC2 (', 100*round(summary(pca_msl)$importance[2, 2], 3), '%)')) +
  theme_bw() +
  theme(legend.title = element_blank(),
        legend.text.align = 0,
        legend.text = element_text(size = 12),
        legend.background = element_blank(),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12)) +
  #ggrepel::geom_text_repel(aes(label = rowname), colour = 'black', max.overlaps = 20) +
  NULL
PCA_msl_plot
#ggsave('plots/postmating_female_response/PCA_12.pdf', height = 3.4, width = 4.8, dpi = 600, useDingbats = FALSE)


## LRT
most_var_lrt <- norm_deseq %>% dplyr::select(contains("LRT")) %>%
  mutate(vars = apply(., 1, var)) %>%
  slice_max(vars, n = 500)

pca_lrt <- prcomp(t(as.matrix(most_var_lrt[, -15])), center = TRUE, scale. = FALSE)
#summary(pca_lrt)

PCA_lrt <- as.data.frame(pca_lrt$x)[, 1:7] %>%
  rownames_to_column() %>%
  separate(rowname, into = c("time", "org", "REP"), remove = FALSE) %>%
  #separate(org, into = c("org", "REP"), sep = "(?<=.)", extra = "drop") %>%
  mutate(t2 = as.numeric(gsub("h", "", x = time)),
         t3 = ifelse(is.na(t2), -1, t2),
         time = fct_relevel(time, "v", "0h", "3h", "6h", "24h"))

rbind(as.matrix(PCA_lrt[, c(5, 6)]),
      as.matrix(PCA_lrt[, c(5, 7)]),
      as.matrix(PCA_lrt[, c(6, 7)])) %>%
  bind_cols(time = rep(PCA_lrt$time, 3),
            org = rep(PCA_lrt$org, 3),
            REP = rep(PCA_lrt$REP, 3),
            pc = rep(c(paste0('PC1 (',100*round(summary(pca_lrt)$importance[2, 1], 3), '%) vs. PC2 (',
                              100*round(summary(pca_lrt)$importance[2, 2], 3), '%)'),
                       paste0('PC1 (',100*round(summary(pca_lrt)$importance[2, 1], 3), '%) vs. PC3 (',
                              100*round(summary(pca_lrt)$importance[2, 3], 3), '%)'),
                       paste0('PC2 (',100*round(summary(pca_lrt)$importance[2, 2], 3), '%) vs. PC3 (',
                              100*round(summary(pca_lrt)$importance[2, 3], 3), '%)')),
                     each = 14)) %>%
  ggplot(aes(x = PC1, y = PC2, colour = time, shape = REP, alpha = .5)) +
  geom_point(size = 8, alpha = .7) +
  scale_colour_viridis_d() +
  scale_fill_viridis_d() +
  scale_shape_manual(values = c(15:18)) +
  facet_wrap(~pc) +
  theme_bw() +
  theme(legend.title = element_blank(),
        legend.text = element_text(size = 12, hjust = 0),
        legend.background = element_blank(),
        axis.text = element_text(size = 10),
        axis.title = element_blank(),
        strip.text = element_text(size = 15)) +
  NULL


# Plot for figure
PCA_lrt_plot <- PCA_lrt %>%
  ggplot(aes(x = PC1, y = PC2, colour = time)) +
  # ggforce::geom_mark_ellipse(aes(fill = time, color = time),
  #                            label.buffer = unit(1, 'mm')) +
  geom_point(size = 3, alpha = .5) +
  scale_colour_viridis_d() +
  scale_fill_viridis_d() +
  labs(x = paste0('PC1 (', 100*round(summary(pca_lrt)$importance[2, 1], 3), '%)'),
       y = paste0('PC2 (', 100*round(summary(pca_lrt)$importance[2, 2], 3), '%)')) +
  theme_bw() +
  theme(legend.title = element_blank(),
        legend.text.align = 0,
        legend.text = element_text(size = 12),
        legend.background = element_blank(),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12)) +
  #ggrepel::geom_text_repel(aes(label = rowname), colour = 'black', max.overlaps = 20) +
  NULL
PCA_lrt_plot
#ggsave('plots/postmating_female_response/PCA_12.pdf', height = 3.4, width = 4.8, dpi = 600, useDingbats = FALSE)

# combined plot
leg <- cowplot::get_legend(PCA_msl_plot)

cowplot::plot_grid(PCA_msl_plot + theme(legend.position = ""),
                   PCA_lrt_plot + theme(legend.position = ""),
                   leg,
                   rel_widths = c(1, 1, 0.15), nrow = 1,
                   labels = c("A)", "B)"))
#ggsave('plots/postmating_female_response/PCA_tissue_timecourse.pdf', height = 2, width = 4.5, dpi = 600, useDingbats = FALSE)


# >>> initial heatmap ####
norm_deseq_annos <- norm_deseq %>%
  mutate(vars = apply(.[, -1], 1, var)) %>%
  filter(vars != 0) %>%
  left_join(all_tissue_spec %>% select(gene_id, bias, sigp), by = "gene_id")

pmr_topanno <- HeatmapAnnotation(organ = metadata_pmr$org,
                                 time = metadata_pmr$timepoint,
                                 col = list(organ = c('MSL' = MetBrewer::met.brewer("Johnson", 5)[3],
                                                      'LRT' = MetBrewer::met.brewer("Johnson", 5)[2]),
                                            # time = setNames(RColorBrewer::brewer.pal(5, name = "YlOrRd")[c(1, 5, 2:4)],
                                            #                 unique(metadata_pmr$timepoint)),
                                            time = setNames(viridis::viridis(5),
                                                            unique(gsub("\\..*", "", x = colnames(norm_deseq_annos[-c(1, 30:32)]))))))

left_annot <- rowAnnotation(
  bias = norm_deseq_annos$bias,
  sigp = norm_deseq_annos$sigp,
  col = list(
    bias = setNames(cbPalette[1:n_distinct(na.omit(norm_deseq_annos$bias)) + 1],
                    unique(na.omit(norm_deseq_annos$bias))),
    sigp = setNames("red",
                    unique(na.omit(norm_deseq_annos$sigp)))
  ),
  na_col = NA,
  title = NULL,
  #show_legend = FALSE,
  show_annotation_name = FALSE)

# draw the heatmap
Heatmap(pheatmap:::scale_rows(norm_deseq_annos[, -c(1, 30:32)]),
        #col = viridis::inferno(25),
        heatmap_legend_param = list(title = "log2(CPM + 1)",
                                    title_position = "leftcenter-rot"),
        #left_annotation = left_annot,
        # right_annotation = right_anno,
        top_annotation = pmr_topanno,
        show_row_names = FALSE,
        show_row_dend = FALSE,
        # show_column_names = FALSE,
        column_split = 2,
        column_gap = unit(5, "mm"),
        row_title = NULL,
        column_title = NULL,
        use_raster = FALSE)



# > Differential expression analysis ####

# >> Pairwise differences ####

# >>> MSL vs LRT ####
dds_p <- DESeqDataSetFromTximport(txi, metadata_pmr, design = ~ grp)

# make contrasts
contrasts.MSLvsLRToriginal <- list(c("grp", "MSL_0", "LRT_0"),
                                   c("grp", "MSL_0.5", "LRT_0.5"),
                                   c("grp", "MSL_3", "LRT_3"),
                                   c("grp", "MSL_6", "LRT_6"),
                                   c("grp", "MSL_24", "LRT_24"))

contrasts.MSLvsLRTshrunken <- list(c("grp_MSL_0_vs_LRT_0"),
                                   c("grp_MSL_0.5_vs_LRT_0.5"),
                                   c("grp_MSL_3_vs_LRT_3"),
                                   c("grp_MSL_6_vs_LRT_6"),
                                   c("grp_MSL_24_vs_LRT_24"))

reference <- c("LRT_0", "LRT_0.5", "LRT_3", "LRT_6", "LRT_24")

MSLvsLRToriginal <- list()
MSLvsLRTshrunken <- list()

# run DGE between tissues for each timepoint and save
if(!file.exists("output/postmating_female_response/MSLvsLRTshrunken.rds")){

  for(i in 1:length(contrasts.MSLvsLRToriginal)){

    dds_p$grp <- relevel(dds_p$grp, ref = reference[i])
    dds_res = DESeq(dds_p)
    res = results(dds_res, contrast=contrasts.MSLvsLRToriginal[[i]], alpha = 0.05)
    resShrunken = lfcShrink(dds_res, coef=contrasts.MSLvsLRTshrunken[[i]], res=res, type="apeglm")
    MSLvsLRTshrunken[[i]] = as.data.frame(resShrunken) %>% rownames_to_column(var = "gene_id")
    MSLvsLRToriginal[[i]] = as.data.frame(res) %>% rownames_to_column(var = "gene_id")

  }

  # combine results
  MSLvsLRTresults <- list(MSLvsLRToriginal, MSLvsLRTshrunken)
  names(MSLvsLRTresults) <- c("MSLvsLRToriginal", "MSLvsLRTshrunken")

  names(MSLvsLRToriginal) <- paste("MSLvs", reference, sep = "")
  names(MSLvsLRTshrunken) <- paste("MSLvs", reference, sep = "")

  saveRDS(MSLvsLRTshrunken, "output/postmating_female_response/MSLvsLRTshrunken.rds")
} else {
  MSLvsLRTshrunken <- readRDS('output/postmating_female_response/MSLvsLRTshrunken.rds')
}

# parse results
pairwise_all_shrunk <- plyr::ldply(MSLvsLRTshrunken) %>%
  mutate(up_in = case_when(padj < 0.05 & log2FoldChange > 1.5 ~ "up_msl",
                           padj < 0.05 & log2FoldChange < -1.5 ~ "up_lrt"),
         timepoint = gsub(".*_", "", x = .id),
         .id = fct_relevel(.id,
                           "MSLvsLRT_0", "MSLvsLRT_0.5", "MSLvsLRT_3", "MSLvsLRT_6", "MSLvsLRT_24"),
         timepoint = fct_relevel(timepoint, "0", "0.5", "3", "6", "24")) %>%
  left_join(all_tissue_spec %>% select(gene_id, bias, sigp))

# volcano plots
pairwise_all_shrunk %>%
  ggplot(aes(x = log2FoldChange, y = -log10(pvalue), colour = up_in)) +
  geom_point() +
  facet_wrap(~timepoint, nrow = 1) +
  #ggsave('plots/postmating_female_response/DEG_volcanos_msl-vs-lrt.pdf', height = 2.5, width = 10, dpi = 600, useDingbats = FALSE)
  NULL



# > Time course analysis ####

# >>>> DESeq2 pairwise vs. unmated

# >> MSL ####
msl_samples <- grepl("MSL", x = colnames(txi$counts))

# Subset txi
txi_msl <- list(
  counts = txi$counts[, msl_samples],
  abundance = txi$abundance[, msl_samples],
  length = txi$length[, msl_samples],
  countsFromAbundance = txi$countsFromAbundance
)

# Preserve metadata if needed
attributes(txi_msl) <- attributes(txi)

dds.msl <- DESeqDataSetFromTximport(txi_msl, metadata_pmr %>% filter(org == "MSL"),
                                    design = ~ grp)

contrasts.msl.original <- list(c("grp", "MSL_0", "MSL_0.5"),
                               c("grp", "MSL_0", "MSL_3"),
                               c("grp", "MSL_0", "MSL_6"),
                               c("grp", "MSL_0", "MSL_24"))

contrasts.msl.shrunken <- list(c("grp_MSL_0_vs_MSL_0.5"),
                               c("grp_MSL_0_vs_MSL_3"),
                               c("grp_MSL_0_vs_MSL_6"),
                               c("grp_MSL_0_vs_MSL_24"))

msl.original <- list()
msl.shrunken <- list()

refs.msl <- c("MSL_0.5", "MSL_3", "MSL_6", "MSL_24")

# perform DEG analysis or load saved analysis
if(!file.exists("output/postmating_female_response/msl.shrunken.rds")){

  for(i in 1:length(contrasts.msl.original)){

    dds.msl$grp = relevel(dds.msl$grp, ref = refs.msl[i])
    dds_res = DESeq(dds.msl)
    res = results(dds_res, contrast=contrasts.msl.original[[i]], alpha = 0.05)
    resShrunken = lfcShrink(dds_res, coef=contrasts.msl.shrunken[[i]], res=res, type="apeglm")
    msl.shrunken[[i]] = as.data.frame(resShrunken) %>% rownames_to_column(var = "gene_id")
    msl.original[[i]] = as.data.frame(res) %>% rownames_to_column(var = "gene_id")

  }

  saveRDS(msl.shrunken, "output/postmating_female_response/msl.shrunken.rds")
} else {
  msl.shrunken <- readRDS('output/postmating_female_response/msl.shrunken.rds')
}


# >> LRT ####
lrt_samples <- grepl("LRT", x = colnames(txi$counts))

# Subset txi
txi_lrt <- list(
  counts = txi$counts[, lrt_samples],
  abundance = txi$abundance[, lrt_samples],
  length = txi$length[, lrt_samples],
  countsFromAbundance = txi$countsFromAbundance
)

# Preserve metadata if needed
attributes(txi_lrt) <- attributes(txi)

dds.lrt <- DESeqDataSetFromTximport(txi_lrt, metadata_pmr %>% filter(org == "LRT"),
                                    design = ~ grp)

contrasts.lrt.original = list(c("grp", "LRT_0", "LRT_0.5"),
                              c("grp", "LRT_0", "LRT_3"),
                              c("grp", "LRT_0", "LRT_6"),
                              c("grp", "LRT_0", "LRT_24"))

contrasts.lrt.shrunken = list(c("grp_LRT_0_vs_LRT_0.5"),
                              c("grp_LRT_0_vs_LRT_3"),
                              c("grp_LRT_0_vs_LRT_6"),
                              c("grp_LRT_0_vs_LRT_24"))

lrt.original <- list()
lrt.shrunken <- list()

refs.lrt <- c("LRT_0.5", "LRT_3", "LRT_6", "LRT_24")

if(!file.exists("output/postmating_female_response/lrt.shrunken.rds")){

  for(i in 1:length(contrasts.lrt.original)){

    dds.lrt$grp = relevel(dds.lrt$grp, ref = refs.lrt[i])
    dds_res = DESeq(dds.lrt)
    res = results(dds_res, contrast=contrasts.lrt.original[[i]], alpha = 0.05)
    resShrunken = lfcShrink(dds_res, coef=contrasts.lrt.shrunken[[i]], res=res, type="apeglm")
    lrt.shrunken[[i]] = as.data.frame(resShrunken) %>% rownames_to_column(var = "gene_id")
    lrt.original[[i]] = as.data.frame(res) %>% rownames_to_column(var = "gene_id")

  }

  saveRDS(lrt.shrunken, "output/postmating_female_response/lrt.shrunken.rds")
} else {
  lrt.shrunken <- readRDS('output/postmating_female_response/lrt.shrunken.rds')
}


# combined shrunken estimates
names(msl.shrunken) <- paste("MSL_0_vs_", refs.msl, sep = "")
names(lrt.shrunken) <- paste("LRT_0_vs_", refs.lrt, sep = "")

mated_unmated <- bind_rows(plyr::ldply(msl.shrunken),
                           plyr::ldply(lrt.shrunken)) %>%
  mutate(
    # reverse sign for LFC
    log2FoldChange = -1 * log2FoldChange,
    up_down = case_when(padj < 0.05 & log2FoldChange > 1.5 ~ "up",
                        padj < 0.05 & log2FoldChange < -1.5 ~ "down"),
    tissue = gsub("_.*", "", x = .id),
    tissue = fct_relevel(tissue, "MSL", "LRT"),
    timepoint = factor(gsub(".*_", "", x = .id)),
    timepoint = fct_relevel(timepoint, "0.5", "3", "6", "24"),
    timepoint = fct_recode(timepoint, "0" = "0.5")) %>%
  mutate(.id = fct_relevel(.id,
                           "LRT_0_vs_LRT_0.5", "LRT_0_vs_LRT_3", "LRT_0_vs_LRT_6", "LRT_0_vs_LRT_24",
                           "MSL_0_vs_MSL_0.5", "MSL_0_vs_MSL_3", "MSL_0_vs_MSL_6", "MSL_0_vs_MSL_24"),
         up_down = fct_relevel(up_down, "up", "down"))


# volcano plot comparing each timepoint to unmated
mated_unmated %>%
  ggplot(aes(x = log2FoldChange, y = -log10(pvalue), colour = up_down)) +
  geom_point() +
  facet_grid(tissue ~ timepoint) +
  #ggsave('plots/postmating_female_response/DEG_volcanos.pdf', height = 4, width = 10, dpi = 600, useDingbats = FALSE)
  NULL

# MSA-like plot
mated_unmated %>%
  ggplot(aes(x = log10(baseMean + 1), y = log2FoldChange, colour = up_down)) +
  geom_point() +
  facet_grid(tissue ~ timepoint)

# what is the 1 gene showing DE at time 0
mated_unmated %>% filter(timepoint == "0", is.na(up_down) == FALSE) %>%
  left_join(uniprot2entrez, by = c("gene_id"))
# LOC106661988 is a ncRNA

# what is the 1 gene showing DE at time 3 in LRT
mated_unmated %>% filter(timepoint == "3", tissue == "LRT", is.na(up_down) == FALSE) %>%
  left_join(uniprot2entrez, by = c("gene_id"))
# LOC106661700

# >>> figure 4 ####
DEG_cols <- mated_unmated %>%
  dplyr::count(up_down, timepoint, tissue, .drop = FALSE) %>% drop_na() %>%
  mutate(nminus = if_else(up_down == "up", n, -1 * n),
         os = if_else(up_down == "up", 5, -5),
         timepoint = fct_relevel(factor(timepoint), "0", "3", "6", "24"),
         tissue = fct_relevel(tissue, "MSL", "LRT")) %>%
  # plot
  ggplot(aes(x = timepoint, y = nminus, fill = tissue)) +
  geom_hline(yintercept = 0) +
  geom_col(position = "dodge", colour = "black") +
  scale_x_discrete(labels = c("0h", "3h", "6h", "24h")) +
  scale_y_continuous(labels = abs) +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)[3:2]) +
  labs(x = "Time after mating", y = "No. differentially expressed genes") +
  theme_bw() +
  theme(legend.position = c(0.1, 0.9),
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.title = element_text(size = 15)) +
  geom_text(
    aes(label = n, y = nminus + os),
    position = position_dodge(0.9),
    vjust = 0.5
  ) +
  NULL
DEG_cols
#ggsave('plots/postmating_female_response/DEG_cols.pdf', height = 4, width = 4, dpi = 600, useDingbats = FALSE)


# >>>> save a list of genes for GO analysis ####
# mated_unmated %>% drop_na(up_down) %>%
#   #left_join(uniprot2entrez, by = c("gene_id" = "gene_id")) %>%
#   write_csv("output/postmating_female_response/pmr_pairwise.csv")


# average foldchange in expression at each timepoint
DEG_dots <- mated_unmated %>%
  group_by(up_down, timepoint, tissue) %>%
  filter(is.na(up_down) == FALSE) %>%
  mutate(nminus = if_else(up_down == "up", 0.15, -0.15)) %>%

  ggplot(aes(x = timepoint, y = log2FoldChange, colour = tissue)) +
  geom_hline(yintercept = 0) +
  geom_point(position = position_jitterdodge(dodge.width = 0.35, jitter.width = 0.25), alpha = .75) +
  scale_x_discrete(labels = c("0h", "3h", "6h", "24h")) +
  #stat_summary(aes(group = interaction(up_down, tissue), fill = tissue), pch = 21, colour = "black", position = position_dodge(width = .25)) +
  scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 5)[3:2]) +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)[3:2]) +
  labs(x = "Time after mating", y = "log2FC") +
  theme_bw() +
  theme(legend.position = c(0.1, 0.9),
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.title = element_text(size = 15)) +
  #geom_text(aes(label = N, y = nminus), position = position_dodge(0.9), vjust = 0.5) +
  NULL
DEG_dots

cowplot::plot_grid(DEG_cols + theme(legend.position = c(0.1, 0.9)),
                   DEG_dots + theme(legend.position = ""),
                   #rel_heights = c(1, 0.4),
                   nrow = 1#, labels = c("A)", "B)")
                   )
#ggsave('plots/postmating_female_response/concordant_timecourse.pdf', height = 10, width = 12, dpi = 600, useDingbats = FALSE)


mated_unmated %>%
  group_by(up_down, timepoint, tissue) %>%
  filter(is.na(up_down) == FALSE) %>%
  summarise(N = n(),
            mn_fc = median(log2FoldChange),
            se_fc = sd(log2FoldChange)/sqrt(N)) %>%
  bind_rows(data.frame(up_down = c("up"),
                       timepoint = c("0"),
                       tissue = c("MSL"),
                       N = c(0),
                       mn_fc = c(0),
                       se_fc = c(0))) %>%
  mutate(nminus = if_else(up_down == "up", 0.15, -0.15)) %>%

  ggplot(aes(x = timepoint, y = mn_fc, colour = tissue)) +
  geom_hline(yintercept = 0) +
  geom_line(aes(group = interaction(tissue, up_down))) +
  geom_point() +
  geom_errorbar(aes(ymin = mn_fc - se_fc, ymax = mn_fc + se_fc), width = .1) +
  scale_x_discrete(labels = c("0h", "3h", "6h", "24h")) +
  scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 5)[3:2]) +
  labs(x = "Time after mating", y = "Median fold-change") +
  theme_bw() +
  theme(legend.position = c(0.1, 0.9),
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.title = element_text(size = 15)) +
  #geom_text(aes(label = N, y = nminus), position = position_dodge(0.9), vjust = 0.5) +
  NULL


# look at correlations between timepoints - is there a delayed set of shared gene expression changes?
mated_unmated %>% select(.id, gene_id, log2FoldChange) %>%
  pivot_wider(names_from = .id,
              values_from = log2FoldChange) %>%
  select(gene_id, MSL = MSL_0_vs_MSL_3, contains("LRT")) %>%
  pivot_longer(cols = 3:6, values_to = "LRT") %>%

  ggplot(aes(x = MSL, y = LRT)) +
  geom_point() +
  ggpubr::stat_cor()  +
  stat_smooth(method = "lm") +
  facet_grid(~factor(name, levels=c('LRT_0_vs_LRT_0.5', 'LRT_0_vs_LRT_3',
                                            'LRT_0_vs_LRT_6', 'LRT_0_vs_LRT_24')))


df2 <- mated_unmated %>% select(gene_id, .id, log2FoldChange) %>%
  mutate(org = str_sub(.id, 1, 3),
         time = gsub(".*_", "", .id)) %>%
  select(gene_id, org, time, log2FoldChange) %>%
  filter(gene_id %in%
           base::intersect(mated_unmated %>%
                             filter(padj < 0.05 & log2FoldChange > 1.5 | log2FoldChange < -1.5 & tissue == "MSL") %>%
                             pull(gene_id),
                           mated_unmated %>%
                             filter(padj < 0.05 & log2FoldChange > 1.5 | log2FoldChange < -1.5 & tissue == "LRT") %>%
                             pull(gene_id)))

df2 %>% inner_join(# self-join by gene_id to create all time combinations
  df2 %>%
    filter(org == "LRT") %>%
    select(gene_id, LRT_time = time, mn_val_LRT = log2FoldChange),
  by = "gene_id"
) %>%
  filter(org == "MSL") %>%
  transmute(
    gene_id,
    MSL_time = time,
    LRT_time,
    mn_val_MSL = log2FoldChange,
    mn_val_LRT
  ) %>%

  ggplot(aes(x = mn_val_MSL, y = mn_val_LRT)) +
  geom_point() +
  ggpubr::stat_cor(label.y = 2.8)  +
  stat_smooth(method = "lm") +
  facet_grid(rows = factor(MSL_time, levels = c('0.5', '3', '6', '24')) ~
               factor(LRT_time, levels = c('0.5', '3', '6', '24')), scales = "free_y")


# > clustering ####

# >>> MSL only ####
msl_matrix <- norm_deseq %>% select(gene_id, contains("MSL")) #%>% as.matrix()
# assign rownames
rownames(msl_matrix) <- msl_matrix$gene_id
msl_matrix <- as.matrix(msl_matrix[, -1])

include_msl <- c(mated_unmated$gene_id[is.na(mated_unmated$up_down) == FALSE & mated_unmated$tissue == "MSL"])

msl_matrix <- subset(msl_matrix, rownames(msl_matrix) %in% include_msl)
dim(msl_matrix)

msl_matrix <- pheatmap:::scale_rows(msl_matrix)

Heatmap(msl_matrix,
        heatmap_legend_param = list(title = "log2(TPM + 1)",
                                    title_position = "leftcenter-rot"),
        show_row_names = FALSE,
        show_row_dend = FALSE,
        row_split = 5,
        column_gap = unit(0, "mm"),
        row_title = NULL,
        column_title = NULL)

msl_dist <- dist(msl_matrix)

msl_hclust <- hclust(msl_dist, method = "complete")

msl_cluster <- cutree(msl_hclust, k = 5) %>%
  # turn the named vector into a tibble
  enframe(name = "gene_id", value = "cluster") %>%
  mutate(cluster = case_when(as.character(cluster) == "5" ~ "2",
                             as.character(cluster) == "2" ~ "3",
                             as.character(cluster) == "3" ~ "5",
                             TRUE ~ as.character(cluster)))

# save clusters for GO analysis
# write_rds(msl_cluster, "output/postmating_female_response/msl_cluster.rds")

trans_cts_msl <- norm_long %>%
  filter(org == "MSL", gene_id %in% include_msl) %>%
  # filter to retain only genes of interest
  filter(gene_id %in% mated_unmated$gene_id[is.na(mated_unmated$up_down) == FALSE]) %>%
  # for each gene
  group_by(gene_id) %>%
  # scale the cts column
  mutate(cts_scaled = (value - mean(value))/sd(value)) %>%
  # for each gene, strain and minute
  group_by(gene_id, org, timepoint) %>%
  # calculate the mean (scaled) cts
  summarise(mean_cts_scaled = mean(cts_scaled),
            nrep = n()) %>%
  ungroup()

trans_msl_cluster <- trans_cts_msl %>%
  filter(org == "MSL", gene_id %in% include_msl) %>%
  inner_join(msl_cluster, by = "gene_id") %>%
  mutate(tisspec = if_else(gene_id %in% all_tissue_spec$gene_id[all_tissue_spec$bias == "M"], "msl", "not"),
         sigp = if_else(gene_id %in% signal_peps$gene_id, "sigp", NA)) %>%
  left_join(all_tissue_spec %>% select(gene_id, bias), by = "gene_id")

# proportion of genes tissue specific in each cluster
trans_msl_cluster %>%
  distinct(gene_id, .keep_all = TRUE) %>%
  count(cluster, tisspec) %>%
  pivot_wider(names_from = tisspec, values_from = n) %>%
  mutate(N = (msl + not),
         p.spec = (msl/N) * 100)

# plot
msl_n <- trans_msl_cluster %>% count(cluster, timepoint) %>% distinct(cluster, n)

msl_lines <- trans_msl_cluster %>% left_join(msl_n) %>%
  mutate(clust = paste0("Cluster ", cluster, " (", n, ")"),
         bias2 = case_when(bias == "M" | bias == "L" ~ bias,
                           TRUE ~ NA)) %>%

  ggplot(aes(x = timepoint, y = mean_cts_scaled, colour = bias2)) +
  geom_line(aes(group = gene_id), alpha = 0.5) +
  scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 5)[2:3], na.value = "grey") +
  labs(x = "Time after mating", y = "normalised counts") +
  facet_wrap(~ clust, nrow = 5) +
  scale_x_discrete(labels = c("unmated", "0h", "3h", "6h", "24h")) +
  theme_bw() +
  theme(legend.title = element_blank(),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 15),
        strip.text = element_text(size = 15)) +
  NULL
msl_lines
#ggsave(msl_lines, file = 'plots/postmating_female_response/MSL_clusters.pdf', height = 10, width = 4, dpi = 600, useDingbats = FALSE)


# >>> LRT only ####
lrt_matrix <- norm_deseq %>% select(gene_id, contains("LRT")) #%>% as.matrix()
# assign rownames
rownames(lrt_matrix) <- lrt_matrix$gene_id
lrt_matrix <- as.matrix(lrt_matrix[, -1])

include_lrt <- c(mated_unmated$gene_id[is.na(mated_unmated$up_down) == FALSE & mated_unmated$tissue == "LRT"])

lrt_matrix <- subset(lrt_matrix, rownames(lrt_matrix) %in% include_lrt)

lrt_matrix <- pheatmap:::scale_rows(lrt_matrix)


Heatmap(lrt_matrix,
        heatmap_legend_param = list(title = "log2(TPM + 1)",
                                    title_position = "leftcenter-rot"),
        show_row_names = FALSE,
        show_row_dend = FALSE,
        row_split = 2,
        column_gap = unit(0, "mm"),
        row_title = NULL,
        column_title = NULL)

lrt_dist <- dist(lrt_matrix)

lrt_hclust <- hclust(lrt_dist, method = "complete")

lrt_cluster <- cutree(lrt_hclust, k = 2) %>%
  # turn the named vector into a tibble
  enframe(name = "gene_id", value = "cluster")

# save clusters for GO analysis
# write_rds(lrt_cluster, "output/postmating_female_response/lrt_cluster.rds")

trans_cts_lrt <- norm_long %>%
  filter(org == "LRT", gene_id %in% include_lrt) %>%
  # filter to retain only genes of interest
  filter(gene_id %in% mated_unmated$gene_id[is.na(mated_unmated$up_down) == FALSE]) %>%
  # for each gene
  group_by(gene_id) %>%
  # scale the cts column
  mutate(cts_scaled = (value - mean(value))/sd(value)) %>%
  # for each gene, strain and minute
  group_by(gene_id, org, timepoint) %>%
  # calculate the mean (scaled) cts
  summarise(mean_cts_scaled = mean(cts_scaled),
            nrep = n()) %>%
  ungroup()

trans_lrt_cluster <- trans_cts_lrt %>%
  filter(org == "LRT", gene_id %in% include_lrt) %>%
  inner_join(lrt_cluster, by = "gene_id") %>%
  mutate(tisspec = if_else(gene_id %in% all_tissue_spec$gene_id[all_tissue_spec$bias == "L"], "lrt", "not"),
         sigp = if_else(gene_id %in% signal_peps$gene_id, "sigp", NA)) %>%
  left_join(all_tissue_spec %>% select(gene_id, bias), by = "gene_id")

# plot
lrt_n <- trans_lrt_cluster %>% count(cluster, timepoint) %>% distinct(cluster, n)

lrt_lines <- trans_lrt_cluster %>%
  left_join(lrt_n) %>%
  mutate(clust = paste0("Cluster ", cluster, " (", n, ")"),
         bias2 = case_when(bias == "M" | bias == "L" ~ bias,
                           TRUE ~ NA)) %>%

  ggplot(aes(x = timepoint, y = mean_cts_scaled, colour = bias2)) +
  geom_line(aes(group = gene_id), alpha = 0.5) +
  labs(x = "Time after mating", y = "normalised counts") +
  facet_wrap(~ clust, nrow = 2) +
  scale_x_discrete(labels = c("unmated", "0h", "3h", "6h", "24h")) +
  #scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 5), na.value = "grey") +
  scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 5)[2:3], na.value = "grey") +
  theme_bw() +
  theme(legend.title = element_blank(),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 15),
        strip.text = element_text(size = 15)) +
  NULL
lrt_lines
#ggsave(lrt_lines, file = 'plots/postmating_female_response/LRT_clusters.pdf', height = 4, width = 4, dpi = 600, useDingbats = FALSE)


bind_rows(trans_msl_cluster,
          trans_lrt_cluster %>% mutate(cluster = as.character(cluster))) %>%
  ggplot(aes(x = timepoint, y = mean_cts_scaled, colour = tisspec)) +
  geom_line(aes(group = gene_id), alpha = 0.5) +
  geom_line(stat = "summary", fun = "median", size = 1.5,
            aes(group = cluster, colour = tisspec)) +
  #stat_smooth(colour = "brown", size = 1.5) +
  labs(x = "Time after mating", y = "normalised counts") +
  facet_grid(rows = vars(org), cols = vars(cluster)) +
  scale_x_discrete(labels = c("unmated", "0h", "3h", "6h", "24h")) +
  scale_colour_manual(values = c(MetBrewer::met.brewer("Johnson", 5)[c(1, 3)], "grey")) +
  theme_bw() +
  #theme(legend.position = "") +
  NULL


# expression of Dros genes in PMR
cimex2dros_frt <- read_csv("output/tissue_specificity/frt2dmelfrt.csv")

trans_msl_cluster %>%
  left_join(uniprot2entrez, by = "gene_id") %>%
  distinct(gene_id, org, .keep_all = TRUE) %>%
  left_join(cimex2dros_frt, by = c("accession" = "Protein_Clec")) %>%
  drop_na(FBgn) %>%
  select(gene_id:cluster, Gene.Name:gene_symbol)

trans_lrt_cluster %>%
  left_join(uniprot2entrez, by = "gene_id") %>%
  distinct(gene_id, org, .keep_all = TRUE) %>%
  left_join(cimex2dros_frt, by = c("accession" = "Protein_Clec")) %>%
  drop_na(FBgn) %>%
  select(gene_id:cluster, Gene.Name:gene_symbol)



# > Final heatmap ####
diff_mat <- norm_deseq_annos %>%
  filter(gene_id %in% mated_unmated$gene_id[is.na(mated_unmated$up_down) == FALSE]) #%>%

library(dendextend)

# Build dendrogram
column_dend <- as.dendrogram(hclust(dist(t(diff_mat[, 2:29]))))

# Function to order one group (LRT or MSL)
order_group <- function(samples) {
  time_point <- sub("\\..*", "", samples)        # extract "v", "0h", "3h", "6h", "24h"
  time_levels <- c("v", "0h", "3h", "6h", "24h") # desired order
  samples[order(factor(time_point, levels = time_levels), samples)]
}

# Extract groups
lrt <- grep("LRT", labels(column_dend), value = TRUE)
msl <- grep("MSL", labels(column_dend), value = TRUE)

# Apply ordering
lrt_ordered <- order_group(lrt)
msl_ordered <- order_group(msl)

# >> separate tissue heatmaps ####

# >>> MSL
msl_dend <- as.dendrogram(hclust(dist(t(msl_matrix))))

# Rotate dendrogram to match this order
msl_dend_final <- rotate(msl_dend, order = msl_ordered)

msl_topanno <- HeatmapAnnotation(time = metadata_pmr$timepoint[15:28],
                                 col = list(time = setNames(viridis::viridis(5),
                                                            unique(gsub("\\..*", "", x = colnames(msl_matrix))))))

#pdf('plots/postmating_female_response/pmr_msl_heatmap.pdf', height = 5, width = 4)
Heatmap(msl_matrix,
        heatmap_legend_param = list(title = "log2(normalised counts)",
                                    title_position = "leftcenter-rot"),
        top_annotation = msl_topanno,
        show_row_names = FALSE,
        show_column_names = FALSE,
        row_split = 5,
        column_gap = unit(0, "mm"),
        row_title = NULL,
        column_title = NULL,
        cluster_columns = msl_dend_final,
        use_raster = FALSE)
#dev.off()


# >>> LRT
lrt_mat <- as.data.frame(lrt_matrix) %>% rownames_to_column() %>%
  filter(rowname %in% c(mated_unmated$gene_id[is.na(mated_unmated$up_down) == FALSE & mated_unmated$tissue == "LRT"])) %>%
  select(-rowname) %>% as.matrix()

lrt_dend <- as.dendrogram(hclust(dist(t(lrt_mat))))

# Rotate dendrogram to match this order
lrt_dend_final <- rotate(lrt_dend, order = lrt_ordered)

lrt_topanno <- HeatmapAnnotation(time = metadata_pmr$timepoint[1:14],
                                 col = list(time = setNames(viridis::viridis(5),
                                                            unique(gsub("\\..*", "", x = colnames(lrt_mat))))))


#5 * nrow(lrt_mat)/nrow(msl_matrix)
#pdf('plots/postmating_female_response/pmr_lrt_heatmap.pdf', height = 3, width = 4)
Heatmap(lrt_mat,
        heatmap_legend_param = list(title = "log2(normalised counts)",
                                    title_position = "leftcenter-rot"),
        top_annotation = lrt_topanno,
        show_row_names = FALSE,
        show_column_names = FALSE,
        row_split = 2,
        column_gap = unit(0, "mm"),
        row_title = NULL,
        column_title = NULL,
        cluster_columns = lrt_dend_final,
        use_raster = FALSE)
#dev.off()


# >> which genes change in expression in both tissues? ####

# # this version uses tissue-specific normalised counts
# comp_mat <- as.data.frame(msl_matrix) %>% rownames_to_column(var = "gene_id") %>%
#   left_join(as.data.frame(lrt_matrix) %>% rownames_to_column(var = "gene_id"),
#             by = "gene_id") %>%
#   filter(gene_id %in%
#            base::intersect(mated_unmated %>% filter(is.na(up_down) == FALSE, tissue == "MSL") %>% pull(gene_id),
#                            mated_unmated %>% filter(is.na(up_down) == FALSE, tissue == "LRT") %>% pull(gene_id)))

# this uses normalised counts across all tissues calculated together
comp_mat <- norm_deseq %>%
  filter(gene_id %in%
           base::intersect(mated_unmated %>% filter(is.na(up_down) == FALSE, tissue == "MSL") %>% pull(gene_id),
                           mated_unmated %>% filter(is.na(up_down) == FALSE, tissue == "LRT") %>% pull(gene_id)))

# assign rownames
rownames(comp_mat) <- comp_mat$gene_id

comp_mat %>%
  left_join(uniprot2entrez, by = "gene_id") %>% distinct(gene_id, .keep_all = TRUE)

comp_matrix <- pheatmap:::scale_rows(as.matrix(comp_mat[, -1]))

Heatmap(comp_matrix,
        heatmap_legend_param = list(title = "log2(normalised counts)",
                                    title_position = "leftcenter-rot"),
        top_annotation = pmr_topanno,
        show_row_names = FALSE,
        show_column_names = FALSE,
        row_split = 2,
        column_gap = unit(0, "mm"),
        row_title = NULL,
        column_title = NULL,
        use_raster = FALSE)

df <- as.data.frame(comp_matrix) %>% rownames_to_column(var = "gene_id") %>%
  pivot_longer(cols = 2:29) %>%
  separate(name, into = c("time", "org", "REP"), remove = FALSE) %>%
  group_by(gene_id, time, org) %>%
  summarise(mn_val = mean(value)) %>%
  ungroup()

line_plot <- df %>%
  ggplot(aes(x = factor(time, levels = c('v', '0h', '3h', '6h', '24h')), y = mn_val, colour = org)) +
  geom_line(aes(group = interaction(gene_id, org)), lwd = 1.5) +
  scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 5)[2:3], na.value = "grey") +
  facet_wrap(~gene_id, nrow = 3) +
  NULL
line_plot

com_cor_dat <- df %>%
  # self-join by gene_id to create all time combinations
  inner_join(
    df %>%
      filter(org == "LRT") %>%
      select(gene_id, LRT_time = time, mn_val_LRT = mn_val),
    by = "gene_id"
  ) %>%
  filter(org == "MSL") %>%
  transmute(
    gene_id,
    MSL_time = time,
    LRT_time,
    mn_val_MSL = mn_val,
    mn_val_LRT
  ) %>%
  mutate(MSL_time = base::as.factor(MSL_time),
         LRT_time = base::as.factor(LRT_time))

com_cor_dat %>%
  ggplot(aes(x = mn_val_MSL, y = mn_val_LRT)) +
  geom_point() +
  ggpubr::stat_cor(label.y = 2.8)  +
  stat_smooth(method = "lm") +
  facet_grid(rows = factor(MSL_time, levels = c('v', '0h', '3h', '6h', '24h')) ~
               factor(LRT_time, levels = c('v', '0h', '3h', '6h', '24h')), scales = "free_y")


com_cor_dat %>%
  group_by(MSL_time, LRT_time) %>%
  do(fit = broom::tidy(cor.test(.$mn_val_MSL, .$mn_val_LRT, method = "p"))) %>%
  unnest(fit) %>%

  ggplot(aes(x = factor(LRT_time, levels = c('v', '0h', '3h', '6h', '24h')),
             y = estimate, colour = MSL_time
  )) +
  geom_hline(yintercept = 0, lty = 2) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = .25, position = position_dodge(width = .5)) +
  geom_line(aes(group = MSL_time), position = position_dodge(width = .5)) +
  geom_point(size = 5, position = position_dodge(width = .5)) +
  labs(x = "LRT timepoint") +
  scale_colour_manual(values = viridis::viridis(n = 5)[c(2, 5, 3, 4, 1)]) +
  #facet_wrap(~ factor(MSL_time, levels = c('v', '0h', '3h', '6h', '24h')), nrow = 1) +
  theme_bw() +
  #theme(legend.position = "") +
  NULL


com_cor_dat %>% filter(MSL_time == LRT_time) %>%
  group_by(MSL_time, LRT_time) %>%
  do(fit = broom::tidy(cor.test(.$mn_val_MSL, .$mn_val_LRT, method = "p"))) %>%
  unnest(fit) %>%

  ggplot(aes(x = factor(LRT_time, levels = c('v', '0h', '3h', '6h', '24h')),
             y = estimate#, colour = MSL_time
  )) +
  geom_hline(yintercept = 0, lty = 2) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = .25, position = position_dodge(width = .5)) +
  geom_line(aes(group = MSL_time), position = position_dodge(width = .5)) +
  geom_point(size = 5, position = position_dodge(width = .5)) +
  labs(x = "Timepoint") +
  #scale_colour_manual(values = viridis::viridis(n = 5)[c(2, 5, 3, 4, 1)]) +
  #facet_wrap(~ factor(MSL_time, levels = c('v', '0h', '3h', '6h', '24h')), nrow = 1) +
  theme_bw() +
  theme(legend.position = "") +
  NULL


cor_plot <- com_cor_dat %>%
  group_by(MSL_time, LRT_time) %>%
  do(fit = broom::tidy(cor.test(.$mn_val_MSL, .$mn_val_LRT, method = "p"))) %>%
  unnest(fit) %>%
  mutate(fac_lab = paste0("MSL ", MSL_time)) %>%

  ggplot(aes(x = factor(LRT_time, levels = c('v', '0h', '3h', '6h', '24h')),
             y = estimate#, colour = MSL_time
             )) +
  geom_hline(yintercept = 0, lty = 2) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = .25) +
  geom_point(size = 5) +
  labs(x = "LRT timepoint") +
  #scale_colour_manual(values = viridis::viridis(n = 5)[c(2, 5, 3, 4, 1)]) +
  facet_wrap(~ factor(fac_lab, levels = c('MSL v', 'MSL 0h', 'MSL 3h', 'MSL 6h', 'MSL 24h')), nrow = 1) +
  theme_bw() +
  theme(legend.position = "") +
  NULL
cor_plot

cowplot::plot_grid(line_plot +
                     labs(x = "Time after mating", y = "normalised expression") +
                     theme_bw() +
                     theme(legend.position = c(0.9, 0.1)),
                   cor_plot + labs(y = "Pearson's r"),
                   rel_heights = c(1, 0.4),
                   nrow = 2,
                   labels = c("A)", "B)"))
#ggsave('plots/postmating_female_response/concordant_timecourse.pdf', height = 10, width = 12, dpi = 600, useDingbats = FALSE)






# > evolutionary rates ####
one_ratio <- read.csv('data/codeml_model0_full_results.csv') %>%
  # filter dS < 2...
  filter(dS < 2) %>%
  # filter S x dS <= 1
  mutate(S.dS = S * dS) %>%
  filter(S.dS >= 1) %>%
  left_join(uniprot2entrez, by = c("GeneID" = "gene_id")) %>%
  # bin evo rates - each bin contains same number of genes - higher bin = higher rate
  mutate(bin = ntile(omega, 10))

# genomewide average dN/dS
one_ratio %>%
  drop_na(omega) %>%
  #group_by(bias) %>%
  summarise(N = n(),
            mn = mean(omega, na.rm = TRUE),
            se = sd(omega, na.rm = TRUE)/sqrt(N))


# >> msl cluster means ####
cl_mns <- one_ratio %>%
  left_join(msl_cluster, by = c("GeneID" = "gene_id")) %>%
  distinct(GeneID, .keep_all = TRUE) %>%
  drop_na(omega) %>%
  group_by(cluster) %>%
  summarise(N = n(),
            mn = mean(omega, na.rm = TRUE),
            se = sd(omega, na.rm = TRUE)/sqrt(N))
cl_mns[6, 1] <- "all"

# plot rates
one_ratio %>%
  left_join(msl_cluster, by = c("GeneID" = "gene_id")) %>%
  distinct(GeneID, .keep_all = TRUE) %>% drop_na() %>%
  ggplot(aes(x = cluster, y = omega)) +
  geom_jitter(alpha = 0.5) +
  geom_hline(yintercept = mean(one_ratio$omega), lty = 2) +
  theme_bw() +
  theme(legend.position = "") +
  NULL

# K-W tests
do.call(bind_rows, lapply(c('1', '2', '3', '4', '5'), function(x) {
  one_ratio %>%
    left_join(msl_cluster, by = c("GeneID" = "gene_id")) %>%
    distinct(GeneID, .keep_all = TRUE) %>%
    mutate(cluster = if_else(grepl(x, cluster), x, 'other')) %>%
    do(fit = broom::tidy(wilcox.test(omega ~ cluster, data = .))) %>%
    unnest(fit) %>%
    mutate(cls = x)
})) %>%
  mutate(pval = ifelse(p.value < 0.001, '< 0.001', round(p.value, 3)),
         sigLabel = case_when(p.value < 0.001 ~ "***",
                              p.value < 0.01 ~ "**",
                              p.value < 0.05 ~ "*",
                              TRUE ~ ''))

# plot the results
cluster_rates_plot <- one_ratio %>%
  left_join(msl_cluster, by = c("GeneID" = "gene_id")) %>%
  distinct(GeneID, .keep_all = TRUE) %>%
  drop_na(omega) %>%
  group_by(cluster) %>%
  summarise(N = n(),
            mn = mean(omega, na.rm = TRUE),
            se = sd(omega, na.rm = TRUE)/sqrt(N)) %>%
  drop_na() %>%

  # plot
  ggplot(aes(x = cluster, y = mn)) +
  geom_rect(aes(ymin = 0.1688327 - 0.001918253, ymax = 0.1688327 + 0.001918253,
                xmin = -Inf, xmax = Inf),
            fill = 'grey', colour = NA, alpha = 0.1) +
  geom_hline(yintercept = 0.1688327, lty = 2, alpha = 0.5) +
  geom_errorbar(aes(ymin = mn - se, ymax = mn + se), width = .25, lwd = 1.2) +
  geom_point(size = 4, pch = 21, stroke = 2, fill = "white") +
  labs(x = "Cluster", y = "dN/dS") +
  #scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 4)) +
  #scale_x_discrete(labels = c("Head", "LRT", "MSL", "OV")) +
  theme_bw() +
  theme(legend.position = "") +
  geom_text(aes(y = 0.085, label = N),
            position = position_dodge(width = .9),
            size = 3, colour = "black") +
  geom_text(aes(y = mn + se + .005, label = c("*", "", "", "", "")),
            size = 5, colour = "black") +
  #ggsave('plots/postmating_female_response/cluster_rates.pdf', height = 2.5, width = 3.5, dpi = 600, useDingbats = FALSE)
  NULL
cluster_rates_plot


# >> lrt cluster means ####
lrt_evo_mns <- one_ratio %>%
  left_join(lrt_cluster, by = c("GeneID" = "gene_id")) %>%
  distinct(GeneID, .keep_all = TRUE) %>%
  drop_na(omega) %>%
  group_by(cluster) %>%
  summarise(N = n(),
            mn = mean(omega, na.rm = TRUE),
            se = sd(omega, na.rm = TRUE)/sqrt(N))
lrt_evo_mns[3, 1] <- "all"

# plot rates
one_ratio %>%
  left_join(lrt_cluster, by = c("GeneID" = "gene_id")) %>%
  distinct(GeneID, .keep_all = TRUE) %>% drop_na() %>%
  ggplot(aes(x = cluster, y = omega)) +
  geom_jitter(alpha = 0.5) +
  geom_hline(yintercept = mean(one_ratio$omega), lty = 2) +
  theme_bw() +
  theme(legend.position = "") +
  NULL

# K-W tests
do.call(bind_rows, lapply(c('1', '2'), function(x) {
  one_ratio %>%
    left_join(lrt_cluster, by = c("GeneID" = "gene_id")) %>%
    distinct(GeneID, .keep_all = TRUE) %>%
    mutate(cluster = if_else(grepl(x, cluster), x, 'other')) %>%
    do(fit = broom::tidy(wilcox.test(omega ~ cluster, data = .))) %>%
    unnest(fit) %>%
    mutate(cls = x)
})) %>%
  mutate(pval = ifelse(p.value < 0.001, '< 0.001', round(p.value, 3)),
         sigLabel = case_when(p.value < 0.001 ~ "***",
                              p.value < 0.01 ~ "**",
                              p.value < 0.05 ~ "*",
                              TRUE ~ ''))

# plot the results
lrt_rates_plot <- one_ratio %>%
  left_join(lrt_cluster, by = c("GeneID" = "gene_id")) %>%
  distinct(GeneID, .keep_all = TRUE) %>%
  drop_na(omega) %>%
  group_by(cluster) %>%
  summarise(N = n(),
            mn = mean(omega, na.rm = TRUE),
            se = sd(omega, na.rm = TRUE)/sqrt(N)) %>%
  drop_na() %>%

  # plot
  ggplot(aes(x = base::as.factor(cluster), y = mn)) +
  geom_rect(aes(ymin = 0.1688327 - 0.001918253, ymax = 0.1688327 + 0.001918253,
                xmin = -Inf, xmax = Inf),
            fill = 'grey', colour = NA, alpha = 0.1) +
  geom_hline(yintercept = 0.1688327, lty = 2, alpha = 0.5) +
  geom_errorbar(aes(ymin = mn - se, ymax = mn + se), width = .25, lwd = 1.2) +
  geom_point(size = 4, pch = 21, stroke = 2, fill = "white") +
  labs(x = "Cluster", y = "dN/dS") +
  #scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 4)) +
  #scale_x_discrete(labels = c("Head", "LRT", "MSL", "OV")) +
  theme_bw() +
  theme(legend.position = "") +
  geom_text(aes(y = 0.085, label = N),
            position = position_dodge(width = .9),
            size = 3, colour = "black") +
  geom_text(aes(y = mn + se + .005, label = c("", "*")),
            size = 5, colour = "black") +
  #ggsave('plots/postmating_female_response/lrt_cluster_rates.pdf', height = 2.2, width = 2, dpi = 600, useDingbats = FALSE)
  NULL
lrt_rates_plot


cowplot::plot_grid(cluster_rates_plot +
                     scale_y_continuous(limits = c(0.085, 0.38)),
                   lrt_rates_plot + theme(axis.title.y = element_blank(), axis.text.y = element_blank()) +
                     scale_y_continuous(limits = c(0.085, 0.38)),
                   rel_widths = c(1, 0.4),
                   nrow = 1)
#ggsave('plots/postmating_female_response/comb_cluster_rates.pdf', height = 2.5, width = 5, dpi = 600, useDingbats = FALSE)

