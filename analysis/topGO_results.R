library(tidyverse)
library(topGO)

# DAVID uniprot ID to entrez_geneID
uniprot2entrez <- read.delim("data/DAVID2entrez_geneID.txt") %>%
  mutate(gene_id = paste0("LOC", To)) %>%
  dplyr::rename(accession = From)

# load GO ids for each gene
go_ids <- read_rds("data/cimex_go_ids.rds") %>%
  left_join(uniprot2entrez, by = c("Accession" = "accession"))

# a small number of genes dont have uniprot IDs associated
go_ids %>% filter(is.na(gene_id))

golist = strsplit(as.character(go_ids$GOID), split = ';')
names(golist) = go_ids$gene_id

go_cats <- c("BP", "CC", "MF")



# > Female tissue biased genes ####
all_tissue_spec <- read_csv("output/tissue_specificity/tau_genes.csv")

# list genes by tissue-specificity
tau_lists <- list(m_genes = factor(as.integer(as.logical(go_ids$gene_id %in% all_tissue_spec$gene_id[all_tissue_spec$bias == "M"]))),
                  l_genes = factor(as.integer(as.logical(go_ids$gene_id %in% all_tissue_spec$gene_id[all_tissue_spec$bias == "L"]))),
                  o_genes = factor(as.integer(as.logical(go_ids$gene_id %in% all_tissue_spec$gene_id[all_tissue_spec$bias == "O"]))),
                  h_genes = factor(as.integer(as.logical(go_ids$gene_id %in% all_tissue_spec$gene_id[all_tissue_spec$bias == "H"]))))

names(tau_lists[[1]]) <- go_ids$gene_id
names(tau_lists[[2]]) <- go_ids$gene_id
names(tau_lists[[3]]) <- go_ids$gene_id
names(tau_lists[[4]]) <- go_ids$gene_id


GO_results <- list()
k <- 1

# iterate through each set of tissue specific genes and each GO category
for(i in 1:n_distinct(go_cats)) {

  for(j in 1:n_distinct(tau_lists)) {

    GOdata = new('topGOdata', ontology = go_cats[i], allGenes = tau_lists[[j]], nodeSize = 15,
                 annot = annFUN.gene2GO, gene2GO = golist)

    allGO = usedGO(object = GOdata)

    resultFisher <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")

    g2 = GenTable(GOdata, classic = resultFisher, orderBy = "weight", ranksOf = "classic", topNodes = length(allGO))
    # correct p-value for multiple testing
    p.adj = p.adjust(g2$classic, method = "fdr")
    sig_results = data.frame(g2, p.adj = p.adj) %>%
      #filter(p.adj < 0.05) %>%
      mutate(GO.cat = go_cats[i])

    print(sig_results)

    # save results to object
    GO_results[[k]] <- data.frame(.id = names(tau_lists[j]), sig_results)
    k <- k + 1

  }

}

GO_tau_comb <- do.call(rbind, GO_results)
#write_csv(GO_tau_comb, "output/topGO_results/topGO_combined_tau.csv")

facet_names <- c(BP = "Biological Process",
                 CC = "Cellular Component",
                 MF = "Molecular Function")

# look at each tissue separately
GO_tau_comb %>%
  filter(.id == "m_genes") %>% #print(n = Inf)
  filter(classic < 0.05) %>%
  ggplot(aes(y = reorder(Term, p.adj), x = -log10(p.adj), colour = GO.cat)) +
  geom_segment(aes(y = reorder(Term, p.adj), yend = reorder(Term, p.adj), x = 0, xend = -log10(p.adj)),
               colour = "black") +
  geom_point(size = 7) +
  scale_colour_brewer(palette = 'Dark2') +
  facet_wrap( ~ GO.cat, scales = 'free_y', labeller = as_labeller(facet_names), ncol = 1) +
  labs(x = '-log10(p-value)') +
  theme_bw() +
  theme(legend.position = 'none',# = element_blank(),
        axis.title.y = element_blank()) +
  geom_text(aes(label = Significant), colour = 'black', size = 3) +
  #ggsave('plots/postmating_female_response/tau_BP_GO.pdf', height = 8, width = 20, dpi = 600, useDingbats = FALSE) +
  NULL

# look across tissues for each GO category
GO_tau_comb %>%
  filter(GO.cat == "BP") %>%
  group_by(.id) %>%
  arrange(desc(p.adj)) %>%
  dplyr::slice(1:10) %>%
  ggplot(aes(y = reorder(Term, p.adj), x = -log10(p.adj), colour = .id)) +
  geom_segment(aes(y = reorder(Term, p.adj), yend = reorder(Term, p.adj), x = 0, xend = -log10(p.adj)),
               colour = "black") +
  geom_point(size = 7) +
  #scale_colour_manual(values = Hiroshige.6) +
  #scale_x_discrete(limits = level_order) +
  facet_wrap(~ .id, scales = "free_y", ncol = 1) +
  labs(y = '-log10(p-value)') +
  theme_bw() +
  theme(legend.position = "",
        legend.title = element_blank(),
        axis.title.y = element_blank()) +
  geom_text(aes(label = Significant), colour = 'black', size = 3) +
  #ggsave('plots/topGO_figs/all_msl_GO.pdf', height = 26, width = 8, dpi = 600, useDingbats = FALSE) +
  NULL


library(clusterprofiler)
library(GO.db)

GO_tau_comb <- read_csv("output/topGO_results/topGO_combined_tau.csv")
parents <- mget(GO_tau_comb$GO.ID[GO_tau_comb$GO.cat == "BP"], GOBPPARENTS)

library(AnnotationDbi)

# summarise_go_terms <- function(go_ids, ontologies = c("BP","MF","CC"), max_terms = 10) {
#
#   # match ontology argument
#   ontologies <- match.arg(ontologies, several.ok = TRUE)
#
#   # ancestor database
#   ancestor_db <- list(
#     BP = GOBPANCESTOR,
#     MF = GOMFANCESTOR,
#     CC = GOCCANCESTOR
#   )
#
#   root_terms <- c(BP="GO:0008150", MF="GO:0003674", CC="GO:0005575")
#
#   results <- list()
#
#   for(ont in ontologies){
#     # filter GO IDs for this ontology
#     # fallback: we try to keep only IDs in GO.db
#     go_in_ont <- go_ids[sapply(go_ids, function(x) !is.null(ancestor_db[[ont]][[x]]))]
#     if(length(go_in_ont)==0) next
#
#     # get all ancestors (excluding root)
#     all_ancestors <- unlist(lapply(go_in_ont, function(go){
#       anc <- ancestor_db[[ont]][[go]]
#       anc[anc != root_terms[ont]]  # drop root
#     }))
#
#     # count frequency of each ancestor
#     anc_counts <- sort(table(all_ancestors), decreasing = TRUE)
#
#     if(length(anc_counts)==0) next
#
#     # select top N most common ancestors
#     top_n <- head(anc_counts, max_terms)
#
#     go_ids_sel <- names(top_n)
#     counts <- as.integer(top_n)
#
#     # get GO term names
#     term_names <- Term(go_ids_sel)
#
#     # store in data frame
#     df <- data.frame(
#       GO_ID = go_ids_sel,
#       Term = term_names,
#       Count = counts,
#       Ontology = ont,
#       stringsAsFactors = FALSE
#     )
#
#     results[[ont]] <- df
#   }
#
#   # combine all ontologies
#   summary_df <- do.call(rbind, results)
#
#   return(summary_df)
# }
#summarise_go_terms(GO_tau_comb$GO.ID[GO_tau_comb$.id == "m_genes"], max_terms = 15)


summarise_go_terms <- function(go_ids,
                               ontologies = c("BP","MF","CC"),
                               max_terms = 10,
                               min_depth = 3,
                               max_cover = 0.7,
                               drop_generic_terms = NULL) {

  result_list <- list()

  for (ont in ontologies) {

    # Select ancestor database
    parents_db <- switch(ont,
                         BP = GOBPANCESTOR,
                         MF = GOMFANCESTOR,
                         CC = GOCCANCESTOR)

    # Keep only GO IDs present in this ontology
    go_in_ont <- go_ids[sapply(go_ids, function(x) x %in% keys(parents_db))]
    if(length(go_in_ont) == 0) next

    # Get ancestors for each GO ID
    ancestors_list <- lapply(go_in_ont, function(go) {
      anc <- parents_db[[go]]
      if(!is.null(anc)) anc <- anc[anc != "all"]  # remove placeholder
      return(anc)
    })

    all_ancestors <- unlist(ancestors_list)
    if(length(all_ancestors) == 0) next

    # Count frequency
    anc_counts <- sort(table(all_ancestors), decreasing = TRUE)

    # Remove generic terms if supplied
    if(!is.null(drop_generic_terms)) {
      anc_counts <- anc_counts[!names(anc_counts) %in% drop_generic_terms]
    }

    # Remove terms that are shared by too many GO IDs
    anc_counts <- anc_counts[anc_counts <= max_cover * length(go_in_ont)]
    if(length(anc_counts) == 0) next

    # Get GO term names using AnnotationDbi::select
    term_info <- AnnotationDbi::select(GO.db,
                                       keys = names(anc_counts),
                                       columns = c("TERM","ONTOLOGY","GOID"),
                                       keytype = "GOID")

    # Filter by min_depth using term hierarchy levels
    # Depth approximated by the number of ancestors (higher = more specific)
    depth_approx <- sapply(names(anc_counts), function(go) length(parents_db[[go]]))
    keep_terms <- names(anc_counts)[depth_approx >= min_depth]
    if(length(keep_terms) == 0) next

    top_anc <- head(anc_counts[keep_terms], max_terms)

    # Merge with term_info
    df <- term_info[match(names(top_anc), term_info$GOID), c("GOID","TERM")]
    df$Count <- as.integer(top_anc)
    df$Depth <- depth_approx[match(names(top_anc), names(depth_approx))]
    df$Ontology <- ont

    result_list[[ont]] <- df
  }

  # Combine all ontologies
  if(length(result_list) == 0) return(data.frame())
  do.call(rbind, result_list)
}

drop_generic <- c("GO:0008150", "GO:0003674", "GO:0005575",
                  "GO:0009987", "GO:0008152", "GO:0003824")  # super-generic terms

summary_msl <- summarise_go_terms(
  go_ids = GO_tau_comb$GO.ID[GO_tau_comb$.id == "m_genes"],
  max_terms = 10,
  min_depth = 7,
  max_cover = 0.7,
  drop_generic_terms = drop_generic
)

summary_msl



# > Postmating response genes ####
mated_unmated <- read_csv("output/postmating_female_response/pmr_pairwise.csv") %>%
  left_join(uniprot2entrez, by = c("gene_id" = "gene_id")) %>%
  distinct(gene_id, tissue, up_down, .keep_all = TRUE)

lrt_up <- split(mated_unmated$gene_id[mated_unmated$up_down == "up" & mated_unmated$tissue == "LRT"],
                mated_unmated$timepoint[mated_unmated$up_down == "up" & mated_unmated$tissue == "LRT"])

lrt_down <- split(mated_unmated$gene_id[mated_unmated$up_down == "down" & mated_unmated$tissue == "LRT"],
                  mated_unmated$timepoint[mated_unmated$up_down == "down" & mated_unmated$tissue == "LRT"])

# msl_up <- split(mated_unmated$gene_id[mated_unmated$up_down == "up" & mated_unmated$tissue == "MSL"],
#                 mated_unmated$timepoint[mated_unmated$up_down == "up" & mated_unmated$tissue == "MSL"])
#
# msl_down <- split(mated_unmated$gene_id[mated_unmated$up_down == "down" & mated_unmated$tissue == "MSL"],
#                   mated_unmated$timepoint[mated_unmated$up_down == "down" & mated_unmated$tissue == "MSL"])


# load genes expressed in LRT for background
expressed_lrt <- read_rds("output/tissue_specificity/expressed_lrt.rds")
expressedlrt <- golist[expressed_lrt]

# load cluster ids
msl_cluster <- read_rds("output/postmating_female_response/msl_cluster.rds")
msl_cluster_list <- split(msl_cluster$gene_id, msl_cluster$cluster)

go_expressed_lrt <- go_ids %>% filter(gene_id %in% expressed_lrt)

expressed = strsplit(as.character(go_expressed_lrt$GOID), split = ';')
names(expressed) = go_expressed_lrt$gene_id

# make list of binary
pmr_lists <- list(
  # msl_up0 = factor(as.integer(as.logical(go_ids$gene_id %in% msl_up$`3`))),
  # msl_up6 = factor(as.integer(as.logical(go_ids$gene_id %in% msl_up$`6`))),
  # msl_up24 = factor(as.integer(as.logical(go_ids$gene_id %in% msl_up$`24`))),
  #
  # msl_down0 = factor(as.integer(as.logical(go_ids$gene_id %in% msl_down$`3`))),
  # msl_down6 = factor(as.integer(as.logical(go_ids$gene_id %in% msl_down$`6`))),
  # msl_down24 = factor(as.integer(as.logical(go_ids$gene_id %in% msl_down$`24`))),

  #lrt_up0 = factor(as.integer(as.logical(go_ids$gene_id %in% lrt_up$`0`))),
  lrt_up6 = factor(as.integer(as.logical(go_expressed_lrt$gene_id %in% lrt_up$`6`))),
  lrt_up24 = factor(as.integer(as.logical(go_expressed_lrt$gene_id %in% lrt_up$`24`))),

  lrt_down0 = factor(as.integer(as.logical(go_expressed_lrt$gene_id %in% lrt_down$`3`))),
  lrt_down6 = factor(as.integer(as.logical(go_expressed_lrt$gene_id %in% lrt_down$`6`))),
  lrt_down24 = factor(as.integer(as.logical(go_expressed_lrt$gene_id %in% lrt_down$`24`)))
)

names(pmr_lists[[1]]) <- go_expressed_lrt$gene_id
names(pmr_lists[[2]]) <- go_expressed_lrt$gene_id
names(pmr_lists[[3]]) <- go_expressed_lrt$gene_id
names(pmr_lists[[4]]) <- go_expressed_lrt$gene_id
names(pmr_lists[[5]]) <- go_expressed_lrt$gene_id
# names(pmr_lists[[6]]) <- go_ids$gene_id
# names(pmr_lists[[7]]) <- go_ids$gene_id
# names(pmr_lists[[8]]) <- go_ids$gene_id
# names(pmr_lists[[9]]) <- go_ids$gene_id
# names(pmr_lists[[10]]) <- go_ids$gene_id
# names(pmr_lists[[11]]) <- go_ids$gene_id
#names(pmr_lists[[12]]) <- go_ids$gene_id

GO_results <- list()
k <- 1

for(i in 1:n_distinct(go_cats)) {

  for(j in 1:n_distinct(pmr_lists)) {

    GOdata = new('topGOdata', ontology = go_cats[i], allGenes = pmr_lists[[j]], nodeSize = 15,
                 annot = annFUN.gene2GO, gene2GO = expressedlrt)

    allGO = usedGO(object = GOdata)

    resultFisher <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")

    g2 = GenTable(GOdata, classic = resultFisher, orderBy = "weight", ranksOf = "classic", topNodes = length(allGO))
    # correct p-value for multiple testing
    p.adj = p.adjust(g2$classic, method = "fdr")
    sig_results = data.frame(g2, p.adj = p.adj) %>% mutate(GO.cat = go_cats[i])

    # save results to object
    GO_results[[k]] <- data.frame(.id = names(pmr_lists[j]), sig_results)
    k <- k + 1

  }

}

GO_pmr_comb <- do.call(rbind, GO_results)

#write_csv(GO_pmr_comb, "output/topGO_results/topGO_combined_pmr.csv")

facet_names <- c(BP = "Biological Process",
                 CC = "Cellular Component",
                 MF = "Molecular Function")

# look at each tissue separately
GO_pmr_comb %>%
  filter(p.adj < 0.05) %>%
  filter(.id == "msl_down6") %>% #print(n = Inf)
  ggplot(aes(y = reorder(Term, p.adj), x = -log10(p.adj), colour = GO.cat)) +
  geom_segment(aes(y = reorder(Term, p.adj), yend = reorder(Term, p.adj), x = 0, xend = -log10(p.adj)),
               colour = "black") +
  geom_point(size = 7) +
  scale_colour_brewer(palette = 'Dark2') +
  facet_wrap( ~ GO.cat, scales = 'free_y', labeller = as_labeller(facet_names), ncol = 1) +
  labs(x = '-log10(p-value)') +
  theme_bw() +
  theme(legend.position = 'none',# = element_blank(),
        axis.title.y = element_blank()) +
  geom_text(aes(label = Significant), colour = 'black', size = 3) +
  #ggsave('plots/postmating_female_response/tau_BP_GO.pdf', height = 8, width = 20, dpi = 600, useDingbats = FALSE) +
  NULL


# > clusters postmating ####

# >> MSL ####
# load genes expressed in MSL for background
expressed_msl <- read_rds("output/tissue_specificity/expressed_msl.rds")
expressed <- golist[expressed_msl]

# load cluster ids
msl_cluster <- read_rds("output/postmating_female_response/msl_cluster.rds")
msl_cluster_list <- split(msl_cluster$gene_id, msl_cluster$cluster)

go_expressed <- go_ids %>% filter(gene_id %in% expressed_msl)

expressed = strsplit(as.character(go_expressed$GOID), split = ';')
names(expressed) = go_expressed$gene_id

cluster_lists <- list(cluster1 = factor(as.integer(as.logical(go_expressed$gene_id %in% msl_cluster_list$`1`))),
                      cluster2 = factor(as.integer(as.logical(go_expressed$gene_id %in% msl_cluster_list$`2`))),
                      cluster3 = factor(as.integer(as.logical(go_expressed$gene_id %in% msl_cluster_list$`3`))),
                      cluster4 = factor(as.integer(as.logical(go_expressed$gene_id %in% msl_cluster_list$`4`))),
                      cluster5 = factor(as.integer(as.logical(go_expressed$gene_id %in% msl_cluster_list$`5`))))

names(cluster_lists[[1]]) <- go_expressed$gene_id
names(cluster_lists[[2]]) <- go_expressed$gene_id
names(cluster_lists[[3]]) <- go_expressed$gene_id
names(cluster_lists[[4]]) <- go_expressed$gene_id
names(cluster_lists[[5]]) <- go_expressed$gene_id


GO_pmr <- list()
k <- 1

for(i in 1:n_distinct(go_cats)) {

  for(j in 1:n_distinct(cluster_lists)) {

    GOdata = new('topGOdata', ontology = go_cats[i], allGenes = cluster_lists[[j]], nodeSize = 15,
                 annot = annFUN.gene2GO, gene2GO = expressed)

    allGO = usedGO(object = GOdata)

    resultFisher <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")

    g2 = GenTable(GOdata, classic = resultFisher, orderBy = "weight", ranksOf = "classic", topNodes = length(allGO))
    # correct p-value for multiple testing
    p.adj = p.adjust(g2$classic, method = "fdr")
    sig_results = data.frame(g2, p.adj = p.adj) %>% mutate(GO.cat = go_cats[i])

    # save results to object
    GO_pmr[[k]] <- data.frame(.id = names(cluster_lists[j]), sig_results)
    k <- k + 1

  }

}

GO_pmr_comb <- do.call(rbind, GO_pmr)

#write_csv(GO_pmr_comb, "output/topGO_results/combined_msl-clusters.csv")

GO_pmr_comb %>%
  filter(classic < 0.05) %>%
  #filter(.id == "cluster1") %>%
  filter(GO.cat == "MF") %>% #print(n = Inf)
  ggplot(aes(y = reorder(Term, p.adj), x = -log10(p.adj), colour = .id)) +
  geom_segment(aes(y = reorder(Term, p.adj), yend = reorder(Term, p.adj), x = 0, xend = -log10(p.adj)),
               colour = "black") +
  geom_point(size = 7) +
  scale_colour_brewer(palette = 'Dark2') +
  facet_wrap( ~ .id, scales = 'free_y', ncol = 1) +
  labs(x = '-log10(p-value)') +
  theme_bw() +
  theme(legend.position = 'none',# = element_blank(),
        axis.title.y = element_blank()) +
  geom_text(aes(label = Significant), colour = 'black', size = 3) +
  #ggsave('plots/postmating_female_response/tau_BP_GO.pdf', height = 8, width = 20, dpi = 600, useDingbats = FALSE) +
  NULL


# >> LRT ####
# load genes expressed in MSL for background
expressed_lrt <- read_rds("output/tissue_specificity/expressed_lrt.rds")
expressed <- golist[expressed_lrt]

# load cluster ids
lrt_cluster <- read_rds("output/postmating_female_response/lrt_cluster.rds")
lrt_cluster_list <- split(lrt_cluster$gene_id, lrt_cluster$cluster)

go_expressed <- go_ids %>% filter(gene_id %in% expressed_lrt)

expressed = strsplit(as.character(go_expressed$GOID), split = ';')
names(expressed) = go_expressed$gene_id

cluster_lists <- list(cluster1 = factor(as.integer(as.logical(go_expressed$gene_id %in% lrt_cluster_list$`1`))),
                      cluster2 = factor(as.integer(as.logical(go_expressed$gene_id %in% lrt_cluster_list$`2`))))

names(cluster_lists[[1]]) <- go_expressed$gene_id
names(cluster_lists[[2]]) <- go_expressed$gene_id


GO_pmr <- list()
k <- 1

for(i in 1:n_distinct(go_cats)) {

  for(j in 1:n_distinct(cluster_lists)) {

    GOdata = new('topGOdata', ontology = go_cats[i], allGenes = cluster_lists[[j]], nodeSize = 15,
                 annot = annFUN.gene2GO, gene2GO = expressed)

    allGO = usedGO(object = GOdata)

    resultFisher <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")

    g2 = GenTable(GOdata, classic = resultFisher, orderBy = "weight", ranksOf = "classic", topNodes = length(allGO))
    # correct p-value for multiple testing
    p.adj = p.adjust(g2$classic, method = "fdr")
    sig_results = data.frame(g2, p.adj = p.adj) %>% mutate(GO.cat = go_cats[i])

    # save results to object
    GO_pmr[[k]] <- data.frame(.id = names(cluster_lists[j]), sig_results)
    k <- k + 1

  }

}

GO_pmr_comb <- do.call(rbind, GO_pmr)

#write_csv(GO_pmr_comb, "output/topGO_results/combined_lrt-clusters.csv")

GO_pmr_comb %>%
  filter(classic < 0.05) %>%
  #filter(.id == "cluster1") %>%
  filter(GO.cat == "MF") %>% #print(n = Inf)
  ggplot(aes(y = reorder(Term, p.adj), x = -log10(p.adj), colour = .id)) +
  geom_segment(aes(y = reorder(Term, p.adj), yend = reorder(Term, p.adj), x = 0, xend = -log10(p.adj)),
               colour = "black") +
  geom_point(size = 7) +
  scale_colour_brewer(palette = 'Dark2') +
  facet_wrap( ~ .id, scales = 'free_y', ncol = 1) +
  labs(x = '-log10(p-value)') +
  theme_bw() +
  theme(legend.position = 'none',# = element_blank(),
        axis.title.y = element_blank()) +
  geom_text(aes(label = Significant), colour = 'black', size = 3) +
  NULL

