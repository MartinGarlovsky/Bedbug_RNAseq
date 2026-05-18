library(tidyverse)
library(igraph)
library(ggraph)
library(tidygraph)

# Define colour palette used for figures
Hiroshige.4 <- MetBrewer::met.brewer('Hiroshige')[c(1, 4, 7, 9)]

# Import UniProt → Entrez gene ID mapping
uniprot2entrez <- read.delim("DAVID2entrez_geneID.txt") %>%
  mutate(gene_id = paste0("LOC", To)) %>%
  dplyr::rename(accession = From)

# Load Cimex → Drosophila ortholog mapping
cim2mel <- read_csv(file = "output/cim2mel.csv")

# > Sfp-MSL results ####
sfp_msl_results <- read_csv("data/wrangled/sfp_msl_results.csv") %>%
  left_join(uniprot2entrez, by = c("msl_prot" = "accession")) %>% dplyr::rename(msl_gene_id = gene_id) %>%
  #left_join(uniprot2entrez, by = c("sfp_prot" = "accession")) %>% dplyr::rename(sfp_gene_id = gene_id) %>%
  mutate(gene_cimex = gsub("\\(.*", "", x = Gene.Name),
         # extract PAE info from array
         pae = gsub("\\[|\\]| ", "", x = chain_pair_pae_min)) %>%
  distinct(pcomb, .keep_all = TRUE) %>%
  separate(pae, into = c("chain_1_pae", "chain_12", "chain_21", "chain_2_pae"), sep = ",") %>%
  mutate(across(chain_1_pae:chain_2_pae, as.numeric))

# Subset high-confidence predicted SFP–MSL interactions (iptm ≥ 0.8)
sfp_msl_interact <- sfp_msl_results %>% filter(iptm >= 0.8)

# Calculate proportion of MSL proteins with predicted SFP interactions
n_distinct(sfp_msl_interact$msl_prot)/n_distinct(sfp_msl_results$msl_prot) * 100

# Identify Drosophila orthologs of interacting MSL proteins
sfp_msl_interact %>% distinct(msl_prot) %>%
  left_join(cim2mel, by = c("msl_prot" = "Protein_Clec")) %>%
  select(msl_prot, FBgn, gene_name) %>%
  drop_na(gene_name) %>%
  print(n = Inf) #%>% pull(FBgn) %>% clipr::write_clip()

# Identify Drosophila orthologs of interacting SFP proteins
sfp_msl_interact %>% distinct(sfp_prot) %>%
  left_join(cim2mel, by = c("sfp_prot" = "Protein_Clec")) %>%
  select(sfp_prot, FBgn, gene_name) %>%
  drop_na(gene_name) %>%
  print(n = Inf)


# Plot heatmap of predicted SFP–MSL interaction strengths
sfp_msl_results %>%
  filter(msl_prot %in% sfp_msl_interact$msl_prot) %>%
  ggplot(aes(msl_prot, sfp_prot, fill = iptm)) +
  geom_tile() +
  geom_tile(data = sfp_msl_results %>%
              filter(msl_prot %in% sfp_msl_interact$msl_prot, iptm >= 0.8)) +
  scale_fill_gradientn(colors = c("white", "white", "orange", "purple"), values = c(0, 0.6, 0.8, 1)) +
  scale_x_discrete(labels = sfp_msl_results$gene_cimex) +
  labs(x = "Mesospermalege protein", y = "Male seminal fluid protein") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 5)) +
  NULL


# Create edge list for SFP–MSL interaction network
links_msl <- data.frame(
  MSL = sfp_msl_interact$msl_prot,
  SFP = sfp_msl_interact$sfp_prot,
  iptm = sfp_msl_interact$iptm)

# Convert edge list to network graph object
g2 <- graph_from_data_frame(links_msl, directed = FALSE)
msl_tidy <- as_tbl_graph(g2)

# Calculate node centrality metrics for the SFP–MSL network
net_stats_msl <- msl_tidy %>%
  activate("nodes") %>%
  mutate(degree = centrality_degree(),
         betweenness = centrality_betweenness()) %>%
  as_tibble() %>%
  mutate(p_type = case_when(name %in% links_msl$MSL & name %in% links_msl$SFP ~ "both",
                            name %in% links_msl$MSL ~ "MSL",
                            name %in% links_msl$SFP ~ "SFP"))

# Plot SFP–MSL interaction network
set.seed(08012026)
msl_tidy %>%
  activate("edges") %>%
  mutate(res_iptm = scales::rescale(links_msl$iptm, to = c(0, 1)),
         confidence = if_else(iptm >= 0.8, "high", "low")) %>%
  activate("nodes") %>%
  mutate(degree = centrality_degree(),
         p_type = case_when(name %in% links_msl$MSL & name %in% links_msl$SFP ~ "both",
                            name %in% links_msl$MSL ~ "MSL",
                            name %in% links_msl$SFP ~ "SFP"),
         name_degree = if_else(degree >= 5, name, ""),
         name_both = if_else(p_type == "both", name, "")
  ) %>%
  ggraph(layout = "fr") +
  geom_edge_link(aes(lty = confidence)) +
  geom_node_point(aes(size = degree, colour = p_type)) +
  scale_colour_manual(values = c("pink", MetBrewer::met.brewer("Johnson", 4)[3], "royalblue")) +
  scale_shape_manual(values = c(15, 17, 16)) +
  scale_size(range = c(4, 10)) +
  theme_graph() +
  NULL


# > Sfp-LRT results ####
lrt_sfp_results <- read_csv("data/wrangled/lrt_sfp_results.csv")%>%
  left_join(uniprot2entrez, by = c("lrt_prot" = "accession")) %>% dplyr::rename(lrt_gene_id = gene_id) %>%
  mutate(gene_cimex = gsub("\\(.*", "", x = Gene.Name),
         # extract PAE info from array
         pae = gsub("\\[|\\]| ", "", x = chain_pair_pae_min)) %>%
  distinct(pcomb, .keep_all = TRUE) %>%
  separate(pae, into = c("chain_1_pae", "chain_12", "chain_21", "chain_2_pae"), sep = ",") %>%
  mutate(across(chain_1_pae:chain_2_pae, as.numeric))



# Calculate proportion of LRT proteins with predicted interactions
n_distinct(lrt_sfp_results$lrt_prot[lrt_sfp_results$iptm >= 0.8])/n_distinct(lrt_sfp_results$lrt_prot) * 100

# Subset high-confidence LRT–SFP interactions
lrt_sfp_interact <- lrt_sfp_results %>% filter(iptm >= 0.8)

# Identify Drosophila orthologs of interacting LRT proteins
lrt_sfp_interact %>% distinct(lrt_prot) %>%
  left_join(cim2mel, by = c("lrt_prot" = "Protein_Clec")) %>%
  select(lrt_prot, FBgn, gene_name) %>%
  drop_na(gene_name) %>%
  print(n = Inf)

# Identify Drosophila orthologs of interacting SFPs
lrt_sfp_interact %>% distinct(sfp_prot) %>%
  left_join(cim2mel, by = c("sfp_prot" = "Protein_Clec")) %>%
  select(FBgn, gene_name) %>%
  drop_na(gene_name) %>%
  print(n = Inf)


# Plot heatmap of predicted LRT–SFP interaction strengths
lrt_sfp_results %>%
  filter(lrt_prot %in% lrt_sfp_results$lrt_prot[lrt_sfp_results$iptm >= 0.8]) %>%
  ggplot(aes(lrt_prot, sfp_prot, fill = iptm)) +
  geom_tile() +
  scale_fill_gradientn(colors = c("white", "white", "orange", "purple"), values = c(0, 0.6, 0.8, 1)) +
  scale_x_discrete(labels = lrt_sfp_results$gene_cimex) +
  labs(x = "Female lower reproductive tract protein", y = "Male seminal fluid protein") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 5)) +
  NULL

# Create edge list for LRT–SFP interaction network
lrt_sfp_links <- data.frame(
  LRT = lrt_sfp_interact$lrt_prot,
  SFP = lrt_sfp_interact$sfp_prot,
  iptm = lrt_sfp_interact$iptm)

# Convert edge list to network graph
lrt_sfp_g <- graph_from_data_frame(lrt_sfp_links, directed = FALSE)
lrt_sfp_tidy <- as_tbl_graph(lrt_sfp_g)

# Calculate node centrality metrics for LRT–SFP network
net_stats_lrt <- lrt_sfp_tidy %>%
  activate("nodes") %>%
  mutate(degree = centrality_degree(),
         betweenness = centrality_betweenness()) %>%
  as_tibble() %>%
  mutate(p_type = case_when(name %in% lrt_sfp_links$LRT & name %in% lrt_sfp_links$SFP ~ "both",
                            name %in% lrt_sfp_links$LRT ~ "LRT",
                            name %in% lrt_sfp_links$SFP ~ "SFP"))

# Plot LRT–SFP interaction network
set.seed(19012026)
lrt_sfp_tidy %>%
  activate("edges") %>%
  mutate(res_iptm = scales::rescale(lrt_sfp_links$iptm, to = c(0, 1)),
         confidence = if_else(iptm >= 0.8, "high", "low")) %>%
  activate("nodes") %>%
  mutate(degree = centrality_degree(),
         p_type = case_when(name %in% lrt_sfp_links$LRT & name %in% lrt_sfp_links$SFP ~ "both",
                            name %in% lrt_sfp_links$LRT ~ "LRT",
                            name %in% lrt_sfp_links$SFP ~ "SFP"),
         name_degree = if_else(degree >= 5, name, ""),
         name_both = if_else(p_type == "both", name, "")
  ) %>%
  ggraph(layout = "fr") +
  geom_edge_link(aes(lty = confidence)) +
  geom_node_point(aes(size = degree,
                      colour = p_type)) +
  scale_colour_manual(values = c("pink", MetBrewer::met.brewer("Johnson", 4)[2], "royalblue")) +
  scale_shape_manual(values = c(15, 17, 16)) +
  scale_size(range = c(4, 10)) +
  theme_graph() +
  NULL


# Compare number of interacting female reproductive tract proteins across tissues
frt_interact <- data.frame(tissue = rep(c("MSL", "LRT"), each = 2),
                           iptms = rep(c("int", "all"), 2),
                           N = c(n_distinct(sfp_msl_results$msl_prot[sfp_msl_results$iptm >= 0.8]),
                                 n_distinct(sfp_msl_results$msl_prot),
                                 n_distinct(lrt_sfp_results$lrt_prot[lrt_sfp_results$iptm >= 0.8]),
                                 n_distinct(lrt_sfp_results$lrt_prot)))

# Plot proportion of proteins with predicted interactions
frt_interact %>%
  ggplot(aes(x = tissue, y = N, fill = iptms)) +
  geom_col(position = "fill")

# Perform Fisher’s exact test comparing interaction proportions
cont_int <- xtabs(N ~ tissue + iptms, data = frt_interact)
chisq.test(cont_int)


# Compare mean network degree across protein classes
bind_rows(net_stats_msl %>% mutate(p_type = if_else(p_type == "both", "both_msl", p_type)),
          net_stats_lrt %>% mutate(p_type = if_else(p_type == "both", "both_lrt", p_type))) %>%
  group_by(p_type) %>%
  summarise(mnm = mean(degree))

# Test difference in degree between MSL and LRT proteins
t.test(net_stats_msl$degree[net_stats_msl$p_type == "MSL"],
       net_stats_lrt$degree[net_stats_lrt$p_type == "LRT"])

# Combine MSL–SFP and LRT–SFP interaction edges
all_links <- bind_rows(links_msl %>% dplyr::rename(FEM = MSL),
                       lrt_sfp_links %>% dplyr::rename(FEM = LRT))

# Build combined female–SFP interaction network
fem_sfp_g <- graph_from_data_frame(all_links, directed = FALSE)
fem_sfp_tidy <- as_tbl_graph(fem_sfp_g)

# Calculate centrality metrics for combined interaction network
net_stats_comb <- fem_sfp_tidy %>%
  activate("nodes") %>%
  mutate(degree = centrality_degree(),
         betweenness = centrality_betweenness()) %>%
  as_tibble() %>%
  mutate(p_type = case_when(name %in% lrt_sfp_links$LRT & name %in% lrt_sfp_links$SFP ~ "both",
                            name %in% lrt_sfp_links$LRT ~ "LRT",
                            name %in% lrt_sfp_links$SFP ~ "SFP"))

# Plot combined female–SFP interaction network
set.seed(23022026)
fem_sfp_tidy %>%
  activate("edges") %>%
  mutate(res_iptm = scales::rescale(all_links$iptm, to = c(0, 1)),
         confidence = if_else(iptm >= 0.8, "high", "low")) %>%
  activate("nodes") %>%
  mutate(degree = centrality_degree(),
         p_type = case_when(name %in% links_msl$MSL & name %in% links_msl$SFP ~ "both",
                            name %in% lrt_sfp_links$LRT & name %in% lrt_sfp_links$SFP ~ "both",
                            name %in% links_msl$MSL ~ "MSL",
                            name %in% lrt_sfp_links$LRT ~ "LRT",
                            name %in% all_links$SFP ~ "SFP"),
         name_degree = if_else(degree >= 5, name, ""),
         name_both = if_else(p_type == "both", name, "")
  ) %>%
  ggraph(layout = "stress", bbox = 20) +
  geom_edge_link(aes(lty = confidence)) +
  geom_node_point(aes(size = degree,
                      colour = p_type)) +
  scale_colour_manual(values = c("pink", MetBrewer::met.brewer("Johnson", 4)[3:2], "royalblue")) +
  scale_shape_manual(values = c(15, 17, 16)) +
  scale_size(range = c(4, 10)) +
  theme_graph() +
  NULL


# Load evolutionary rate estimates (dN/dS) and filter unreliable estimates
one_ratio <- read.csv('../Bedbug_genomics/run_dnds/codeml_model0_full_results.csv') %>%
  filter(dS < 2) %>%
  mutate(S.dS = S * dS) %>%
  filter(S.dS >= 1) %>%
  left_join(uniprot2entrez, by = c("GeneID" = "gene_id")) %>%
  mutate(bin = ntile(omega, 10))

# Create subsets of predicted interactions using lower iptm thresholds
sfp_msl_interact_6 <- sfp_msl_results[which(sfp_msl_results$iptm >= 0.6), ]
sfp_msl_interact_75 <- sfp_msl_results[which(sfp_msl_results$iptm >= 0.75), ]

# Classify genes by interaction status for evolutionary rate comparison
af3_one_ratio <- one_ratio %>%
  mutate(ppi = case_when(accession %in% sfp_msl_results$msl_prot[sfp_msl_results$iptm >= 0.8] ~ "msl_ppi",
                         accession %in% sfp_msl_results$sfp_prot[sfp_msl_results$iptm >= 0.8] ~ "sfp_ppi",
                         accession %in% sfp_msl_results$msl_prot ~ "msl",
                         accession %in% sfp_msl_results$sfp_prot ~ "sfp",
                         accession %in% lrt_sfp_results$lrt_prot[lrt_sfp_results$iptm >= 0.8] ~ "lrt_ppi",
                         accession %in% lrt_sfp_results$sfp_prot[lrt_sfp_results$iptm >= 0.8] ~ "sfp_ppi",
                         accession %in% lrt_sfp_results$lrt_prot ~ "lrt",
                         accession %in% lrt_sfp_results$sfp_prot ~ "sfp",
                         TRUE ~ "other"),
         ppi6 = case_when(accession %in% sfp_msl_results$msl_prot[sfp_msl_results$iptm >= 0.6]  ~ "msl_ppi",
                          accession %in% sfp_msl_results$msl_prot ~ "msl",
                          TRUE ~ "other"),
         ppi75 = case_when(accession %in% sfp_msl_results$msl_prot[sfp_msl_results$iptm >= 0.75] ~ "msl_ppi",
                           accession %in% sfp_msl_results$msl_prot ~ "msl",
                           TRUE ~ "other")) %>% filter(ppi != "other")

# Plot distribution of evolutionary rates across protein interaction categories
af3_one_ratio %>%
  ggplot(aes(x = ppi, y = omega)) +
  geom_jitter() +
  labs(y = "dN/dS") +
  theme_bw() +
  theme(legend.position = "") +
  NULL

# Perform pairwise Wilcoxon tests comparing evolutionary rates across protein interaction categories
broom::tidy(pairwise.wilcox.test(x = af3_one_ratio$omega, g = af3_one_ratio$ppi, p.adjust.method = "fdr")) %>%
  mutate(p.value = ifelse(p.value < 0.001, '< 0.001', round(p.value, 3)))


# Plot summary statistics of evolutionary rates for tissues and interaction status
af3_one_ratio %>% filter(ppi != "other") %>%
  separate(ppi, into = c("tiss", "int"), remove = FALSE) %>%
  mutate(int = if_else(is.na(int) == TRUE, "not", int)) %>%
  group_by(tiss, int) %>%
  summarise(N = n(),
            mn = mean(omega),
            se = sd(omega)/sqrt(N)) %>%

  ggplot(aes(x = tiss, y = mn, colour = tiss, shape = int)) +
  geom_errorbar(aes(ymin = mn - se, ymax = mn + se), position = position_dodge(width = .65), lwd = 1.2, width = 0) +
  geom_point(size = 3, stroke = 2, position = position_dodge(width = .65), fill = "white") +
  scale_colour_manual(values = c(MetBrewer::met.brewer("Johnson", 4)[3:2], "royalblue"), guide = F) +
  scale_shape_manual(values = c(19, 21)) +
  scale_x_discrete(labels = c("LRT", "MSL", "Sfps")) +
  labs(x = "", y = "dN/dS") +
  theme_bw() +
  geom_text(aes(y = 0.15, label = N),
            position = position_dodge(width = .65),
            size = 3, colour = "black") +
  #ggsave("plots/postmating_female_response/evo_rates_af3.pdf", height = 2.5, width = 4)
  NULL


# Test difference in evolutionary rates between interacting and non-interacting MSL proteins (iptm ≥ 0.6)
af3_one_ratio %>% filter(ppi6 != "other") %>%
  do(fit = broom::tidy(wilcox.test(omega ~ ppi6, data = .))) %>%
  unnest(fit)


# Test difference in evolutionary rates between SFP interactors and non-interactors across all genes
one_ratio %>%
  mutate(ppi = if_else(accession %in% sfp_msl_results$sfp_prot[sfp_msl_results$iptm >= 0.8], "ppi", "not")) %>%
  do(fit = broom::tidy(wilcox.test(omega ~ ppi, data = .))) %>%
  unnest(fit)
