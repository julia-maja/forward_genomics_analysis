
# Section 0: Load packages  -----------------------------------------------
library(shadowtext)
library(clusterProfiler)
# install.packages("org.Dr.eg.db")
# BiocManager::install("org.Dr.eg.db")
#library(org.Dr.eg.db) #Danio rerio
library(org.Bt.eg.db) #Bos taurus
library(org.Hs.eg.db) #Homo sapiens
library(GO.db)
library(enrichplot)
library(ggrepel)
library(here)
library(tidyverse)
library(readr)
library(patchwork)
library(dplyr)
#this looks like a fun package
#BiocManager::install("orthogene")

#difficulties installing and running, manually downloading and analyzing input
# source("https://bioconductor.org/biocLite.R")
# biocLite("RDAVIDWebService")
# 
# BiocManager::install("RDAVIDWebService")
# 
# install.packages("RDAVIDWebService")
# library(RDAVIDWebService)

# Section 1: GO analysis with clusterprofiler --------------------------------------------------

#diel activity pattern 
#category_name <- "cathem_vs_all"
#category_name <- "all_vs_cathem"
category_name <- "crep_vs_all"
#category_name <- "diurn_vs_all"
#category_name <- "nocturn_vs_all"
#category_name <- "diurn_vs_nocturn"
#category_name <- "nocturn_vs_diurn"

output_genes <- read.table(here(paste0("output/mam_nc/", category_name, "/myOutput_with_FDR.txt")))
colnames(output_genes) <- output_genes[1,]
output_genes <- output_genes[2:nrow(output_genes),]
#returns a list of all genes
gene_list <- output_genes %>% pull(elementID)

#alternatively, includes only the genes significant after multiple testing correction
gene_list <- read.table(here(paste0("output/mam_nc/", category_name, "/sig_genes.txt"))) %>% pull(V1)

#perfect match genes
# perfect_match <- read.table(here(paste0("output/mam_nc/", category_name, "/perfect_match_genes.txt")))
# sig_perf_match <- read.table(here(paste0("output/mam_nc/", category_name, "/sig_perf_match_genes.txt")))


enrichFrame <- enrichGO(gene = gene_list,
                        OrgDb = org.Bt.eg.db,
                        keyType = "SYMBOL", ont = "ALL",
                        pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)

barplot(enrichFrame, x = "GeneRatio", color = "p.adjust", title = "Top 15 of GO Enrichment",
        showCategory = 15, label_format = 80)

enrichplot::dotplot(enrichFrame, x = "GeneRatio", color = "p.adjust", title = "Top 15 of GO Enrichment",
        showCategory = 15, label_format = 80)

# Section 2: GO analysis with DAVID ------------------------------

#david_results <- read.csv("C:\\Users\\ameli\\Downloads\\DAVIDFunctAnnotClusterReport_diurnal vs all cow ref_2026-11-08.csv")

# david_results <- read.csv("C:\\Users\\ameli\\Downloads\\DAVIDFunctAnnotClusterReport_crepuscular vs all cow ref_2026-11-08.csv")
# david_results <- read.csv("C:\\Users\\ameli\\Downloads\\DAVIDFunctAnnotClusterReport_crepuscular_2026-11-10.csv")

david_results <- read.csv("C:\\Users\\ameli\\Downloads\\DAVIDChartReport_cathemeral losses_2026-12-16.csv")
david_results <- read.csv("C:\\Users\\ameli\\Downloads\\DAVIDChartReport_diurnal losses_2026-12-16.csv")

david_results <- read.csv("C:\\Users\\ameli\\Downloads\\DAVIDChartReport_vesper_losses_cow_ref_2026-12-17.csv")
david_results <- read.csv("C:\\Users\\ameli\\Downloads\\DAVIDChartReport_artio_diurnal_losses_stringent_2026-12-17.csv")

david_top <- david_results %>% filter(!is.na(Benjamini), Benjamini > 0, is.finite(Benjamini)) %>%
  arrange(Benjamini) %>%
  #slice_head(n = 25) %>%
  mutate(Term_label = str_trunc(Term, 75), Term_label = reorder(Term_label, Fold.Enrichment))

category_name <- "KEGG_PATHWAY"

david_top %>%
  #filter(Category == category_name) %>%
  arrange(Benjamini) %>%
  slice_head(n = 27) %>%
  ggplot(., aes(x = Fold.Enrichment, y = Term_label, size = Count,color = -log10(Benjamini))) +
  geom_point() + scale_color_gradient(low = "steelblue", high = "red", name = "-log10(Benjamini)") +
  labs(title = category_name, x = "Fold enrichment", y = NULL, size = "Gene count") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9),plot.title = element_text(face = "bold")) +
  facet_wrap(~Category, scales = "free_y")


# Section 3: volcano plot + gene intactness boxplots ----------------------------------

species <- "mammal"

matrix_path <- file.path( "input/matrices/mammal_matrix.tsv/mammal_matrix.tsv")
gene_data <- read.delim(matrix_path)
rownames(gene_data) <- gene_data[[1]]
gene_data <- gene_data %>% dplyr::select(-"element")

#dataset_name <- "all_vs_cathem"
#dataset_name <- "crep_vs_all"
#dataset_name <- "diurn_vs_all" 
#dataset_name <- "nocturn_vs_all"
dataset_name <- "diurn_vs_nocturn"
#dataset_name <- "nocturn_vs_diurn"

FG_output_path <- file.path("output",paste0("mam_nc/", dataset_name, "/myOutput_with_FDR.txt"))

genes <- read.delim(FG_output_path, sep = "")

pheno_file <- paste0("input/mam_nc/", dataset_name, "/", dataset_name, ".txt") 
FG_species <- (read.delim(pheno_file, sep = "") %>% dplyr::select(species) %>% unlist() %>% as.vector)

#might be differences in spelling, check later, 36 species
missing_species <- FG_species[!FG_species %in% colnames(gene_data)]
FG_species <- FG_species[FG_species %in% colnames(gene_data)]

foreground_species <- (read.delim(pheno_file, sep = "") %>% filter(species %in% colnames(gene_data))
                       %>% filter(pheno == 0) %>% dplyr::select(species) %>% unlist() %>% as.vector)

background_species <- (read.delim(pheno_file, sep = "") %>% filter(species %in% colnames(gene_data))
                       %>% filter(pheno == 1) %>% dplyr::select(species) %>% unlist() %>% as.vector)

foreground_avg_intactness <- gene_data %>% dplyr::select(foreground_species) %>% rowMeans(na.rm = TRUE) 
background_avg_intactness <- gene_data %>% dplyr::select(background_species) %>% rowMeans(na.rm = TRUE) 

avg_intactness <- merge(foreground_avg_intactness, background_avg_intactness, by = 0)
colnames(avg_intactness) <- c("elementID", "foreground_avg_intactness", "background_avg_intactness")

avg_intactness <- merge(avg_intactness, genes, by = "elementID")
avg_intactness["ratio"] <- avg_intactness$foreground_avg_intactness/avg_intactness$background_avg_intactness
avg_intactness["outliers"] <- case_when(avg_intactness$GLS_FDR <= 0.005 ~ avg_intactness$elementID)

clock_gene_list <- c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "ARNTL", "CSNK1D", "CSNK1E", "NPAS2", "NR1D1")

plot <- ggplot(avg_intactness, aes(x = log10(ratio), y = -log10(GLS_FDR))) +
  geom_point() + geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "blue", linewidth = 1) +
  geom_text_repel(aes(label = outliers)) + 
  geom_text_repel(aes(label = ifelse(GLS_FDR <= 0.05 & ratio >= 2, as.character(elementID), ""))) +
  geom_text_repel(aes(label = ifelse(GLS_FDR <= 0.05 & ratio <= 0.5, as.character(elementID), ""))) +
  ggtitle(paste(species,dataset_name)) + theme_bw() +
  geom_label(data = avg_intactness %>% filter(elementID %in% clock_gene_list & GLS_FDR <= 0.05), aes(label = elementID), colour = "red")
plot               

pdf(here(paste0("mammal_diel_sig_gene_plots/", dataset_name, "_volcano_plot.pdf")), height = 6, width = 10.5)
plot
dev.off()


# boxplots
gene_name <- "LOC533093"

foreground_intactness <- (gene_data %>% dplyr::select(foreground_species) %>% filter(rownames(.) == gene_name)
                          %>% t() %>% as.data.frame() %>% mutate(group = "trait absent species"))

background_intactness <- (gene_data %>% dplyr::select(background_species) %>% filter(rownames(.) == gene_name)
                          %>% t() %>% as.data.frame() %>% mutate(group = "trait present species"))

df <- bind_rows(foreground_intactness, background_intactness) 
names(df)[1] <- "intactness"

ggplot(df, aes(x = group, y = intactness, fille = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  labs(title = gene_name, y = "%intact") +
  theme_minimal()

