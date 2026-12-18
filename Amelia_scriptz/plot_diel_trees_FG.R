# Section 0: Load packages ------------------------------------------------

### plot trees showing trait presence/ absence alongside gene presence/ absence

library(dplyr)
library(tibble)
library(ape)
library(geiger)
library(ggnewscale)
library(ggtree)
library(ggplot2)
library(here)
library(tidyverse)
library(ggrepel)
library(ggridges)
library(phytools)
library(GO.db)
library(enrichplot)
library(clusterProfiler)
library(org.Bt.eg.db) #Bos taurus

source(here("Amelia_scriptz/sleep_functions.R"))
source("Amelia_scriptz/Amelia_delta_code.R")

# Section 1: Load in the data  --------------------------------------------

#gene_data <- read.delim(here("mammal_matrix_human_L_M.tsv"))  #human reference, lost = 0 % intactness, missing = NA % intactness

gene_data <- read.delim(here("mammal_matrix_cow_L_M.tsv")) #cow reference, lost = 0 % intactness, missing = NA % intactness

#read in the mammal diel activity pattern data
df_diel <- readRDS(here("TOGA_species_with_diel_genome_taxonomy_info.rds"))
df_diel <- filter(df_diel, !is.na(diel))

df_diel %>% group_by(Order) %>% filter(n() > 14) %>%
ggplot(., aes(x = Order, fill = diel)) + geom_bar(position = "fill") + 
  scale_fill_manual(values = custom.colours) + theme_bw()

#custom.colours <- c("#dd8ae7", "#EECBAD" ,"#FC8D62", "#FFEC10", "#66C2A5", "palegreen")
custom.colours <- c("#dd8ae7", "#EECBAD" ,"#FC8D62", "#66C2A5")

findMRCANode2 <- function(phylo = trpy_n, trait.data = trait.data, taxonomic_level_col = 8, taxonomic_level_name = "Artiodactyla"){
  trait.data <- trait.data %>% group_by_at(taxonomic_level_col) %>% filter(n()>1)
  trait.data.filtered <- trait.data[trait.data[,taxonomic_level_col] == taxonomic_level_name, ]
  tip_vector <- as.vector(trait.data.filtered[, "Cox_tree_tips"])
  #find the node number of the MRCA of these species
  MRCA_node <- findMRCA(phylo, tip_vector$Cox_tree_tips)
  node_df <- data.frame(clade_name = taxonomic_level_name, node_number = MRCA_node)
  return(node_df)
}

order.colours <- c("red", "violet", "darkgreen", "royalblue","dodgerblue", "skyblue", "orange", "brown", "green", "grey60", "pink",
                   "navy", "magenta", "darkolivegreen3", "indianred",  "darkmagenta","orangered", "springgreen", "gold")

# Section 2: diel activity vs clock gene intactness tree plots ------------------------------------------

#cows
#gene_list <- c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "ARNTL", "CSNK1D", "CSNK1E", "NPAS2", "NR1D1")

#visual gene list
#gene_list <- c("RHO", "OPN3", "OPN4", "OPN5", "RGR", "RRH")

#humans
gene_list <- c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "BMAL1", "CSNK1D", "CSNK1E", "NPAS2", "NR1D1")

#save unlabelled
for(i in gene_list){
  gene_intactness <- (gene_data  %>% filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                      dplyr::rename(!!i := 2, species = 1) %>% filter(species != "element"))
  gene_intactness[[i]] <- as.numeric(gene_intactness[[i]]) #923 species? Not 924?

  # combine trait and gene data and color tip labels by taxonomic order
  df_diel_gene <- merge(gene_intactness, df_diel, by.x = "species", by.y = "tips") #922 species
  df_diel_gene <- as.data.frame(df_diel_gene) %>% filter(!is.na(Diel_flexibility)) #742 with data 
  df_diel_gene <- df_diel_gene[!is.na(df_diel_gene[, i]), ]
  
  #Cox mammal tree
  tree <- readRDS(here("maxCladeCred_mammal_tree.rds"))
  
  df_diel_gene <- filter(df_diel_gene, Cox_tree_tips %in% tree$tip.label) #742 species
  tree <- keep.tip(tree, df_diel_gene$Cox_tree_tips)
  
  nodes_list <- list()
  order_list <- df_diel_gene %>% group_by(Order) %>% filter(n()>1) 
  
  for(x in unique(order_list$Order)){
    node_df <- findMRCANode2(phylo = tree, trait.data = df_diel_gene, taxonomic_level_col = 9, taxonomic_level_name = x)
    nodes_list[[x]] <- node_df
    nodes_df <- do.call(rbind, nodes_list)}
  
  tree <- groupClade(tree, c(nodes_df$node_number))
  
  nodes_left <- nodes_df %>% filter(clade_name %in% c("Rodentia", "Eulipotyphla", "Chiroptera", "Lagomorpha"))
  nodes_right <- nodes_df %>% filter(!clade_name %in% c("Rodentia", "Eulipotyphla", "Chiroptera", "Lagomorpha"))

  plot <- ggtree(tree, aes(colour = group), layout="circular") %<+% df_diel_gene[, c("Cox_tree_tips", "diel", i)]
  plot <- plot + geom_tile(data = plot$data[1:length(tree$tip.label), ], 
                         aes(x = x, y = y, fill = diel, width = 12),inherit.aes = FALSE,color = "transparent",) +
  scale_colour_manual(values = c("black", order.colours, "brown"), label = c("ancestral", unique(order_list$Order)), guide = "none") +
  scale_fill_manual(values = custom.colours)  +
    #scale_fill_manual(values = c("dodgerblue4", "orange"))  +
    geom_cladelab(node = nodes_left$node_number, label = nodes_left$clade_name, offset = 25, hjust = 1, barsize = 1, fontsize = 3) +
    geom_cladelab(node = nodes_right$node_number, label = nodes_right$clade_name, offset = 25, barsize = 1, fontsize = 3) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = plot$data[1:length(tree$tip.label), ],
    aes(x = x+15, y = y, fill = .data[[i]], width = 12), inherit.aes = FALSE, color = "transparent") +
  scale_fill_gradient(low = "red", high = "black", limits = c(0,1))
  #plot

  #pdf(here(paste0("clock_genes/", i, "_diel_plot_max_crep_human_ref.pdf")), width = 10, height = 7)
  jpeg(here(paste0("clock_genes/", i, "_diel_plot_max_crep_human_ref.jpeg")), width = 10, height = 7, units = "in", res = 300)
  print(plot)
  dev.off()
}

# Section 3: phylANOVA ----------------------------------------------------

#gene list from KEGG pathway
gene_list <- c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "ARNTL", "CSNK1D", "CSNK1E", "NPAS2", "NR1D1")

ANOVA_list <- list()
for(i in gene_list){
  gene_intactness <- (gene_data  %>% filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                        dplyr::rename(!!i := 2, species = 1) %>% filter(species != "element"))
  gene_intactness[[i]] <- as.numeric(gene_intactness[[i]])
  df_diel_gene <- merge(gene_intactness, df_diel, by.x = "species", by.y = "tips")
  df_diel_gene <- as.data.frame(df_diel_gene) %>% filter(!is.na(Diel_flexibility)) #all have order info
  df_diel_gene <- df_diel_gene[!is.na(df_diel_gene[, i]), ]
  df_diel_gene <- df_diel_gene %>% group_by(Diel_flexibility) %>% filter(n()>1)
  phylANOVA <- calculatePhylANOVA(df_diel_gene, i, "Diel_flexibility")
  ANOVA_list[[i]] <- phylANOVA
  phylANOVA_df <- do.call(rbind, ANOVA_list)
}

phylANOVA_df <- as.data.frame(phylANOVA_df) %>% select(Pf)
phylANOVA_df$p.adj <- p.adjust(phylANOVA_df$Pf, method = "fdr", n = nrow(phylANOVA_df))

#non-phylogenetic ANOVA
ANOVA_list <- list()
for(i in gene_list){
  gene_intactness <- (gene_data  %>% filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                        dplyr::rename(!!i := 2, species = 1) %>% filter(species != "element"))
  gene_intactness[[i]] <- as.numeric(gene_intactness[[i]])
  df_diel_gene <- merge(gene_intactness, df_diel, by.x = "species", by.y = "tips")
  df_diel_gene <- as.data.frame(df_diel_gene) %>% filter(!is.na(Diel_flexibility))
  df_diel_gene <- df_diel_gene[!is.na(df_diel_gene[, i]), ]
  #df_diel_gene <- df_diel_gene %>% group_by(Order) %>% filter(n()>1)
  ANOVA <- aov(unlist(df_diel_gene[, i]) ~ Diel_flexibility, data = df_diel_gene)
  ANOVA_list[[i]] <- summary(ANOVA)[[1]]
  ANOVA_df <- do.call(rbind, ANOVA_list) 
}

ANOVA_df <- ANOVA_df %>% filter(!is.na(`Pr(>F)`)) %>% select(`Pr(>F)`) 
ANOVA_df$p.adj <- p.adjust(ANOVA_df$`Pr(>F)`, method = "fdr", n = nrow(ANOVA_df))
ANOVA_df %>% filter(p.adj <= 0.05) #which are significant?

#number of species
count_list <- list()
for(i in gene_list){
  gene_intactness <- (gene_data  %>% filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                        dplyr::rename(!!i := 2, species = 1) %>% filter(species != "element"))
  gene_intactness[[i]] <- as.numeric(gene_intactness[[i]])
  df_diel_gene <- merge(gene_intactness, df_diel, by.x = "species", by.y = "tips")
  df_diel_gene <- as.data.frame(df_diel_gene) %>% filter(!is.na(Cox_tree_tips))
  df_diel_gene <- df_diel_gene[!is.na(df_diel_gene[, i]), ]
  #df_diel_gene <- df_diel_gene %>% group_by(Order) %>% filter(n()>1)
  df_diel_gene <- df_diel_gene %>% filter(!is.na(Diel_flexibility))
  count_list[[i]] <- nrow(df_diel_gene)
  count_df <- do.call(rbind, count_list) 
}

ANOVA_df <- cbind(ANOVA_df, count_df)

#combine into one dataframe and save out
test2 <- cbind(phylANOVA_df, ANOVA_df)

saveRDS(cbind(phylANOVA_df, ANOVA_df), here("phylANOVA/clock_genes_vs_flexibility_updated_NAs.rds"))


# Section 4: Post hoc analysis and boxplots ----------------------------------------------

#post hoc test
i = "CSKN1D"
gene_intactness <- (gene_data  %>% filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                      dplyr::rename(!!i := 2, species = 1) %>% filter(species != "element"))
gene_intactness[[i]] <- as.numeric(gene_intactness[[i]])
df_diel_gene <- merge(gene_intactness, df_diel, by.x = "species", by.y = "tips")
df_diel_gene <- as.data.frame(df_diel_gene)
df_diel_gene <- as.data.frame(df_diel_gene) %>% filter(!is.na(diel))
df_diel_gene <- df_diel_gene[!is.na(df_diel_gene[, i]), ]
df_diel_gene <- df_diel_gene %>% group_by(Order) %>% filter(n()>1)
ANOVA <- aov(unlist(df_diel_gene[, i]) ~ diel, data = df_diel_gene)
tukey.two.way <-TukeyHSD(ANOVA)
post_hoc <- data.frame(results = tukey.two.way$diel)
significant_comparisons <- post_hoc %>% filter(results.p.adj <= 0.005) %>% select(results.p.adj)

df_diel_gene %>% filter(!is.na(Cox_tree_tips)) %>%
  group_by(Order) %>%
  filter(n()>5) %>% 
  ggplot(., aes(x = diel, y = CSKN1D, fill = diel)) + 
  geom_boxplot(outlier.shape = NA) +
  #geom_violin() +
  geom_jitter(aes(colour = Order), size = 4) +
  #geom_label(data = . %>% filter(PER2 < 0.5), aes(label = paste(Family, Cox_tree_tips))) +
  #scale_fill_manual(values = c("#dd8ae7", "#EECBAD" ,"#FC8D62", "#66C2A5")) +
  theme_bw() +
  #theme(legend.position = "none") +
  ylim(0.97, 1) + facet_wrap(~Order)
  #theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") 

#Diel flexibility
i = "NPAS2"
gene_intactness <- (gene_data  %>% filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                      dplyr::rename(!!i := 2, species = 1) %>% filter(species != "element"))
gene_intactness[[i]] <- as.numeric(gene_intactness[[i]])
df_diel_gene <- merge(gene_intactness, df_diel, by.x = "species", by.y = "tips")

df_diel_gene %>% filter(!is.na(Cox_tree_tips) & !is.na(Diel_flexibility)) %>%
  filter(NPAS2 < 0.20) %>%
  ggplot(., aes(x = Diel_flexibility, y = NPAS2, fill = Diel_flexibility)) + geom_boxplot(outlier.shape = NA) +
  #geom_jitter() +
  scale_fill_manual(values = c("dodgerblue", "orange"))  + 
  geom_label(data = . %>% filter(NPAS2 < 0.25), aes(label = paste(Family, Cox_tree_tips))) +
  #geom_text_repel(aes(label = ifelse(NPAS2 < 0.25, as.character(paste(Family, Cox_tree_tips)), "")), force = 0.1) +
  theme(legend.position = "none") +
  theme_bw()


# Section 5: Diel flexibility ---------------------------------------------

df_diel <- readRDS(here("TOGA_species_with_diel_genome_taxonomy_info.rds")) %>%
  filter(!is.na(Cox_diel) & !is.na(Diel_flexibility))

df_diel %>% group_by(Order) %>% filter(n()>14) %>%
  group_by(Order, Diel_flexibility) %>%
  summarize(flexibility_total = n()) %>%
  ggplot(., aes(x = Order, y = flexibility_total, fill = Diel_flexibility)) +
  geom_col(position = position_fill()) +
  scale_fill_manual(values = c("dodgerblue4", "orange")) + theme_bw()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") 

test1 <- df_diel %>% 
  group_by(Order) %>% filter(n()>14) %>%
  group_by(Order, Diel_flexibility) %>%
  summarize(flexible_n = n()) %>%
  mutate(flexible_proportion = flexible_n/sum(flexible_n)) %>% filter(Diel_flexibility == 1)
  
test2 <- as.data.frame(table(df_diel$Order, df_diel$Cox_diel)) 
colnames(test2) <- c("Order", "Cox_diel", "diel_n")
test2 <- test2 %>% group_by(Order) %>%
  mutate(diel_proportion = diel_n/sum(diel_n))

test <- merge(test1, test2, by = "Order", all = TRUE)

ggplot(test, aes(x = flexible_proportion, y = diel_proportion, fill = Order)) + 
  geom_col() +
  theme_bw() + facet_wrap(~Cox_diel)
  
#tree plot 
nodes_list <- list()
order_list <- df_diel %>% group_by(Order) %>% filter(n()>1) 

tree <- readRDS(here("maxCladeCred_mammal_tree.rds"))
df_diel <- filter(df_diel, Cox_tree_tips %in% tree$tip.label) #742 species
tree <- keep.tip(tree, df_diel$Cox_tree_tips)

for(x in unique(order_list$Order)){
  node_df <- findMRCANode2(phylo = tree, trait.data = df_diel, taxonomic_level_col = 6, taxonomic_level_name = x)
  nodes_list[[x]] <- node_df
  nodes_df <- do.call(rbind, nodes_list)}

tree <- groupClade(tree, c(nodes_df$node_number))

nodes_left <- nodes_df %>% filter(clade_name %in% c("Rodentia", "Eulipotyphla", "Chiroptera", "Lagomorpha"))
nodes_right <- nodes_df %>% filter(!clade_name %in% c("Rodentia", "Eulipotyphla", "Chiroptera", "Lagomorpha"))

plot <- ggtree(tree, aes(colour = group), layout="circular") %<+% df_diel[, c("Cox_tree_tips", "Diel_flexibility", "Cox_diel")]
plot <- plot + geom_tile(data = plot$data[1:length(tree$tip.label), ], 
                         aes(x = x, y = y, fill = Diel_flexibility, width = 6),inherit.aes = FALSE,color = "transparent",) +
  scale_colour_manual(values = c("black", order.colours, "brown"), label = c("ancestral", unique(order_list$Order)), guide = "none") +
  
  scale_fill_manual(values = c("dodgerblue4", "orange"))  +
  geom_cladelab(node = nodes_left$node_number, label = nodes_left$clade_name, offset = 40, hjust = 1, barsize = 1) +
  geom_cladelab(node = nodes_right$node_number, label = nodes_right$clade_name, offset = 40, barsize = 1) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = plot$data[1:length(tree$tip.label), ],
            aes(x = x+8, y = y, fill = Cox_diel, width = 6), inherit.aes = FALSE, color = "transparent") +
  scale_fill_manual(values = custom.colours)  +
  geom_tiplab(size = 1.5, offset = 12, show.legend = FALSE, colour = "black") 
plot

pdf(here("mammal_activity_vs_flexibility.pdf"), width = 15, height = 15)
plot
dev.off()


# Section 5.5 chi squared test for homogeneity ----------------------------

df_diel <- readRDS(here("TOGA_species_with_diel_genome_taxonomy_info.rds")) %>% filter(!is.na(diel)) %>%
  group_by(Order) %>% filter(n()>5)
test <- as.data.frame(table(df_diel$diel, df_diel$Order)) %>% pivot_wider(names_from = "Var2", values_from = "Freq")

test <- as.table(test)

#test$sum <- rowSums(test[2:ncol(test)])


# Section 5.5 pagels lambda -----------------------------------------------

trait.data <- readRDS(here("TOGA_species_with_diel_genome_taxonomy_info.rds")) %>% filter(!is.na(diel)) %>%
  group_by(Order) %>% filter(n()>14)

mam.tree <- readRDS(here("maxCladeCred_mammal_tree.rds"))
trait.data <- trait.data[trait.data$Cox_tree_tips %in% mam.tree$tip.label,]
mam.tree <- keep.tip(mam.tree, tip = trait.data$Cox_tree_tips)

#all branches need to have a positive length
#replace branches with length 0 with 1% of the 1% quantile (replace it with a number very close to zero)
mam.tree$edge.length[mam.tree$edge.length == 0] <- quantile(mam.tree$edge.length, 0.1)*0.1

#function phylo.signal isn't working so load in the base code
#rep doesn't do anything?
phylo.signal <- function(trait, phy, rep = 999) {
  if (length(attributes(factor(trait))$levels) == length(trait)) 
    stop("Are you sure this variable is categorical?")
  
  phy <- keep.tip(phy, tip = names(trait))
  
  # calculate likelihood corresponding to maximum likelihood value of lambda
  obs <- fitDiscrete(phy, trait, transform="lambda")
  
  # calculate likelihood of model with no phylogenetic signal
  #null <- fitDiscrete(transform(phylo, "lambda", 0), trait)
  # this wasn't working so I tested the likelihood of the lambda against a tree with traits randomly distributed
  trait.random <- sample(trait)
  names(trait.random) <- names(trait)
  null <- fitDiscrete(phy, trait.random, transform = "lambda")
  
  # calculate the likelihood ratio between the two models
  LLR <- -2*(null$opt$lnL - obs$opt$lnL)
  
  # what is the p value of this likelihood ratio?
  p <- pchisq(LLR, df=1, lower.tail=FALSE)
  
  return(data.frame(row.names=NULL, lambda=obs$opt$lambda, obs=obs$opt$lnL, null=null$opt$lnL, LLR=LLR, p=p))
}

#function to create a vector of trait data, with species in same order as in tree (mam.tree$tip.label)
makeTraitVector <- function(trait.data = trait.data, taxonomic_level = "Order", clade_name = "Primates"){
  trait.data.filtered <- trait.data[trait.data[,taxonomic_level] == clade_name, ]
  sps_order <- as.data.frame(mam.tree$tip.label)
  colnames(sps_order) <- "Cox_tree_tips"
  sps_order$id <- 1:nrow(sps_order)
  trait.data.filtered <- merge(trait.data.filtered, sps_order, by = "Cox_tree_tips")
  trait.data.filtered <- trait.data.filtered[order(trait.data.filtered$id), ]
  trait <- trait.data.filtered$diel
  names(trait) <- trait.data.filtered$Cox_tree_tips
  trait <- trait[!duplicated(names(trait))]
  return(trait)
}


#calculate signal for mammal orders

trait.vector.list <- lapply(unique(trait.data$Order), function(x) makeTraitVector(trait = trait.data, taxonomic_level = "Order", clade_name = x))
names(trait.vector.list) <- unique(trait.data$Order)
phylo.sig.list <- lapply(trait.vector.list, function(x) phylo.signal(trait = x, phy = mam.tree, rep = 999))
order_df <- do.call(rbind.data.frame, phylo.sig.list)
order_df$Order <- row.names(order_df)

ggplot(order_df, aes(x = Order, y = lambda, fill = p)) + geom_col() + theme_bw()

# Section 6: calculate phylogenetic signal ----------------------------------


#calculate phylogenetic signal for diel activity patterns
trait.data <- readRDS(here("TOGA_species_with_diel_genome_taxonomy_info.rds")) %>%
  filter(!is.na(diel) & !is.na(Diel_flexibility)) %>% filter(!duplicated(Cox_tree_tips))

mam.tree <- readRDS(here("maxCladeCred_mammal_tree.rds"))

calculateDelta2 <- function(order_name = "Artiodactyla"){
  
  trait.data <- readRDS(here("TOGA_species_with_diel_genome_taxonomy_info.rds")) %>%
    filter(!is.na(diel) & !is.na(Diel_flexibility)) %>% filter(!duplicated(Cox_tree_tips))
  
  trait.data <- trait.data %>% filter(Order == order_name)
  mam.tree.trimmed <- keep.tip(mam.tree, trait.data$Cox_tree_tips)
  trait.data <- filter(trait.data, Cox_tree_tips %in% mam.tree.trimmed$tip.label)

  sps_order <- as.data.frame(mam.tree.trimmed$tip.label)
  colnames(sps_order) <- "Cox_tree_tips"
  sps_order$id <- 1:nrow(sps_order)
  trait.data <- merge(trait.data, sps_order, by = "Cox_tree_tips")
  trait.data <- trait.data %>% arrange(id)
  trait <- trait.data$diel
  delta_diel <- delta(trait, mam.tree.trimmed, 0.1, 0.0589, 10000, 10, 100)
  random_delta <- rep(NA,10) #create a list of 100 NA values to fill in later
  for (i in 1:10){
    rtrait <- sample(trait) #randomly place samples across the tree
    random_delta[i] <- delta(rtrait,mam.tree.trimmed,0.1,0.0589,10000,10,100) #calculate the delta for each of these simulated trees
  }
  p_value <- sum(random_delta>delta_diel)/length(random_delta)
  return(paste(delta_diel, p_value, order_name, sep = "_"))
}

#run for all orders with more than 20 species (their recommended cutoff)
order_list <- trait.data %>% group_by(Order) %>% filter(n() >= 15) 
table(order_list$Order, order_list$diel)

delta_list <- list()
for(i in unique(order_list$Order)){
  order_delta <- calculateDelta2(order_name = i)
  delta_list[i] <- order_delta
  delta_df <- do.call(rbind.data.frame, delta_list)
}

colnames(delta_df) <- c("delta_pvalue")
delta_df <- delta_df %>% separate(delta_pvalue, into = c("delta", "pvalue", "Order"), sep = "_")

delta_df$delta <- as.numeric(delta_df$delta)
delta_df$pvalue <- as.numeric(delta_df$pvalue)

write.csv(delta_df, here("delta_df.csv"), row.names = FALSE)
delta_df <- read.csv(here("delta_df.csv"))

ggplot(delta_df, aes(x = Order, y = delta, fill = pvalue)) + geom_col() +
  theme_bw()

#compare phylogenetic signal to proportion of flexible species
delta_df <- merge(delta_df, test1, by = "Order")

delta_df[delta_df$Order == "Chiroptera", "delta"] <- 10

ggplot(delta_df, aes(x = delta, y = flexible_proportion)) +
  geom_point(size = 5) + geom_smooth(method = "lm") +
  theme_bw() 

# Section 7: Clock gene vs diel by order ----------------------------------

#Diel activity patterns vs clock genes by Order
gene_data <- read.delim(here("mammal_matrix_human_L_M.tsv"))  #human reference, lost = 0 % intactness, missing = NA % intactness

#gene_data <- read.delim(here("mammal_matrix_cow_L_M.tsv")) #cow reference, lost = 0 % intactness, missing = NA % intactness
df_diel <- readRDS(here("TOGA_species_with_diel_genome_taxonomy_info.rds"))
df_diel <- filter(df_diel, !is.na(diel))

#gene list from KEGG pathway
#gene_list <- c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "ARNTL", "CSNK1D", "CSNK1E", "NPAS2", "NR1D1")
gene_list <- c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "BMAL1", "CSNK1D", "CSNK1E", "NPAS2", "NR1D1")
#order_list <- df_diel %>% group_by(Order) %>% filter(n()>100 & length(unique(diel))>1) %>% pull(Order)
order_list <- c("Carnivora", "Artiodactyla", "Chiroptera", "Primates", "Eulipotyphla")

ANOVA_order_list <- list()
ANOVA_list <- list()

for(x in unique(order_list)){
  df_subset <- df_diel[df_diel$Order == x, ]
  for(i in gene_list){
  gene_intactness <- (gene_data  %>% filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                        dplyr::rename(!!i := 2, species = 1) %>% filter(species != "element"))
  gene_intactness[[i]] <- as.numeric(gene_intactness[[i]])
  df_diel_gene <- merge(gene_intactness, df_subset, by.x = "species", by.y = "tips")
  df_diel_gene <- as.data.frame(df_diel_gene) %>% filter(!is.na(diel))
  df_diel_gene <- df_diel_gene[!is.na(df_diel_gene[, i]), ]
  phylANOVA <- calculatePhylANOVA(df_diel_gene, i, "diel")
  ANOVA_list[[i]] <- phylANOVA
  phylANOVA_df <- do.call(rbind, ANOVA_list)}
  ANOVA_order_list[[x]] <- phylANOVA_df
  phylANOVA_order <- do.call(rbind, ANOVA_order_list)
}

phylANOVA_order <- as.data.frame(phylANOVA_order)
phylANOVA_order$Order <- rep(order_list, each = length(gene_list))
phylANOVA_order$Pf <- unlist(phylANOVA_order$Pf)
phylANOVA_order$p.adj <- p.adjust(phylANOVA_order$Pf, method = "fdr", n = nrow(phylANOVA_order))
significant_order_genes <- phylANOVA_order %>% filter(p.adj <= 0.05) %>% select(Pf, Order)

phylNOVA_long <- phylANOVA_order %>% select(Pf, p.adj, Order)

#post hoc follow up tests for significant associations
i = "CRY2"
gene_intactness <- (gene_data  %>% filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                      dplyr::rename(!!i := 2, species = 1) %>% filter(species != "element"))
gene_intactness[[i]] <- as.numeric(gene_intactness[[i]])
df_diel_gene <- merge(gene_intactness, df_diel, by.x = "species", by.y = "tips")
df_diel_gene <- as.data.frame(df_diel_gene)
df_diel_gene <- as.data.frame(df_diel_gene) %>% filter(Order == "Artiodactyla")
df_diel_gene <- df_diel_gene[!is.na(df_diel_gene[, i]), ]
phylANOVA <- calculatePhylANOVA(df_diel_gene, i, "diel")
phylANOVA


ARNTL_plot <- ggplot(df_diel_gene, aes(x = diel, y = ARNTL, fill = diel)) +
  geom_boxplot() + theme_bw() + ggtitle("ARNTL in Eulipotyphla")


CRY2_plot <- ggplot(df_diel_gene, aes(x = diel, y = CRY2, fill = diel)) +
  geom_boxplot() + theme_bw() + ggtitle("CRY2 in Artiodactyla")

CRY1_plot <- ggplot(df_diel_gene, aes(x = diel, y = CRY1, fill = diel)) +
  geom_boxplot() + theme_bw() + ggtitle("CRY1 in Artiodactyla")

PER2_plot <- ggplot(df_diel_gene, aes(x = diel, y = PER2, fill = diel)) +
  geom_boxplot() + theme_bw() + ggtitle("PER2 in Artiodactyla")

(CRY1_plot + theme(legend.position = "none")) + (CRY2_plot + theme(legend.position = "none")) + (PER2_plot + theme(legend.position = "none"))

CRY2_plot + ylim(0.7, 1)

# Section 4: Artio specific associations -----------------------------------

diel_full <- read.csv(here("sleepy_artiodactyla_full.csv")) %>% select(tips, Suborder, Family, Parvorder)
diel_full <- merge(df_diel, diel_full, all.x = TRUE)

i = "PER2"
gene_intactness <- (gene_data  %>% filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                      dplyr::rename(!!i := 2, species = 1) %>% filter(species != "element"))
gene_intactness[[i]] <- as.numeric(gene_intactness[[i]])
df_diel_gene <- merge(gene_intactness, diel_full, by = "species")
df_diel_gene <- as.data.frame(df_diel_gene)
df_diel_gene <- as.data.frame(df_diel_gene) %>% filter(Order == "Artiodactyla")
df_diel_gene <- df_diel_gene[!is.na(df_diel_gene[, i]), ]
phylANOVA <- calculatePhylANOVA(df_diel_gene, i, "diel")
phylANOVA

ggplot(df_diel_gene, aes(x = diel, y = PER2)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(position = position_dodge(0.75), size = 2) + 
  theme_bw() + ggtitle(paste0(i, " in Artiodactyla")) + facet_wrap(~Suborder)

#with p values
stat.test <- data.frame(group1 = c("cathemeral", "cathemeral", "cathemeral", "crepuscular", "crepuscular", "diurnal"),
                        group2 = c("crepuscular", "diurnal", "nocturnal", "diurnal", "nocturnal", "nocturnal"),
                        p.adj = c(phylANOVA$Pt[2], phylANOVA$Pt[3], phylANOVA$Pt[4], phylANOVA$Pt[7], phylANOVA$Pt[8], phylANOVA$Pt[12]),
                        y.position = c(1.1, 1.15, 1.2, 1.25, 1.3, 1.35))

stat.test <- stat.test %>% add_x_position(x = "diel")
#stat.test <- stat.test %>% mutate(xmin = xmin + 1, xmax = xmax + 1)

ggplot(df_diel_gene, aes(x = diel, y = PER2)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(position = position_dodge(0.75), size = 2) +
  stat_pvalue_manual(stat.test, label = "p.adj", size = 3) +
  theme_bw() + ggtitle(paste0(i, " in Artiodactyla")) #+ facet_wrap(~Suborder)


# Section 4: Binary trait plots -------------------------------------------
# get the binary trait data
trait_data <- "diurn_vs_all" # variable 
trait_path <- file.path(here("input"),dataset_name,
                        trait_data #remove this if using SV paste0(trait_data, ".txt")
)
trait <- read.delim(trait_path, header = TRUE, sep = " ")

df <- trait %>% full_join(gene_intactness, by = "species")
#binary trait plots

plot <- ggtree(tree, layout="circular") %<+% df[, c("species", "pheno", gene_name)]
plot <- plot + geom_tile(
    data = plot$data[1:length(tree$tip.label), ],
    aes(x = x, y = y, fill = pheno, width = 6),
    inherit.aes = FALSE,
    color = "transparent",
  ) +
  scale_fill_gradient(
    low = "tomato",
    high = "green3"
  )  +
  ggnewscale::new_scale_fill() +
  geom_tile(
    data = plot$data[1:length(tree$tip.label), ],
    aes(x = x+8, y = y, fill = .data[[gene_name]], width = 6),
    inherit.aes = FALSE,
    color = "transparent"
  ) +
  scale_fill_gradient(
    low = "yellow",
    high = "black"
  )  + 
  geom_tiplab(size = 1.5, offset = 12, show.legend = FALSE) +
  ggtitle(paste(gene_name, trait_data, species))

plot


# png(here(paste0(gene_name, "_diel_plot_labelled.png")), width = 15, height = 15, units = "cm", res = 225)
# plot
# dev.off()

# pdf(here(paste0(gene_name, "_binary_diel_plot_labelled.pdf")), width = 15, height = 15)
# plot
# dev.off()


# Section 5: Plot specific genes ------------------------------------------

i = "CEBPG"
gene_intactness <- (gene_data  %>% dplyr::filter(element == i) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") %>% 
                      dplyr::rename(!!i := 2, species = 1) %>% dplyr::filter(species != "element"))

df_diel_gene <- merge(gene_intactness, df_diel, by = "species")


df_diel_gene %>%
  ggplot(., aes(x = crepuscular, y = as.numeric(CEBPG))) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  labs(title = i, y = "%intact", x = "") +
  theme_minimal() +
  geom_text_repel(aes(label = ifelse(CEBPG <= 0.6, paste(as.character(Order), as.character(species)), ""), colour = diel)) +
  scale_colour_manual(values = custom.colours) +
  theme(legend.position = "none")
  

# Section 6: Plot all clock genes across orders ---------------------------

gene_list <- c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "ARNTL", "CSNK1D", "CSNK1E", "NPAS2", "NR1D1")

gene_list <- c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "CSNK1D", "CSNK1E", "NPAS2", "NR1D1")

gene_intactness <- gene_data  %>% filter(element %in% gene_list) %>% t() %>% as.data.frame() %>% rownames_to_column(var = "a") 
colnames(gene_intactness) <- c("species", gene_intactness[1, 2:ncol(gene_intactness)])
df_diel_gene <- merge(gene_intactness, df_diel, by = "species") %>% filter(species != "element")
df_diel_gene <- as.data.frame(df_diel_gene)
df_diel_gene <- as.data.frame(df_diel_gene) %>% filter(!is.na(Order))

df_diel_gene <- pivot_longer(df_diel_gene, cols = 2:ncol(gene_intactness), names_to = "gene_name", values_to = "percent_intactness") %>%
  mutate(percent_intactness = as.numeric(percent_intactness))

df_diel_gene %>%
  filter(gene_name %in% c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "NR1D1")) %>%
  group_by(Order) %>%
  filter(n()>10) %>% 
  ggplot(., aes(x = Order, y = percent_intactness, fill = Order)) + geom_boxplot() +
  geom_jitter(position = position_dodge(width = 0.75), size = 2) +
  #scale_fill_manual(values = c("#dd8ae7", "#EECBAD" ,"#FC8D62", "#66C2A5")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  facet_wrap(~gene_name)


df_diel_gene %>%
  group_by(Order) %>%
  filter(n()>10) %>% 
  ggplot(., aes(x = Order, y = percent_intactness, fill = Order)) + geom_boxplot() +
  geom_jitter(position = position_dodge(width = 0.75), size = 2) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") 


df_diel_gene %>%
  group_by(Order) %>%
  filter(n()>10) %>% 
  group_by(Order, gene_name) %>%
  summarize(sd = sd(percent_intactness, na.rm = TRUE)) %>%
  ggplot(., aes(colour = Order, y = sd, x = gene_name)) + geom_point()


df_diel_gene$cathemeral <- str_replace(df_diel_gene$cathemeral, "non_cathemeral", "0")
df_diel_gene$cathemeral <- str_replace(df_diel_gene$cathemeral, "cathemeral", "1")
df_diel_gene$cathemeral <- as.numeric(df_diel_gene$cathemeral)

df_diel_gene %>% group_by(Order, gene_name) %>% 
  mutate(cathemeral_proprtion = sum(cathemeral)/n(), sd = sd(percent_intactness, na.rm = TRUE)) %>%
  ggplot(., aes(colour = Order, y = sd, x = cathemeral_proprtion)) + geom_point()


# Section 7: Check for species that have low percent intactness  --------

#sequencing gaps could explain the few species that seem to have low percent intactness for many genes (ie Aetelus genus)

#there are 19, 974 genes so any with under 10 000 have either lost or not found half of the genes 
test1 <- as.data.frame(colSums(gene_data[,-1], na.rm = TRUE))
test1$species <- rownames(test1)

test2 <- as.data.frame(colSums(is.na(gene_data[,-1])))
test2$species <- rownames(test2)

overall_intactness <- merge(test1, test2, by = "species") #935 species (and subspecies)
colnames(overall_intactness) <- c("species", "total_intactness", "total_NAs")

overall_intactness <- merge(overall_intactness, df_diel[, c("tips", "Cox_tree_tips")], by.x = "species", by.y = "tips") 

tree <- readRDS(here("maxCladeCred_mammal_tree.rds"))
filter(overall_intactness, !Cox_tree_tips %in% tree$tip.label)

overall_intactness <- filter(overall_intactness, Cox_tree_tips %in% tree$tip.label) #797
tree <- keep.tip(tree, overall_intactness$Cox_tree_tips)

plot <- ggtree(tree, layout="circular") %<+% overall_intactness[, c("Cox_tree_tips", "total_intactness", "total_NAs")]
plot <- plot + geom_tile(data = plot$data[1:length(tree$tip.label), ],
                         aes(x = x, y = y, fill = total_intactness, width = 6), inherit.aes = FALSE, color = "transparent") +
  scale_fill_gradient(low = "tomato", high = "green3")  +
  ggnewscale::new_scale_fill() +
  geom_tile(data = plot$data[1:length(tree$tip.label), ], aes(x = x+8, y = y, fill = total_NAs, width = 6), inherit.aes = FALSE, color = "transparent" ) +
  scale_fill_gradient(high = "yellow", low = "black")  + 
  geom_tiplab(size = 1.5, offset = 12, show.legend = FALSE) +
  ggtitle("mammal intactness vs human reference")

plot

pdf(here("mammal intactness vs human reference.pdf"), width = 15, height = 15)
plot
dev.off()

overall_intactness <- gene_data %>% t() %>% as.data.frame()
colnames(test) <- test[1,]



# Section: Loss status analysis -------------------------------------------

gene_status <- read.delim(here("mammal_matrix_cow_status.tsv"))

#still some species with numbers
test <- apply(gene_status[, -1], 2, function(x) gsub("\\.", "", x))
test <- apply(test[, -1], 2, function(x) gsub("\\d+", "Unknown", x))

gene_status <- as.data.frame(cbind(gene_status[, 1], test)) %>% rename(., element = V1)

df_diel <- readRDS(here("TOGA_species_with_diel_genome_taxonomy_info.rds")) %>% filter(!is.na(diel)) #742 species

#make a version with the diel and taxonomic info

gene_status_wide <- gene_status %>% t() %>% as.data.frame()
colnames(gene_status_wide) <- gene_status_wide[1,]
gene_status_wide <- gene_status_wide[2:nrow(gene_status_wide),]
gene_status_wide$tips <- rownames(gene_status_wide)
gene_status_wide <- merge(df_diel[, c("Cox_tree_tips", "tips", "Order", "Family", "diel")], gene_status_wide, by = "tips", all = TRUE)

#save out
saveRDS(gene_status_wide, here("mammal_matrix_cow_status_wide_diel_taxonomy.rds"))

#look at gene losses in specific orders or families

clocK_gene_list <- c("CLOCK", "PER1", "PER2", "CRY2", "CRY1", "ARNTL", "CSNK1D", "CSNK1E", "NPAS2", "NR1D1") #cow clock genes
visual_gene_list <- c("RHO", "OPN3", "OPN4", "OPN5", "RGR", "RRH") #visual gene list

test <- gene_status_wide %>% filter(Order == "Artiodactyla") %>% 
  select("tips", "diel", "Order", "Family", all_of(clocK_gene_list), all_of(visual_gene_list))

ggplot(test, aes(x = diel, fill = CRY2)) + geom_bar(stat = "count", position = position_dodge())

#check for any other big losses
all_the_same = apply(test, 2, function(x) all(x %in% c("L")))

#all_unknown <- all_the_same[all_the_same == TRUE]

all_the_same <- all_the_same[all_the_same == TRUE]

lost_genes <- test %>% select(tips, names(all_the_same)) #%>% select(-names(all_unknown))

data.frame(genes = names(all_the_same)) %>% write_tsv(., here("diel_gene_lists/cow_reference_cathemeral_losses.tsv"))

#make a list of all the background vs foreground species
foreground <- df_diel %>% filter(diel == "crepuscular" & Order == "Artiodactyla") %>% 
  filter(tips %in% colnames(gene_status)) %>% pull(tips)

background <- df_diel %>% filter(diel != "crepuscular" & Order == "Artiodactyla") %>% 
  filter(tips %in% colnames(gene_status)) %>%  pull(tips)


#filter for genes lost in all foreground species and intact in all the background species
foreground_genes <- gene_status %>% dplyr::select(element, all_of(foreground))
background_genes <- gene_status %>% dplyr::select(element, all_of(background))

#gene should be lost in any foreground species (across all rows) but not lost in all foreground species

all_the_same = apply(foreground_genes, 1, function(x) any(x %in% c("L")))

lost_genes <- foreground_genes[all_the_same,]
 
all_the_same = apply(background_genes, 1, function(x) all(!x %in% c("L")))

present_genes <- background_genes[all_the_same,]

#take the intersection between the two (genes both lost in cathemeral species but not lost in non cathemeral species)
#final_genes <- present_genes %>% filter(element %in% lost_genes$element)
final_genes <- lost_genes %>% filter(element %in% present_genes$element)

#how many are lost
final_long <- final_genes %>% t() %>% as.data.frame()
colnames(final_long) <- final_long[1,]
final_long <- final_long[2:nrow(final_long),]

lost_list <- list()
for(i in colnames(final_long)){
  lost_count <- final_long %>% group_by(.[,i]) %>%
    summarize(count = n())
  lost_count <- lost_count[lost_count$`.[, i]` == "L", "count"]
  lost_list[i] <- lost_count
}

#use to filter the original dataframe
test <- as.data.frame(lost_list) %>% t() %>% as.data.frame() %>% rename(., lost_count = V1)
test$element <- rownames(test)

final_genes <- merge(test, final_genes, by = "element")

#can now filter out by number of losses
final_genes_filtered <- filter(final_genes, lost_count >1)

gene_list <- final_genes_filtered %>% select(element)

#save out for DAVID analysis
write_tsv(gene_list, here("diel_gene_lists/crepuscular_artio_gene_losses_stringent.tsv"))

#gene_status %>% select(element) %>% write_tsv(., here("diel_gene_lists/cow_reference_background_genes.tsv"))

#fast and loose enrichment analysis
# enrichFrame <- enrichGO(gene = gene_list$element,
#                         OrgDb = org.Bt.eg.db,
#                         keyType = "SYMBOL", ont = "ALL",
#                         pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
# 
# barplot(enrichFrame, x = "GeneRatio", color = "p.adjust", title = "Top 15 of GO Enrichment",
#         showCategory = 15, label_format = 80)
# 
# enrichplot::dotplot(enrichFrame, x = "GeneRatio", color = "p.adjust", title = "Top 15 of GO Enrichment",
#                     showCategory = 15, label_format = 80)
# 
