# Section 0: Load in packages ---------------------------------------------
library(tidyr)
library(dplyr)
library(ggplot2)
library(corHMM)
library(rfishbase)
library(geiger)
library(here)
library(ggtree)
library(RColorBrewer)
library(stringr)
library(kableExtra)
library(webshot)
library(readxl)
library(rstatix)
library(ggpubr)
library(rlang)
library(ggnewscale)
library(patchwork)
library(taxadb)
library(taxize)
library(RColorBrewer)

setwd(here())



# Section: Plot trees -----------------------------------------------------
#plot them on the tree
trpy_n <- readRDS(here("maxCladeCred_mammal_tree.rds"))

mammal_list <- filter(mammal_list, tips %in% trpy_n$tip.label) #737 in mammal tree
trpy_n <- keep.tip(trpy_n, mammal_list$tips)

ggtree(trpy_n, layout = "circular") + geom_tiplab(size = 2)

#plotting with activity patterns as a binary trait
artio_list <- filter(artio_list, tips %in% trpy_n$tip.label) #134 in mammal tree
trpy_n <- keep.tip(trpy_n, artio_list$tips)

#save as newick
write.tree(trpy_n, file = here("134_artios.nwk"))

custom.colours <- c("#dd8ae7", "#EECBAD" ,"#FC8D62", "#FFEC10", "#66C2A5", "palegreen")

artio_tree <- ggtree(trpy_n, layout = "circular")
artio_tree <- artio_tree %<+% artio_list[, c("tips", "Activity_pattern")]
artio_tree <- artio_tree + 
  geom_tiplab(size = 3, offset = 3) + 
  geom_tile(data = artio_tree$data[1:length(trpy_n$tip.label),], aes(x=x + 1, y=y, fill = Activity_pattern, width = 4), inherit.aes = FALSE, colour = "transparent") +
  scale_fill_manual(values = custom.colours)

artio_tree
  
#gains and losses of an activity pattern
activity_pattern <- "diurnal"

artio_tree <- ggtree(trpy_n, layout = "circular")
artio_tree <- artio_tree %<+% artio_list[, c("tips", activity_pattern)]
artio_tree <- artio_tree + 
  geom_tile(data = artio_tree$data[1:length(trpy_n$tip.label),], 
            aes(x=x + 1, y=y, fill = diurnal, width = 4), 
            inherit.aes = FALSE, colour = "transparent")  +
  scale_fill_manual(values = c("#FC8D62", "black")) + theme(legend.position = "none")

artio_tree


# Binary trait state modelling results --------------------------------------------

#artiodactyla all species
model_results_crep <- readRDS(here("artio_crep_all_species_ER_ARD_models_2026-10-05_.rds"))
model_results_di <- readRDS(here("artio_di_all_species_ER_ARD_models_2026-10-05_.rds"))
model_results_noc <- readRDS(here("artio_noc_all_species_ER_ARD_models_2026-10-05_.rds"))
model_results_cath <- readRDS(here("artio_cath_all_species_ER_ARD_models_2026-10-05_.rds"))

#artiodactyla TOGA2
model_results_crep <- readRDS(here("artio_crep_TOGA2_species_ER_ARD_models_2026-10-16_.rds"))
model_results_di <- readRDS(here("artio_di_TOGA2_species_ER_ARD_models_2026-10-16_.rds"))
model_results_noc <- readRDS(here("artio_noc_TOGA2_species_ER_ARD_models_2026-10-16_.rds"))
model_results_cath <- readRDS(here("artio_cath_TOGA2_species_ER_ARD_models_2026-10-16_.rds"))

#mammals plus cetaceans, all species
model_results_crep <- readRDS(here("mammals_plus_cet_crep_all_species_ER_ARD_models_2026-10-12_.rds"))
model_results_di <- readRDS(here("mammals_plus_cet_di_all_species_ER_ARD_models_2026-10-12_.rds"))
model_results_noc <- readRDS(here("mammals_plus_cet_noc_all_species_ER_ARD_models_2026-10-12_.rds"))
model_results_cath <- readRDS(here("mammals_plus_cet_cath_all_species_ER_ARD_models_2026-10-10_.rds"))

#mammals plus cetaceans, TOGA2
model_results_crep <- readRDS(here("mammals_plus_cet_crep_TOGA2_species_ER_ARD_models_2026-10-09_.rds"))
model_results_di <- readRDS(here("mammals_plus_cet_di_TOGA2_species_ER_ARD_models_2026-10-09_.rds"))
model_results_noc <- readRDS(here("mammals_plus_cet_noc_TOGA2_species_ER_ARD_models_2026-10-09_.rds"))
model_results_cath <- readRDS(here("mammals_plus_cet_cath_TOGA2_species_ER_ARD_models_2026-10-09_.rds"))

#mammals minus cetaceans, TOGA2
model_results_crep <- readRDS(here("mammals_minus_cet_crep_TOGA2_species_ER_ARD_models_2026-10-09_.rds"))
model_results_di <- readRDS(here("mammals_minus_cet_di_TOGA2_species_ER_ARD_models_2026-10-09_.rds"))
model_results_noc <- readRDS(here("mammals_minus_cet_noc_TOGA2_species_ER_ARD_models_2026-10-09_.rds"))
model_results_cath <- readRDS(here("mammals_minus_cet_cath_TOGA2_species_ER_ARD_models_2026-10-09_.rds"))

#mammals minus cetaceans, all species
model_results_crep <- readRDS(here("mammals_minus_cet_crep_all_species_ER_ARD_models_2026-10-09_.rds"))
model_results_di <- readRDS(here("mammals_minus_cet_di_all_species_ER_ARD_models_2026-10-10_.rds"))
model_results_noc <- readRDS(here("mammals_minus_cet_noc_all_species_ER_ARD_models_2026-10-10_.rds"))
model_results_cath <- readRDS(here("mammals_minus_cet_cath_all_species_ER_ARD_models_2026-10-10_.rds"))


#function to return the model likelihoods
binary_likelihoods <- function(model_results = model_results_crep) {
  likelihoods <- c(model_results$ER_model$AIC, 
                  model_results$SYM_model$AIC,
                  model_results$ARD_model$AIC)
  names(likelihoods) <- c("ER", "ARD")
  return(likelihoods)
}

model_results <- data.frame(crep = binary_likelihoods(model_results_crep),
                            di = binary_likelihoods(model_results_di),
                            noc = binary_likelihoods(model_results_noc),
                            cath = binary_likelihoods(model_results_cath))
          
#ARD is the most likely model for all except crepuscular

#the nodes are numbered after all the tips, so subtract the total number of tips to get the root

plotReconstruction <- function(diel = "crep", model = "ARD"){
  
  if(diel == "crep" & model == "ARD"){
  model_results <- model_results_crep$ARD
  colour <- "#EECBAD"
  }
  
  if(diel == "di" & model == "ARD"){
    model_results <- model_results_di$ARD
    colour <- "#FC8D62"
  }
  
  if(diel == "noc" & model == "ARD"){
    model_results <- model_results_noc$ARD
    colour <- "#66C2A5"
  }
  
  if(diel == "cath" & model == "ARD"){
    model_results <- model_results_cath$ARD
    colour <- "#dd8ae7"
  }
  
  if(diel == "crep" & model == "ER"){
    model_results <- model_results_crep$ER
    colour <- "#EECBAD"
  }
  
  if(diel == "di" & model == "ER"){
    model_results <- model_results_di$ER
    colour <- "#FC8D62"
  }
  
  if(diel == "noc" & model == "ER"){
    model_results <- model_results_noc$ER
    colour <- "#66C2A5"
  }
  
  if(diel == "cath" & model == "ER"){
    model_results <- model_results_cath$ER
    colour <- "#dd8ae7"
  }
  
  
  lik.anc <- as.data.frame(rbind(model_results$tip.states, model_results$states))
  colnames(lik.anc) <- c("present", "absent")
  phylo_tree <- model_results$phy
  #associate each of these species and their trait states with its node
  lik.anc$node <- c(1:length(phylo_tree$tip.label), (length(phylo_tree$tip.label) + 1):(phylo_tree$Nnode + length(phylo_tree$tip.label)))
  
  #return the state at the root
  root.state <- lik.anc[length(phylo_tree$tip.label) + 1, c("present", "absent")]
  
  #plot the ancestral reconstruction
  ancestral_plot_binary <- ggtree(phylo_tree, layout = "circular", linewidth = 2) %<+% lik.anc + aes(color = present) + 
    geom_tippoint(aes(color = present), shape = 16, size = 1.5) +
    scale_colour_gradient(low = "black", high = colour) + 
    annotate("text", x = 1, y = 1, label =  
               paste0("Root =", round(root.state$present,3), " present,", "\n ", round(root.state$absent,3), " absent"), vjust = 2)
  
  return(ancestral_plot_binary)
  
}

crep_plot <- plotReconstruction("crep", "ARD")
di_plot <- plotReconstruction("di", "ARD")
noc_plot <- plotReconstruction("noc", "ARD")
cath_plot <- plotReconstruction("cath", "ARD")

png(here("anc_recon_mammals_minus_cetaceans_all_species_binary_diel_ARD.png"), units = "cm", width = 30, height = 30, res = 900)
(crep_plot + di_plot)/
  (noc_plot + cath_plot)
dev.off()

crep_plot <- plotReconstruction("crep", "ER")
di_plot <- plotReconstruction("di", "ER")
noc_plot <- plotReconstruction("noc", "ER")
cath_plot <- plotReconstruction("cath", "ER")

png(here("reconstruction_plots/anc_recon_artio_all_sps_binary_diel_ER.png"), units = "cm", width = 30, height = 30, res = 900)
(crep_plot + di_plot)/
  (noc_plot + cath_plot)
dev.off()


# Section: All mammal diel dataset ----------------------------------------
mammal_list1 <- mammal_list[1:400,]
mammal_list2 <- mammal_list[401:924,]

x1 <- synonyms(mammal_list1$Species_name, db="itis", rows = 1) #17 species not found
x2 <- synonyms(mammal_list2$Species_name, db="itis", rows = 1) #28 species not found

mam_synonyms1 <- synonyms_df(x1)
mam_synonyms2 <- synonyms_df(x2)
mam_synonyms <- rbind(mam_synonyms1, mam_synonyms2)

#save out because this loves to crash
saveRDS(mam_synonyms, here("mammal_synonym_list_full.rds"))

#create a separate list of subspecies
#mammal_subspecies_list <- filter(mam_synonyms, )

#create a list of all the synonyms
mam_synonyms$tips <- str_replace(mam_synonyms$syn_name, " ", "_")
mammal_synonym_list <- mam_synonyms %>% pull(tips)

Bennie_mam_data <- read_excel(here("Bennie_diel_activity_data.xlsx"))
colnames(Bennie_mam_data) <- "SpeciesBehaviourReference"
Bennie_mam_data$SpeciesBehaviourReference <- str_replace(string = Bennie_mam_data$SpeciesBehaviourReference, pattern = " ", replacement  = "_")
Bennie_mam_data <- separate(Bennie_mam_data, col = SpeciesBehaviourReference, into = c("tips", "diel", "Reference"), sep = " ")
Bennie_mam_data$diel <- tolower(Bennie_mam_data$diel)
Bennie_mam_data$Species_name <- str_replace(string = Bennie_mam_data$tips, pattern = "_", replacement  = " ")
Bennie_mam_data <- Bennie_mam_data[1:4477, c("tips", "diel", "Species_name") ]
Bennie_mam_data <- filter(Bennie_mam_data, tips %in% c(mammal_list$tips, mammal_synonym_list))

Cox_mam_data <- read_xlsx(here("Cox_diel_activity_data.xlsx"))
Cox_mam_data$tips<- str_replace(string = Cox_mam_data$Binomial_iucn, pattern = " ", replacement  = "_")
Cox_mam_data <- filter(Cox_mam_data, tips %in% c(mammal_list$tips, mammal_synonym_list))

maor_mam_data <- read_excel(here("Maor_diel_activity_data.xlsx"))
maor_mam_data <- maor_mam_data[17:3403, 1:4]
colnames(maor_mam_data) <- c("Order", "Family", "Species", "Maor_activity_pattern")
maor_mam_data$Maor_activity_pattern <- tolower(maor_mam_data$Maor_activity_pattern)
maor_mam_data$tips <- str_replace(maor_mam_data$Species, " ", "_")
maor_mam_data <- maor_mam_data[!duplicated(maor_mam_data$tips),]
maor_mam_data <- filter(maor_mam_data, tips %in% c(mammal_list$tips, mammal_synonym_list))

Baker_mam_data <- read.csv(here("Baker_mam_data.csv"))
Baker_mam_data <- filter(Baker_mam_data, tips %in% c(mammal_list$tips, mammal_synonym_list))

#save out a standard mammal dataframe with synonyms and taxonomy information
mammal_list <- readRDS(here("mammal_TOGA2.rds"))
mammal_synonym_list <- readRDS(here("mammal_synonym_list_full.rds")) 
mammal_synonym_list <- str_replace_all(mammal_synonym_list$syn_name, " ", "_")



# Section: Final mammal diel dataframes -----------------------------------------
mammal_list <- readRDS(here("mammal_TOGA2.rds"))
mammal_synonym_list <- readRDS(here("mammal_synonym_list_full.rds")) 
mammal_synonym_list <- str_replace_all(mammal_synonym_list$syn_name, " ", "_")

Cox_mam_data <- read_xlsx(here("Cox_diel_activity_data.xlsx")) #5103 unique species
Cox_mam_data$tips<- str_replace(string = Cox_mam_data$Binomial_iucn, pattern = " ", replacement  = "_")

Cox_mam_data <- Cox_mam_data %>% dplyr::select(tips, Activity_DD, Order)
colnames(Cox_mam_data) <- c("species", "diel","Order")
Cox_mam_data$diel <- tolower(Cox_mam_data$diel)
#remove one duplicate Leopardus_geoffroyi, nocturnal in both entries
Cox_mam_data <- Cox_mam_data[!duplicated(Cox_mam_data$species), ]

mammal_diel <- read.csv(here("artiodactyla_activity_patterns.csv"))
mammal_diel$Order <- "Artiodactyla"

cetacean_list <- readRDS(here("cetacean_list.rds"))

Cox_mam_data_cet <- rbind(Cox_mam_data, mammal_diel) #5252 sps
Cox_mam_data_cet <- Cox_mam_data_cet %>% filter(Order != "Cetartiodactyla") #5019 sps

#save with binary categorizations for reconstructions
Cox_mam_data_cet <- Cox_mam_data_cet %>%  
  mutate(crepuscular = case_when(diel %in% c("crepuscular", "crepuscular/cathemeral", "nocturnal/crepusclar", "diurnal/crepuscular") ~ "crepuscular",
                                 !diel %in% c("crepuscular", "crepuscular/cathemeral", "nocturnal/crepusclar", "diurnal/crepuscular") ~ "non_crepuscular"),
         diurnal = case_when(diel %in% c("diurnal", "diurnal/crepuscular") ~ "diurnal",
                             !diel %in% c("diurnal", "diurnal/crepuscular") ~ "non_diurnal"),
         nocturnal = case_when(diel %in% c("nocturnal", "nocturnal/crepuscular") ~ "nocturnal",
                               !diel %in% c("nocturnal", "nocturnal/crepuscular") ~ "non_nocturnal"),
         cathemeral = case_when(diel %in% c("cathemeral", "cathemeral/crepuscular") ~ "cathemeral",
                                !diel %in% c("cathemeral", "cathemeral/crepuscular") ~ "non_cathemeral"))

trpy_n <- readRDS(here("maxCladeCred_mammal_tree.rds"))
missing_species <- filter(Cox_mam_data_cet, !species %in% trpy_n$tip.label) #7 missing sps
Cox_mam_data_cet <- filter(Cox_mam_data_cet, species %in% trpy_n$tip.label) #5012 in mammal tree

Cox_mam_data_cet$tips <- Cox_mam_data_cet$species

#save out for corhmm
write.csv(Cox_mam_data_cet, here("corhmm_input/mammal_activity_patterns_with_cetaceans_full.csv"), row.names = FALSE)

#filter for species in TOGA2 output, 727 sps
Cox_mam_data_TOGA2 <- filter(Cox_mam_data_cet, tips %in% c(mammal_list$tips, mammal_synonym_list, mammal_list$Notes))

trpy_n <- keep.tip(trpy_n, Cox_mam_data_TOGA2$species)

#save as newick
write.tree(trpy_n, file = here("727_mammals_with_cetaceans.nwk"))

#save out for corhmm
write.csv(Cox_mam_data_TOGA2, here("corhmm_input/mammal_activity_patterns_with_cetaceans_TOGA2.csv"), row.names = FALSE)

#save out for forwards genomics
saveRDS(Cox_mam_data_TOGA2[, c("diel", "species")], here("mammal_activity_patterns_with_cetaceans.rds"))

Cox_mam_data_artio <- Cox_mam_data_cet %>% filter(!species %in% cetacean_list) #4959 in mammal tree

#save out for corhmm
write.csv(Cox_mam_data_artio, here("corhmm_input/mammal_activity_patterns_no_cetaceans_full.csv"), row.names = FALSE)

#filter for species in TOGA2 output, 674 species
Cox_mam_data_TOGA2 <- filter(Cox_mam_data_artio, tips %in% c(mammal_list$tips, mammal_synonym_list, mammal_list$Notes))

#save out for corhmm
write.csv(Cox_mam_data_TOGA2, here("corhmm_input/mammal_activity_patterns_no_cetaceans_TOGA2.csv"), row.names = FALSE)

trpy_n <- keep.tip(trpy_n, Cox_mam_data_TOGA2$species)

#save as newick
write.tree(trpy_n, file = here("674s_mammals_no_cetaceans.nwk"))

#save out for forwards genomics
saveRDS(Cox_mam_data_TOGA2[, c("diel", "species")], here("mammal_activity_patterns_no_cetaceans.rds"))

# Plot TOGA2 species ------------------------------------------------------

trpy_n <- readRDS(here("maxCladeCred_mammal_tree.rds"))
trait.data <- Cox_mam_data_TOGA2 %>% filter(diel != "na")
trait.data$diel <- str_replace(trait.data$diel, "cathemeral/crepuscular", "crepuscular")
trait.data$diel <- str_replace(trait.data$diel, "diurnal/crepuscular", "crepuscular")
trait.data$diel <- str_replace(trait.data$diel, "nocturnal/crepuscular", "crepuscular")

trait.data <- filter(trait.data, tips %in% trpy_n$tip.label)
trpy_n <- keep.tip(trpy_n, trait.data$tips)

custom.colours <- c("#dd8ae7", "#EECBAD" ,"#FC8D62", "#66C2A5")
#order.colours <- c(brewer.pal(name = "Set1", n = 8), brewer.pal(name = "Set2", n = 8), brewer.pal(name = "Set3", n = 8))
order.colours <- c("red", "violet", "springgreen", "royalblue","dodgerblue", "skyblue", "orange", "brown", "green", "grey", "pink",
                   "navy", "magenta", "darkgreen", "indianred",  "darkmagenta","yellow",  "orangered", "darkolivegreen3", "gold")

#custom.colours <- c("#dd8ae7", "#EECBAD" ,"#FC8D62", "#FFEC10", "#66C2A5", "palegreen", "blue", "lightblue")

findMRCANode2 <- function(phylo = trpy_n, trait.data = trait.data, taxonomic_level_col = 3, taxonomic_level_name = "Artiodactyla"){
  trait.data <- trait.data %>% group_by_at(taxonomic_level_col) %>% filter(n()>1)
  trait.data.filtered <- trait.data[trait.data[,taxonomic_level_col] == taxonomic_level_name, ]
  tip_vector <- as.vector(trait.data.filtered[, "tips"])
  #find the node number of the MRCA of these species
  MRCA_node <- findMRCA(phylo, tip_vector$tips)
  node_df <- data.frame(clade_name = taxonomic_level_name, node_number = MRCA_node)
  return(node_df)
}

nodes_list <- list()
order_list <- trait.data %>% group_by(Order) %>% filter(n()>1) 

for(i in unique(order_list$Order)){
  node_df <- findMRCANode2(phylo = trpy_n, trait.data = trait.data, taxonomic_level_col = 3, taxonomic_level_name = i)
  nodes_list[[i]] <- node_df
  nodes_df <- do.call(rbind, nodes_list)
}

trpy_n <- groupClade(trpy_n, c(nodes_df$node_number))

nodes_left <- nodes_df %>% filter(clade_name %in% c("Rodentia", "Eulipotyphla", "Chiroptera", "Lagomorpha"))
nodes_right <- nodes_df %>% filter(!clade_name %in% c("Rodentia", "Eulipotyphla", "Chiroptera", "Lagomorpha"))

diel.plot <- ggtree(trpy_n, aes(colour = group), layout = "circular", size = 1)
diel.plot <- diel.plot %<+% trait.data[, c("tips", "diel", "Order")]
diel.plot <- diel.plot + 
  #geom_tiplab(size = 2, offset = 3, colour = "black") + 
  geom_tile(data = diel.plot$data[1:length(trpy_n$tip.label),], aes(x=x + 1, y=y, fill = diel, width = 4), inherit.aes = FALSE, colour = "transparent") +
  scale_fill_manual(values = custom.colours) +
  geom_cladelab(node = nodes_left$node_number, label = nodes_left$clade_name, offset = 4, hjust = 1) +
  geom_cladelab(node = nodes_right$node_number, label = nodes_right$clade_name, offset = 4) +
  #scale_colour_viridis_d(option = "turbo") 
  scale_colour_manual(values = c("black", order.colours), label = c("ancestral", unique(order_list$Order))) +
  theme(legend.position = "none")

diel.plot

pdf(here("diel_plots/TOGA_mammal_diel_long.pdf"), width = 20, height = 40)
diel.plot
dev.off()

diel.plot <- ggtree(trpy_n, aes(colour = group), layout = "circular", size = 1) 
diel.plot <- diel.plot %<+% trait.data[, c("tips", "diel", "Order")]
diel.plot <- diel.plot + 
  geom_tile(data = diel.plot$data[1:length(trpy_n$tip.label),], aes(x=x + 10, y=y, fill = diel, width = 10), inherit.aes = FALSE, colour = "transparent") +
  scale_fill_manual(values = custom.colours) +
  geom_cladelab(node = c(126, 468, 663), label = c("Bos taurus", "Homo sapiens", "Elephas maximus"), offset = 15) +
  geom_cladelab(node = c(579), label = c("Mus musculus"), offset = 15, hjust = 1) +
  scale_colour_manual(values = c("black", order.colours), label = NULL) +
  theme(legend.position = "none")
  
diel.plot
               
trait.data %>% 
  filter(diel != "na") %>%
  ggplot(., aes(fill = diel, x = Order)) + geom_histogram(stat = "count")  +
  theme_classic() + scale_fill_viridis_d() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

#diel.plot <- ggtree(trpy_n, layout = "rectangular")
diel.plot <- ggtree(trpy_n, aes(colour = group), layout = "rectangular")
diel.plot <- diel.plot %<+% trait.data[, c("tips", "diel", "Order")]
diel.plot <- diel.plot + 
  #geom_tiplab(size = 1.5, offset = 3, colour = "black") + 
  geom_tile(data = diel.plot$data[1:length(trpy_n$tip.label),], aes(x=x + 1, y=y, fill = diel, width = 4), inherit.aes = FALSE, colour = "transparent") +
  scale_fill_viridis_d()+
  scale_colour_manual(values = c(order.colours, "green"), label = nodes_df$clade_name) +
  geom_cladelab(node = nodes_df$node_number, label = nodes_df$clade_name, offset = 5)

diel.plot

