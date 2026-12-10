# Section 0: Load in packages ---------------------------------------------
library(tidyverse)
#library(geiger)
library(here)
library(ggtree)
library(taxize)
library(RColorBrewer)
library(readxl)

#library(rstatix)
library(ggpubr)
library(ggnewscale)
library(patchwork)
#library(taxadb)

library(RColorBrewer)

setwd(here())


# Section 1: load in TOGA mammal genome and taxonomy data -------------------------------------------------

TOGA_species <- read_delim("C:\\Users\\ameli\\Downloads\\assemblies_and_species.tsv")
TOGA_species <- TOGA_species %>% select(- c("Assembly submission date", "Assembly submitter organization"))
TOGA_species <- TOGA_species %>% separate(`Taxonomic Lineage`, into = c("Class"), sep = ";", remove = FALSE)

#filter for only mammals
TOGA_species <- TOGA_species %>% filter(Class == "Mammalia")

#remove duplicates for now, leaves 924 species (how are there 935 in gene intactness matrix?)
length(unique(TOGA_species$Species))
TOGA_species <- TOGA_species %>% filter(!duplicated(Species))

#list of orders from wikipedia
mammal_orders <- c("Afrosoricida", "Artiodactyla", "Carnivora", "Cetacea", "Chiroptera", "Cingulata", "Dasyuromorphia", "Dermoptera", "Didelphimorphia", 
                   "Diprotodontia", "Eulipotyphla", "Erinaceomorpha", "Hyracoidea", "Lagomorpha", "Macroscelidea", "Microbiotheria", "Monotremata", "Notoryctemorphia", 
                   "Paucituberculata", "Peramelemorphia", "Perissodactyla", "Pholidota", "Pilosa", "Primates", "Proboscidea", "Rodentia", "Scandentia", 
                   "Sirenia", "Soricomorpha", "Tubulidentata")

TOGA_list <- list()
for(i in mammal_orders){
  TOGA_species_i <- TOGA_species %>% mutate(Order = str_extract(`Taxonomic Lineage`, i)) %>% filter(!is.na(Order))
  TOGA_list[[i]] <- TOGA_species_i
  TOGA_species_taxonomy <- do.call(rbind, TOGA_list) #955 species
}

TOGA_species_taxonomy <- TOGA_species_taxonomy %>% filter(!duplicated(Species)) #924 species
length(unique(TOGA_species_taxonomy$Species))

#use taxize to get synonyms
# mammal_synonyms <- synonyms(TOGA_species_taxonomy$Species, db = "itis", rows = 1)
# test <- synonyms_df(mammal_synonyms) %>% select(".id", "syn_name")
# test <- test %>% pivot_wider(., names_from = ".id", values_from = "syn_name") %>% t(.) %>% as.data.frame(.)
# test$Species <- row.names(test)
# test <- unnest_wider(test,V1, names_sep = " ")
# test <- test %>% unite(synonyms, `V1 1`:`V1 44`, sep=", ", na.rm=TRUE)
# saveRDS(test, here("TOGA2_mammal_synonyms.rds"))

mammal_synonyms <- readRDS(here("TOGA2_mammal_synonyms.rds"))
TOGA_species_taxonomy <- merge(TOGA_species_taxonomy, mammal_synonyms, by = "Species", all = TRUE)

#use taxize to get family
# family_info <- tax_name(TOGA_species_taxonomy$Species, get = "family", db = "both", rows = 1)
# saveRDS(family_info, here("TOGA2_family_taxonomy.rds"))
# family_info <- readRDS(here("TOGA2_family_taxonomy.rds")) %>% filter(!duplicated(query)) 
# TOGA_species_taxonomy <- merge(TOGA_species_taxonomy, family_info, by.x = "Species", by.y = "query", all = TRUE)
# mammal_families <- unique(TOGA_species_taxonomy[!is.na(TOGA_species_taxonomy$family), "family"])
# mammal_families <- c(mammal_families, "Talpidae", "Ziphiidae", "Soricidae", "Aotidae", "Solenodontidae", "Myocastoridae", "Hydrochaeridae", "Erinaceidae") #add in missing families
# saveRDS(mammal_families, here("mammal_family_list.rds"))

mammal_families <- readRDS(here("mammal_family_list.rds"))

TOGA_list <- list()
for(i in mammal_families){
  TOGA_species_i <- TOGA_species_taxonomy %>% mutate(family = str_extract(`Taxonomic Lineage`, i)) %>% filter(!is.na(family))
  TOGA_list[[i]] <- TOGA_species_i
  TOGA_species_taxonomy_full <- do.call(rbind, TOGA_list) 
}

TOGA_species_taxonomy <- merge(TOGA_species_taxonomy, TOGA_species_taxonomy_full[, c("Species", "family")], by = "Species", all = TRUE)
length(unique(TOGA_species_taxonomy$Species))

TOGA_species_taxonomy <- TOGA_species_taxonomy %>% select(Species, `Common name`, `Directory Name`, `Other species names`, synonyms, Order, family, `Taxonomic Lineage`, `Source of assembly`, `NCBI assembly status`,
                                                          `contig N50 (bp)`, `scaffold N50 (bp)`, `No. ancestral genes with intact ORF`, `No. ancestral genes with missing sequences`, `No. ancestral genes with inactivating mutations`)

colnames(TOGA_species_taxonomy) <- c("Species", "Common_name", "Directory_name", "Other_species_names", "Synonyms", "Order", "Family", "Taxonomic_lineage", "Assembly_source", "NCBI_assembly_status", "contig_N50_bp", "scaffold_N50_bp", "Total_intact_ORF_ancestral_genes", "Total_ancestral_genes_with_missing_sequences", "Total_ancestral_genes_with_inactivating_mutations")

TOGA_species_taxonomy$tips <- str_replace_all(TOGA_species_taxonomy$Species, " ", "_")
TOGA_species_taxonomy$Synonyms <- str_replace_all(TOGA_species_taxonomy$Synonyms, " ", "_")
TOGA_species_taxonomy$Synonyms <- str_replace_all(TOGA_species_taxonomy$Synonyms, ",_", ", ")
TOGA_species_taxonomy$Other_species_names <- str_replace_all(TOGA_species_taxonomy$Other_species_names, " ", "_")

#check for species in the Cox mammal tree
tree <- readRDS(here("maxCladeCred_mammal_tree.rds"))

TOGA_species_taxonomy <- TOGA_species_taxonomy %>% mutate(Cox_tree_tips = case_when(tips %in% tree$tip.label ~ tips,
                                                                                    Synonyms %in% tree$tip.label ~ Synonyms,
                                                                                    word(Synonyms, sep = ", ") %in% tree$tip.label ~ word(Synonyms, sep = ", "),
                                                                                    word(Synonyms, 2, sep = ", ") %in% tree$tip.label ~ word(Synonyms, 2, sep = ", "),
                                                                                    Other_species_names %in% tree$tip.label ~ Other_species_names,
                                                                                    word(Other_species_names, sep = ",") %in% tree$tip.label ~ word(Other_species_names, sep = ","),
                                                                                    word(Other_species_names, 2, sep = ",") %in% tree$tip.label ~ word(Other_species_names, 2, sep = ","),
                                                                                    word(Other_species_names, 3, sep = ",") %in% tree$tip.label ~ word(Other_species_names, 3, sep = ",")
                                                                                    ))

#subspecies are not in the tree, exclude for now and leave a note
TOGA_species_taxonomy <- TOGA_species_taxonomy %>% mutate(Notes = case_when(str_count(tips, "_") == 2 ~ "Subspecies"))
TOGA_species_taxonomy[TOGA_species_taxonomy$tips %in% c("Bubalus_kerabau", "Cercopithecus_albogularis", "Myotis_pilosatibialis",
                                                        "Tupaia_chinensis", "Prionailurus_iriomotensis", "Equus_przewalskii"), "Notes"] <- "Subspecies"

#note feral horse is in the tree and could be used as a proxy for Equus przewalskii

#manually replace
TOGA_species_taxonomy[TOGA_species_taxonomy$tips == "Tonatia_bakeri", "Cox_tree_tips"] <- "Tonatia_saurophila"
TOGA_species_taxonomy[TOGA_species_taxonomy$tips == "Artibeus_intermedius", "Cox_tree_tips"] <- "Artibeus_lituratus"
TOGA_species_taxonomy[TOGA_species_taxonomy$tips == "Cnephaeus_nilssonii", "Cox_tree_tips"] <- "Eptesicus_nilssonii"
TOGA_species_taxonomy[TOGA_species_taxonomy$tips == "Pteropus_medius", "Cox_tree_tips"] <- "Pteropus_giganteus"
TOGA_species_taxonomy[TOGA_species_taxonomy$tips == "Nannospalax_galili", "Cox_tree_tips"] <- "Spalax_ehrenbergi"
TOGA_species_taxonomy[TOGA_species_taxonomy$tips == "Microtus_obscurus", "Cox_tree_tips"] <- "Microtus_arvalis"
TOGA_species_taxonomy[TOGA_species_taxonomy$tips == "Grammomys_dolichurus", "Cox_tree_tips"] <- "Grammomys_dolichurus"


#domesticated species are not in the tree, exclude for now and leave a note
TOGA_species_taxonomy[TOGA_species_taxonomy$tips %in% c("Bos_frontalis", "Bos_indicus", "Bos_taurus", "Bos_grunniens", "Bos_indicus_x_Bos_taurus", "Bubalus_bubalis", 
                                                        "Camelus_bactrianus", "Capra_hircus", "Lama_glama", "Lama_glama_chaku", "Vicugna_pacos", "Vicugna_pacos_huacaya", 
                                                        "Felis_catus", "Cavia_porcellus", "Equus_caballus", "Equus_asinus", "Ovis_aries"), "Notes"] <- "Domesticated"



#recently described species or potential subspecies
TOGA_species_taxonomy[TOGA_species_taxonomy$tips %in% c("Balaenoptera_ricei", "Giraffa_tippelskirchi", "Platanista_minor", "Holochilus_nanus",
                                                        "Plecturocebus_miltoni", "Neophocaena_sunameri", "Crocidura_gueldenstaedtii", "Hipposideros_pendleburyi",
                                                        "Chiropotes_israelita", "Chiropotes_sagulatus", "Spilogale_interrupta", "Sicista_trizona", "Eumops_nanus",
                                                        "Rhinopoma_cystops", "Rhinolophus_foetidus", "Rhabdomys_dilectus", "Plecturocebus_grovesi", "Glossophaga_mutica",
                                                        "Platyrrhinus_guianensis", "Pithecia_mittermeieri", "Murina_feae", "Miniopterus_fuliginosus", "Eospalax_rufescens",
                                                        "Sturnira_hondurensis", "Sturnira_parvidens"), "Notes"] <- "Recently_described_species"
TOGA_species_taxonomy[TOGA_species_taxonomy$tips %in% c("Microcebus_sp._3_GT-2019"), "Notes"] <- "Unclassified"

#can continue looking for these, appears to be 17 species missing from the Cox mammal tree with unclear reasons
missing_species <- TOGA_species_taxonomy %>% filter(is.na(Cox_tree_tips)) %>% filter(is.na(Notes)) %>% pull(tips)
TOGA_species_taxonomy[TOGA_species_taxonomy$tips %in% missing_species, "Notes"] <- "Missing_from_Cox_tree"

TOGA_species_taxonomy %>% filter(is.na(Cox_tree_tips)) %>% nrow() #127 species

#add in the activity pattern data
Cox_mam_data <- read_xlsx(here("Cox_diel_activity_data.xlsx")) %>% select("Binomial_iucn", "Activity_DD", "Flexible_DD")
Cox_mam_data$Activity_DD <- tolower(Cox_mam_data$Activity_DD)
Cox_mam_data$tips <- str_replace(string = Cox_mam_data$Binomial_iucn, pattern = " ", replacement  = "_")
Cox_mam_data <- Cox_mam_data %>% filter(!duplicated(tips)) %>% select(Activity_DD, Flexible_DD, tips) #Remove Leopardus geoffroyi duplicate (both nocturnal)
colnames(Cox_mam_data) <- c("Cox_diel", "Diel_flexibility", "tips")

TOGA_species <- merge(TOGA_species_taxonomy, Cox_mam_data, by.x = "Cox_tree_tips", by.y = "tips", all.x = TRUE) #234 NA
  
#add in cetaceans
artio_diel <- read.csv(here("artiodactyla_with_sources.csv")) 
artio_diel$tips <- str_replace(string = artio_diel$Species_name, pattern = " ", replacement  = "_")
artio_diel <- artio_diel %>% select(Maximum_crepuscularity_activity_pattern, tips)
colnames(artio_diel) <- c("Artiodactyla_diel", "tips")
missing_artio <- artio_diel %>% filter(!artio_diel$tips %in% TOGA_species$Cox_tree_tips)

TOGA_species <- merge(TOGA_species, artio_diel, by.x = "Cox_tree_tips", by.y = "tips", all.x = TRUE)

TOGA_species$Cox_diel <- na_if(TOGA_species$Cox_diel, "na") # one species
TOGA_species$Diel_flexibility <- na_if(TOGA_species$Diel_flexibility, "NA") # one species
  
TOGA_species <- TOGA_species %>% mutate(diel = case_when(!is.na(Artiodactyla_diel) ~ Artiodactyla_diel,
                                                                                    is.na(Artiodactyla_diel) ~ Cox_diel)) #181 NA

test <- TOGA_species %>% filter(is.na(diel) & !is.na(Cox_tree_tips)) %>% select(tips, Other_species_names, Synonyms, Order, Family) #54 NA species with no notes

#save out the species with the synonyms and taxonomic data
saveRDS(TOGA_species, here("TOGA_species_with_diel_genome_taxonomy_info.rds"))

bats_df <- TOGA_species %>% filter(Order == "Chiroptera")
saveRDS(bats_df, here("bats_df_with_diel_genome_taxonomy_info.rds"))


# Section 2: Genome quality plots -----------------------------------------

#ways to look at genome quality
ggplot(TOGA_species_taxonomy, aes(x = Order, fill = `NCBI assembly status`)) + geom_bar(position = "fill") + theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") 

ggplot(TOGA_species_taxonomy, aes(x = Order, y = log(`contig N50 (bp)`))) + geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(colour = `NCBI assembly status`)) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") 

ggplot(TOGA_species_taxonomy, aes(x = Order, y = log(`scaffold N50 (bp)`))) + geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(colour = `NCBI assembly status`)) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") 

TOGA_species_taxonomy %>% filter(Order == "Artiodactyla") %>%
 ggplot(., aes(x = family, y = log(`contig N50 (bp)`))) + geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(colour = `NCBI assembly status`)) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") 

species <- "mammal_human_ref" # variable
#species <- "mammal"
matrix_path <- file.path(here("input/matrices"),
                         paste0(species, "_matrix", ".tsv"),
                         paste0(species, "_matrix", ".tsv"))

gene_data <- read.delim(matrix_path)

TOGA_species_taxonomy %>% filter(!species %in% colnames(gene_data))
TOGA_species_taxonomy$tips <- str_replace_all(TOGA_species_taxonomy$Species, " ", "_")

test[!colnames(gene_data) %in% TOGA_species_taxonomy$tips] #13 species 

test1 <- as.data.frame(colSums(gene_data[,-1], na.rm = TRUE))
test1$species <- rownames(test1)

test2 <- as.data.frame(colSums(is.na(gene_data[,-1])))
test2$species <- rownames(test2)

overall_intactness <- merge(test1, test2, by = "species") #935 species (and subspecies)
colnames(overall_intactness) <- c("species", "total_intactness", "total_NAs")

TOGA_species <- merge(TOGA_species_taxonomy, overall_intactness, by.x = "tips", by.y = "species") #922 species

ggplot(TOGA_species, aes(x = Order, y = log(total_intactness))) + geom_boxplot(outlier.shape = NA) + 
  geom_jitter(aes(colour = `NCBI assembly status`)) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") 

tree <- readRDS(here("maxCladeCred_mammal_tree.rds"))

#tree$tip.label[!tree$tip.label %in% TOGA_species$tips] # 39 species including humans

missing_species <- filter(TOGA_species, !tips %in% tree$tip.label)
TOGA_species <- filter(TOGA_species, tips %in% tree$tip.label) #
tree <- keep.tip(tree, TOGA_species$tips) #

TOGA_species <- 

plot <- ggtree(tree, layout="circular") %<+% TOGA_species[, c("Species", "total_intactness", "total_NAs", "`NCBI assembly status`", "`scaffold N50 (bp)`", "`contig N50 (bp)`")]
plot <- plot + geom_tile(data = plot$data[1:length(tree$tip.label), ],
                         aes(x = x, y = y, fill = total_intactness, width = 6), inherit.aes = FALSE, color = "transparent") +
  #scale_fill_gradient(low = "tomato", high = "green3")  +
  #ggnewscale::new_scale_fill() +
  geom_tile(data = plot$data[1:length(tree$tip.label), ], aes(x = x+8, y = y, fill = `NCBI assembly status`, width = 6), inherit.aes = FALSE, color = "transparent" ) +
  #scale_fill_gradient(high = "yellow", low = "black")  + 
  geom_tiplab(size = 1.5, offset = 12, show.legend = FALSE) +
  ggtitle("mammal intactness vs human reference")

plot


# Section 2: CORHMM input --------------------------------------

mammal_diel <- read.csv(here("artiodactyla_with_sources.csv"))
mammal_diel <- mammal_diel %>% dplyr::select(-References)
colnames(mammal_diel) <- c("Species_name", "Suborder", "Family", "Activity_pattern", "max_crep")

mammal_diel <- mammal_diel %>%  
  mutate(crepuscular = case_when(max_crep == "crepuscular" ~ "crepuscular",
                                 max_crep != "crepuscular" ~ "non_crepuscular"),
         diurnal = case_when(Activity_pattern %in% c("diurnal", "diurnal/crepuscular") ~ "diurnal",
                             !Activity_pattern %in% c("diurnal", "diurnal/crepuscular") ~ "non_diurnal"),
         nocturnal = case_when(Activity_pattern %in% c("nocturnal", "nocturnal/crepuscular") ~ "nocturnal",
                               !Activity_pattern %in% c("nocturnal", "nocturnal/crepuscular") ~ "non_nocturnal"),
         cathemeral = case_when(Activity_pattern %in% c("cathemeral", "cathemeral/crepuscular") ~ "cathemeral",
                                !Activity_pattern %in% c("cathemeral", "cathemeral/crepuscular") ~ "non_cathemeral")
  )

mammal_diel$tips <- str_replace(mammal_diel$Species, " ", "_")

write.csv(mammal_diel, here("corhmm_input/artiodactyla_binary_activity_patterns_full.csv"), row.names = FALSE)

# Section 3: Binary trait state modelling results --------------------------------------------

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


# Section 4: Forward genomics input ---------------------------------------

mammal_list <- read_excel(here("TOGA2_mammals.xlsx")) %>% as.data.frame(.)

#extract just the species name

mammal_list <- tidyr::separate(mammal_list, col = Species, into = c("tips", "common_name", "extra"), sep = "__") %>%
  dplyr::select(tips, common_name)
mammal_list$Species_name <- str_replace(mammal_list$tips, "_", " ")

#remove duplicates, leaves 924 species
mammal_list <- mammal_list[!duplicated(mammal_list$tips),]


#save for forward genomics input
artio_df <- artio_list %>% select(tips, Activity_pattern)
colnames(artio_df) <- c("species", "diel")

write.csv(artio_df, here("artiodactyla_activity_patterns.csv"), row.names = FALSE)

