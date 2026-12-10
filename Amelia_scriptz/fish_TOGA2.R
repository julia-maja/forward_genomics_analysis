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

setwd(here())

# Section 1: input and compare species --------------------------------------

fish_list <- readRDS(here("TOGA2_fish.rds")) #166 fish

fish_diel <- readRDS(here("trait_data_fish_expanded.RDS")) #6793 species
fish_diel <- fish_diel %>% select(-c(diel1, diel2, species, crepuscular))
fish_diel <- fish_diel %>%  
  mutate(crepuscular = case_when(diel %in% c("cathemeral/crepuscular", "nocturnal/crepuscular", "diurnal/crepuscular") ~ "crepuscular",
                                 diel %in% c("cathemeral", "diurnal", "nocturnal") ~ "non_crepuscular"),
         diurnal = case_when(diel %in% c("diurnal", "diurnal/crepuscular") ~ "diurnal",
                             !diel %in% c("diurnal", "diurnal/crepuscular") ~ "non_diurnal"),
         nocturnal = case_when(diel %in% c("nocturnal", "nocturnal/crepuscular") ~ "nocturnal",
                               !diel %in% c("nocturnal", "nocturnal/crepuscular") ~ "non_nocturnal"),
         cathemeral = case_when(diel %in% c("cathemeral", "cathemeral/crepuscular") ~ "cathemeral",
                                !diel %in% c("cathemeral", "cathemeral/crepuscular") ~ "non_cathemeral")
  )

write.csv(fish_diel, here("corhmm_input/fish_binary_activity_patterns_full.csv"))

missing_fish <- fish_list[!fish_list %in% fish_diel$tips] #45 species, I'll have to check these

#how many of our fish are in their list? 121
fish_diel <- filter(fish_diel, tips %in% fish_list)


#save for corhmm input
write.csv(fish_diel, here("corhmm_input/fish_binary_activity_patterns_TOGA2.csv"))


# Section: Plot trees -----------------------------------------------------

#plot them on the tree
trpy_n <- readRDS(here("tr_tree_calibrated_fish.rds"))
nrow(filter(fish_diel, species %in% trpy_n$tip.label))


fish_diel <- filter(fish_diel, tips %in% trpy_n$tip.label) # in fish tree
trpy_n <- keep.tip(trpy_n, fish_diel$tips)

ggtree(trpy_n, layout = "circular") + geom_tiplab(size = 2)

custom.colours <- c("#dd8ae7", "#EECBAD" ,"#FC8D62", "#FFEC10", "#66C2A5", "palegreen")

fish_tree <- ggtree(trpy_n, layout = "circular")
fish_tree <- fish_tree %<+% fish_diel[, c("tips", "diel")]
fish_tree <- fish_tree + 
  geom_tiplab(size = 3, offset = 3) + 
  geom_tile(data = fish_tree$data[1:length(trpy_n$tip.label),], aes(x=x + 1, y=y, fill = diel, width = 4), inherit.aes = FALSE, colour = "transparent") +
  scale_fill_manual(values = custom.colours)

fish_tree
  
#gains and losses of an activity pattern
activity_pattern <- "crepuscular"

fish_tree <- ggtree(trpy_n, layout = "circular")
fish_tree <- fish_tree %<+% fish_diel[, c("tips", activity_pattern)]
fish_tree <- fish_tree + 
  geom_tile(data = fish_tree$data[1:length(trpy_n$tip.label),], 
            aes(x=x + 1, y=y, fill = crepuscular, width = 4), 
            inherit.aes = FALSE, colour = "transparent")  +
  scale_fill_manual(values = c("#EECBAD", "black")) + theme(legend.position = "none")

fish_tree


# Binary trait state modelling results --------------------------------------------

#select file

#all species
model_results_crep <- readRDS(here("fish_crep_all_species_ER_ARD_models_2026-10-05_.rds"))
model_results_di <- readRDS(here("fish_di_all_species_ER_ARD_models_2026-10-05_.rds"))
model_results_noc <- readRDS(here("fish_noc_all_species_ER_ARD_models_2026-10-05_.rds"))
model_results_cath <- readRDS(here("fish_cath_all_species_ER_ARD_models_2026-10-05_.rds"))

#TOGA2 species
model_results_crep <- readRDS(here("fish_crep_TOGA2_species_ER_ARD_models_2026-10-16_.rds")) 
model_results_di <- readRDS(here("fish_di_TOGA2_species_ER_ARD_models_2026-10-16_.rds")) 
model_results_noc <- readRDS(here("fish_noc_TOGA2_species_ER_ARD_models_2026-10-16_.rds")) 
model_results_cath <- readRDS(here("fish_cath_TOGA2_species_ER_ARD_models_2026-10-16_.rds")) 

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
          
#ARD is the most likely model for all diel patterns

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
  ancestral_plot_binary <- ggtree(phylo_tree, layout = "circular", linewidth = 1.5) %<+% lik.anc + aes(color = present) + 
    geom_tippoint(aes(color = present), shape = 16, size = 1.5) +
    scale_colour_gradient(low = "black", high = colour) + 
    annotate("text", x = 1, y = 1, label =  
               paste0("Root =", round(root.state$present,3), " present,", "\n ", round(root.state$absent,3), " absent"), vjust = 7.5)
  
  
  return(ancestral_plot_binary)
  
}

crep_plot <- plotReconstruction("crep", "ARD")
di_plot <- plotReconstruction("di", "ARD")
noc_plot <- plotReconstruction("noc", "ARD")
cath_plot <- plotReconstruction("cath", "ARD")

png(here("anc_recon_fish_all_sps_binary_diel_ARD.png"), units = "cm", width = 30, height = 30, res = 900)
(crep_plot + di_plot)/
  (noc_plot + cath_plot)
dev.off()

crep_plot <- plotReconstruction("crep", "ER")
di_plot <- plotReconstruction("di", "ER")
noc_plot <- plotReconstruction("noc", "ER")
cath_plot <- plotReconstruction("cath", "ER")

png(here("reconstruction_plots/anc_recon_fish_all_sps_binary_diel_ER.png"), units = "cm", width = 30, height = 30, res = 900)
(crep_plot + di_plot)/
  (noc_plot + cath_plot)
dev.off()



# Section: Forward genomics results ---------------------------------------

SV_genes <- read.table(here("output/SV/myOutput_with_FDR.txt"))
colnames(SV_genes) <- SV_genes[1,]
SV_genes <- SV_genes[2:nrow(SV_genes),]

