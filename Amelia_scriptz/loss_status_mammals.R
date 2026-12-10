
TOGA_species <- read_delim("C:\\Users\\ameli\\Downloads\\assemblies_and_species.tsv")
TOGA_species <- TOGA_species %>% select(- c("Assembly submission date", "Assembly submitter organization"))
TOGA_species <- TOGA_species %>% separate(`Taxonomic Lineage`, into = c("Class"), sep = ";", remove = FALSE)

#filter for only mammals
df <- TOGA_species %>% filter(Class == "Mammalia") %>% arrange(`Directory Name`)
species_names <- as.vector(df$`Directory Name`)
species_names <- species_names[!species_names %in% c("Bos_taurus__cattle__HLbosTau10__GCF_002263795.3", "Suncus_etruscus__White-toothed_pygmy_shrew__HLsunEtr2",
                                                     "Hipposideros_abae__Aba_roundleaf_bat__HLhipAba1A__GCA_985612475.1", "Eonycteris_spelaea__lesser_dawn_bat__HLeonSpe2A", 
                                                     "Bos_taurus__cattle__bosTau9__GCF_002263795.1", "Hipposideros_jonesi__Joness_roundleaf_bat__HLhipJon1A__GCA_985610605.1",
                                                     "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf1A__GCA_985611765.1", "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf2A__GCA_985608535.1")]

# species_names <- species_names[!species_names %in% c("Eonycteris_spelaea__lesser_dawn_bat__HLeonSpe2A", "Hipposideros_jonesi__Joness_roundleaf_bat__HLhipJon1A__GCA_985610605.1")]
# species_names <- c(species_names, "Eonycteris_spelaea__lesser_dawn_bat__HLeonSpe2B__GCA_062009626.1", "Eonycteris_spelaea__lesser_dawn_bat__HLeonSpe2B__GCA_062009622.1", "Hipposideros_abae__Aba_roundleaf_bat__HLhipAba1A__GCA_985612475.2", "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf1A__GCA_985611765.3", 
#                    "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf1A__GCA_985611765.2", "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf1A__GCA_988272275.2", "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf2A__GCA_985608535.3", "Hipposideros_jonesi__Joness_roundleaf_bat__HLhipJon1A__GCA_985610605.2", 
#                    "Hipposideros_jonesi__Joness_roundleaf_bat__HLhipJon1B__GCA_988273205.2")

species_names <- c(species_names, "Suncus_etruscus__White-toothed_pygmy_shrew__HLsunEtr2__GCA_061549455.1", "Hipposideros_abae__Aba_roundleaf_bat__HLhipAba1A__GCA_985612475.2",  
                   "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf1A__GCA_985611765.3", "Eonycteris_spelaea__lesser_dawn_bat__HLeonSpe2A__GCA_062009622.1", "Eonycteris_spelaea__lesser_dawn_bat__HLeonSpe2B__GCA_062009626.1",
                   "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf2B__GCA_988273165.2", 
                   "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf1B__GCA_988272275.2", 
                   "Hipposideros_caffer__Sundevalls_roundleaf_bat__HLhipCaf2A__GCA_985608535.3", "Hipposideros_jonesi__Joness_roundleaf_bat__HLhipJon1A__GCA_985610605.3", "Hipposideros_jonesi__Joness_roundleaf_bat__HLhipJon1B__GCA_988273205.2")

#species_names <- species_names[1100:1175]

loss_file_path <- file.path(
  #"/Users/ameli/Documents/cow_reference_loss_summary/",
  "/Users/ameli/Documents/TOGA2_mammal_human_ref/",
  paste0(species_names, "/loss_summary.tsv"))

data_frames <- list()

for (i in seq_along(species_names)) {
  data_frames[[species_names[i]]] <- read.delim(loss_file_path[i])
}

subset <- data_frames[601:700]
test <- do.call(rbind, subset)
test <- test %>% select(entry, status)
test$species <- rownames(test)
test <- separate(test, col = "entry", into = c("element1", "element", "element2"), sep = "#")

test1 <- test %>% pivot_wider(names_from = "species", values_from = "status")
saveRDS(test, here("loss_summary_601_700.RDS"))



# # data_frames <- data_frames[names(data_frames) %in% subset]
# 
# pheno_file <- "/Users/juliamaja/Desktop/forward_genomics_analysis/input/sv.1/SV_phenotypes.txt" 
# foreground_species <- (read.delim(pheno_file, sep = "")
#                        %>% filter(pheno == 0)
#                        %>% dplyr::select(species)
#                        # %>% filter(species %in% subset) ########## turn this off for all species
#                        %>% unlist()
#                        %>% as.vector
# )
# background_species <- (read.delim(pheno_file, sep = "")
#                        %>% filter(pheno == 1)
#                        %>% dplyr::select(species)
#                        # %>% filter(species %in% subset) ########## turn this off for all species
#                        %>% unlist()
#                        %>% as.vector
# )
# 
# 
# foreground_losses <- Reduce(
#   intersect,
#   lapply(foreground_species, function(sp) {
#     data_frames[[sp]] %>%
#       filter(status == "L") %>%
#       pull(entry)
#   })
# )
# 
# background_intact <- Reduce(
#   intersect,
#   lapply(background_species, function(sp) {
#     data_frames[[sp]] %>%
#       filter(status == "FI"
#   | status == "I"
#   | status == "PI"
#   | status == "UL"
#   | status == "M"
#   | status == "PG"
#   #| status == "L"
#             ) %>%
#       pull(entry)
#   })
# )
# 
# intersect(foreground_losses, background_intact)
# 
# background_losses <- Reduce(
#   intersect,
#   lapply(background_species, function(sp) {
#     data_frames[[sp]] %>%
#       filter(status == "L") %>%
#       pull(entry)
#   })
# )
# 
# 
# fg_specific_losses <- foreground_losses[!foreground_losses %in% intersect(foreground_losses, background_losses)]
# 
# fg_all <- Reduce(intersect, lapply(foreground_species, function(sp) {
#   data_frames[[sp]] %>% pull(entry)
# }))
# 
# fg_L <- Reduce(intersect, lapply(foreground_species, function(sp) {
#   data_frames[[sp]] %>%
#     filter(status == "L") %>%
#     pull(entry)
# }))
# 
# fg_not_L <- Reduce(intersect, lapply(foreground_species, function(sp) {
#   data_frames[[sp]] %>%
#     filter(status != "L") %>%
#     pull(entry)
# }))
# 
# # Entries missing from both subsets
# missing_entries <- setdiff(fg_all, union(fg_L, fg_not_L))
# 
# length(missing_entries)
# 
# data_frames %>%
#   bind_rows(.id = "species") %>%
#   filter(entry %in% head(missing_entries, 10)) %>%
#   select(species, entry, status) %>%
#   arrange(entry, species)
# 
