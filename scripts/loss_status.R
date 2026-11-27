
tree <- read.tree("/Users/juliamaja/Desktop/forward_genomics_analysis/input/sv.1/tree.nwk")

species_names <- as.vector(tree$tip.label)
species_names <- species_names[!species_names %in% "Gasterosteus_aculeatus"]


SV_data_avg <- read.csv("/Users/juliamaja/Desktop/SV/SV_data_avg.csv")
df <- SV_data_avg %>% filter(tips %in% species_names) %>% select(tips, Order)

subset <- df %>% filter(  #Order == "Cichliformes" | 
                          Order == "Cyprinodontiformes" | 
                          Order == "Beloniformes" |
                          #Order == "Anabantiformes" |
                          Order == "Perciformes"
                        )
subset <- subset$tips

loss_file_path <- file.path(
  "/Users/juliamaja/Downloads",
  paste0(species_names, "_loss_summary.tsv")
)

data_frames <- list()

for (i in seq_along(species_names)) {
  data_frames[[species_names[i]]] <- read.delim(loss_file_path[i])
}

# data_frames <- data_frames[names(data_frames) %in% subset]

pheno_file <- "/Users/juliamaja/Desktop/forward_genomics_analysis/input/sv.1/SV_phenotypes.txt" 
foreground_species <- (read.delim(pheno_file, sep = "")
                       %>% filter(pheno == 0)
                       %>% dplyr::select(species)
                       # %>% filter(species %in% subset) ########## turn this off for all species
                       %>% unlist()
                       %>% as.vector
)
background_species <- (read.delim(pheno_file, sep = "")
                       %>% filter(pheno == 1)
                       %>% dplyr::select(species)
                       # %>% filter(species %in% subset) ########## turn this off for all species
                       %>% unlist()
                       %>% as.vector
)
background_species <- background_species[!background_species %in% "Gasterosteus_aculeatus"]




foreground_losses <- Reduce(
  intersect,
  lapply(foreground_species, function(sp) {
    data_frames[[sp]] %>%
      filter(status == "L") %>%
      pull(entry)
  })
)

background_intact <- Reduce(
  intersect,
  lapply(background_species, function(sp) {
    data_frames[[sp]] %>%
      filter(status == "FI"
  | status == "I"
  | status == "PI"
  | status == "UL"
  | status == "M"
  | status == "PG"
  #| status == "L"
            ) %>%
      pull(entry)
  })
)

intersect(foreground_losses, background_intact)

background_losses <- Reduce(
  intersect,
  lapply(background_species, function(sp) {
    data_frames[[sp]] %>%
      filter(status == "L") %>%
      pull(entry)
  })
)


fg_specific_losses <- foreground_losses[!foreground_losses %in% intersect(foreground_losses, background_losses)]

fg_all <- Reduce(intersect, lapply(foreground_species, function(sp) {
  data_frames[[sp]] %>% pull(entry)
}))

fg_L <- Reduce(intersect, lapply(foreground_species, function(sp) {
  data_frames[[sp]] %>%
    filter(status == "L") %>%
    pull(entry)
}))

fg_not_L <- Reduce(intersect, lapply(foreground_species, function(sp) {
  data_frames[[sp]] %>%
    filter(status != "L") %>%
    pull(entry)
}))

# Entries missing from both subsets
missing_entries <- setdiff(fg_all, union(fg_L, fg_not_L))

length(missing_entries)

data_frames %>%
  bind_rows(.id = "species") %>%
  filter(entry %in% head(missing_entries, 10)) %>%
  select(species, entry, status) %>%
  arrange(entry, species)

