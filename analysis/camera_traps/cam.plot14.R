# Load required libraries
library(tidyverse)   # includes ggplot2, dplyr, tidyr
library(viridis)

# Read model summary output
summary_df <- read.csv("cam.model.summary.output.twoweek.csv")

# Extract all unique species from the model output
extract_species_from_params <- function(df) {
  # Get species from different parameter types
  species_params <- df$Parameter[grepl("^(psi|alpha0|alpha1|alpha2|beta0)\\[", df$Parameter)]
  
  # Extract species names using regex
  species_from_psi <- gsub("psi\\[([^,]+),.*", "\\1", 
                           species_params[grepl("^psi\\[", species_params)])
  species_from_alpha0 <- gsub("alpha0\\[([^]]+)\\]", "\\1", 
                              species_params[grepl("^alpha0\\[", species_params)])
  species_from_alpha1 <- gsub("alpha1\\[([^]]+)\\]", "\\1", 
                              species_params[grepl("^alpha1\\[", species_params)])
  species_from_alpha2 <- gsub("alpha2\\[([^]]+)\\]", "\\1", 
                              species_params[grepl("^alpha2\\[", species_params)])
  species_from_beta0 <- gsub("beta0\\[([^]]+)\\]", "\\1", 
                             species_params[grepl("^beta0\\[", species_params)])
  
  # Combine all species and get unique values
  all_species <- unique(c(species_from_psi, species_from_alpha0, 
                          species_from_alpha1, species_from_alpha2, species_from_beta0))
  
  # Remove any that are actually transect names
  all_species <- all_species[!grepl("^T[0-9]+$", all_species)]
  
  return(all_species)
}

# Get actual species from model
model_species <- extract_species_from_params(summary_df)
cat("\n=== SPECIES FOUND IN MODEL OUTPUT ===\n")
cat(sprintf("Total species/taxa in model: %d\n", length(model_species)))
cat("Species list:\n")
print(sort(model_species))

# Create a taxonomic reference table for known species
taxonomic_reference <- data.frame(
  Species = c(
    # Birds (Aves)
    "Psophia_crepitans", "Geotrygon_montana", "Penelope_jacquacu", 
    "Pauxi_tuberosa", "Tinamus_major", "Nothocrax_urumutum",
    "Urubitinga_urubitinga", "Spizaetus_ornatus", "Daptrius_ater",
    "Turdus_sp_", "Turdus_sp", "Tigrisoma_lineatum",
    # Primates
    "Cebus_albifrons", "Sapajus_apella", "Saimiri_cassiquiarensis",
    # Rodents
    "Cuniculus_paca", "Dasyprocta_fuliginosa", "Guerlinguetus_aestuans",
    "Myoprocta_pratti", "Proechimys_sp_", "Proechimys_sp",
    # Artiodactyls
    "Dicotyles_tajacu", "Mazama_americana", "Passalites_nemorivagus", 
    "Tayassu_pecari",
    # Perissodactyls
    "Tapirus_terrestris",
    # Carnivores
    "Canis_familiaris", "Eira_barbara", "Herpailurus_yagouaroundi", 
    "Leopardus_pardalis", "Leopardus_sp_", "Leopardus_sp", 
    "Leopardus_wiedii", "Panthera_onca", "Puma_concolor", 
    "Speothos_venaticus", "Nasua_nasua", "Procyon_cancrivorus",
    # Xenarthrans (Cingulata)
    "Cabassous_unicinctus", "Dasypus_novemcinctus", "Dasypus_sp_", "Dasypus_sp",
    "Priodontes_maximus",
    # Xenarthrans (Pilosa)
    "Myrmecophaga_tridactyla", "Tamandua_tetradactyla",
    # Marsupials
    "Didelphis_marsupialis", "Metachirus_nudicaudatus", "Philander_opossum",
    # Bats
    "Desmodus_sp_", "Desmodus_sp",
    # Reptiles
    "Ameiva_ameiva", "Salvator_merianae", "Tupinambis_sp",
    # Add common alternative spellings or variations
    "Crypturellus_sp", "Crypturellus_sp_"
  ),
  Class = c(
    rep("Aves", 12),
    rep("Mammalia", 3),  # Primates
    rep("Mammalia", 6),  # Rodents
    rep("Mammalia", 4),  # Artiodactyls
    "Mammalia",          # Perissodactyl
    rep("Mammalia", 12), # Carnivores
    rep("Mammalia", 6),  # Cingulata
    rep("Mammalia", 2),  # Pilosa
    rep("Mammalia", 3),  # Marsupials
    rep("Mammalia", 2),  # Bats
    rep("Reptilia", 3),  # Reptiles
    "Aves"               # Crypturellus
  ),
  TaxonGroup = c(
    "Gruiformes", "Columbiformes", rep("Galliformes", 2), 
    "Tinamiformes", "Cuculiformes", rep("Accipitriformes", 2), 
    "Falconiformes", rep("Passeriformes", 2), "Pelecaniformes",
    rep("Primates", 3),
    rep("Rodentia", 6),
    rep("Artiodactyla", 4),
    "Perissodactyla",
    rep("Carnivora", 12),
    rep("Cingulata", 6),
    rep("Pilosa", 2),
    rep("Didelphimorphia", 3),
    rep("Chiroptera", 2),
    rep("Squamata", 3),
    "Tinamiformes"
  ),
  stringsAsFactors = FALSE
)

# Function to assign taxonomic class based on species name patterns
assign_taxonomic_class <- function(species_name, reference_df) {
  # First check if it's in our reference table
  if (species_name %in% reference_df$Species) {
    ref_row <- reference_df[reference_df$Species == species_name, ][1, ]
    return(list(Class = ref_row$Class, TaxonGroup = ref_row$TaxonGroup))
  }
  
  # Check for class-level identifications (from NI conversions)
  if (species_name %in% c("Mammalia", "Aves", "Reptilia")) {
    return(list(Class = species_name, TaxonGroup = "Class-level ID"))
  }
  
  # Try to infer from genus patterns
  genus <- strsplit(species_name, "_")[[1]][1]
  
  # Common bird genera
  bird_genera <- c("Psophia", "Geotrygon", "Penelope", "Pauxi", "Tinamus", 
                   "Nothocrax", "Urubitinga", "Spizaetus", "Daptrius", 
                   "Turdus", "Tigrisoma", "Crypturellus", "Mitu", "Crax")
  
  # Common mammal genera
  mammal_genera <- c("Cebus", "Sapajus", "Saimiri", "Cuniculus", "Dasyprocta",
                     "Guerlinguetus", "Myoprocta", "Proechimys", "Dicotyles",
                     "Mazama", "Tayassu", "Tapirus", "Canis", "Eira", 
                     "Herpailurus", "Leopardus", "Panthera", "Puma", "Speothos",
                     "Nasua", "Procyon", "Cabassous", "Dasypus", "Priodontes",
                     "Myrmecophaga", "Tamandua", "Didelphis", "Metachirus",
                     "Philander", "Desmodus", "Pecari")
  
  # Common reptile genera
  reptile_genera <- c("Ameiva", "Salvator", "Tupinambis", "Chelonoidis", "Caiman")
  
  if (genus %in% bird_genera) {
    return(list(Class = "Aves", TaxonGroup = "Unknown_Bird"))
  } else if (genus %in% mammal_genera) {
    return(list(Class = "Mammalia", TaxonGroup = "Unknown_Mammal"))
  } else if (genus %in% reptile_genera) {
    return(list(Class = "Reptilia", TaxonGroup = "Unknown_Reptile"))
  } else {
    # Default to Unknown
    return(list(Class = "Unknown", TaxonGroup = "Unknown"))
  }
}

# Create species classification dataframe for all species in model
species_classes <- data.frame(
  Species = model_species,
  stringsAsFactors = FALSE
)

# Assign taxonomic information
taxonomic_info <- lapply(species_classes$Species, 
                         function(x) assign_taxonomic_class(x, taxonomic_reference))

species_classes$Class <- sapply(taxonomic_info, function(x) x$Class)
species_classes$TaxonGroup <- sapply(taxonomic_info, function(x) x$TaxonGroup)

# Create display names that show "(from NI)" for class-level identifications
create_display_name <- function(species_name) {
  # Check if the species name is a taxonomic class (processed from NI)
  if (species_name %in% c("Mammalia", "Aves", "Reptilia")) {
    return(paste0(species_name, " (from NI)"))
  } else {
    return(species_name)
  }
}

# Add display names to species_classes
species_classes$Display_Name <- sapply(species_classes$Species, create_display_name)

# Print classification summary
cat("\n=== TAXONOMIC CLASSIFICATION SUMMARY ===\n")
class_summary <- table(species_classes$Class)
cat("Species by Class:\n")
print(class_summary)

cat("\nSpecies with Unknown classification:\n")
unknown_species <- species_classes$Species[species_classes$Class == "Unknown"]
if (length(unknown_species) > 0) {
  print(unknown_species)
} else {
  cat("None - all species classified!\n")
}

# Check for processed NI cases
ni_processed <- species_classes$Species[species_classes$Species %in% c("Mammalia", "Aves", "Reptilia")]
if (length(ni_processed) > 0) {
  cat("\nClass-level identifications (processed from NI):\n")
  print(ni_processed)
}

# Define trail use (confirmed data)
trail_use <- data.frame(
  Transect = paste0("T", 1:12),
  Use = c("Low/unused", "Low/unused", "Frequent/Intense", "Low/unused",
          "Low/unused", "Frequent/Intense", "Frequent/Intense", "Low/unused",
          "Frequent/Intense", "Frequent/Intense", "Frequent/Intense", "Low/unused")
)

# Extract castanheira tree counts per transect from original data
if (file.exists("May.cameratrap.csv")) {
  cat("Reading castanheira data from May.cameratrap.csv...\n")
  castanheira_data <- read.csv("May.cameratrap.csv", stringsAsFactors = FALSE)
  castanheira_counts <- castanheira_data %>%
    select(transect, number_castanheiras) %>%
    filter(!is.na(number_castanheiras)) %>%
    distinct() %>%
    group_by(transect) %>%
    summarise(Trees = first(number_castanheiras), .groups = 'drop') %>%
    rename(Transect = transect)
  cat("Castanheira counts extracted:\n")
  print(castanheira_counts)
} else {
  cat("May.cameratrap.csv not found, using fallback data...\n")
  # Fallback data if file not found
  castanheira_counts <- data.frame(
    Transect = paste0("T", 1:12),
    Trees = c(5, 2, 8, 3, 1, 1, 1, 4, 4, 2, 3, 1)
  )
}

# Create species order based on taxonomic grouping (using original species names for ordering)
species_order <- species_classes %>%
  arrange(
    factor(Class, levels = c("Aves", "Mammalia", "Reptilia", "Unknown")),
    TaxonGroup, 
    Species
  ) %>%
  pull(Species)

# Create display order (with "(from NI)" labels for plotting)
display_order <- species_classes %>%
  arrange(
    factor(Class, levels = c("Aves", "Mammalia", "Reptilia", "Unknown")),
    TaxonGroup, 
    Species
  ) %>%
  pull(Display_Name)

# Color schemes for different classes
class_colors <- c("Aves" = "#3498db", "Mammalia" = "#e74c3c", 
                  "Reptilia" = "#2ecc71", "Unknown" = "#95a5a6")

cat("\n=== STARTING PLOT GENERATION ===\n")

# 1. Bar Plot of Site Richness
richness_df <- summary_df %>%
  filter(grepl("^species_richness\\[", Parameter)) %>%
  mutate(Transect = sub("species_richness\\[(.*)\\]", "\\1", Parameter)) %>%
  left_join(trail_use, by = "Transect") %>%
  left_join(castanheira_counts, by = "Transect") %>%
  mutate(Transect = factor(Transect, levels = paste0("T", 1:12)))

cat("Richness dataframe with tree counts:\n")
print(richness_df[c("Transect", "Mean", "Trees")])

richness_stats <- richness_df %>%
  group_by(Use) %>%
  summarise(
    mean_richness = mean(Mean, na.rm = TRUE),
    sd_richness = sd(Mean, na.rm = TRUE),
    n = n()
  )

p1 <- ggplot(richness_df, aes(x = Transect, y = Mean, fill = Use)) +
  geom_bar(stat = "identity") +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  geom_text(aes(label = ifelse(is.na(Trees), "?", Trees), 
                y = Quantile_97.5 + 1.5), 
            size = 3.5, hjust = 0.5, color = "black", fontface = "bold") +
  scale_fill_manual(values = c("Frequent/Intense" = "#FFC107", "Low/unused" = "#2196F3")) +
  labs(title = "Species Richness per Transect (2-week sampling periods)",
       subtitle = sprintf("Total species in model: %d | Frequent use: %.1f±%.1f | Low use: %.1f±%.1f | Castanheira tree counts above bars",
                          length(model_species),
                          richness_stats$mean_richness[richness_stats$Use == "Frequent/Intense"],
                          richness_stats$sd_richness[richness_stats$Use == "Frequent/Intense"],
                          richness_stats$mean_richness[richness_stats$Use == "Low/unused"],
                          richness_stats$sd_richness[richness_stats$Use == "Low/unused"]),
       x = "Transect", y = "Mean Species Richness (95% CI)",
       fill = "Trail Use") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("cam.species.richness.bar.png", p1, width = 8, height = 6, dpi = 300)
cat("✓ Species richness bar plot saved\n")

# 2. Heatmap of Species Occupancy
psi_df <- summary_df %>%
  filter(grepl("^psi\\[", Parameter), !grepl("psi_mean", Parameter)) %>%
  mutate(Species = sub("psi\\[([^,]+),.*", "\\1", Parameter),
         Transect = sub("psi\\[.*,(T[0-9]+)\\]", "\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  filter(!is.na(Species)) %>%
  mutate(Transect = factor(Transect, levels = paste0("T", 1:12)),
         Mean = pmin(Mean, 1),  # Cap at 1
         Display_Species = factor(Display_Name, levels = display_order))

p2 <- ggplot(psi_df, aes(x = Transect, y = Display_Species, fill = Mean)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma", name = "Occupancy\nProbability", limits = c(0, 1)) +
  theme_minimal() +
  labs(title = "Species Occupancy Probabilities Across Transects",
       subtitle = sprintf("Showing %d species/taxa from 2-week aggregated data", 
                          length(unique(psi_df$Species))),
       x = "Transect", y = "Species (Ordered by Taxonomic Group)") +
  theme(axis.text.y = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("cam.species.occupancy.heatmap.png", p2, width = 10, height = 8, dpi = 300)
cat("✓ Species occupancy heatmap saved\n")

# 3. Box Plot of Species-Specific Occupancy (Transect Level)
psi_box_df <- psi_df %>%
  filter(!is.na(Species), !is.na(Class)) %>%  # Remove NA entries
  select(Species, Transect, Mean, Class, TaxonGroup) %>%
  rename(Occupancy = Mean)

p3 <- ggplot(psi_box_df, aes(x = Species, y = Occupancy)) +
  geom_boxplot(aes(fill = Class)) +
  scale_fill_manual(values = class_colors, drop = FALSE) +
  scale_x_discrete(limits = species_order) +
  theme_minimal() +
  labs(title = "Species-Specific Occupancy Probabilities",
       x = "Species (Grouped by Taxonomic Similarity)", y = "Occupancy Probability",
       fill = "Class") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
ggsave("cam.species.occupancy.boxplot.png", p3, width = 12, height = 6, dpi = 300)
cat("✓ Species occupancy boxplot saved\n")

# 4. Occupancy Intercept Plot (alpha0) - Using dynamic species list
alpha0_df <- summary_df %>%
  filter(grepl("^alpha0\\[", Parameter)) %>%
  mutate(Species = sub("alpha0\\[([^]]+)\\]", "\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  filter(!is.na(Species)) %>%
  mutate(Display_Species = factor(Display_Name, levels = display_order[display_order %in% Display_Name]))

alpha0_df$Significant <- ifelse((alpha0_df$Quantile_2.5 > 0 | alpha0_df$Quantile_97.5 < 0), "Yes", "No")
n_sig_alpha0 <- sum(alpha0_df$Significant == "Yes")
n_positive_alpha0 <- sum(alpha0_df$Mean > 0 & alpha0_df$Significant == "Yes")
n_negative_alpha0 <- sum(alpha0_df$Mean < 0 & alpha0_df$Significant == "Yes")

p4 <- ggplot(alpha0_df, aes(x = Display_Species, y = Mean, color = Class)) +
  geom_point(size = 3, aes(shape = Significant)) +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  scale_color_manual(values = class_colors, drop = FALSE) +
  scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  coord_flip() +
  theme_minimal() +
  labs(title = sprintf("Occupancy Intercept (%d significant: %d positive, %d negative)",
                       n_sig_alpha0, n_positive_alpha0, n_negative_alpha0),
       subtitle = "Baseline occupancy probability in logit scale (reference conditions)",
       x = "Species", y = "Occupancy intercept α₀ (95% CI)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("cam.alpha0.occupancy.intercept.png", p4, width = 8, height = 10, dpi = 300)
cat("✓ Occupancy intercept plot saved\n")

# 5. Detection Intercept Plot (beta0) - Using dynamic species list
beta0_df <- summary_df %>%
  filter(grepl("^beta0\\[", Parameter)) %>%
  mutate(Species = sub("beta0\\[([^]]+)\\]", "\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  filter(!is.na(Species)) %>%
  mutate(Display_Species = factor(Display_Name, levels = display_order[display_order %in% Display_Name]))

# Calculate detection probabilities and significance
beta0_df$Detection_Prob <- plogis(beta0_df$Mean)
beta0_df$Significant <- ifelse((beta0_df$Quantile_2.5 > 0 | beta0_df$Quantile_97.5 < 0), "Yes", "No")
mean_detection <- mean(beta0_df$Detection_Prob, na.rm = TRUE)
n_sig_beta0 <- sum(beta0_df$Significant == "Yes")
n_positive_beta0 <- sum(beta0_df$Mean > 0 & beta0_df$Significant == "Yes")
n_negative_beta0 <- sum(beta0_df$Mean < 0 & beta0_df$Significant == "Yes")

p5 <- ggplot(beta0_df, aes(x = Display_Species, y = Mean, color = Class)) +
  geom_point(size = 3, aes(shape = Significant)) +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  scale_color_manual(values = class_colors, drop = FALSE) +
  scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  coord_flip() +
  theme_minimal() +
  labs(title = sprintf("Detection Intercept (%d significant: %d positive, %d negative)",
                       n_sig_beta0, n_positive_beta0, n_negative_beta0),
       subtitle = sprintf("Baseline detectability in logit scale (Mean p = %.3f)", mean_detection),
       x = "Species", y = "Detection intercept β₀ (95% CI)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("cam.beta0.detection.intercept.png", p5, width = 8, height = 10, dpi = 300)
cat("✓ Detection intercept plot saved\n")

# 6. Trail Use Effect (alpha1)
alpha1_df <- summary_df %>%
  filter(grepl("^alpha1\\[", Parameter)) %>%
  mutate(Species = sub("alpha1\\[([^]]+)\\]", "\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  filter(!is.na(Species)) %>%
  mutate(Display_Species = factor(Display_Name, levels = display_order[display_order %in% Display_Name]))

alpha1_df$Significant <- ifelse((alpha1_df$Quantile_2.5 > 0 | alpha1_df$Quantile_97.5 < 0), "Yes", "No")
n_sig_alpha1 <- sum(alpha1_df$Significant == "Yes")
n_positive_alpha1 <- sum(alpha1_df$Mean > 0 & alpha1_df$Significant == "Yes")
n_negative_alpha1 <- sum(alpha1_df$Mean < 0 & alpha1_df$Significant == "Yes")

p6 <- ggplot(alpha1_df, aes(x = Display_Species, y = Mean, color = Class)) +
  geom_point(size = 3, aes(shape = Significant)) +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  scale_color_manual(values = class_colors, drop = FALSE) +
  scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  coord_flip() +
  theme_minimal() +
  labs(title = sprintf("Trail Use Effect (%d significant: %d positive, %d negative)",
                       n_sig_alpha1, n_positive_alpha1, n_negative_alpha1),
       subtitle = "Positive = prefers frequent/intense use, Negative = prefers low/unused",
       x = "Species", y = "Trail use effect α₁ (95% CI)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("cam.alpha1.trail.use.effect.png", p6, width = 8, height = 10, dpi = 300)
cat("✓ Trail use effect plot saved\n")

# 7. Castanheira Effect (alpha2)
alpha2_df <- summary_df %>%
  filter(grepl("^alpha2\\[", Parameter)) %>%
  mutate(Species = sub("alpha2\\[([^]]+)\\]", "\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  filter(!is.na(Species)) %>%
  mutate(Display_Species = factor(Display_Name, levels = display_order[display_order %in% Display_Name]))

alpha2_df$Significant <- ifelse((alpha2_df$Quantile_2.5 > 0 | alpha2_df$Quantile_97.5 < 0), "Yes", "No")
n_sig_alpha2 <- sum(alpha2_df$Significant == "Yes")
n_positive_alpha2 <- sum(alpha2_df$Mean > 0 & alpha2_df$Significant == "Yes")
n_negative_alpha2 <- sum(alpha2_df$Mean < 0 & alpha2_df$Significant == "Yes")

p7 <- ggplot(alpha2_df, aes(x = Display_Species, y = Mean, color = Class)) +
  geom_point(size = 3, aes(shape = Significant)) +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  scale_color_manual(values = class_colors, drop = FALSE) +
  scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  coord_flip() +
  theme_minimal() +
  labs(title = sprintf("Castanheira Tree Effect (%d significant: %d positive, %d negative)",
                       n_sig_alpha2, n_positive_alpha2, n_negative_alpha2),
       subtitle = "Positive = attracted to trees, Negative = avoids trees",
       x = "Species", y = "Castanheira effect α₂ (95% CI)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("cam.alpha2.castanheira.effect.png", p7, width = 8, height = 10, dpi = 300)
cat("✓ Castanheira effect plot saved\n")

# Write comprehensive summary
sink("model_results_summary_dynamic.txt")
cat("================================================================================\n")
cat("  MULTI-SPECIES OCCUPANCY MODEL - DYNAMIC ANALYSIS RESULTS\n")
cat("================================================================================\n\n")

cat("DATA EXTRACTION SUMMARY\n")
cat("-----------------------\n")
cat(sprintf("Total species/taxa extracted from model: %d\n", length(model_species)))
cat("\nTaxonomic breakdown:\n")
for(cls in names(class_summary)) {
  cat(sprintf("  %s: %d species\n", cls, class_summary[cls]))
}

if(length(unknown_species) > 0) {
  cat("\nSpecies requiring taxonomic verification:\n")
  for(sp in unknown_species) {
    cat(sprintf("  - %s\n", sp))
  }
}

cat("\n\nMODEL CONFIGURATION\n")
cat("-------------------\n")
cat("Sampling design: 2-week aggregation periods\n")
cat("Effort: Binary (0 = no sampling, 1 = sampling occurred)\n")
cat("Covariates:\n")
cat("  - Trail use: Binary (Frequent/Intense vs Low/unused)\n")
cat("  - Castanheira density: Continuous (standardized)\n")
cat("  - Sampling effort: Binary per 2-week period\n")

cat("\n\nKEY FINDINGS\n")
cat("------------\n")
cat(sprintf("Mean species richness: %.2f ± %.2f SD\n", 
            mean(richness_df$Mean, na.rm = TRUE), sd(richness_df$Mean, na.rm = TRUE)))
cat(sprintf("Species with significant occupancy intercept: %d/%d (%.1f%%)\n",
            n_sig_alpha0, nrow(alpha0_df), 100*n_sig_alpha0/nrow(alpha0_df)))
cat(sprintf("  - Positive baseline occupancy: %d species\n", n_positive_alpha0))
cat(sprintf("  - Negative baseline occupancy: %d species\n", n_negative_alpha0))
cat(sprintf("Species with significant trail use effect: %d/%d (%.1f%%)\n",
            n_sig_alpha1, nrow(alpha1_df), 100*n_sig_alpha1/nrow(alpha1_df)))
cat(sprintf("  - Prefer frequent use: %d species\n", n_positive_alpha1))
cat(sprintf("  - Prefer low/unused: %d species\n", n_negative_alpha1))
cat(sprintf("Species with significant castanheira effect: %d/%d (%.1f%%)\n",
            n_sig_alpha2, nrow(alpha2_df), 100*n_sig_alpha2/nrow(alpha2_df)))
cat(sprintf("  - Attracted to trees: %d species\n", n_positive_alpha2))
cat(sprintf("  - Avoid trees: %d species\n", n_negative_alpha2))
cat(sprintf("Species with significant detection intercept: %d/%d (%.1f%%)\n",
            n_sig_beta0, nrow(beta0_df), 100*n_sig_beta0/nrow(beta0_df)))
cat(sprintf("  - High detectability: %d species\n", n_positive_beta0))
cat(sprintf("  - Low detectability: %d species\n", n_negative_beta0))
cat(sprintf("Mean detection probability: %.3f\n", mean_detection))

cat("\n\nSPECIES HIGHLIGHTS\n")
cat("------------------\n")

# Most detectable species
top_detect <- beta0_df %>% arrange(desc(Detection_Prob)) %>% head(5)
cat("Most detectable species:\n")
for(i in seq_len(nrow(top_detect))) {
  cat(sprintf("  %s (%s): p=%.3f\n", 
              top_detect$Species[i], top_detect$Class[i], top_detect$Detection_Prob[i]))
}

# Least detectable species
low_detect <- beta0_df %>% arrange(Detection_Prob) %>% head(5)
cat("\nLeast detectable species:\n")
for(i in seq_len(nrow(low_detect))) {
  cat(sprintf("  %s (%s): p=%.3f\n", 
              low_detect$Species[i], low_detect$Class[i], low_detect$Detection_Prob[i]))
}

cat("\n================================================================================\n")
cat(sprintf("Analysis completed: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat("================================================================================\n")
sink()

cat("\n=== PLOT GENERATION COMPLETED SUCCESSFULLY ===\n")
cat("All plots have been saved to the current directory.\n")
cat("Summary saved to: model_results_summary_dynamic.txt\n")
cat("\nNote: This analysis dynamically extracted species from your model output,\n")
cat("ensuring all species (including NI→Mammalia conversions) are included.\n")