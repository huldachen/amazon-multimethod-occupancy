# Load required libraries
library(tidyverse)   # includes ggplot2, dplyr, tidyr
library(viridis)

# Check if file exists in current directory
if (!file.exists("dna.model.summary.output.csv")) {
  stop("Error: dna.model.summary.output.csv not found in current directory. 
       Please ensure you're running this script from the correct folder or that the model has been run first.")
}

# Read model summary output
summary_df <- read.csv("dna.model.summary.output.csv")

# Extract species list from the model output
species_from_model <- unique(sub("psi_mean\\[(.*)\\]", "\\1", 
                                 summary_df$Parameter[grep("^psi_mean\\[", summary_df$Parameter)]))

# Define trail use (from your DNA data)
trail_use <- data.frame(
  Transect = paste0("T", 1:12),
  Use = c("Low/unused", "Low/unused", "Frequent/Intense", "Low/unused",
          "Low/unused", "Frequent/Intense", "Frequent/Intense", "Low/unused",
          "Low/unused", "Frequent/Intense", "Frequent/Intense", "Low/unused"),
  Castanheiras = c(5, 2, 8, 3, 5, 4, 2, 7, 0, 1, 0, 3)  # From your data
)

# Define species classes and taxonomic groups with cleaned names (DNA data specific)
# Based on typical DNA species detected in tropical forests
species_classes <- data.frame(
  Species = species_from_model,
  Class = rep("Mammalia", length(species_from_model)),  # Most DNA detections are mammals
  TaxonGroup = rep("Mixed", length(species_from_model)),  # Will be updated based on actual species
  stringsAsFactors = FALSE
)

# Create display names function (consistent with encounter plot style)
create_display_name <- function(species_name) {
  # Format species names for better display
  return(species_name)
}

# Add display names to species_classes
species_classes$Display_Name <- sapply(species_classes$Species, create_display_name)

# Color schemes for different classes (consistent with encounter plots)
class_colors <- c("Aves" = "#3498db", "Mammalia" = "#e74c3c", 
                  "Reptilia" = "#2ecc71", "Unknown" = "#95a5a6")

cat("\n=== STARTING DNA PLOT GENERATION ===\n")

# 1. Bar Plot of Transect-Level Species Richness
richness_df <- summary_df %>%
  filter(grepl("^species_richness\\[T", Parameter)) %>%
  mutate(Transect = sub("species_richness\\[(.*)\\]", "\\1", Parameter)) %>%
  left_join(trail_use, by = "Transect") %>%
  mutate(Transect = factor(Transect, levels = paste0("T", 1:12)))

p1 <- ggplot(richness_df, aes(x = Transect, y = Mean, fill = Use)) +
  geom_bar(stat = "identity") +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  geom_text(aes(label = ifelse(is.na(Castanheiras), "?", Castanheiras), 
                y = Quantile_97.5 + 0.5), 
            size = 3.5, hjust = 0.5, color = "black", fontface = "bold") +
  scale_fill_manual(values = c("Frequent/Intense" = "#FFC107", "Low/unused" = "#2196F3")) +
  labs(title = "DNA-based Species Richness per Transect",
       subtitle = sprintf("Total species in model: %d | Frequent use: %.1f±%.1f | Low use: %.1f±%.1f | Castanheira tree counts above bars",
                         length(unique(species_classes$Species)),
                         mean(richness_df$Mean[richness_df$Use == "Frequent/Intense"], na.rm = TRUE),
                         sd(richness_df$Mean[richness_df$Use == "Frequent/Intense"], na.rm = TRUE),
                         mean(richness_df$Mean[richness_df$Use == "Low/unused"], na.rm = TRUE),
                         sd(richness_df$Mean[richness_df$Use == "Low/unused"], na.rm = TRUE)),
       x = "Transect", y = "Mean Species Richness (95% CI)",
       fill = "Trail Use") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("dna.species.richness.transect.bar.png", p1, width = 8, height = 6, dpi = 300)
cat("✓ DNA species richness bar plot saved\n")

# 2. Heatmap of Species Occupancy at TRANSECT Level
psi_df <- summary_df %>%
  filter(grepl("^psi\\[", Parameter)) %>%
  mutate(
    temp = sub("psi\\[", "", Parameter),
    temp = sub("\\]$", "", temp),
    Species = sub(",T[0-9]+", "", temp),
    Transect = sub(".*,(T[0-9]+)", "\\1", temp)
  ) %>%
  left_join(species_classes, by = "Species") %>%
  mutate(Transect = factor(Transect, levels = paste0("T", 1:12)))

# Order species by taxonomic group and mean occupancy
species_order <- species_classes %>%
  arrange(TaxonGroup, Species) %>%
  pull(Species)

# Create display order
display_order <- species_classes %>%
  arrange(TaxonGroup, Species) %>%
  pull(Display_Name)

psi_df <- psi_df %>%
  mutate(Display_Species = factor(Display_Name, levels = display_order))

p2 <- ggplot(psi_df, aes(x = Transect, y = Display_Species, fill = Mean)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma", name = "Occupancy\nProbability", limits = c(0, 1)) +
  theme_minimal() +
  labs(title = "DNA-based Species Occupancy Probabilities Across Transects",
       subtitle = sprintf("Showing %d species from DNA survey data", 
                         length(unique(psi_df$Species))),
       x = "Transect", y = "Species (Grouped by Taxonomic Similarity)") +
  theme(axis.text.y = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("dna.species.occupancy.transect.heatmap.png", p2, width = 10, height = 12, dpi = 300)
cat("✓ DNA species occupancy heatmap saved\n")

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
  labs(title = "DNA-based Species-Specific Occupancy Probabilities",
       x = "Species (Grouped by Taxonomic Similarity)", y = "Occupancy Probability",
       fill = "Class") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
ggsave("dna.species.occupancy.boxplot.png", p3, width = 12, height = 6, dpi = 300)
cat("✓ DNA species occupancy boxplot saved\n")

# 4. Occupancy Intercept Plot (alpha0[species])
alpha0_df <- summary_df %>%
  filter(grepl("^alpha0\\[", Parameter)) %>%
  mutate(Species = sub("alpha0\\[(.*)\\]", "\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  mutate(Species = factor(Species, levels = species_order))

# Add significance testing and display species
alpha0_df <- alpha0_df %>%
  mutate(Significant = ifelse((Quantile_2.5 > 0 & Quantile_97.5 > 0) | (Quantile_2.5 < 0 & Quantile_97.5 < 0), "Yes", "No"),
         Display_Species = factor(Display_Name, levels = display_order[display_order %in% Display_Name]))

p4 <- ggplot(alpha0_df, aes(x = Display_Species, y = Mean, color = Class)) +
  geom_point(size = 3, aes(shape = Significant)) +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  scale_color_manual(values = class_colors, drop = FALSE) +
  scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  coord_flip() +
  theme_minimal() +
  labs(title = "DNA-based Species-Specific Occupancy Intercepts",
       subtitle = "Baseline occupancy probability in logit scale (reference conditions)",
       x = "Species (Grouped by Taxonomic Similarity)",
       y = "Species-specific intercept, alpha0 (95% CI, Logit Scale)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("dna.alpha0.occupancy.intercept.png", p4, width = 8, height = 10, dpi = 300)
cat("✓ DNA alpha0 occupancy intercept plot saved\n")

# 5. Trail Use Effect Plot (alpha1[species])
alpha1_df <- summary_df %>%
  filter(grepl("^alpha1\\[", Parameter)) %>%
  mutate(Species = sub("alpha1\\[(.*)\\]", "\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  mutate(Species = factor(Species, levels = species_order))

# Add significance testing and display species
alpha1_df <- alpha1_df %>%
  mutate(Significant = ifelse((Quantile_2.5 > 0 & Quantile_97.5 > 0) | (Quantile_2.5 < 0 & Quantile_97.5 < 0), "Yes", "No"),
         Display_Species = factor(Display_Name, levels = display_order[display_order %in% Display_Name]))

p5 <- ggplot(alpha1_df, aes(x = Display_Species, y = Mean, color = Class)) +
  geom_point(size = 3, aes(shape = Significant)) +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  scale_color_manual(values = class_colors, drop = FALSE) +
  scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  coord_flip() +
  theme_minimal() +
  labs(title = "DNA-based Effect of Trail Use on Species Occupancy",
       subtitle = "Trail use effect (Frequent/Intense vs Low/unused)",
       x = "Species (Grouped by Taxonomic Similarity)",
       y = "Species-specific effect of the use covariate, alpha1 (95% CI, Logit Scale)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("dna.alpha1.trail.use.effect.png", p5, width = 8, height = 10, dpi = 300)
cat("✓ DNA alpha1 trail use effect plot saved\n")

# 6. Castanheira Density Effect Plot (alpha2[species])
alpha2_df <- summary_df %>%
  filter(grepl("^alpha2\\[", Parameter)) %>%
  mutate(Species = sub("alpha2\\[(.*)\\]", "\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  mutate(Species = factor(Species, levels = species_order))

# Add significance testing and display species
alpha2_df <- alpha2_df %>%
  mutate(Significant = ifelse((Quantile_2.5 > 0 & Quantile_97.5 > 0) | (Quantile_2.5 < 0 & Quantile_97.5 < 0), "Yes", "No"),
         Display_Species = factor(Display_Name, levels = display_order[display_order %in% Display_Name]))

p6 <- ggplot(alpha2_df, aes(x = Display_Species, y = Mean, color = Class)) +
  geom_point(size = 3, aes(shape = Significant)) +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  scale_color_manual(values = class_colors, drop = FALSE) +
  scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  coord_flip() +
  theme_minimal() +
  labs(title = "DNA-based Effect of Castanheira Density on Species Occupancy",
       subtitle = "Castanheira tree density effect on occupancy probability",
       x = "Species (Grouped by Taxonomic Similarity)",
       y = "Species-specific effect of the castanheiras covariate, alpha2 (95% CI, Logit Scale)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("dna.alpha2.castanheira.effect.png", p6, width = 8, height = 10, dpi = 300)
cat("✓ DNA alpha2 castanheira effect plot saved\n")

# 7. Detection Intercept Plot (beta0[species])
beta0_df <- summary_df %>%
  filter(grepl("^beta0\\[", Parameter)) %>%
  mutate(Species = sub("beta0\\[(.*)\\]", "\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  filter(!is.na(Species), !is.na(Class)) %>%
  mutate(Species = factor(Species, levels = species_order))

if (nrow(beta0_df) == 0) {
  cat("Warning: No beta0 parameters found in summary_df or failed to match species. Skipping plot p7.\n")
} else {
  # Add significance testing and display species
  beta0_df <- beta0_df %>%
    mutate(Significant = ifelse((Quantile_2.5 > 0 & Quantile_97.5 > 0) | (Quantile_2.5 < 0 & Quantile_97.5 < 0), "Yes", "No"),
           Display_Species = factor(Display_Name, levels = display_order[display_order %in% Display_Name]))
  
  # Calculate mean detection probability for subtitle
  mean_detection <- round(mean(plogis(beta0_df$Mean), na.rm = TRUE), 3)
  
  p7 <- ggplot(beta0_df, aes(x = Display_Species, y = Mean, color = Class)) +
    geom_point(size = 3, aes(shape = Significant)) +
    geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
    scale_color_manual(values = class_colors, drop = FALSE) +
    scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    coord_flip() +
    theme_minimal() +
    labs(title = "DNA-based Species-Specific Detection Intercepts",
         subtitle = sprintf("Baseline detectability in logit scale (Mean p = %.3f)", mean_detection),
         x = "Species (Grouped by Taxonomic Similarity)",
         y = "Species-specific detection intercept, beta0 (95% CI, Logit Scale)",
         color = "Class", shape = "Significant") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("dna.beta0.detection.intercept.png", p7, width = 8, height = 10, dpi = 300)
  cat("✓ DNA beta0 detection intercept plot saved\n")
}

# 8. Write Model Results Summary to Text File
sink("dna.model.results.summary.txt")

cat("================================================================================\n")
cat("  MULTI-SPECIES OCCUPANCY MODEL - DNA ENVIRONMENTAL ANALYSIS RESULTS\n")
cat("================================================================================\n\n")

# Calculate taxonomic breakdown
total_species <- length(species_from_model)
taxonomic_summary <- species_classes %>%
  group_by(Class) %>%
  summarise(count = n()) %>%
  arrange(desc(count))

cat("DATA EXTRACTION SUMMARY\n")
cat("-----------------------\n")
cat(sprintf("Total species/taxa extracted from model: %d\n\n", total_species))

cat("Taxonomic breakdown:\n")
for (i in seq_len(nrow(taxonomic_summary))) {
  cat(sprintf("  %s: %d species\n", taxonomic_summary$Class[i], taxonomic_summary$count[i]))
}

# Check for species requiring verification
unknown_species <- species_classes$Species[species_classes$TaxonGroup == "Mixed" | species_classes$Class == "Unknown"]
if (length(unknown_species) > 0) {
  cat("\nSpecies requiring taxonomic verification:\n")
  for (species in unknown_species) {
    cat(sprintf("  - %s\n", species))
  }
}

cat("\n\nMODEL CONFIGURATION\n")
cat("-------------------\n")
cat("Sampling design: Environmental DNA (eDNA) metabarcoding\n")
cat("Spatial structure: 12 transects (T1-T12) with up to 3 sampling points each\n")
cat("Replication: Up to 4 technical replicates per sampling point\n")
cat("Detection occasions: Binary presence/absence per replicate\n")
cat("Covariates:\n")
cat("  - Trail use: Binary (Frequent/Intense vs Low/unused)\n")
cat("  - Castanheira density: Continuous count per transect\n")
cat("  - Detection probability: Species-specific intercepts\n\n")

# Calculate key findings
mean_richness <- mean(richness_df$Mean, na.rm = TRUE)
sd_richness <- sd(richness_df$Mean, na.rm = TRUE)

# Significance calculations
if (nrow(alpha0_df) > 0) {
  sig_alpha0 <- sum(alpha0_df$Significant == "Yes", na.rm = TRUE)
  pos_alpha0 <- sum(alpha0_df$Mean > 0 & alpha0_df$Significant == "Yes", na.rm = TRUE)
  neg_alpha0 <- sum(alpha0_df$Mean < 0 & alpha0_df$Significant == "Yes", na.rm = TRUE)
} else {
  sig_alpha0 <- pos_alpha0 <- neg_alpha0 <- 0
}

if (nrow(alpha1_df) > 0) {
  sig_alpha1 <- sum(alpha1_df$Significant == "Yes", na.rm = TRUE)
  pos_alpha1 <- sum(alpha1_df$Mean > 0 & alpha1_df$Significant == "Yes", na.rm = TRUE)
  neg_alpha1 <- sum(alpha1_df$Mean < 0 & alpha1_df$Significant == "Yes", na.rm = TRUE)
} else {
  sig_alpha1 <- pos_alpha1 <- neg_alpha1 <- 0
}

if (nrow(alpha2_df) > 0) {
  sig_alpha2 <- sum(alpha2_df$Significant == "Yes", na.rm = TRUE)
  pos_alpha2 <- sum(alpha2_df$Mean > 0 & alpha2_df$Significant == "Yes", na.rm = TRUE)
  neg_alpha2 <- sum(alpha2_df$Mean < 0 & alpha2_df$Significant == "Yes", na.rm = TRUE)
} else {
  sig_alpha2 <- pos_alpha2 <- neg_alpha2 <- 0
}

if (nrow(beta0_df) > 0) {
  sig_beta0 <- sum(beta0_df$Significant == "Yes", na.rm = TRUE)
  high_detect <- sum(plogis(beta0_df$Mean) > 0.5 & beta0_df$Significant == "Yes", na.rm = TRUE)
  low_detect <- sum(plogis(beta0_df$Mean) <= 0.5 & beta0_df$Significant == "Yes", na.rm = TRUE)
  mean_detection_prob <- mean(plogis(beta0_df$Mean), na.rm = TRUE)
} else {
  sig_beta0 <- high_detect <- low_detect <- 0
  mean_detection_prob <- NA
}

cat("KEY FINDINGS\n")
cat("------------\n")
cat(sprintf("Mean species richness: %.2f ± %.2f SD\n", mean_richness, sd_richness))
cat(sprintf("Species with significant occupancy intercept: %d/%d (%.1f%%)\n", 
            sig_alpha0, total_species, (sig_alpha0/total_species)*100))
cat(sprintf("  - Positive baseline occupancy: %d species\n", pos_alpha0))
cat(sprintf("  - Negative baseline occupancy: %d species\n", neg_alpha0))
cat(sprintf("Species with significant trail use effect: %d/%d (%.1f%%)\n", 
            sig_alpha1, total_species, (sig_alpha1/total_species)*100))
cat(sprintf("  - Prefer frequent use: %d species\n", pos_alpha1))
cat(sprintf("  - Prefer low/unused: %d species\n", neg_alpha1))
cat(sprintf("Species with significant castanheira effect: %d/%d (%.1f%%)\n", 
            sig_alpha2, total_species, (sig_alpha2/total_species)*100))
cat(sprintf("  - Attracted to trees: %d species\n", pos_alpha2))
cat(sprintf("  - Avoid trees: %d species\n", neg_alpha2))

if (!is.na(mean_detection_prob)) {
  cat(sprintf("Species with significant detection intercept: %d/%d (%.1f%%)\n", 
              sig_beta0, total_species, (sig_beta0/total_species)*100))
  cat(sprintf("  - High detectability (p>0.5): %d species\n", high_detect))
  cat(sprintf("  - Low detectability (p<=0.5): %d species\n", low_detect))
  cat(sprintf("Mean detection probability: %.3f\n", mean_detection_prob))
}

# Species highlights
if (nrow(beta0_df) > 0) {
  # Most detectable species
  most_detectable <- beta0_df %>%
    mutate(detection_prob = plogis(Mean)) %>%
    arrange(desc(detection_prob)) %>%
    head(5)
  
  # Least detectable species
  least_detectable <- beta0_df %>%
    mutate(detection_prob = plogis(Mean)) %>%
    arrange(detection_prob) %>%
    head(5)
  
  cat("\n\nSPECIES HIGHLIGHTS\n")
  cat("------------------\n")
  cat("Most detectable species:\n")
  for (i in seq_len(min(5, nrow(most_detectable)))) {
    species_class_info <- species_classes$Class[species_classes$Species == most_detectable$Species[i]][1]
    if (is.na(species_class_info)) species_class_info <- "Unknown"
    cat(sprintf("  %s (%s): p=%.3f\n", 
                most_detectable$Species[i], 
                species_class_info,
                most_detectable$detection_prob[i]))
  }
  
  cat("\nLeast detectable species:\n")
  for (i in seq_len(min(5, nrow(least_detectable)))) {
    species_class_info <- species_classes$Class[species_classes$Species == least_detectable$Species[i]][1]
    if (is.na(species_class_info)) species_class_info <- "Unknown"
    cat(sprintf("  %s (%s): p=%.3f\n", 
                least_detectable$Species[i], 
                species_class_info,
                least_detectable$detection_prob[i]))
  }
}

# Most widespread species
top_species <- psi_df %>%
  group_by(Species) %>%
  summarise(Mean_Occ = mean(Mean, na.rm = TRUE)) %>%
  arrange(desc(Mean_Occ)) %>%
  head(5)

cat("\nMost widespread species (highest occupancy):\n")
for (i in seq_len(nrow(top_species))) {
  species_class_info <- species_classes$Class[species_classes$Species == top_species$Species[i]][1]
  if (is.na(species_class_info)) species_class_info <- "Unknown"
  cat(sprintf("  %s (%s): occupancy=%.3f\n", 
              top_species$Species[i], 
              species_class_info,
              top_species$Mean_Occ[i]))
}

# Rarest species
rare_species <- psi_df %>%
  group_by(Species) %>%
  summarise(Mean_Occ = mean(Mean, na.rm = TRUE)) %>%
  arrange(Mean_Occ) %>%
  head(5)

cat("\nRarest species (lowest occupancy):\n")
for (i in seq_len(nrow(rare_species))) {
  species_class_info <- species_classes$Class[species_classes$Species == rare_species$Species[i]][1]
  if (is.na(species_class_info)) species_class_info <- "Unknown"
  cat(sprintf("  %s (%s): occupancy=%.3f\n", 
              rare_species$Species[i], 
              species_class_info,
              rare_species$Mean_Occ[i]))
}

cat("\n\nTRANSECT-LEVEL RESULTS\n")
cat("----------------------\n")
# Richness by trail use
frequent_transects <- richness_df[richness_df$Use == "Frequent/Intense", ]
low_transects <- richness_df[richness_df$Use == "Low/unused", ]

cat(sprintf("Frequent/Intense use transects (n=%d): %.2f ± %.2f mean species richness\n", 
            nrow(frequent_transects), 
            mean(frequent_transects$Mean, na.rm = TRUE),
            sd(frequent_transects$Mean, na.rm = TRUE)))
cat(sprintf("Low/unused transects (n=%d): %.2f ± %.2f mean species richness\n", 
            nrow(low_transects), 
            mean(low_transects$Mean, na.rm = TRUE),
            sd(low_transects$Mean, na.rm = TRUE)))

# Highest and lowest richness transects
highest_richness <- richness_df[which.max(richness_df$Mean), ]
lowest_richness <- richness_df[which.min(richness_df$Mean), ]

cat(sprintf("\nHighest richness: %s (%.2f species, %s, %d castanheiras)\n", 
            highest_richness$Transect, highest_richness$Mean, 
            highest_richness$Use, highest_richness$Castanheiras))
cat(sprintf("Lowest richness: %s (%.2f species, %s, %d castanheiras)\n", 
            lowest_richness$Transect, lowest_richness$Mean, 
            lowest_richness$Use, lowest_richness$Castanheiras))

cat("\n\nCONSERVATION IMPLICATIONS\n")
cat("-------------------------\n")
cat("- Biodiversity hotspots: Transects with highest species richness should be prioritized\n")
cat("- Trail management: Balance between accessibility and species conservation needs\n")
cat("- Habitat enhancement: Consider castanheira tree planting in low-richness areas\n")
cat("- Monitoring protocols: Focus on species with intermediate detection probabilities\n")
cat("- Taxonomic verification: Confirm identity of species flagged as requiring verification\n")
cat("- eDNA methodology: Optimize sampling design based on detection probability patterns\n")

sink()
cat("DNA model results summary saved to dna.model.results.summary.txt\n")
cat("\n=== DNA PLOT GENERATION COMPLETED SUCCESSFULLY ===\n")
cat("All plots have been saved to the current directory.\n")

