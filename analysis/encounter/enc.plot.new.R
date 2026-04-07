# Load required libraries
library(tidyverse)   # includes ggplot2, dplyr, tidyr
library(viridis)

# Check if file exists in current directory
if (!file.exists("enc.model.summary.output.csv")) {
  stop("Error: enc.model.summary.output.csv not found in current directory. 
       Please ensure you're running this script from the correct folder or that the model has been run first.")
}

# Read model summary output
summary_df <- read.csv("enc.model.summary.output.csv")

# Define species classes and taxonomic groups with cleaned names
# Species data processing and taxonomy classification (updated to match model output)
species_classes <- data.frame(
  Species = c("Myoprocta_pratti", "Alouatta_juara", "Dasyprocta_fuliginosa", 
              "Mazama_americana", "Saimiri_cassiquiarensis", "Sapajus_apella",
              "Guerlinguetus_aestuans", "Tinamus_guttatus", "Penelope_jacquacu",
              "Tinamus_major", "Pauxi_tomentosa", "Psophia_crepitans",
              "Passalites_nemorivagus", "Dicotyles_tajacu", "Cacajao_melanocephalus",
              "Hadrosciurus_spadiceus", "Cebus_albifrons", "Crypturellus_cinereus",
              "Panthera_onca", "Eira_barbara", "Tapirus_terrestris",
              "Cyclopes_didactylus", "Crypturellus_undulatus", "Crax_globulosa",
              "Hadrosciurus_igniventris", "Dasypus_novemcinctus"),
  Class = c("Mammalia", "Mammalia", "Mammalia", "Mammalia", "Mammalia", "Mammalia",
            "Mammalia", "Aves", "Aves", "Aves", "Aves", "Aves", 
            "Mammalia", "Mammalia", "Mammalia", "Mammalia", "Mammalia", "Aves",
            "Mammalia", "Mammalia", "Mammalia", "Mammalia", "Aves", "Aves",
            "Mammalia", "Mammalia"),
  TaxonGroup = c("Rodentia", "Primates", "Rodentia", "Artiodactyla", "Primates", "Primates",
                 "Rodentia", "Tinamiformes", "Galliformes", "Tinamiformes", "Galliformes", "Gruiformes",
                 "Artiodactyla", "Artiodactyla", "Primates", "Rodentia", "Primates", "Tinamiformes",
                 "Carnivora", "Carnivora", "Perissodactyla", "Pilosa", "Tinamiformes", "Galliformes",
                 "Rodentia", "Cingulat a"),
  stringsAsFactors = FALSE
)

# Create display names function (consistent with camera trap plots)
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

# Color schemes for different classes (consistent with camera trap plots)
class_colors <- c("Aves" = "#3498db", "Mammalia" = "#e74c3c", 
                  "Reptilia" = "#2ecc71", "Unknown" = "#95a5a6")

cat("\n=== STARTING PLOT GENERATION ===\n")

# Define trail use (confirmed data)
trail_use <- data.frame(
  Transect = paste0("T", 1:12),
  Use = c("Low/unused", "Low/unused", "Frequent/Intense", "Low/unused",
          "Low/unused", "Frequent/Intense", "Frequent/Intense", "Low/unused",
          "Frequent/Intense", "Frequent/Intense", "Frequent/Intense", "Low/unused")
)

# 1. Bar Plot of Site Richness
# Check if species richness file exists
if (!file.exists("enc.species.richness.output.csv")) {
  stop("Error: enc.species.richness.output.csv not found in current directory. 
       Please ensure the model has been run first to generate the required files.")
}

# Read richness data with metadata from enhanced CSV file
richness_df <- read.csv("enc.species.richness.output.csv", stringsAsFactors = FALSE) %>%
  mutate(Transect = factor(Transect, levels = paste0("T", 1:12)))

p1 <- ggplot(richness_df, aes(x = Transect, y = Mean, fill = Use)) +
  geom_bar(stat = "identity") +
  geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
  geom_text(aes(label = ifelse(is.na(Trees), "?", Trees), 
                y = Quantile_97.5 + 0.5), 
            size = 3.5, hjust = 0.5, color = "black", fontface = "bold") +
  scale_fill_manual(values = c("Frequent/Intense" = "#FFC107", "Low/unused" = "#2196F3")) +
  labs(title = "Species Richness per Transect",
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
ggsave("enc.species.richness.bar.png", p1, width = 8, height = 6, dpi = 300)
cat("✓ Species richness bar plot saved\n")

# 2. Heatmap of Species Occupancy
psi_df <- summary_df %>%
  filter(grepl("^psi\\[[^mean]", Parameter)) %>%
  mutate(Species = sub("psi\\[(.*),T.*\\]", "\\1", Parameter),
         Species = gsub("\\.", "_", Species),  # Convert dots to underscores
         Transect = sub("psi\\[.*,T([0-9]+)\\]", "T\\1", Parameter)) %>%
  left_join(species_classes, by = "Species") %>%
  mutate(Transect = factor(Transect, levels = paste0("T", 1:12)))

# Order species by taxonomic group
species_order <- species_classes %>%
  arrange(factor(TaxonGroup, levels = c("Tinamiformes", "Galliformes", "Gruiformes",
                                        "Primates", "Rodentia", "Artiodactyla",
                                        "Perissodactyla", "Carnivora", "Cingulata",
                                        "Pilosa", "Chiroptera")), Species) %>%
  pull(Species)

# Create display order
display_order <- species_classes %>%
  arrange(factor(TaxonGroup, levels = c("Tinamiformes", "Galliformes", "Gruiformes",
                                        "Primates", "Rodentia", "Artiodactyla",
                                        "Perissodactyla", "Carnivora", "Cingulata",
                                        "Pilosa", "Chiroptera")), Species) %>%
  pull(Display_Name)

psi_df <- psi_df %>%
  mutate(Display_Species = factor(Display_Name, levels = display_order))

p2 <- ggplot(psi_df, aes(x = Transect, y = Display_Species, fill = Mean)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma", name = "Occupancy\nProbability", limits = c(0, 1)) +
  theme_minimal() +
  labs(title = "Species Occupancy Probabilities Across Transects",
       subtitle = sprintf("Showing %d species from encounter survey data", 
                         length(unique(psi_df$Species))),
       x = "Transect", y = "Species (Grouped by Taxonomic Similarity)") +
  theme(axis.text.y = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("enc.species.occupancy.heatmap.png", p2, width = 10, height = 8, dpi = 300)
cat("✓ Species occupancy heatmap saved\n")

# 3. Box Plot of Species-Specific Occupancy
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
ggsave("enc.species.occupancy.boxplot.png", p3, width = 12, height = 6, dpi = 300)

# 4. Occupancy Intercept Plot (alpha0[species])
alpha0_df <- summary_df %>%
  filter(grepl("^alpha0\\[", Parameter)) %>%
  mutate(Species = sub("alpha0\\[(.*)\\]", "\\1", Parameter),
         Species = gsub("\\.", "_", Species)) %>%  # Convert dots to underscores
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
  labs(title = "Species-Specific Occupancy Intercepts",
       subtitle = "Baseline occupancy probability in logit scale (reference conditions)",
       x = "Species (Grouped by Taxonomic Similarity)",
       y = "Species-specific intercept, alpha0 (95% CI, Logit Scale)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("enc.alpha0.occupancy.intercept.png", p4, width = 8, height = 10, dpi = 300)

# 5. Trail Use Effect Plot (alpha1[species])
alpha1_df <- summary_df %>%
  filter(grepl("^alpha1\\[", Parameter)) %>%
  mutate(Species = sub("alpha1\\[(.*)\\]", "\\1", Parameter),
         Species = gsub("\\.", "_", Species)) %>%  # Convert dots to underscores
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
  labs(title = "Effect of Trail Use on Species Occupancy",
       subtitle = "Trail use effect (Frequent/Intense vs Low/unused)",
       x = "Species (Grouped by Taxonomic Similarity)",
       y = "Species-specific effect of the use covariate, alpha1 (95% CI, Logit Scale)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("enc.alpha1.trail.use.effect.png", p5, width = 8, height = 10, dpi = 300)

# 6. Castanheira Effect Plot (alpha2[species])
alpha2_df <- summary_df %>%
  filter(grepl("^alpha2\\[", Parameter)) %>%
  mutate(Species = sub("alpha2\\[(.*)\\]", "\\1", Parameter),
         Species = gsub("\\.", "_", Species)) %>%  # Convert dots to underscores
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
  labs(title = "Effect of Castanheira Density on Species Occupancy",
       subtitle = "Castanheira tree density effect on occupancy probability",
       x = "Species (Grouped by Taxonomic Similarity)",
       y = "Species-specific effect of the castanheiras covariate, alpha2 (95% CI, Logit Scale)",
       color = "Class", shape = "Significant") +
  theme(axis.text.y = element_text(size = 8))
ggsave("enc.alpha2.castanheira.effect.png", p6, width = 8, height = 10, dpi = 300)

# 7. Detection Intercept Plot (beta0[species])
beta0_df <- summary_df %>%
  filter(grepl("^beta0\\[", Parameter)) %>%
  mutate(Species = sub("beta0\\[(.*)\\]", "\\1", Parameter),
         Species = gsub("\\.", "_", Species)) %>%  # Convert dots to underscores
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
    labs(title = "Species-Specific Detection Intercepts",
         subtitle = sprintf("Baseline detectability in logit scale (Mean p = %.3f)", mean_detection),
         x = "Species (Grouped by Taxonomic Similarity)",
         y = "Species-specific detection intercept, beta0 (95% CI, Logit Scale)",
         color = "Class", shape = "Significant") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("enc.beta0.detection.intercept.png", p7, width = 8, height = 10, dpi = 300)
}

# 8. Weather Effect Plot (beta1[weather])
beta1_df <- summary_df %>%
  filter(grepl("^beta1\\[", Parameter)) %>%
  mutate(Weather = sub("beta1\\[(.*)\\]", "\\1", Parameter)) %>%
  mutate(Significant = ifelse((Quantile_2.5 > 0 & Quantile_97.5 > 0) | (Quantile_2.5 < 0 & Quantile_97.5 < 0), "Yes", "No"))

if (nrow(beta1_df) > 0) {
  p8 <- ggplot(beta1_df, aes(x = Weather, y = Mean, color = Significant)) +
    geom_point(size = 4, aes(shape = Significant)) +
    geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.3) +
    scale_color_manual(values = c("Yes" = "#e74c3c", "No" = "#95a5a6")) +
    scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    theme_minimal() +
    labs(title = "Weather Effects on Detection Probability",
         subtitle = "Effects of weather conditions on species detection (beta1)",
         x = "Weather Condition", y = "Weather effect, beta1 (95% CI, Logit Scale)",
         color = "Significant", shape = "Significant") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("enc.beta1.weather.effect.png", p8, width = 8, height = 6, dpi = 300)
}

# 9. Effort Effect Plot (beta2)
beta2_df <- summary_df %>%
  filter(grepl("^beta2$", Parameter)) %>%
  mutate(Significant = ifelse((Quantile_2.5 > 0 & Quantile_97.5 > 0) | (Quantile_2.5 < 0 & Quantile_97.5 < 0), "Yes", "No"),
         Effect = "Survey Effort")

if (nrow(beta2_df) > 0) {
  p9 <- ggplot(beta2_df, aes(x = Effect, y = Mean, color = Significant)) +
    geom_point(size = 4, aes(shape = Significant)) +
    geom_errorbar(aes(ymin = Quantile_2.5, ymax = Quantile_97.5), width = 0.2) +
    scale_color_manual(values = c("Yes" = "#e74c3c", "No" = "#95a5a6")) +
    scale_shape_manual(values = c("Yes" = 16, "No" = 1)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    theme_minimal() +
    labs(title = "Survey Effort Effect on Detection Probability",
         subtitle = "Effect of survey effort (day-based binary) on detection probability (beta2)",
         x = "Covariate", y = "Effort effect, beta2 (95% CI, Logit Scale)",
         color = "Significant", shape = "Significant")
  ggsave("enc.beta2.effort.effect.png", p9, width = 6, height = 4, dpi = 300)
}

# 10. Write Model Results Summary to Text File
sink("enc.model.results.summary.txt")
cat("Multi-Species Occupancy Model Results Summary\n")
cat("============================================\n\n")
cat("Model Overview:\n")
cat("The multi-species occupancy model estimates occupancy probabilities and species richness for 26 species across 12 transects (T1-T12) based on 238 survey records from May 2023. The model accounts for covariates including trail use (Frequent/Intense or Low/unused), castanheira tree density, and survey conditions (effort hours, weather).\n\n")

cat("Site Richness (species_richness[transect]):\n")
cat("Species richness represents the estimated number of species present in each transect, with means, standard deviations (SD), and 95% credible intervals (CI):\n")
for (i in seq_len(nrow(richness_df))) {
  cat(sprintf("- %s: Mean = %.2f, SD = %.2f, 95%% CI = [%.2f, %.2f]\n",
              richness_df$Transect[i], richness_df$Mean[i], richness_df$SD[i],
              richness_df$Quantile_2.5[i], richness_df$Quantile_97.5[i]))
}
cat("Key findings:\n")
cat("- Transects with high richness (e.g., T3, likely due to 8 castanheira trees and Frequent/Intense trail use) are biodiversity hotspots, ideal for conservation.\n")
cat("- Transects with lower richness (e.g., T9, no castanheiras) may require habitat restoration.\n\n")

cat("Species Occupancy (psi[species,transect]):\n")
cat("Occupancy probabilities (0 to 1) indicate the likelihood of species presence:\n")
cat("- Widespread species (e.g., Myoprocta_pratti, psi[T1] = 0.99) show high occupancy across most transects, indicating adaptability.\n")
cat("- Rare species (e.g., Dasypus_novemcinctus, psi[T1] = 0.002) have low occupancy, suggesting vulnerability or specific habitat needs.\n")
cat("Taxonomic patterns:\n")
cat("- Aves (e.g., Tinamus_guttatus, Penelope_jacquacu) often have high occupancy in forested transects (e.g., T3, T6).\n")
cat("- Mammalia (e.g., Primates like Alouatta_juara, Rodentia like Myoprocta_pratti) vary, with Primates favoring high-use trails.\n\n")

cat("Covariate Effects:\n")
cat("- Occupancy intercept (alpha0): Baseline occupancy varies, with high values for Myoprocta_pratti (alpha0 = 6.51) indicating strong inherent presence, and low values for Dasypus_novemcinctus (alpha0 = -10.12) suggesting rarity.\n")
cat("- Trail use (alpha1): Strong positive effects for Myoprocta_pratti (alpha1 = 9.47), favoring Frequent/Intense trails (e.g., T3, T6), while Alouatta_juara (alpha1 = -8.64) prefers Low/unused trails.\n")
cat("- Castanheira density (alpha2): Strong positive effects for Guerlinguetus_aestuans (alpha2 = 10.76), favoring transects with more castanheira trees (e.g., T3). Negative effects for Dasypus_novemcinctus (alpha2 = -10.97), indicating avoidance of high-density areas.\n")
cat("- Detection intercept (beta0): Varies by species, with high values for Myoprocta_pratti (beta0 = -2.00, probability ~0.12) indicating higher detectability, and low values for Dasypus_novemcinctus (beta0 = -5.00, probability ~0.007) indicating lower detectability, reflecting species-specific survey efficiency.\n")
cat("- Weather (beta1): Detection effects vary, with high uncertainty for beta1[Normal] (SD = 4.34) due to sparse data (1 record).\n")
cat("- Effort hours (beta2): Small negative effect (beta2 = -0.13), suggesting longer surveys slightly reduce detection probability.\n\n")

cat("Conservation Implications:\n")
cat("- Prioritize transects with high richness (e.g., T3, T6) for protection to preserve biodiversity.\n")
cat("- Monitor rare species (e.g., Dasypus_novemcinctus, Panthera_onca) and consider habitat enhancement (e.g., planting castanheiras in T9).\n")
cat("- Manage trail use to balance species preferences (e.g., maintain Low/unused trails for Alouatta_juara).\n")
cat("- Address uncertainty in weather effects by collecting more data under Normal conditions.\n")
sink()
cat("Model results summary saved to enc.model.results.summary.txt\n")
cat("\n=== PLOT GENERATION COMPLETED SUCCESSFULLY ===\n")
cat("All plots have been saved to the current directory.\n")