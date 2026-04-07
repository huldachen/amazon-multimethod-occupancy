# Load required libraries
library(tidyverse)   # includes ggplot2, dplyr, tidyr
library(viridis)

# Note: run this script from the analysis/signals/ directory,
# or set your working directory to the folder containing sig.model.summary.output.csv

# Read model summary output
summary_df <- read.csv("sig.model.summary.output.csv")

# Define species classes and taxonomic groups with cleaned names
# Species data processing and taxonomy classification (updated to match model output)
species_classes <- data.frame(
  Species = c("Alouatta_juara", "Cabassous_unicinctus", "Crypturellus_atrocapillus", 
              "Crypturellus_erythropus", "Crypturellus_undulatus", "Cuniculus_paca",
              "Dasyprocta_fuliginosa", "Dasypus_kappleri", "Dasypus_novemcinctus", 
              "Dicotyles_tajacu", "Felidae_sp", "Guerlinguetus_aestuans",
              "Hydrochoerus_hydrochaeris", "Leopardus_pardalis", "Leopardus_wiedii",
              "Mazama_americana", "Myoprocta_pratti", "Myrmecophaga_tridactyla",
              "Panthera_onca", "Passalites_nemorivagus", "Penelope_jacquacu",
              "Priotontes_maximus", "Psophia_crepitans", "Puma_concolor",
              "Saimiri_cassiquiarensis", "Sapajus_apella", "Tapirus_terrestris",
              "Tayassu_pecari", "Tinamus_guttatus", "Tinamus_major"),
  Class = c("Mammalia", "Mammalia", "Aves", "Aves", "Aves", "Mammalia",
            "Mammalia", "Mammalia", "Mammalia", "Mammalia", "Mammalia", "Mammalia",
            "Mammalia", "Mammalia", "Mammalia", "Mammalia", "Mammalia", "Mammalia",
            "Mammalia", "Mammalia", "Aves", "Mammalia", "Aves", "Mammalia",
            "Mammalia", "Mammalia", "Mammalia", "Mammalia", "Aves", "Aves"),
  TaxonGroup = c("Primates", "Cingulata", "Tinamiformes", "Tinamiformes", "Tinamiformes", "Rodentia",
                 "Rodentia", "Cingulata", "Cingulata", "Artiodactyla", "Carnivora", "Rodentia",
                 "Rodentia", "Carnivora", "Carnivora", "Artiodactyla", "Rodentia", "Pilosa",
                 "Carnivora", "Artiodactyla", "Galliformes", "Cingulata", "Gruiformes", "Carnivora",
                 "Primates", "Primates", "Perissodactyla", "Artiodactyla", "Tinamiformes", "Tinamiformes"),
  stringsAsFactors = FALSE
)

# Create display names function (consistent with signals plots)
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

# Color schemes for different classes (consistent with signals plots)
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
# Read richness data with metadata from enhanced CSV file
richness_df <- read.csv("sig.species.richness.output.csv", stringsAsFactors = FALSE) %>%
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
ggsave("sig.species.richness.bar.png", p1, width = 8, height = 6, dpi = 300)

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
       subtitle = sprintf("Showing %d species from signal survey data", 
                         length(unique(psi_df$Species))),
       x = "Transect", y = "Species (Grouped by Taxonomic Similarity)") +
  theme(axis.text.y = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("sig.species.occupancy.heatmap.png", p2, width = 10, height = 8, dpi = 300)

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
ggsave("sig.species.occupancy.boxplot.png", p3, width = 12, height = 6, dpi = 300)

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
ggsave("sig.alpha0.occupancy.intercept.png", p4, width = 8, height = 10, dpi = 300)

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
ggsave("sig.alpha1.trail.use.effect.png", p5, width = 8, height = 10, dpi = 300)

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
ggsave("sig.alpha2.castanheira.effect.png", p6, width = 8, height = 10, dpi = 300)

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
  ggsave("sig.beta0.detection.intercept.png", p7, width = 8, height = 10, dpi = 300)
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
  ggsave("sig.beta1.weather.effect.png", p8, width = 8, height = 6, dpi = 300)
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
         subtitle = "Effect of survey effort (sampling period-based) on detection probability (beta2)",
         x = "Covariate", y = "Effort effect, beta2 (95% CI, Logit Scale)",
         color = "Significant", shape = "Significant")
  ggsave("sig.beta2.effort.effect.png", p9, width = 6, height = 4, dpi = 300)
}


# 10. Write Model Results Summary to Text File
sink("sig.model.results.summary.txt")
cat("Multi-Species Occupancy Model Results Summary\n")
cat("============================================\n\n")
cat("Model Overview:\n")
cat("The multi-species occupancy model estimates occupancy probabilities and species richness for", length(unique(species_classes$Species)), "species across 12 transects (T1-T12) based on signal survey records from May to October 2023. The model accounts for covariates including trail use (Frequent/Intense or Low/unused), castanheira tree density, and survey conditions (effort hours, weather). Sampling used 10-day maximum gap periods for detection windows.\n\n")

cat("Site Richness (species_richness[transect]):\n")
cat("Species richness represents the estimated number of species present in each transect, with means, standard deviations (SD), and 95% credible intervals (CI):\n")
for (i in seq_len(nrow(richness_df))) {
  cat(sprintf("- %s: Mean = %.2f, SD = %.2f, 95%% CI = [%.2f, %.2f]\n",
              richness_df$Transect[i], richness_df$Mean[i], richness_df$SD[i],
              richness_df$Quantile_2.5[i], richness_df$Quantile_97.5[i]))
}

# Compute key findings dynamically
mean_richness <- mean(richness_df$Mean)
high_richness_transects <- richness_df %>%
  filter(Mean > mean_richness) %>%
  arrange(desc(Mean)) %>%
  pull(Transect)
low_richness_transects <- richness_df %>%
  filter(Mean < mean_richness) %>%
  arrange(Mean) %>%
  pull(Transect)
cat("Key findings:\n")
cat(sprintf("- Transects with high richness (e.g., %s) are biodiversity hotspots, potentially influenced by trail use and castanheira trees.\n", paste(head(high_richness_transects, 4), collapse = ", ")))
cat(sprintf("- Transects with lower richness (e.g., %s) may require further investigation or habitat restoration.\n\n", paste(head(low_richness_transects, 1), collapse = ", ")))

# Species Occupancy
psi_species_avg <- psi_df %>%
  group_by(Species) %>%
  summarise(Avg_Occupancy = mean(Mean), .groups = "drop") %>%
  left_join(species_classes, by = "Species")
widespread_species <- psi_species_avg %>%
  arrange(desc(Avg_Occupancy)) %>%
  head(1) %>%
  pull(Species)
rare_species <- psi_species_avg %>%
  arrange(Avg_Occupancy) %>%
  head(1) %>%
  pull(Species)

# Example specific psi for T1
psi_example_wide <- psi_df %>%
  filter(Species == widespread_species, Transect == "T1") %>%
  pull(Mean)
if(length(psi_example_wide) == 0) psi_example_wide <- 0.00
psi_example_rare <- psi_df %>%
  filter(Species == rare_species, Transect == "T1") %>%
  pull(Mean)
if(length(psi_example_rare) == 0) psi_example_rare <- 0.00

cat("Species Occupancy (psi[species,transect]):\n")
cat("Occupancy probabilities (0 to 1) indicate the likelihood of species presence:\n")
cat(sprintf("- Widespread species (e.g., %s, psi[T1] = %.2f) show high occupancy across most transects, indicating adaptability.\n", widespread_species, psi_example_wide))
cat(sprintf("- Rare species (e.g., %s, psi[T1] = %.2f) have low occupancy, suggesting vulnerability or specific habitat needs.\n", rare_species, psi_example_rare))

# Taxonomic patterns
aves_avg <- psi_species_avg %>%
  filter(Class == "Aves") %>%
  summarise(Avg = mean(Avg_Occupancy, na.rm = TRUE)) %>%
  pull(Avg)
if(length(aves_avg) == 0 || is.na(aves_avg)) aves_avg <- 0.00

mammalia_avg <- psi_species_avg %>%
  filter(Class == "Mammalia") %>%
  summarise(Avg = mean(Avg_Occupancy, na.rm = TRUE)) %>%
  pull(Avg)
if(length(mammalia_avg) == 0 || is.na(mammalia_avg)) mammalia_avg <- 0.00

example_aves <- psi_species_avg %>%
  filter(Class == "Aves") %>%
  arrange(desc(Avg_Occupancy)) %>%
  head(2) %>%
  pull(Species)
example_mammalia <- psi_species_avg %>%
  filter(TaxonGroup %in% c("Primates", "Rodentia")) %>%
  arrange(desc(Avg_Occupancy)) %>%
  head(2) %>%
  pull(Species)

cat("Taxonomic patterns:\n")
cat(sprintf("- Aves (avg occupancy %.2f, e.g., %s) often have varying occupancy across transects.\n", aves_avg, paste(example_aves, collapse = ", ")))
cat(sprintf("- Mammalia (avg occupancy %.2f, e.g., %s) vary, with some species favoring specific trail conditions.\n\n", mammalia_avg, paste(example_mammalia, collapse = ", ")))

# Covariate Effects
alpha0_max <- alpha0_df %>%
  arrange(desc(Mean)) %>%
  head(1)
alpha0_min <- alpha0_df %>%
  arrange(Mean) %>%
  head(1)
alpha1_pos <- alpha1_df %>%
  arrange(desc(Mean)) %>%
  head(1)
alpha1_neg <- alpha1_df %>%
  arrange(Mean) %>%
  head(1)
alpha2_pos <- alpha2_df %>%
  arrange(desc(Mean)) %>%
  head(1)
alpha2_neg <- alpha2_df %>%
  arrange(Mean) %>%
  head(1)

cat("Covariate Effects:\n")
cat(sprintf("- Occupancy intercept (alpha0): Baseline occupancy varies, with high values for %s (alpha0 = %.2f) indicating strong inherent presence, and low values for %s (alpha0 = %.2f) suggesting rarity.\n", alpha0_max$Species, alpha0_max$Mean, alpha0_min$Species, alpha0_min$Mean))
cat(sprintf("- Trail use (alpha1): Strong positive effects for %s (alpha1 = %.2f), favoring Frequent/Intense trails. Negative effects for %s (alpha1 = %.2f) indicate preference for Low/unused trails.\n", alpha1_pos$Species, alpha1_pos$Mean, alpha1_neg$Species, alpha1_neg$Mean))
cat(sprintf("- Castanheira density (alpha2): Strong positive effects for %s (alpha2 = %.2f), favoring transects with more castanheira trees. Negative effects for %s (alpha2 = %.2f), indicating avoidance of high-density areas.\n", alpha2_pos$Species, alpha2_pos$Mean, alpha2_neg$Species, alpha2_neg$Mean))

if (nrow(beta0_df) > 0) {
  beta0_max <- beta0_df %>%
    arrange(desc(Mean)) %>%
    head(1)
  beta0_min <- beta0_df %>%
    arrange(Mean) %>%
    head(1)
  cat(sprintf("- Detection intercept (beta0): Varies by species, with high values for %s (beta0 = %.2f, probability ~%.3f) indicating higher detectability, and low values for %s (beta0 = %.2f, probability ~%.3f) indicating lower detectability.\n", beta0_max$Species, beta0_max$Mean, plogis(beta0_max$Mean), beta0_min$Species, beta0_min$Mean, plogis(beta0_min$Mean)))
}

if (nrow(beta1_df) > 0) {
  cat("- Weather effects (beta1): Detection probability varies with weather conditions based on signal survey methodology.\n")
}

if (nrow(beta2_df) > 0) {
  cat(sprintf("- Survey effort (beta2): Effect of sampling period effort on detection probability (beta2 = %.2f).\n\n", beta2_df$Mean))
}

cat("Conservation Implications:\n")
cat(sprintf("- Prioritize transects with high richness (e.g., %s) for protection to preserve biodiversity.\n", paste(head(high_richness_transects, 3), collapse = ", ")))
cat(sprintf("- Monitor rare species (e.g., %s) and consider habitat enhancement.\n", rare_species))
cat("- Manage trail use to balance species preferences and ecological needs.\n")
cat("- Consider castanheira tree planting in low-density areas to enhance habitat quality.\n")
cat("- Continue signal survey methodology for effective monitoring of cryptic and elusive species.\n")
sink()
cat("Model results summary saved to sig.model.results.summary.txt\n")
  head(1)
alpha1_neg <- alpha1_df %>%
  arrange(Mean) %>%
  head(1)
alpha2_pos <- alpha2_df %>%
  arrange(desc(Mean)) %>%
  head(1)
alpha2_neg <- alpha2_df %>%
  arrange(Mean) %>%
  head(1)

cat("Covariate Effects:\n")
cat(sprintf("- Occupancy intercept (alpha0): Baseline occupancy varies, with high values for %s (alpha0 = %.2f) indicating strong inherent presence, and low values for %s (alpha0 = %.2f) suggesting rarity.\n", alpha0_max$Species, alpha0_max$Mean, alpha0_min$Species, alpha0_min$Mean))
cat(sprintf("- Trail use (alpha1): Strong positive effects for %s (alpha1 = %.2f), favoring Frequent/Intense trails, while %s (alpha1 = %.2f) prefers Low/unused trails.\n", alpha1_pos$Species, alpha1_pos$Mean, alpha1_neg$Species, alpha1_neg$Mean))
cat(sprintf("- Castanheira density (alpha2): Strong positive effects for %s (alpha2 = %.2f), favoring transects with more castanheira trees. Negative effects for %s (alpha2 = %.2f), indicating avoidance of high-density areas.\n", alpha2_pos$Species, alpha2_pos$Mean, alpha2_neg$Species, alpha2_neg$Mean))

# Detection covariates
beta1_sunny <- summary_df %>%
  filter(Parameter == "beta1[Sunny]") %>%
  pull(Mean)
beta1_cloudy <- summary_df %>%
  filter(Parameter == "beta1[Cloudy]") %>%
  pull(Mean)
beta1_sd <- summary_df %>%
  filter(grepl("^beta1", Parameter)) %>%
  summarise(Avg_SD = mean(SD)) %>%
  pull(Avg_SD)
beta2_mean <- summary_df %>%
  filter(Parameter == "beta2") %>%
  pull(Mean)
cat(sprintf("- Weather (beta1): Detection effects for Sunny (beta1 = %.2f) and Cloudy (beta1 = %.2f), with uncertainty (SD ~%.2f).\n", beta1_sunny, beta1_cloudy, beta1_sd))
cat(sprintf("- Effort hours (beta2): Effect (beta2 = %.2f), suggesting impact of survey duration on detection.\n\n", beta2_mean))

# Conservation Implications
cat("Conservation Implications:\n")
cat(sprintf("- Prioritize transects with high richness (e.g., %s) for protection to preserve biodiversity.\n", paste(head(high_richness_transects, 4), collapse = ", ")))
cat(sprintf("- Monitor rare species (e.g., %s) and consider habitat enhancement.\n", rare_species))
cat("- Manage trail use to balance species preferences.\n")
cat("- Collect more data to reduce uncertainty in detection effects.\n")
sink()
cat("Model results summary saved to model_results_summary.txt\n")
