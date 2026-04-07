# Load required packages
library(rjags)
library(dplyr)
library(stringr)
library(coda)
library(purrr)

# =============================================================================
# CONFIGURATION
# Path to JAGS model file (relative to this script's location)
JAGS_MODEL_FILE <- "../../models/dna.multi_species_occupancy.jags"

# MCMC parameters — tuned for convergence (Gelman-Rubin R̂ < 1.1).
# Adjust based on your own convergence diagnostics.
N_CHAINS <- 3
N_ADAPT  <- 10000   # Adaptation iterations
N_ITER   <- 60000   # Post-adaptation sampling iterations
THIN     <- 20      # Thinning interval to reduce autocorrelation
# =============================================================================

# Load eDNA data
data <- read.csv("2025.fly.dna.clean.csv", stringsAsFactors = FALSE)

# Ensure transect is character
data$Transect <- as.character(data$Transect)

# Inspect key columns
cat("Number of records per transect:\n")
print(table(data$Transect))
cat("Unique Final_taxa values:\n")
print(unique(data$Final_taxa))
cat("Unique use values:\n")
print(unique(data$use))
cat("Unique Sample values per Transect-Sample_point (should be ~4):\n")
print(data %>% group_by(Transect, Sample_point) %>% summarise(n_samples = n_distinct(Sample), .groups = "drop"))

# BETTER PREPROCESSING - Keep them distinct
data <- data %>%
  mutate(
    number_castanheiras = as.numeric(number_castanheiras),
    use = factor(use, levels = c("Low/unused", "Frequent/Intense")),
    Final_taxa_clean = case_when(
      Final_taxa == "not_sampled" ~ "NOT_SAMPLED",
      Final_taxa == "no_data" ~ "NO_DATA",
      TRUE ~ Final_taxa
    )
  )
species_list <- unique(data$Final_taxa_clean[!data$Final_taxa_clean %in% c("NOT_SAMPLED", "NO_DATA")])
cat("Unique Final_taxa_clean (species only):\n")
print(species_list)

# Define transects
transects <- paste0("T", 1:12)
n_transects <- length(transects)
n_species <- length(species_list)

# Covariates - handle missing transects with defaults
transects_df <- data.frame(Transect = transects) %>%
  left_join(data %>%
              group_by(Transect) %>%
              summarise(use_val = first(use[!is.na(use)]), cast_val = first(number_castanheiras[!is.na(number_castanheiras)]), .groups = "drop"),
            by = "Transect") %>%
  mutate(use_val = if_else(is.na(use_val), factor("Low/unused", levels = levels(data$use)), use_val),
         cast_val = if_else(is.na(cast_val), 0, cast_val)) %>%
  mutate(use_numeric = as.numeric(use_val) - 1, castanheiras = as.numeric(cast_val))

use_numeric <- transects_df$use_numeric
castanheiras <- transects_df$castanheiras
use_numeric <- (use_numeric - mean(use_numeric)) / sd(use_numeric); use_numeric[is.na(use_numeric)] <- 0
castanheiras_std <- (castanheiras - mean(castanheiras)) / sd(castanheiras); castanheiras_std[is.na(castanheiras_std)] <- 0

# Detection history: pack only observed occasions consecutively (no NAs in 1:n_occasions)
max_occasions <- 12
y <- array(NA, dim = c(n_species, n_transects, max_occasions))  # Initialize, but will overwrite with packed
total_records_processed <- 0
n_occasions_vec <- numeric(n_transects)

for (t in 1:n_transects) {
  tran <- transects[t]
  transect_data <- data %>% filter(Transect == tran)
  available_points <- unique(transect_data$Sample_point)
  cat("Processing transect", tran, "with", nrow(transect_data), "records and points:", toString(available_points), "\n")
  
  occasion_counter <- 0
  
  for (k in 1:max_occasions) {
    point_idx <- ceiling(k / 4)
    point <- paste0(tran, "P", point_idx)
    c_num <- ((k - 1) %% 4) + 1
    
    if (!(point %in% available_points)) {
      cat("  Missing point", point, "for", tran, ": Skipping (not sampled)\n")
      next
    }
    
    date_data <- transect_data %>% filter(Sample_point == point, str_detect(Sample, paste0("_C", c_num, "$")))
    
    if (nrow(date_data) > 0) {
      total_records_processed <- total_records_processed + nrow(date_data)
      taxa_values <- unique(date_data$Final_taxa_clean)
      
      if ("NOT_SAMPLED" %in% taxa_values) {
        cat("  Occasion", k, "(", point, "_C", c_num, "): NOT_SAMPLED -> Skipping\n")
        next
      } else if (all(taxa_values %in% c("NO_DATA", NA_character_))) {
        occasion_counter <- occasion_counter + 1
        y[, t, occasion_counter] <- 0
        cat("  Occasion", k, "(", point, "_C", c_num, "): NO_DATA -> 0 (packed at", occasion_counter, ")\n")
      } else {
        occasion_counter <- occasion_counter + 1
        for (i in 1:n_species) {
          y[i, t, occasion_counter] <- as.integer(any(date_data$Final_taxa_clean == species_list[i], na.rm = TRUE))
        }
        cat("  Occasion", k, "(", point, "_C", c_num, "): Normal detections (packed at", occasion_counter, ")\n")
      }
    } else {
      cat("  Occasion", k, "(", point, "_C", c_num, "): No records -> Skipping\n")
      next
    }
  }
  
  n_occasions_vec[t] <- occasion_counter
  cat("Effective n_occasions for", tran, ":", n_occasions_vec[t], "\n")
}

cat("Total records processed:", total_records_processed, "\n")

# JAGS model structure is defined in: models/dna.multi_species_occupancy.jags
# Occupancy submodel:  logit(psi[i,t]) = alpha0[i] + alpha1[i]*use[t] + alpha2[i]*castanheiras[t]
# Detection submodel:  logit(p[i,t,o]) = beta0[i]  (constant detection per species)
# No effort covariate for eDNA — detection modelled as species-specific intercept only.
# All priors: dnorm(0, 0.01)  (weakly informative, SD = 10 on logit scale)

# JAGS data
jags_data <- list(
  y = y,
  n_species = n_species,
  n_t = n_transects,
  n_occasions = n_occasions_vec,
  use = use_numeric,
  castanheiras = castanheiras_std
)

# Initial values
inits <- function() {
  list(
    z = array(1, dim = c(n_species, n_transects)),
    alpha0 = rnorm(n_species, 0, 0.1),
    alpha1 = rnorm(n_species, 0, 0.1),
    alpha2 = rnorm(n_species, 0, 0.1),
    beta0 = rnorm(n_species, 0, 0.1)
  )
}

# Update parameters to monitor
parameters <- c("alpha0", "alpha1", "alpha2", "beta0", 
                "psi", "psi_mean",           
                "z",
                "species_richness")

# Run JAGS model
jags_fit <- jags.model(
  file     = JAGS_MODEL_FILE,
  data     = jags_data,
  inits    = inits,
  n.chains = N_CHAINS,
  n.adapt  = N_ADAPT
)
samples <- coda.samples(
  jags_fit,
  variable.names = parameters,
  n.iter = N_ITER,
  thin   = THIN
)

# Clean species names for relabeling
clean_species_names <- gsub("[^A-Za-z0-9 ]", "_", species_list)
clean_species_names <- gsub(" +", "_", clean_species_names)
clean_species_names <- make.unique(clean_species_names)

# Relabel samples
relabel_samples <- function(samples, species_names, transects) {
  mcmc_list <- lapply(samples, function(chain) {
    for (i in 1:length(species_names)) {
      colnames(chain)[colnames(chain) == paste0("alpha0[", i, "]")] <- paste0("alpha0[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("alpha1[", i, "]")] <- paste0("alpha1[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("alpha2[", i, "]")] <- paste0("alpha2[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("beta0[", i, "]")] <- paste0("beta0[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("psi_mean[", i, "]")] <- paste0("psi_mean[", species_names[i], "]")
      for (t in 1:length(transects)) {
        colnames(chain)[colnames(chain) == paste0("psi[", i, ",", t, "]")] <- paste0("psi[", species_names[i], ",", transects[t], "]")
        colnames(chain)[colnames(chain) == paste0("z[", i, ",", t, "]")] <- paste0("z[", species_names[i], ",", transects[t], "]")
      }
    }
    for (t in 1:length(transects)) {
      colnames(chain)[colnames(chain) == paste0("species_richness[", t, "]")] <- paste0("species_richness[", transects[t], "]")
    }
    return(chain)
  })
  return(as.mcmc.list(lapply(mcmc_list, as.mcmc)))
}

# Apply relabeling
labeled_samples <- relabel_samples(samples, clean_species_names, transects)

# Summarize results and save to CSV
cat("Summary of posterior distributions:\n")
options(max.print = 1e6)
model_summary <- summary(labeled_samples)
print(model_summary)

# Extract statistics and quantiles
stats <- as.data.frame(model_summary$statistics)
quants <- as.data.frame(model_summary$quantiles)
summary_df <- cbind(
  Parameter = rownames(stats),
  stats,
  quants
)
colnames(summary_df) <- c("Parameter", "Mean", "SD", "Naive_SE", "Time_series_SE", 
                          "Quantile_2.5", "Quantile_25", "Quantile_50", "Quantile_75", "Quantile_97.5")

# Save full summary to CSV
write.csv(summary_df, file = "dna.model.summary.output.csv", row.names = FALSE)
cat("Model summary saved to dna.model.summary.output.csv\n")

# Separate different parameter types
transect_occupancy <- summary_df[grep("^psi\\[", summary_df$Parameter), ]
transect_richness <- summary_df[grep("^species_richness\\[T", summary_df$Parameter), ]

# Save to separate files
write.csv(transect_occupancy, "dna_occupancy_transect_level.csv", row.names = FALSE)
write.csv(transect_richness, "dna_species_richness_transect.csv", row.names = FALSE)
cat("Transect-level occupancy saved to dna_occupancy_transect_level.csv\n")
cat("Transect-level richness saved to dna_species_richness_transect.csv\n")

# Save species_richness interpretation
richness_interpretation <- data.frame(
  Transect = paste0("T", 1:12),
  Description = rep("[Placeholder: Run model to get species_richness values at transect level]", 12),
  Notes = c(
    "Check species_richness[T1], likely high due to 5 castanheira trees.",
    "Check species_richness[T2].",
    "Check species_richness[T3], likely high due to 8 castanheira trees and Frequent/Intense use.",
    "Check species_richness[T4].",
    "Check species_richness[T5].",
    "Check species_richness[T6], likely high due to Frequent/Intense use.",
    "Check species_richness[T7], likely high due to Frequent/Intense use.",
    "Check species_richness[T8].",
    "Check species_richness[T9], likely low due to zero castanheira trees.",
    "Check species_richness[T10], likely high due to Frequent/Intense use.",
    "Check species_richness[T11], likely high due to Frequent/Intense use.",
    "Check species_richness[T12]."
  )
)
write.csv(richness_interpretation, file = "dna.species.richness.interpretation.csv", row.names = FALSE)
cat("Species richness interpretation saved to dna.species.richness.interpretation.csv\n")

# Convergence diagnostics
cat("Gelman-Rubin diagnostics (univariate):\n")
gelman_result <- tryCatch({
  gelman.diag(labeled_samples, multivariate = FALSE)
}, error = function(e) {
  cat("Gelman diagnostic failed:", e$message, "\n")
  return(NULL)
})
if (!is.null(gelman_result)) {
  print(gelman_result)
  gelman_df <- as.data.frame(gelman_result$psrf)
  gelman_df$Parameter <- rownames(gelman_df)
  colnames(gelman_df) <- c("Point_Estimate", "Upper_CI", "Parameter")
  gelman_df <- gelman_df[, c("Parameter", "Point_Estimate", "Upper_CI")]
  write.csv(gelman_df, file = "dna.gelman_result.csv", row.names = FALSE)
  cat("Gelman-Rubin diagnostics saved to dna.gelman_result.csv\n")
}

# Trace plots
cat("Available parameters for trace plots:\n")
param_names <- colnames(labeled_samples[[1]])
print(head(param_names, 10))

# Select trace plot parameters dynamically (adjusted: no beta1/beta2)
trace_params <- c(
  param_names[grepl("^alpha0\\[", param_names)][1],
  param_names[grepl("^alpha1\\[", param_names)][1],
  param_names[grepl("^alpha2\\[", param_names)][1],
  param_names[grepl("^beta0\\[", param_names)][1]
)

# Filter out NA or invalid parameters
trace_params <- trace_params[!is.na(trace_params) & trace_params %in% param_names]
if (length(trace_params) == 0) {
  cat("Error: No valid parameters available for trace plots\n")
} else {
  cat("Selected parameters for trace plots:", paste(trace_params, collapse = ", "), "\n")
  
  # Set up PDF graphics device
  pdf(file = "trace_plots.pdf",
      width = 20, height = 10)
  
  # Adjust margins and set 2x2 plot grid (4 parameters)
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  
  # Generate trace plots with individual titles
  tryCatch({
    for (i in seq_along(trace_params)) {
      traceplot(labeled_samples[, trace_params[i], drop = FALSE], 
                main = paste("Trace Plot:", trace_params[i]))
    }
  }, error = function(e) {
    cat("Error in traceplot:", e$message, "\n")
  }, finally = {
    dev.off()
    cat("Trace plots saved to trace_plots.pdf\n")
  })
}

