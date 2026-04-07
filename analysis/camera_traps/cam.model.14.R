# Load required packages
library(rjags)
library(dplyr)
library(lubridate)
library(coda)

# =============================================================================
# CONFIGURATION
# Path to JAGS model file (relative to this script's location)
JAGS_MODEL_FILE <- "../../models/cam_multi_species_occupancy_twoweek.jags"

# MCMC parameters — tuned for convergence (Gelman-Rubin R̂ < 1.1).
# Adjust based on your own convergence diagnostics.
N_CHAINS <- 3
N_ADAPT  <- 10000   # Adaptation iterations
N_ITER   <- 60000   # Post-adaptation sampling iterations
THIN     <- 20      # Thinning interval to reduce autocorrelation
# =============================================================================

# Load camera trap data (single input file - no separate effort file needed)
data <- read.csv("May.cameratrap.csv", stringsAsFactors = FALSE)

# Ensure transect is character
data$transect <- as.character(data$transect)

# Inspect key columns
cat("Number of records per transect:\n")
print(table(data$transect))
cat("Unique final_taxa values:\n")
print(unique(data$final_taxa))
cat("Unique use values:\n")
print(unique(data$use))
cat("Unique number_castanheiras values:\n")
print(unique(data$number_castanheiras))
cat("Unique class values:\n")
print(unique(data$class))

# Clean number_of_animals
clean_number_of_animals <- function(x) {
  x <- as.character(x)
  nums <- suppressWarnings(as.numeric(x))
  invalid <- is.na(nums) & !is.na(x) & x != "Empty"
  if (any(invalid)) {
    cat("Invalid number_of_animals entries:\n")
    print(unique(x[invalid]))
  }
  nums[x == "Empty"] <- 0
  nums[is.na(nums) & !is.na(x) & x != "Empty"] <- 1
  return(nums)
}

# Preprocess data (date process)
# Modified preprocessing to handle Empty and NI cases
data <- data %>%
  mutate(
    date = ymd(`data..YMD.`),
    datetime = as.POSIXct(paste(`data..YMD.`, time), format = "%Y%m%d %H:%M"),
    number_of_animals = clean_number_of_animals(number_of_animals),
    number_castanheiras = as.numeric(number_castanheiras),
    use = factor(use, levels = c("Low/unused", "Frequent/Intense")),
    # Keep "Empty" as is for sampling effort tracking
    # Replace "NI" with class value when number_of_animals > 0
    final_taxa_processed = case_when(
      final_taxa == "Empty" ~ NA_character_,  # Empty means effort but no capture
      final_taxa == "NI" & number_of_animals > 0 & !is.na(class) ~ class,  # Use class for unidentified animals
      final_taxa == "Homo sapiens" ~ NA_character_,  # Exclude humans
      TRUE ~ final_taxa
    )
  )

# Print how NI cases were handled
ni_cases <- data %>% 
  filter(final_taxa == "NI") %>%
  select(transect, date, final_taxa, class, number_of_animals, final_taxa_processed) %>%
  distinct()
if(nrow(ni_cases) > 0) {
  cat("\nNI cases and their classification:\n")
  print(ni_cases)
}

# Print Empty cases to confirm sampling effort
empty_cases <- data %>% 
  filter(final_taxa == "Empty") %>%
  select(transect, date, final_taxa, number_of_animals) %>%
  distinct()
if(nrow(empty_cases) > 0) {
  cat("\nEmpty cases (sampling effort with no captures):\n")
  cat("Number of Empty records:", nrow(empty_cases), "\n")
}

# Define transects
transects <- paste0("T", 1:12)

# Validate transects in data
if (!all(transects %in% data$transect)) {
  cat("Warning: Some transects not found in data:\n")
  print(setdiff(transects, data$transect))
}

# Define species list (now using processed taxa, excluding NA)
species_list <- unique(data$final_taxa_processed[!is.na(data$final_taxa_processed)])
cat("\nSpecies list (after processing NI and exclusions):\n")
print(species_list)

# Function to create two-week periods
create_twoweek_periods <- function(dates) {
  if(length(dates) == 0) return(list())
  
  min_date <- min(dates)
  max_date <- max(dates)
  
  # Create two-week periods starting from the minimum date
  period_starts <- seq(from = min_date, to = max_date, by = 14)
  period_ends <- period_starts + 13
  
  # Adjust the last period end to not exceed max_date
  period_ends[length(period_ends)] <- min(period_ends[length(period_ends)], max_date)
  
  # Create list of periods with their dates
  periods <- list()
  for(i in 1:length(period_starts)) {
    period_dates <- dates[dates >= period_starts[i] & dates <= period_ends[i]]
    if(length(period_dates) > 0) {
      periods[[length(periods) + 1]] <- list(
        start = period_starts[i],
        end = period_ends[i],
        dates = period_dates,
        period_num = i
      )
    }
  }
  
  return(periods)
}

# Define survey occasions (aggregate to two-week periods)
survey_periods <- data %>%
  group_by(transect) %>%
  summarise(
    all_dates = list(sort(unique(as.Date(date[!is.na(date)])))),
    .groups = "drop"
  ) %>%
  mutate(
    periods = lapply(all_dates, create_twoweek_periods),
    n_occasions = lengths(periods)
  ) %>%
  arrange(match(transect, transects))

cat("\nTwo-week survey periods per transect:\n")
for(i in 1:nrow(survey_periods)) {
  cat("Transect", survey_periods$transect[i], "- Number of 2-week periods:", survey_periods$n_occasions[i], "\n")
  periods <- survey_periods$periods[[i]]
  if(length(periods) > 0) {
    for(j in 1:length(periods)) {
      cat("  Period", j, ": ", as.character(periods[[j]]$start), "to", as.character(periods[[j]]$end),
          "(", length(periods[[j]]$dates), "survey days)\n")
    }
  }
}

# Create detection history and covariates
n_species <- length(species_list)
n_locations <- length(transects)
max_occasions <- max(survey_periods$n_occasions)
y <- array(0, dim = c(n_species, n_locations, max_occasions))
effort <- array(NA, dim = c(n_locations, max_occasions))
use_numeric <- numeric(n_locations)
castanheiras <- numeric(n_locations)
total_records_processed <- 0
total_empty_occasions <- 0

for (l in 1:n_locations) {
  transect_data <- data %>% filter(transect == transects[l])
  cat("\nProcessing transect", transects[l], "with", nrow(transect_data), "records\n")
  
  periods_index <- which(survey_periods$transect == transects[l])
  if (length(periods_index) != 1) {
    cat("Warning: No or multiple matches for transect", transects[l], "in survey_periods, skipping\n")
    next
  }
  
  periods <- survey_periods$periods[[periods_index]]
  cat("Number of two-week periods for", transects[l], ":", length(periods), "\n")
  
  # Assign use_numeric
  use_vals <- transect_data$use[!is.na(transect_data$use)]
  use_numeric[l] <- if (length(use_vals) > 0) as.numeric(use_vals[1]) - 1 else 0
  
  # Assign castanheiras
  castanheiras_vals <- unique(transect_data$number_castanheiras[!is.na(transect_data$number_castanheiras)])
  castanheiras[l] <- if (length(castanheiras_vals) > 0) castanheiras_vals[1] else 0
  
  if (length(castanheiras_vals) > 1) {
    cat("Warning: Multiple number_castanheiras values for transect", transects[l], ":", castanheiras_vals, "\n")
  } else if (castanheiras[l] == 0 && transects[l] != "T9") {
    cat("Warning: Unexpected zero number_castanheiras for transect", transects[l], "\n")
  }
  
  # Process each two-week period
  for (o in 1:length(periods)) {
    period <- periods[[o]]
    # Get all data within this two-week period
    period_data <- transect_data %>% 
      filter(as.Date(date) >= period$start & as.Date(date) <= period$end)
    
    cat("  Period", o, "for", transects[l], "(", as.character(period$start), "to", 
        as.character(period$end), ") with", nrow(period_data), "records\n")
    
    total_records_processed <- total_records_processed + nrow(period_data)
    
    # EFFORT: Binary - 1 if any sampling occurred in this 2-week period, 0 if not
    if (nrow(period_data) > 0) {
      # Sampling was conducted in this period - effort = 1
      effort[l, o] <- 1
      cat("    Sampling effort made (effort = 1)\n")
      # Check if all records are Empty (sampling effort but no animals)
      empty_records <- sum(period_data$final_taxa == "Empty", na.rm = TRUE)
      if (empty_records > 0) {
        cat("    Found", empty_records, "Empty records (sampling effort with no captures)\n")
        total_empty_occasions <- total_empty_occasions + 1
      }
      
      # Process detections (excluding NA which includes Empty and Homo sapiens)
      if (all(is.na(period_data$final_taxa_processed))) {
        # All records are either Empty, Homo sapiens, or truly NA
        y[, l, o] <- 0
      } else {
        # Check for each species (including NI->class conversions)
        for (i in 1:n_species) {
          # Species is detected if it appears at least once in the period
          y[i, l, o] <- as.integer(any(period_data$final_taxa_processed == species_list[i], na.rm = TRUE))
          if(y[i, l, o] == 1) {
            n_detections <- sum(period_data$final_taxa_processed == species_list[i], na.rm = TRUE)
            cat("    Detected", species_list[i], "(", n_detections, "records in period)\n")
          }
        }
      }
    } else {
      # No data for this period - no sampling effort made
      effort[l, o] <- 0
      y[, l, o] <- 0
      cat("    No sampling effort in this period (effort = 0)\n")
    }
  }
  
  # Fill remaining occasions with NA for effort and 0 for detections
  if (length(periods) < max_occasions) {
    effort[l, (length(periods) + 1):max_occasions] <- NA
    y[, l, (length(periods) + 1):max_occasions] <- 0
  }
}

# Verify processing
cat("\n=== PROCESSING SUMMARY ===\n")
cat("Total records processed across all transects:", total_records_processed, "\n")
cat("Total periods with 'Empty' records (effort but no captures):", total_empty_occasions, "\n")
if (total_records_processed != nrow(data)) {
  cat("Warning: Total records processed (", total_records_processed, ") does not match input data (", nrow(data), ")\n")
}

# Verify covariates
cat("\ncastanheiras values per transect:\n")
print(data.frame(transect = transects, castanheiras = castanheiras))
cat("\nuse_numeric values per transect:\n")
print(data.frame(transect = transects, use_numeric = use_numeric))

# Effort summary
cat("\nEffort summary (1 = sampling occurred, 0 = no sampling in that 2-week period):\n")
for(l in 1:n_locations) {
  cat(sprintf("Transect %s: ", transects[l]))
  n_periods <- survey_periods$n_occasions[l]
  if(n_periods > 0) {
    effort_values <- effort[l, 1:n_periods]
    n_sampled <- sum(effort_values, na.rm=TRUE)
    cat(sprintf("Total periods=%d, Periods with sampling=%d, Effort pattern: [%s]\n", 
                n_periods, n_sampled, 
                paste(effort_values, collapse=", ")))
  } else {
    cat("No survey periods\n")
  }
}

cat("\nDimensions of y array:", dim(y), "\n")
cat("Number of two-week periods per transect:\n")
print(data.frame(transect = transects, n_periods = survey_periods$n_occasions))

# Detection summary
cat("\nSpecies detection summary across all two-week periods:\n")
for(i in 1:n_species) {
  total_detections <- sum(y[i,,], na.rm = TRUE)
  cat(sprintf("%-40s: %d detections across all transects and periods\n", 
              species_list[i], total_detections))
}

# Standardize continuous covariates
castanheiras_std <- scale(castanheiras)[, 1]
if (any(is.na(castanheiras_std))) {
  cat("Warning: NA in castanheiras_std, replacing with 0\n")
  castanheiras_std[is.na(castanheiras_std)] <- 0
}
# Note: effort is binary (0 or 1) but we still standardize for the model
effort_std <- scale(effort, center = TRUE, scale = TRUE)
effort_std[is.na(effort_std)] <- 0

# JAGS model structure is defined in: models/cam_multi_species_occupancy_twoweek.jags
# Occupancy submodel:  logit(psi[i,l]) = alpha0[i] + alpha1[i]*use[l] + alpha2[i]*castanheiras[l]
# Detection submodel:  logit(p[i,l,o]) = beta0[i] + beta2*effort[l,o]
# All priors: dnorm(0, 0.01)  (weakly informative, SD = 10 on logit scale)

# Prepare JAGS inputs
jags_data <- list(
  y = y,
  n_species = n_species,
  n_locations = n_locations,
  n_occasions = survey_periods$n_occasions,
  use = use_numeric,
  castanheiras = castanheiras_std,
  effort = effort_std
)

# Initial values
inits <- function() {
  list(
    z = array(1, dim = c(n_species, n_locations)),
    alpha0 = rnorm(n_species, 0, 0.1),
    alpha1 = rnorm(n_species, 0, 0.1),
    alpha2 = rnorm(n_species, 0, 0.1),
    beta0 = rnorm(n_species, 0, 0.1),
    beta2 = rnorm(1, 0, 0.1)
  )
}

# Parameters to monitor
parameters <- c("alpha0", "alpha1", "alpha2", "beta0", "beta2", "psi_mean", "psi", "z", "species_richness")

# Run JAGS
cat("\n=== RUNNING JAGS MODEL WITH TWO-WEEK PERIODS ===\n")
jags_fit <- jags.model(
  file = JAGS_MODEL_FILE,
  data = jags_data,
  inits = inits,
  n.chains = N_CHAINS,
  n.adapt  = N_ADAPT
)

# MCMC sampling
samples <- coda.samples(
  jags_fit,
  variable.names = parameters,
  n.iter = N_ITER,
  thin   = THIN
)

# Save results as RDS
saveRDS(samples, "cam_jags_output_twoweek.rds")

# Clean species names for relabeling
clean_species_names <- gsub("[^A-Za-z0-9 ]", "_", species_list)
clean_species_names <- gsub(" +", "_", clean_species_names)
clean_species_names <- make.unique(clean_species_names)

# Relabel parameters
relabel_samples <- function(samples, species_names, transects) {
  mcmc_list <- lapply(samples, function(chain) {
    for (i in 1:length(species_names)) {
      colnames(chain)[colnames(chain) == paste0("alpha0[", i, "]")] <- paste0("alpha0[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("alpha1[", i, "]")] <- paste0("alpha1[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("alpha2[", i, "]")] <- paste0("alpha2[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("beta0[", i, "]")] <- paste0("beta0[", species_names[i], "]")  # Added beta0 relabeling
      colnames(chain)[colnames(chain) == paste0("psi_mean[", i, "]")] <- paste0("psi_mean[", species_names[i], "]")
      for (l in 1:length(transects)) {
        colnames(chain)[colnames(chain) == paste0("psi[", i, ",", l, "]")] <- paste0("psi[", species_names[i], ",", transects[l], "]")
        colnames(chain)[colnames(chain) == paste0("z[", i, ",", l, "]")] <- paste0("z[", species_names[i], ",", transects[l], "]")
      }
    }
    for (l in 1:length(transects)) {
      colnames(chain)[colnames(chain) == paste0("species_richness[", l, "]")] <- paste0("species_richness[", transects[l], "]")
    }
    return(chain)
  })
  return(as.mcmc.list(lapply(mcmc_list, as.mcmc)))
}

# Apply relabeling
labeled_samples <- relabel_samples(samples, clean_species_names, transects)

# Summarize results and save to CSV
cat("\nSummary of posterior distributions:\n")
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
write.csv(summary_df, file = "cam.model.summary.output_twoweek.csv", row.names = FALSE)
cat("Model summary saved to cam.model.summary.output_twoweek.csv\n")

# Save species_richness separately
richness_df <- summary_df[grep("^species_richness\\[", summary_df$Parameter), ]
write.csv(richness_df, file = "cam.species.richness.output_twoweek.csv", row.names = FALSE)
cat("Species richness summary saved to cam.species.richness.output_twoweek.csv\n")

# Save species_richness interpretation
richness_interpretation <- data.frame(
  Transect = paste0("T", 1:12),
  Description = rep("[Two-week period aggregation results]", 12),
  Notes = c(
    "Check species_richness[T1] for exact richness, likely high due to 5 castanheira trees.",
    "Check species_richness[T2] for exact value.",
    "Check species_richness[T3], likely high due to 8 castanheira trees and Frequent/Intense use.",
    "Check species_richness[T4] for exact value.",
    "Check species_richness[T5] for exact value.",
    "Check species_richness[T6], likely high due to Frequent/Intense use.",
    "Check species_richness[T7], likely high due to Frequent/Intense use.",
    "Check species_richness[T8] for exact value.",
    "Check species_richness[T9], likely low due to zero castanheira trees.",
    "Check species_richness[T10], likely high due to Frequent/Intense use.",
    "Check species_richness[T11], likely high due to Frequent/Intense use.",
    "Check species_richness[T12] for exact value."
  )
)
write.csv(richness_interpretation, file = "cam.species.richness.interpretation_twoweek.csv", row.names = FALSE)
cat("Species richness interpretation saved to species_richness_interpretation_twoweek.csv\n")

# Convergence diagnostics
cat("\nGelman-Rubin diagnostics (univariate):\n")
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
  write.csv(gelman_df, file = "gelman_result_twoweek.csv", row.names = FALSE)
  cat("Gelman-Rubin diagnostics saved to gelman_result_twoweek.csv\n")
}

# Trace plots
cat("\nGenerating trace plots for two-week period model...\n")
param_names <- colnames(labeled_samples[[1]])
# Select trace plot parameters dynamically
trace_params <- c(
  if (any(grepl("alpha0\\[Myoprocta_pratti\\]", param_names))) "alpha0[Myoprocta_pratti]" else
    param_names[grepl("^alpha0\\[", param_names)][1],
  if (any(grepl("alpha1\\[Myoprocta_pratti\\]", param_names))) "alpha1[Myoprocta_pratti]" else
    param_names[grepl("^alpha1\\[", param_names)][1],
  if (any(grepl("alpha2\\[Myoprocta_pratti\\]", param_names))) "alpha2[Myoprocta_pratti]" else
    param_names[grepl("^alpha2\\[", param_names)][1],
  if (any(grepl("beta0\\[Myoprocta_pratti\\]", param_names))) "beta0[Myoprocta_pratti]" else
    param_names[grepl("^beta0\\[", param_names)][1],
  "beta2"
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
  
  # Adjust margins and set 2x2 plot grid
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  
  # Generate trace plots with individual titles
  tryCatch({
    for (i in seq_along(trace_params)) {
      traceplot(labeled_samples[, trace_params[i], drop = FALSE],
                main = paste("Trace Plot (2-week periods):", trace_params[i]))
    }
  }, error = function(e) {
    cat("Error in traceplot:", e$message, "\n")
  }, finally = {
    dev.off()
    cat("Trace plots saved to trace_plots.pdf\n")
  })
}

cat("\n=== TWO-WEEK AGGREGATION COMPLETE ===\n")
cat("Key changes from daily aggregation:\n")
cat("1. Survey occasions now represent 2-week periods instead of daily\n")
cat("2. 'Empty' records indicate sampling effort with no captures\n")
cat("3. 'NI' records with animal counts are classified using the 'class' column\n")
cat("4. Detection histories aggregated at 2-week interval for reduced temporal autocorrelation\n")
cat("5. Effort is BINARY: 1 if ANY sampling occurred in the 2-week period, 0 if no sampling\n")
cat("6. Each 2-week period is treated as one sampling occasion\n")
cat("7. No separate effort file needed - all data comes from May.cameratrap.csv\n")

