# Load required packages
library(rjags)
library(dplyr)
library(lubridate)
library(coda)
library(tidyr)

# =============================================================================
# CONFIGURATION
# Path to JAGS model file (relative to this script's location)
JAGS_MODEL_FILE <- "../../models/sig.multi_species_occupancy_10day_binary.jags"

# MCMC parameters — tuned for convergence (Gelman-Rubin R̂ < 1.1).
# Adjust based on your own convergence diagnostics.
N_CHAINS <- 3
N_ADAPT  <- 10000   # Adaptation iterations
N_ITER   <- 60000   # Post-adaptation sampling iterations
THIN     <- 20      # Thinning interval to reduce autocorrelation
# =============================================================================

# Load signals data
data <- read.csv("May.signals.csv", stringsAsFactors = FALSE)

# Ensure transect is character
data$transect <- as.character(data$transect)

# Inspect key columns
cat("Number of records per transect:\n")
print(table(data$transect))
cat("Original final_taxa values:\n")
print(unique(data$final_taxa[!data$final_taxa %in% "No records"]))
cat("Unique effort_hours values:\n")
print(unique(data$effort_hours))
cat("Unique weather_conditions values:\n")
print(unique(data$weather_conditions))
cat("Unique use values:\n")
print(unique(data$use))



# Custom function to parse effort_hours (HH:MM or H:MM to numeric hours)
parse_effort_hours <- function(x) {
  hours <- rep(NA_real_, length(x))
  valid <- grepl("^[0-9]{1,2}:[0-9]{2}$", x, perl = TRUE)
  for (i in which(valid)) {
    parts <- as.numeric(unlist(strsplit(as.character(x[i]), ":")))
    if (length(parts) == 2 && all(!is.na(parts)) && parts[2] < 60) {
      hours[i] <- parts[1] + parts[2] / 60
    }
  }
  if (any(!valid)) {
    cat("Invalid effort_hours entries:\n")
    print(unique(x[!valid]))
  }
  return(hours)
}

# Custom function to clean number_of_animals
clean_number_of_animals <- function(x) {
  x <- as.character(x)
  nums <- suppressWarnings(as.numeric(x))
  invalid <- is.na(nums) & !is.na(x) & x != "No records"
  if (any(invalid)) {
    cat("Invalid number_of_animals entries:\n")
    print(unique(x[invalid]))
  }
  nums[x == "Group"] <- 5
  nums[x == "Do not know"] <- 1
  nums[is.na(nums) & !is.na(x) & x != "No records"] <- 1
  nums[x == "No records"] <- 0
  return(nums)
}

# Function to resolve NI (Not Identified) records using taxonomic information
resolve_NI_taxa <- function(final_taxa, class, order, family, genus) {
  resolved_taxa <- final_taxa
  
  # For NI records, try to identify using taxonomic hierarchy
  ni_rows <- which(final_taxa == "NI" | is.na(final_taxa))
  
  for (i in ni_rows) {
    if (!is.na(genus[i]) && genus[i] != "NI" && genus[i] != "") {
      # If genus is available, use it
      resolved_taxa[i] <- genus[i]
    } else if (!is.na(family[i]) && family[i] != "NI" && family[i] != "") {
      # If only family is available, use family level
      resolved_taxa[i] <- paste0(family[i], "_sp")
    } else if (!is.na(order[i]) && order[i] != "NI" && order[i] != "") {
      # If only order is available, use order level
      resolved_taxa[i] <- paste0(order[i], "_sp")
    } else if (!is.na(class[i]) && class[i] != "NI" && class[i] != "") {
      # If only class is available, use class level
      resolved_taxa[i] <- paste0(class[i], "_sp")
    } else {
      # Keep as unidentified
      resolved_taxa[i] <- "Unidentified"
    }
  }
  
  return(resolved_taxa)
}

# Function to create sampling periods with maximum gap limit (flexible grouping)
create_14day_periods <- function(dates, max_gap_days = 10) {
  if (length(dates) == 0) return(integer(0))
  
  # Sort dates
  dates <- sort(unique(dates))
  n_dates <- length(dates)
  
  if (n_dates == 1) return(1)
  
  # Initialize periods
  periods <- numeric(n_dates)
  periods[1] <- 1
  current_period <- 1
  period_start <- dates[1]
  
  for (i in 2:n_dates) {
    days_diff <- as.numeric(difftime(dates[i], period_start, units = "days"))
    
    # If more than max_gap_days from period start, start new period
    if (days_diff > max_gap_days) {
      current_period <- current_period + 1
      period_start <- dates[i]
    }
    periods[i] <- current_period
  }
  
  return(periods)
}

# Clean and preprocess data
data <- data %>%
  mutate(
    date = ymd(data..YMD.),
    effort_hours = parse_effort_hours(effort_hours),
    number_of_animals = clean_number_of_animals(number_of_animals),
    number_castanheiras = as.numeric(number_castanheiras),
    weather_conditions = factor(weather_conditions, 
                                levels = c("Sunny", "Cloudy", "Partially cloudy")),
    use = factor(use, levels = c("Low/unused", "Frequent/Intense")),
    # Resolve NI records using taxonomic information
    final_taxa_resolved = resolve_NI_taxa(final_taxa, class, order, family, genus),
    # Keep "No records" as NA for detection history
    final_taxa_clean = ifelse(final_taxa == "No records", NA_character_, final_taxa_resolved)
  )

# Create species list after data cleaning
cat("Cleaned final_taxa values:\n")
species_list <- unique(data$final_taxa_clean[!is.na(data$final_taxa_clean)])
print(species_list)
cat("Resolved", sum(data$final_taxa == "NI", na.rm = TRUE), "NI records using taxonomic information\n")

# Check available species and provide info
cat("Available species in dataset (first 5):", paste(head(species_list, 5), collapse = ", "), "\n")
cat("Total number of species:", length(species_list), "\n")
if (!"Myoprocta_pratti" %in% species_list) {
  cat("Note: 'Myoprocta_pratti' not found in dataset. Using", species_list[1], "for trace plots.\n")
}

# Log parsed effort_hours and number_of_animals
cat("Parsed effort_hours sample (first 10):\n")
print(head(data$effort_hours, 10))
cat("Cleaned number_of_animals sample (first 10):\n")
print(head(data$number_of_animals, 10))

# Impute NA effort_hours with mean
mean_effort <- mean(data$effort_hours[!is.na(data$effort_hours)], na.rm = TRUE)
if (is.na(mean_effort)) {
  cat("Warning: mean_effort is NA, setting to 3 hours\n")
  mean_effort <- 3
}
data$effort_hours[is.na(data$effort_hours)] <- mean_effort
cat("Imputed", sum(is.na(data$effort_hours)), "NA effort_hours with mean:", mean_effort, "\n")

# Define transects and create sampling periods per transect (10-day max gap)
transects <- paste0("T", 1:12)

# Create sampling periods for each transect (max 10-day gaps)
survey_periods <- data %>%
  filter(!is.na(date)) %>%
  group_by(transect) %>%
  summarise(
    dates = list(sort(unique(date))),
    periods = list(create_14day_periods(sort(unique(date)))),
    .groups = "drop"
  ) %>%
  mutate(
    n_occasions = lengths(periods),
    max_period = sapply(periods, function(x) if(length(x) > 0) max(x) else 0)
  ) %>%
  arrange(match(transect, transects))

# Verify transects and survey periods
cat("Transects in data:\n")
print(transects)
cat("Sampling periods per transect (10-day max gap):\n")
print(data.frame(transect = survey_periods$transect, 
                 n_occasions = survey_periods$n_occasions, 
                 max_period = survey_periods$max_period,
                 dates = sapply(survey_periods$dates, toString)))

# Validate transect matching
if (!all(transects %in% survey_periods$transect)) {
  cat("Error: Some transects not found in survey_periods:\n")
  print(setdiff(transects, survey_periods$transect))
  stop("Transect mismatch")
}
if (!all(survey_periods$transect %in% transects)) {
  cat("Error: Unexpected transects in survey_periods:\n")
  print(setdiff(survey_periods$transect, transects))
  stop("Transect mismatch")
}

# Create detection history and covariates based on sampling periods (10-day max gap)
n_species <- length(species_list)
n_locations <- length(transects)
max_occasions <- max(survey_periods$n_occasions)
y <- array(0, dim = c(n_species, n_locations, max_occasions))
effort <- array(NA, dim = c(n_locations, max_occasions))
weather_numeric <- array(NA, dim = c(n_locations, max_occasions))
use_numeric <- numeric(n_locations)
castanheiras <- numeric(n_locations)
total_records_processed <- 0

# Add date-to-period mapping for each transect separately
# First create a lookup table for date-to-period mapping
date_period_lookup <- data %>%
  filter(!is.na(date)) %>%
  group_by(transect) %>%
  summarise(
    unique_dates = list(sort(unique(date))),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    periods = list(create_14day_periods(unique_dates, max_gap_days = 10)),
    date_period_map = list(data.frame(date = unique_dates, period = periods))
  ) %>%
  select(transect, date_period_map) %>%
  unnest(date_period_map)

# Join the period information back to the main data
data_with_periods <- data %>%
  filter(!is.na(date)) %>%
  left_join(date_period_lookup, by = c("transect", "date"))

for (l in 1:n_locations) {
  transect_data <- data_with_periods %>% filter(transect == transects[l])
  cat("Processing transect", transects[l], "with", nrow(transect_data), "records\n")
  
  periods_index <- which(survey_periods$transect == transects[l])
  if (length(periods_index) != 1) {
    cat("Error: No or multiple matches for transect", transects[l], "in survey_periods\n")
    stop("Survey periods indexing error")
  }
  
  n_periods <- survey_periods$n_occasions[periods_index]
  cat("Number of sampling periods for", transects[l], ":", n_periods, "\n")
  
  # Assign use_numeric with 0/1 encoding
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
  
  # Process each sampling period
  for (p in 1:n_periods) {
    period_data <- transect_data %>% filter(period == p)
    cat("  Period", p, "for", transects[l], "with", nrow(period_data), "records\n")
    total_records_processed <- total_records_processed + nrow(period_data)
    
    if (nrow(period_data) > 0) {
      # Sum effort hours across all dates in this sampling period
      effort[l, p] <- sum(period_data$effort_hours, na.rm = TRUE)
      
      # Use most common weather condition in the period
      weather_vals <- period_data$weather_conditions[!is.na(period_data$weather_conditions)]
      if (length(weather_vals) > 0) {
        weather_mode <- names(sort(table(weather_vals), decreasing = TRUE))[1]
        weather_numeric[l, p] <- as.numeric(factor(weather_mode, levels = levels(data$weather_conditions)))
      } else {
        weather_numeric[l, p] <- 1 # Default to first level
      }
      
      # Binary detection for each species in this sampling period (0/1)
      if (all(is.na(period_data$final_taxa_clean))) {
        y[, l, p] <- 0
      } else {
        for (i in 1:n_species) {
          # Binary detection: 1 if species detected at least once, 0 otherwise
          detected <- any(period_data$final_taxa_clean == species_list[i], na.rm = TRUE)
          y[i, l, p] <- as.integer(detected)
          if (detected) {
            n_detections <- sum(period_data$final_taxa_clean == species_list[i], na.rm = TRUE)
            cat("    Species", species_list[i], "detected", n_detections, "times in period", p, "(recorded as 1)\n")
          }
        }
      }
    } else {
      cat("Warning: No data for transect", transects[l], "in period", p, ", using defaults\n")
      effort[l, p] <- 0  # No effort if no sampling
      weather_numeric[l, p] <- 1 # Default to first level
      y[, l, p] <- 0
    }
  }
  
  # Fill remaining periods with zeros (no sampling occurred)
  if (n_periods < max_occasions) {
    effort[l, (n_periods + 1):max_occasions] <- 0
    weather_numeric[l, (n_periods + 1):max_occasions] <- 1
    y[, l, (n_periods + 1):max_occasions] <- 0
  }
}

# Verify total records processed
cat("Total records processed:", total_records_processed, "\n")
cat("Total records in data:", nrow(data), "\n")

# Summary of 10-day maximum gap sampling periods (Binary)
cat("\n=== SAMPLING PERIOD SUMMARY (10-DAY MAX GAP, BINARY) ===\n")
cat("Maximum occasions across all transects:", max_occasions, "\n")
cat("Detection history dimensions (species x locations x periods):", dim(y), "\n")
cat("Total detections (binary) across all species and periods:", sum(y, na.rm = TRUE), "\n")
cat("Species detected in most periods:", species_list[which.max(apply(y, 1, sum, na.rm = TRUE))], "\n")
cat("Proportion of periods with detections (when species present):", mean(y, na.rm = TRUE), "\n")

# Show period grouping for first few transects as example
cat("\n=== PERIOD GROUPING EXAMPLES ===\n")
for (t in transects[1:min(3, length(transects))]) {
  transect_periods <- data_with_periods %>% 
    filter(transect == t) %>%
    select(date, period) %>%
    distinct() %>%
    arrange(date)
  if (nrow(transect_periods) > 0) {
    cat("Transect", t, ":\n")
    for (i in 1:nrow(transect_periods)) {
      cat("  Period", transect_periods$period[i], ":", as.character(transect_periods$date[i]), "\n")
    }
  }
}

# Standardize covariates
use_numeric <- (use_numeric - mean(use_numeric)) / sd(use_numeric)
use_numeric[is.na(use_numeric)] <- 0 # Handle NA after standardization
castanheiras_std <- (castanheiras - mean(castanheiras)) / sd(castanheiras)
castanheiras_std[is.na(castanheiras_std)] <- 0
effort_std <- (effort - mean(effort, na.rm = TRUE)) / sd(effort, na.rm = TRUE)
effort_std[is.na(effort_std)] <- 0
weather_numeric[is.na(weather_numeric)] <- 1 # Default to first level

# JAGS model structure is defined in: models/sig.multi_species_occupancy_10day_binary.jags
# Occupancy submodel:  logit(psi[i,l]) = alpha0[i] + alpha1[i]*use[l] + alpha2[i]*castanheiras[l]
# Detection submodel:  logit(p[i,l,o]) = beta0[i] + beta1[weather[l,o]] + beta2*effort[l,o]
# Weather (beta1) and binary effort (beta2) modeled as detection covariates.
# All priors: dnorm(0, 0.01)  (weakly informative, SD = 10 on logit scale)

# Prepare JAGS data
jags_data <- list(
  y = y,
  n_species = n_species,
  n_locations = n_locations,
  n_occasions = survey_periods$n_occasions,
  use = use_numeric,
  castanheiras = castanheiras_std,
  effort = effort_std,
  weather = weather_numeric,
  n_weather = length(levels(data$weather_conditions))
)

# Initial values
inits <- function() {
  list(
    z = array(1, dim = c(n_species, n_locations)),
    alpha0 = rnorm(n_species, 0, 0.1),
    alpha1 = rnorm(n_species, 0, 0.1),
    alpha2 = rnorm(n_species, 0, 0.1),
    beta0 = rnorm(n_species, 0, 0.1),
    beta1 = rnorm(jags_data$n_weather, 0, 0.1),
    beta2 = rnorm(1, 0, 0.1)
  )
}

# Parameters to monitor
parameters <- c("alpha0", "alpha1", "alpha2", "beta0", "beta1", "beta2", "psi_mean", "psi", "z", "species_richness")

# Run JAGS model (take times)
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
relabel_samples <- function(samples, species_names, weather_levels, transects) {
  mcmc_list <- lapply(samples, function(chain) {
    for (i in 1:length(species_names)) {
      colnames(chain)[colnames(chain) == paste0("alpha0[", i, "]")] <- paste0("alpha0[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("alpha1[", i, "]")] <- paste0("alpha1[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("alpha2[", i, "]")] <- paste0("alpha2[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("beta0[", i, "]")] <- paste0("beta0[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("psi_mean[", i, "]")] <- paste0("psi_mean[", species_names[i], "]")
      for (l in 1:length(transects)) {
        colnames(chain)[colnames(chain) == paste0("psi[", i, ",", l, "]")] <- paste0("psi[", species_names[i], ",", transects[l], "]")
        colnames(chain)[colnames(chain) == paste0("z[", i, ",", l, "]")] <- paste0("z[", species_names[i], ",", transects[l], "]")
      }
    }
    for (w in 1:length(weather_levels)) {
      colnames(chain)[colnames(chain) == paste0("beta1[", w, "]")] <- paste0("beta1[", weather_levels[w], "]")
    }
    for (l in 1:length(transects)) {
      colnames(chain)[colnames(chain) == paste0("species_richness[", l, "]")] <- paste0("species_richness[", transects[l], "]")
    }
    return(chain)
  })
  return(as.mcmc.list(lapply(mcmc_list, as.mcmc)))
}

# Apply relabeling
labeled_samples <- relabel_samples(samples, clean_species_names, levels(data$weather_conditions), transects)

# Summarize results and save to CSV
cat("Summary of posterior distributions:\n")
cat("Note: beta1[Sunny], beta1[Cloudy] are categorical effects.\n")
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
write.csv(summary_df, file = "sig.model.summary.output.csv", row.names = FALSE)
cat("Model summary saved to sig.model.summary.output.csv\n")

# Save species_richness separately with metadata
richness_df <- summary_df[grep("^species_richness\\[", summary_df$Parameter), ]

# Extract transect information and add metadata
richness_df$Transect <- gsub("species_richness\\[(.+)\\]", "\\1", richness_df$Parameter)

# Define trail use metadata
trail_use_data <- data.frame(
  Transect = paste0("T", 1:12),
  Use = c("Low/unused", "Low/unused", "Frequent/Intense", "Low/unused",
          "Low/unused", "Frequent/Intense", "Frequent/Intense", "Low/unused",
          "Frequent/Intense", "Frequent/Intense", "Frequent/Intense", "Low/unused"),
  stringsAsFactors = FALSE
)

# Add castanheira tree counts (actual fixed counts per transect)
tree_counts <- c(5, 2, 8, 1, 1, 1, 1, 2, 0, 2, 3, 1)  # T1-T12 actual counts
richness_df$Trees <- tree_counts[match(richness_df$Transect, paste0("T", 1:12))]

# Merge with trail use data
richness_df <- merge(richness_df, trail_use_data, by = "Transect", all.x = TRUE)

# Reorder columns for better readability
richness_df <- richness_df[, c("Parameter", "Transect", "Use", "Trees", "Mean", "SD", 
                               "Naive_SE", "Time_series_SE", "Quantile_2.5", "Quantile_25", 
                               "Quantile_50", "Quantile_75", "Quantile_97.5")]

write.csv(richness_df, file = "sig.species.richness.output.csv", row.names = FALSE)
cat("Species richness summary with metadata saved to sig.species.richness.output.csv\n")

# Save species_richness interpretation
richness_interpretation <- data.frame(
  Transect = paste0("T", 1:12),
  Description = rep("[Placeholder: Run model to get species_richness values]", 12),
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
write.csv(richness_interpretation, file = "sig.species.richness.interpretation.csv", row.names = FALSE)
cat("Species richness interpretation saved to species_richness_interpretation.csv\n")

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
  write.csv(gelman_df, file = "gelman_result.csv", row.names = FALSE)
  cat("Gelman-Rubin diagnostics saved to gelman_result.csv\n")
}

# Trace plots
cat("Available parameters for trace plots:\n")
param_names <- colnames(labeled_samples[[1]])
print(head(param_names, 10))

# Select trace plot parameters dynamically using first available species
first_species <- clean_species_names[1]  # Use first species from actual data
trace_params <- c(
  paste0("alpha0[", first_species, "]"),
  paste0("alpha1[", first_species, "]"),
  paste0("alpha2[", first_species, "]"),
  paste0("beta0[", first_species, "]"),
  "beta1[Sunny]",
  "beta2"
)

# Filter out NA or invalid parameters
trace_params <- trace_params[!is.na(trace_params) & trace_params %in% param_names]
if (length(trace_params) == 0) {
  cat("Error: No valid parameters available for trace plots\n")
} else {
  cat("Selected parameters for trace plots:", paste(trace_params, collapse = ", "), "\n")
  
  # Set up PDF graphics device in current folder
  pdf(file = "sig.trace_plots.pdf", 
      width = 20, height = 10)
  
  # Adjust margins and set 2x3 plot grid for 5 parameters
  par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  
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
    cat("Trace plots saved to sig.trace_plots.pdf\n")
  })
}

