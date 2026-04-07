# Load required packages
library(rjags)
library(dplyr)
library(lubridate)
library(coda)
library(purrr)

# =============================================================================
# CONFIGURATION
# Path to JAGS model file (relative to this script's location)
JAGS_MODEL_FILE <- "../../models/enc.multi.species.occupancy.day.jags"

# MCMC parameters — tuned for convergence (Gelman-Rubin R̂ < 1.1).
# Adjust based on your own convergence diagnostics.
N_CHAINS <- 3
N_ADAPT  <- 10000   # Adaptation iterations
N_ITER   <- 20000   # Post-adaptation sampling iterations
THIN     <- 10      # Thinning interval to reduce autocorrelation
# =============================================================================

# Load encounter data
data <- read.csv("May.encounter.csv", stringsAsFactors = FALSE)

# Ensure transect is character
data$transect <- as.character(data$transect)

# Inspect key columns
cat("Number of records per transect:\n")
print(table(data$transect))
cat("Unique final_taxa values:\n")
print(unique(data$final_taxa))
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

# Clean and preprocess data (consistent with camera trap model)
data <- data %>%
  mutate(
    date = ymd(data..YMD.),
    effort_hours = parse_effort_hours(effort_hours),
    number_castanheiras = as.numeric(number_castanheiras),
    weather_conditions = factor(weather_conditions, 
                                levels = c("Sunny", "Cloudy", "Rainy", "Partly Cloudy", "Normal")),
    use = factor(use, levels = c("Low/unused", "Frequent/Intense")),
    # Process final_taxa: "No records" means sampling effort but no animals observed
    final_taxa_processed = case_when(
      final_taxa == "No records" ~ NA_character_,  # Effort made but no animals
      TRUE ~ final_taxa
    )
  )

# Log parsed effort_hours (for reference, but using day-based effort in model)
cat("Parsed effort_hours sample (first 10):\n")
print(head(data$effort_hours, 10))

# UPDATED APPROACH: Using 10-day sampling periods with effort in hours
# CONFIRMED: Sampling effort is based on DIFFERENT SAMPLING PERIODS for each transect
cat("Using ~10-day sampling periods with effort calculated as total hours per period\n")
cat("IMPORTANT: 20230501 and 20230510 are in different sampling periods\n")
cat("IMPORTANT: Effort is sum of hours across all dates within each sampling period\n")

# Define species list (after processing, excluding NA)
species_list <- unique(data$final_taxa_processed[!is.na(data$final_taxa_processed)])
cat("\nSpecies list (after processing 'No records' as sampling effort):\n")
print(species_list)
cat("Number of species:", length(species_list), "\n")

# Define transects and create 10-day sampling periods within each transect
transects <- paste0("T", 1:12) # Sequential: T1, T2, ..., T12

# Function to create ~10-day sampling periods
# Ensures dates like 20230501 and 20230510 are in different periods
create_sampling_periods <- function(dates, period_days = 8) {
  if (length(dates) == 0) return(list())
  
  dates_sorted <- sort(dates)
  periods <- list()
  current_period <- c(dates_sorted[1])
  period_start <- dates_sorted[1]
  
  for (i in 2:length(dates_sorted)) {
    # Check if current date is within period_days of period start
    # Using < to ensure 20230501 and 20230510 (9 days apart) are in separate periods
    if (as.numeric(dates_sorted[i] - period_start) < period_days) {
      current_period <- c(current_period, dates_sorted[i])
    } else {
      # Start new period
      periods <- append(periods, list(current_period))
      current_period <- c(dates_sorted[i])
      period_start <- dates_sorted[i]
    }
  }
  # Add the last period
  periods <- append(periods, list(current_period))
  
  return(periods)
}

# Create sampling periods for each transect
survey_periods <- data %>%
  group_by(transect) %>%
  summarise(dates = list(sort(unique(date[!is.na(date)]))), .groups = "drop") %>%
  mutate(
    sampling_periods = map(dates, create_sampling_periods),
    n_periods = map_int(sampling_periods, length),
    n_occasions = n_periods
  ) %>%
  arrange(match(transect, transects)) # Align with transects order

# Verify transects and sampling periods
cat("Transects in data:\n")
print(transects)
cat("Sampling periods per transect (10-day periods):\n")
survey_periods_display <- data.frame(
  transect = survey_periods$transect, 
  n_periods = survey_periods$n_periods,
  total_dates = lengths(survey_periods$dates)
)
print(survey_periods_display)

# Additional verification: Show sampling periods per transect
cat("\n=== 10-DAY SAMPLING PERIODS VERIFICATION ===\n")
for (i in 1:nrow(survey_periods)) {
  transect_id <- survey_periods$transect[i]
  periods_list <- survey_periods$sampling_periods[[i]]
  if (length(periods_list) > 0) {
    cat(sprintf("%s: %d sampling periods\n", transect_id, length(periods_list)))
    for (j in 1:length(periods_list)) {
      period_dates <- periods_list[[j]]
      if (length(period_dates) > 0) {
        date_range <- paste(min(period_dates), "to", max(period_dates))
        cat(sprintf("  Period %d: %d dates from %s\n", 
                    j, length(period_dates), date_range))
      }
    }
  }
}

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

# Create detection history and covariates based on sampling periods
n_species <- length(species_list)
n_locations <- length(transects)
max_occasions <- max(survey_periods$n_occasions)
y <- array(0, dim = c(n_species, n_locations, max_occasions))
effort <- array(0, dim = c(n_locations, max_occasions))  # Initialize with 0 for effort hours
weather_numeric <- array(NA, dim = c(n_locations, max_occasions))
use_numeric <- numeric(n_locations)
castanheiras <- numeric(n_locations)
total_records_processed <- 0
total_no_records_occasions <- 0

for (l in 1:n_locations) {
  transect_data <- data %>% filter(transect == transects[l])
  cat("Processing transect", transects[l], "with", nrow(transect_data), "records\n")
  periods_index <- which(survey_periods$transect == transects[l])
  if (length(periods_index) != 1) {
    cat("Error: No or multiple matches for transect", transects[l], "in survey_periods\n")
    stop("Survey periods indexing error")
  }
  sampling_periods <- survey_periods$sampling_periods[[periods_index]]
  cat("Sampling periods for", transects[l], ":", length(sampling_periods), "periods\n")
  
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
  
  for (p in seq_along(sampling_periods)) {
    period_dates <- sampling_periods[[p]]
    period_data <- transect_data %>% filter(date %in% period_dates)
    cat("  Period", p, "for", transects[l], "with dates:", toString(period_dates), 
        "and", nrow(period_data), "records\n")
    total_records_processed <- total_records_processed + nrow(period_data)
    
    if (nrow(period_data) > 0) {
      # EFFORT: Sum of effort hours across all dates in this sampling period
      period_effort_hours <- sum(period_data$effort_hours, na.rm = TRUE)
      effort[l, p] <- period_effort_hours
      cat("    Sampling effort:", period_effort_hours, "hours across period\n")
      
      # Use weather from the most frequent condition in this period
      weather_modes <- period_data$weather_conditions[!is.na(period_data$weather_conditions)]
      if (length(weather_modes) > 0) {
        weather_mode <- names(sort(table(weather_modes), decreasing = TRUE))[1]
        weather_numeric[l, p] <- as.numeric(factor(weather_mode, 
                                                   levels = levels(period_data$weather_conditions)))
      } else {
        weather_numeric[l, p] <- 1 # Default to first level
      }
      
      # Check if all records are "No records" (sampling effort but no animals)
      no_records_count <- sum(period_data$final_taxa == "No records", na.rm = TRUE)
      if (no_records_count > 0) {
        cat("    Found", no_records_count, "'No records' entries (sampling effort with no animals)\n")
        total_no_records_occasions <- total_no_records_occasions + 1
      }
      
      # Process detections (using processed taxa, excluding NA which includes "No records")
      if (all(is.na(period_data$final_taxa_processed))) {
        # All records are either "No records" or truly NA
        y[, l, p] <- 0
      } else {
        # Check for each species
        for (i in 1:n_species) {
          y[i, l, p] <- as.integer(any(period_data$final_taxa_processed == species_list[i], na.rm = TRUE))
          if(y[i, l, p] == 1) {
            n_detections <- sum(period_data$final_taxa_processed == species_list[i], na.rm = TRUE)
            cat("    Detected", species_list[i], "(", n_detections, "records in period)\n")
          }
        }
      }
    } else {
      # No data for this period - no sampling effort made
      effort[l, p] <- 0
      weather_numeric[l, p] <- 1 # Default to first level
      y[, l, p] <- 0
      cat("    No sampling effort in this period (effort = 0 hours)\n")
    }
  }
  # Fill remaining occasions with 0 for effort and detections, NA for weather
  if (length(sampling_periods) < max_occasions) {
    effort[l, (length(sampling_periods) + 1):max_occasions] <- 0
    weather_numeric[l, (length(sampling_periods) + 1):max_occasions] <- NA
    y[, l, (length(sampling_periods) + 1):max_occasions] <- 0
  }
}

# Verify processing (consistent with camera trap model)
cat("\n=== PROCESSING SUMMARY ===\n")
cat("Total records processed across all transects:", total_records_processed, "\n")
cat("Total occasions with 'No records' (effort but no captures):", total_no_records_occasions, "\n")
if (total_records_processed != nrow(data)) {
  cat("Warning: Total records processed (", total_records_processed, ") does not match input data (", nrow(data), ")\n")
}

# Verify covariates
cat("\ncastanheiras values per transect:\n")
print(data.frame(transect = transects, castanheiras = castanheiras))
cat("\nuse_numeric values per transect:\n")
print(data.frame(transect = transects, use_numeric = use_numeric))

# Effort summary (now using hours per sampling period)
cat("\nEffort summary (total hours per 10-day sampling period):\n")
for(l in 1:n_locations) {
  cat(sprintf("Transect %s: ", transects[l]))
  n_periods <- survey_periods$n_occasions[l]
  if(n_periods > 0) {
    effort_values <- effort[l, 1:n_periods]
    total_effort <- sum(effort_values, na.rm=TRUE)
    cat(sprintf("Total periods=%d, Total effort hours=%.2f, Effort per period: [%s]\n", 
                n_periods, total_effort, 
                paste(sprintf("%.2f", effort_values), collapse=", ")))
  } else {
    cat("No survey periods\n")
  }
}

cat("\nDimensions of y array:", dim(y), "\n")
cat("Number of sampling periods per transect:\n")
print(data.frame(transect = transects, n_periods = survey_periods$n_occasions))

# Detection summary (consistent with camera trap model)
cat("\nSpecies detection summary across all survey occasions:\n")
for(i in 1:n_species) {
  total_detections <- sum(y[i,,], na.rm = TRUE)
  cat(sprintf("%-40s: %d detections across all transects and occasions\n", 
              species_list[i], total_detections))
}

# Standardize continuous covariates (consistent with camera trap model)
castanheiras_std <- scale(castanheiras)[, 1]
if (any(is.na(castanheiras_std))) {
  cat("Warning: NA in castanheiras_std, replacing with 0\n")
  castanheiras_std[is.na(castanheiras_std)] <- 0
}

# Standardize effort (now in hours per sampling period)
effort_values <- as.vector(effort[!is.na(effort) & effort > 0])
if (length(effort_values) > 0) {
  effort_std <- array(NA, dim = dim(effort))
  effort_std[!is.na(effort)] <- scale(effort[!is.na(effort)])[, 1]
  cat("Effort standardization: Mean =", mean(effort_values), ", SD =", sd(effort_values), "\n")
} else {
  effort_std <- effort
  cat("Warning: No positive effort values found for standardization\n")
}
weather_numeric[is.na(weather_numeric)] <- 1 # Default to first level

# JAGS model structure is defined in: models/enc.multi.species.occupancy.day.jags
# Occupancy submodel:  logit(psi[i,l]) = alpha0[i] + alpha1[i]*use[l] + alpha2[i]*castanheiras[l]
# Detection submodel:  logit(p[i,l,o]) = beta0[i] + beta1[weather[l,o]] + beta2*effort_std[l,o]
# Weather (beta1) and effort-hours (beta2) modeled as detection covariates.
# All priors: dnorm(0, 0.01)  (weakly informative, SD = 10 on logit scale)

# Prepare JAGS data (including weather effects and 10-day sampling periods)
jags_data <- list(
  y = y,
  n_species = n_species,
  n_locations = n_locations,
  n_occasions = survey_periods$n_occasions,
  use = use_numeric,
  castanheiras = castanheiras_std,
  effort_std = effort_std,
  weather = weather_numeric,
  n_weather = length(levels(data$weather_conditions))
)

# Initial values (including weather effects)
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

# Parameters to monitor (including weather effects)
parameters <- c("alpha0", "alpha1", "alpha2", "beta0", "beta1", "beta2", "psi_mean", "psi", "z", "species_richness")

# Run JAGS model (with weather effects on detection and 10-day sampling periods)
cat("\n=== RUNNING JAGS MODEL WITH 10-DAY PERIOD EFFORT (HOURS) + WEATHER ===\n")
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
saveRDS(samples, "enc.jags.output.day.rds")

# Clean species names for relabeling (using "." separation)
clean_species_names <- gsub("[^A-Za-z0-9 ]", ".", species_list)
clean_species_names <- gsub(" +", ".", clean_species_names)
clean_species_names <- make.unique(clean_species_names)

# Relabel samples (including weather effects, using "." separation)
relabel_samples <- function(samples, species_names, weather_levels, transects) {
  mcmc_list <- lapply(samples, function(chain) {
    for (i in 1:length(species_names)) {
      colnames(chain)[colnames(chain) == paste0("alpha0[", i, "]")] <- paste0("alpha0[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("alpha1[", i, "]")] <- paste0("alpha1[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("alpha2[", i, "]")] <- paste0("alpha2[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("beta0[", i, "]")] <- paste0("beta0[", species_names[i], "]")
      colnames(chain)[colnames(chain) == paste0("psi_mean[", i, "]")] <- paste0("psi.mean[", species_names[i], "]")
      for (l in 1:length(transects)) {
        colnames(chain)[colnames(chain) == paste0("psi[", i, ",", l, "]")] <- paste0("psi[", species_names[i], ",", transects[l], "]")
        colnames(chain)[colnames(chain) == paste0("z[", i, ",", l, "]")] <- paste0("z[", species_names[i], ",", transects[l], "]")
      }
    }
    for (w in 1:length(weather_levels)) {
      colnames(chain)[colnames(chain) == paste0("beta1[", w, "]")] <- paste0("beta1[", weather_levels[w], "]")
    }
    for (l in 1:length(transects)) {
      colnames(chain)[colnames(chain) == paste0("species_richness[", l, "]")] <- paste0("species.richness[", transects[l], "]")
    }
    return(chain)
  })
  return(as.mcmc.list(lapply(mcmc_list, as.mcmc)))
}

# Apply relabeling
labeled_samples <- relabel_samples(samples, clean_species_names, levels(data$weather_conditions), transects)

# Summarize results and save to CSV
cat("Summary of posterior distributions:\n")
cat("Note: Using day-based binary effort + weather effects on detection probability\n")
cat("Weather effects (beta1) affect detection but NOT occupancy probability\n")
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
write.csv(summary_df, file = "enc.model.summary.output.csv", row.names = FALSE)
cat("Model summary saved to enc.model.summary.output.csv\n")

# Save species_richness separately with transect metadata
richness_df <- summary_df[grep("^species\\.richness\\[", summary_df$Parameter), ]

# Add transect metadata to richness data
richness_df$Transect <- sub("species\\.richness\\[(.*)\\]", "\\1", richness_df$Parameter)
richness_df$Trees <- NA
richness_df$Use <- NA

# Create transect metadata from collected data (fix use_intensity to use_numeric)
use_labels <- ifelse(use_numeric == 0, "Low/unused", "Frequent/Intense")
transect_metadata <- data.frame(
  Transect = transects,
  Trees = castanheiras,
  Use = use_labels,
  stringsAsFactors = FALSE
)

# Merge metadata with richness data
richness_df <- merge(richness_df, transect_metadata, by = "Transect", all.x = TRUE)
richness_df$Trees.x <- NULL
richness_df$Use.x <- NULL
names(richness_df)[names(richness_df) == "Trees.y"] <- "Trees"
names(richness_df)[names(richness_df) == "Use.y"] <- "Use"

write.csv(richness_df, file = "enc.species.richness.output.csv", row.names = FALSE)
cat("Species richness summary with metadata saved to enc.species.richness.output.csv\n")

# Save species richness interpretation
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
write.csv(richness_interpretation, file = "enc.species.richness.interpretation.csv", row.names = FALSE)
cat("Species richness interpretation saved to enc.species.richness.interpretation.csv\n")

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
  write.csv(gelman_df, file = "enc.gelman.result.csv", row.names = FALSE)
  cat("Gelman-Rubin diagnostics saved to enc.gelman.result.csv\n")
}

# Trace plots
cat("Available parameters for trace plots:\n")
param_names <- colnames(labeled_samples[[1]])
print(head(param_names, 10))

# Select trace plot parameters dynamically (using "." separation)
trace_params <- c(
  if (any(grepl("alpha0\\[Myoprocta\\.pratti\\]", param_names))) "alpha0[Myoprocta.pratti]" else 
    param_names[grepl("^alpha0\\[.*Myoprocta.*pratti.*\\]", param_names)][1],
  if (any(grepl("alpha1\\[Myoprocta\\.pratti\\]", param_names))) "alpha1[Myoprocta.pratti]" else 
    param_names[grepl("^alpha1\\[.*Myoprocta.*pratti.*\\]", param_names)][1],
  if (any(grepl("alpha2\\[Myoprocta\\.pratti\\]", param_names))) "alpha2[Myoprocta.pratti]" else 
    param_names[grepl("^alpha2\\[.*Myoprocta.*pratti.*\\]", param_names)][1],
  if (any(grepl("beta0\\[Myoprocta\\.pratti\\]", param_names))) "beta0[Myoprocta.pratti]" else 
    param_names[grepl("^beta0\\[.*Myoprocta.*pratti.*\\]", param_names)][1],
  "beta1[Sunny]",
  "beta2"
)

# Filter out NA or invalid parameters
trace_params <- trace_params[!is.na(trace_params) & trace_params %in% param_names]
if (length(trace_params) == 0) {
  cat("Error: No valid parameters available for trace plots\n")
} else {
  cat("Selected parameters for trace plots:", paste(trace_params, collapse = ", "), "\n")
  
  # Set up PDF graphics device (save in current folder)
  pdf(file = file.path(getwd(), "enc.trace.plots.pdf"), 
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
    cat("Trace plots saved to enc.trace.plots.pdf\n")
  })
}
  
