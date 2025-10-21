library(zoo)
library(dplyr)
library(ggplot2)
library(depmixS4)
library(lubridate)
library(ggplot2)
library(gridExtra)  # For displaying multiple plots on one page
## Functions ========== ========== ========== ========== ==========

set_wd <- function() {
  #' set working directory to the current path
  script_path <- commandArgs(trailingOnly = FALSE)
  script_path <- grep("--file=", script_path, value = TRUE)
  script_path <- sub("--file=", "", script_path)
  
  if (length(script_path) > 0) {
    setwd(dirname(script_path))
  } else {
    # if run in RStudio
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
      setwd(dirname(rstudioapi::getSourceEditorContext()$path))
    }
  }
}
handle_conflict <- function() {
  #' Check function conflicts in interactive mode and specify preferred functions
  
  # check conflict in interactive mode
  if (interactive()) {
    library(conflicted)
  }
  
  # choose preferred function
  if (requireNamespace("conflicted", quietly = TRUE)) {
    conflicted::conflict_prefer("select", "dplyr")
    conflicted::conflict_prefer("filter", "dplyr")
  }
}
anomaly_na_approx <- function(col) {
  #' use linear approx to impute NA and anomalies for each column
  
  # if col isn't numeric, there's nothing to remove/interpolate
  if (!is.numeric(col)) {
    return(col)
  }
  
  # wipe anomalous data
  col_scaled <- scale(col)
  
  anomalies <- abs(col_scaled) > 3
  col[anomalies] <- NA
  
  # interpolate data
  valid_index <- which(!is.na(col))
  na_index <- which(is.na(col))
  
  if (length(na_index) == 0) {
    return(col)
  }
  
  approx_data <- approx(x = valid_index, y = col[valid_index], xout = na_index)
  col[na_index] <- approx_data$y
  
  return(col)
}
data_cleaning <- function(df) {
  #' use linear approx to impute NA and anomalies
  
  data <- as.data.frame(lapply(df, anomaly_na_approx))
  return(data)
}
convert_datetime <- function(df) {
  #' convert date and time to datetime
  
  df$Date <- as.Date(df$Date, format = "%d/%m/%Y")
  df$Datetime <- as.POSIXct(paste(df$Date, df$Time), format = "%Y-%m-%d %H:%M:%S")
  df <- df %>% dplyr::select(-Date, -Time)
  return(df)
}

discretize <- function(values) {
  return(round(values * 2) / 2) # So it can round to half ints
}

### Main ========== ========== ========== ========== ==========

set_wd()
handle_conflict()

## Part 1: 

# create datetime and clean NA and anomalies
data <- read.table("Group_Assignment_Dataset.txt", header = TRUE, sep = ",")
data <- convert_datetime(data)
data <- data_cleaning(data)

# Select Monday morning as the time window
start_time <- 8
end_time <- 16
monday_morning_data <- data %>% filter(
  wday(Datetime, week_start = 1) == 1,
  hour(Datetime) >= start_time,
  hour(Datetime) < end_time
)
ntimes_vector <- rep(480, 53) # num observations from 8am to 4pm

# depmix
set.seed(1)
start_states <- 4
end_states <- 16
fit_result <- data.frame(
  logLik = numeric(end_states - start_states + 1),
  BIC = numeric(end_states - start_states + 1)
)
for (states in start_states:end_states) {
  mod <- depmix(
    response = Global_active_power ~ 1, data = monday_morning_data,
    nstates = states,
    family = gaussian(),
    ntimes = ntimes_vector
  )
  mod_fit <- fit(mod)
  row_index <- states - start_states + 1
  fit_result[row_index, "logLik"] <- logLik(mod_fit)
  fit_result[row_index, "BIC"] <- BIC(mod_fit)
}

# ========== Add: Record states information for each loop, for comparison in Part 2 ==========
fit_result$States <- seq(from = start_states, to = end_states, by = 1)
# ==========

# plot loglik and BIC
lik_p <- ggplot(fit_result, aes(x = start_states:end_states, y = logLik)) +
  geom_line(linewidth = 1, color = "blue") +
  labs(
    title = "Log-likelihood",
    x = "Number of States",
    y = "Log-likelihood"
  ) +
  theme_light()

bic_p <- ggplot(fit_result, aes(x = start_states:end_states, y = BIC)) +
  geom_line(linewidth = 1, color = "red") +
  labs(
    title = "BIC",
    x = "Number of States",
    y = "BIC"
  ) +
  theme_light()

print(lik_p)
print(bic_p)


# ========== ========== ========== ========== ==========

## Part 2: Discretization of the continuous variable and retraining the HMM
num_states <- seq(4, 16, by=2)

# Discretize to half int
discretized_data <- monday_morning_data
discretized_data$Global_active_power <- discretize(monday_morning_data$Global_active_power)


# training the HMM 
log_likelihood_discretized <- numeric(length(num_states))
BIC_discretized <- numeric(length(num_states))

# inference for HMM with different state numbers on discretized data
for (i in seq_along(num_states)) {
  model_discretized <- depmix(Global_active_power ~ 1, data = discretized_data, 
                              nstates = num_states[i], family = multinomial(), ntimes = ntimes_vector)
  fit_model_discretized <- fit(model_discretized)
  
  log_likelihood_discretized[i] <- logLik(fit_model_discretized)
  BIC_discretized[i] <- BIC(fit_model_discretized)
  
  cat("States:", num_states[i], "Discretized Log-Likelihood:", log_likelihood_discretized[i], 
      "\nDiscretized BIC:", BIC_discretized[i], "\n")
}

# comparing Log-Likelihood values
# ========== Modification: filter correct Continuous LogLik by num_states from fit_result ==========
subset_cont <- fit_result[ fit_result$States %in% num_states, ]  # Corresponding to even states
comparison <- data.frame(
  States = num_states,
  Continuous_Log_Likelihood = subset_cont$logLik,
  Discretized_Log_Likelihood = log_likelihood_discretized
)

# ========== Add: Print the result of compare ==========
cat("\n========== comparison table ==========\n")
print(comparison)
cat("======================================\n")

# ==========

plot(num_states, log_likelihood_discretized, type = "b", pch = 19, col = "blue",
     xlab = "Number of States", ylab = "Log-Likelihood",
     main = "Log-Likelihood (discretized data)", 
     ylim = c(min(log_likelihood_discretized) - 200, max(log_likelihood_discretized) + 200))

plot(num_states, BIC_discretized, type = "b", pch = 19, col = "red",
     xlab = "Number of States" , ylab = "BIC",
     main = "BIC (discretized data)", 
     ylim = c(min(BIC_discretized) - 500, max(BIC_discretized) + 500))


# discrete data plot ======================================

# Create Histogram for Continuous Raw Data
p1 <- ggplot(monday_morning_data, aes(x = Global_active_power)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(title = "Continuous Data Distribution",
       x = "Global Active Power",
       y = "Frequency") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

# Create Bar Plot for Discretized Data
p2 <- ggplot(discretized_data, aes(x = factor(Global_active_power))) +
  geom_bar(fill = "salmon", color = "black", alpha = 0.7) +
  labs(title = "Discretized Data Distribution (0.5 Interval)",
       x = "Discretized Global Active Power",
       y = "Frequency") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1))

# Display Plots in Grid
grid.arrange(p1, p2, ncol = 1)

# Density Comparison Plot
p3 <- ggplot() +
  geom_density(data = monday_morning_data, aes(x = Global_active_power, fill = "Continuous Data"), 
               alpha = 0.5) +
  geom_density(data = discretized_data, aes(x = Global_active_power, fill = "Discretized Data"), 
               alpha = 0.5) +
  scale_fill_manual(values = c("Continuous Data" = "skyblue", "Discretized Data" = "salmon")) +
  labs(title = "Continuous vs Discretized Data Density Comparison",
       x = "Global Active Power",
       y = "Density",
       fill = "Data Type") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        legend.position = "bottom")

# Display Density Comparison Plot
print(p3)

# Print summary data
cat("Number of Unique Values After Discretization:", 
    length(unique(discretized_data$Global_active_power)), "\n")
cat("All Unique Discretized Values:", 
    sort(unique(discretized_data$Global_active_power)), "\n")



