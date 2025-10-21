library(zoo)
library(dplyr)
library(ggplot2)

## Functions ========== ========== ========== ========== ==========
set_wd <- function() {
  # set working directory to the current path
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

data_cleaning <- function(col) {
  # remove NA and use linear approx to interpolate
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

calculate_anomaly_score <- function(week, average_week) {
  # Merge week data with avg
  week <- week %>%
    mutate(Weekday = weekdays(Datetime)) %>%
    inner_join(average_week, by = c("Weekday", "Time"))

  # Calculate deviation
  deviation <- week$Global_intensity - week$avg_intensity
  score <- sqrt(mean(deviation^2, na.rm = TRUE))

  return(score)
}

calculate_time_index <- function(week_data) {
  first_datetime <- min(week_data$Datetime)

  week_data <- week_data %>%
    mutate(TimeIndex = as.numeric(difftime(Datetime, first_datetime, units = "mins")))

  return(week_data)
}

check_na <- function(df) {
  # Check if input is a data frame
  if (!is.data.frame(df)) {
    stop("Input must be a data frame")
  }

  # Calculate NA count for each column
  na_by_col <- sapply(df, function(x) sum(is.na(x)))

  # Calculate NA percentage for each column
  na_percent_by_col <- round(na_by_col / nrow(df) * 100, 2)

  # Create result data frame
  result <- data.frame(
    column = names(na_by_col),
    na_count = na_by_col,
    na_percent = na_percent_by_col
  )

  # Calculate overall statistics
  total_cells <- nrow(df) * ncol(df)
  total_na <- sum(na_by_col)
  total_percent <- round(total_na / total_cells * 100, 2)

  # Print results
  cat("\n=== NA Value Statistics Report ===\n")
  print(result)
  cat("\nTotal:\n")
  cat("Total cells:", total_cells, "\n")
  cat("Total NA values:", total_na, "\n")
  cat("Total NA percentage:", total_percent, "%\n")

  # Return result data frame for further analysis
  invisible(result)
}

## Main ========== ========== ========== ========== ==========
set_wd()

data <- read.table("Group_Assignment_Dataset.txt", header = TRUE, sep = ",")
data$Date <- as.Date(data$Date, format = "%d/%m/%Y")
data$Datetime <- as.POSIXct(paste(data$Date, data$Time), format = "%Y-%m-%d %H:%M:%S")
data <- data %>% select(-Date, -Time)

# Subset data from Jan 1, 2007 (Monday) - Dec 30, 2007 (Sunday) for 52 full weeks
data <- subset(data, format(Datetime, "%Y-%m-%d") != "2007-12-31")

data <- as.data.frame(lapply(data, data_cleaning))

# Only need the Date and Global_intensity columns
intensity <- select(data, Datetime, Global_intensity)
Sys.setlocale("LC_TIME", "en_US.UTF-8")
intensity <- mutate(intensity, Weekday = weekdays(Datetime))

# Split data by week
data_by_week <- split(intensity, as.numeric(format(intensity$Datetime, "%W")))

# finding smoothed weeks using rollmean k=8 for good luck (changeable 7-10)
# edge values are filled with the original values
smoothed_week <- lapply(data_by_week, function(week) {
  week %>%
    mutate(
      Time = format(Datetime, "%H:%M:%S"),
      Global_intensity = coalesce(
        rollmean(Global_intensity,
          k = 8, fill = NA,
          align = "center"
        ),
        Global_intensity
      )
    )
})

# rebind the smoothed weeks
binded_smoothed_week <- bind_rows(smoothed_week)

# Find the avg week
average_week <- binded_smoothed_week %>%
  group_by(Weekday, Time = format(Datetime, "%H:%M:%S")) %>%
  summarize(
    avg_intensity = mean(Global_intensity, na.rm = TRUE),
    Datetime = first(Datetime), # any arbitrary datetime from each group works here
    .groups = "drop"
  )

# Set weekday order
weekday_order <- c("Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday", "Sunday")
average_week$Weekday <- factor(average_week$Weekday, levels = weekday_order)
average_week <- average_week %>% arrange(Weekday, Time)

# a table of anomaly scores
anomaly_scores <- sapply(smoothed_week, calculate_anomaly_score, average_week = average_week)
anomaly_table <- data.frame(
  Week_ID = names(anomaly_scores),
  Anomaly_Score = anomaly_scores
) %>%
  arrange(Anomaly_Score)

print(anomaly_table)

# Max and min anomalies
min_anamoly <- smoothed_week[[anomaly_table$Week_ID[1]]]
max_anamoly <- smoothed_week[[anomaly_table$Week_ID[nrow(anomaly_table)]]]

max_anamoly <- calculate_time_index(max_anamoly)
min_anamoly <- calculate_time_index(min_anamoly)
average_week <- calculate_time_index(average_week)

# Combine the data for plotting
p <- ggplot() +
  # Plot 1: highest anomaly week
  geom_line(data = max_anamoly, aes(x = TimeIndex, y = Global_intensity, color = "Highest Anomaly Week"), linewidth = 0.5) +

  # Plot 2: lowest anomaly week
  geom_line(data = min_anamoly, aes(x = TimeIndex, y = Global_intensity, color = "Lowest Anomaly Week"), linewidth = 0.5) +

  # Plot 3: average smoothed week
  geom_line(data = average_week, aes(x = TimeIndex, y = avg_intensity, color = "Average Smoothened Week"), linewidth = 0.5) +

  # Labeling
  labs(title = "Comparison of Smoothened Weeks", x = "Weekday", y = "Global Intensity") +
  scale_x_continuous(
    breaks = seq(0, 10079, by = 1440),
    labels = c("Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday", "Sunday") # Labels for each day
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
print(p)
