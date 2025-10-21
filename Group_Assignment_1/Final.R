library(ggplot2)
library(corrplot)
library(dplyr)
library(zoo)
library(rstudioapi)

## Functions ====
# interpolate the NA values
interpolate_na <- function(col) {
  # if col is char
  if (is.character(col)) {
    return(col)
  }

  valid_index <- which(!is.na(col))
  na_index <- which(is.na(col))

  # col has no NA, just return
  if (length(na_index) == 0) {
    return(col)
  }

  approx_data <- approx(x = valid_index, y = col[valid_index], xout = na_index)
  result <- col
  result[na_index] <- approx_data$y
  return(result)
}

# calculate number of abnormalies and percentage
count_abnormalies <- function(col) {
  result <- scale(col)
  abnormalies <- abs(result) > 3
  num_abnormalies <- sum(abnormalies)
  num_data <- length(col)
  abnormalies_percent <- (num_abnormalies / num_data) * 100
  return(
    list(
      num_abnormalies = num_abnormalies,
      num_data = num_data,
      abnormalies_percent = abnormalies_percent
    )
  )
}

time_to_sec <- function(time_str) {
  hms_time <- strptime(time_str, format = "%H:%M:%S")
  return(hms_time$hour * 3600 + hms_time$min * 60 + hms_time$sec)
}

night_hack <- function(data) {
  # Midnight - 7:30 AM: 25200-52200 seconds
  data$TimeAsSeconds <- ifelse(data$TimeAsSeconds <= 27000, data$TimeAsSeconds + 25200,
    # 5:00 PM - Midnight: 61200-86400(25200 diff) --> 0-25200 (for continuous data)
    ifelse(data$TimeAsSeconds >= 61200 & data$TimeAsSeconds <= 86400,
      data$TimeAsSeconds - 61200, NA
    )
  ) ## no other val possible
  return(data)
}

# Linear and poly fitting
perform_fitting <- function(data) {
  fit_linear <- lm(avg_intensity ~ TimeAsSeconds, data = data)

  fit_poly <- lm(avg_intensity ~ poly(TimeAsSeconds, 8, raw = FALSE), data = data)

  data$fit_linear <- predict(fit_linear)
  data$fit_poly <- predict(fit_poly)

  return(data)
}

# Day + night plot
plot_regression_results <- function(data_weekdays, data_weekends, label, time_period) {
  p <- ggplot() +
    geom_line(data = data_weekdays, aes(x = TimeAsSeconds, y = avg_intensity, color = "Weekday Avg Intensity")) +
    geom_line(data = data_weekdays, aes(x = TimeAsSeconds, y = fit_linear, color = "Weekday Linear Fit"), linewidth = 1, alpha = 0.75) +
    geom_line(data = data_weekdays, aes(x = TimeAsSeconds, y = fit_poly, color = "Weekday Polynomial Fit"), linetype = "dotdash", linewidth = 1) +
    geom_line(data = data_weekends, aes(x = TimeAsSeconds, y = avg_intensity, color = "Weekend Avg Intensity")) +
    geom_line(data = data_weekends, aes(x = TimeAsSeconds, y = fit_linear, color = "Weekend Linear Fit"), linewidth = 1, alpha = 0.75) +
    geom_line(data = data_weekends, aes(x = TimeAsSeconds, y = fit_poly, color = "Weekend Polynomial Fit"), linetype = "dotdash", linewidth = 1) +
    labs(title = label, x = "Time", y = "Global Intensity") +
    scale_color_manual(values = c(
      "Weekday Avg Intensity" = "#FF6969",
      "Weekday Linear Fit" = "#FF0000",
      "Weekday Polynomial Fit" = "#F00000",
      "Weekend Avg Intensity" = "#6969FF",
      "Weekend Linear Fit" = "#0000FF",
      "Weekend Polynomial Fit" = "#0000F0"
    ), name = "Legend") +
    theme_minimal()

  if (time_period == "day") {
    # Daytime: 07:30am (27000 sec) to 05:00pm (61200 sec)
    breaks <- seq(27000, 61200, by = 3600) # per hour
    labels <- c("07:30", "08:30", "09:30", "10:30", "11:30", "12:30", "13:30", "14:30", "15:30", "16:30")
    p <- p + scale_x_continuous(breaks = breaks, labels = labels, limits = c(27000, 61200))
  } else if (time_period == "night") {
    # Nighttime: 5:00pm (night_hack adjusted 0-25200 sec) to 12:00pm + 00:00am to 7:30am (night_hack adjusted 25200-52200 sec)
    breaks <- seq(0, 52200, by = 3600)
    labels <- c(
      "17:00", "18:00", "19:00", "20:00", "21:00", "22:00", "23:00", "00:00",
      "01:00", "02:00", "03:00", "04:00", "05:00", "06:00", "07:00"
    )
    p <- p + scale_x_continuous(breaks = breaks, labels = labels, limits = c(0, 52200))
  }
  return(p)
}


## Main ====
# Part 1 ======================================================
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

# load data
econs_data <- read.table("Group_Assignment_Dataset.txt",
  header = TRUE,
  sep = ","
)

head(which(is.na(econs_data), arr.ind = TRUE), n = 10)

# use lapply to keep the original type of each column
approxed_data <- as.data.frame(lapply(econs_data, function(col) {
  if (is.numeric(col)) {
    return(interpolate_na(col))
  } else {
    return(col)
  }
}))

# calculate z-score of each features
zscore_data_list <- lapply(approxed_data[, 3:ncol(approxed_data)], count_abnormalies)
zscore_data <- data.frame(do.call(rbind, zscore_data_list))

# unlist
zscore_data <- data.frame(lapply(zscore_data, unlist))

total_abnormalies_percent <- (sum(zscore_data$num_abnormalies) /
  sum(zscore_data$num_data)) * 100
print(sprintf("Total abnormal percentage: %.2f%%", total_abnormalies_percent))

## Grabbing week 22 subset
approxed_data$Date <- as.Date(approxed_data$Date, format = "%d/%m/%Y")
print(head(approxed_data$Date))
# Find the first date
start_date <- min(approxed_data$Date)
start_date <- as.Date(start_date)
week_22_begin <- start_date + (21 * 7)

# End = (Sunday) of week 22
week_22_end <- week_22_begin + 6

print("extracting data between the following dates:")
print(week_22_begin)
print(week_22_end)

week_22_data <- subset(approxed_data, Date >= week_22_begin & Date <= week_22_end)
# Part 2 ======================================================
## Main ====
data_for_cor <- week_22_data[, c(
  "Global_active_power",
  "Global_reactive_power",
  "Voltage",
  "Global_intensity",
  "Sub_metering_1",
  "Sub_metering_2",
  "Sub_metering_3"
)]

# calculate correlation
cor_matrix <- cor(data_for_cor, method = "pearson")
print("Pearson Correlation Matrix:")
print(cor_matrix)

# plot
corrplot(
  cor_matrix,
  method = "color",
  type = "upper",
  tl.col = "black",
  tl.srt = 45,
  addCoef.col = "black"
)

# Part 3 ======================================================
data_part3 <- week_22_data
data_part3$DateTime <- as.POSIXct(strptime(paste(week_22_data$Date, week_22_data$Time), format = "%Y-%m-%d %H:%M:%S"))

Sys.setlocale("LC_TIME", "C")
data_part3$DayType <- ifelse(weekdays(data_part3$DateTime) %in% c("Saturday", "Sunday"), "Weekend", "Weekday")

# Selecting 7:30 am to 5 pm as day, and the rest is night (from pdf example)
day_start <- strptime("07:30:00", format = "%H:%M:%S")
day_end <- strptime("17:00:00", format = "%H:%M:%S")

day_time <- subset(data_part3, data_part3$Time >= format(day_start, "%H:%M:%S") & data_part3$Time <= format(day_end, "%H:%M:%S"))
night_time <- subset(data_part3, data_part3$Time <= format(day_start, "%H:%M:%S") | data_part3$Time >= format(day_end, "%H:%M:%S"))

# Weekday avg
weekday_day_avg <- day_time %>%
  filter(DayType == "Weekday") %>%
  group_by(Time) %>%
  summarise(avg_intensity = mean(Global_intensity))

weekday_night_avg <- night_time %>%
  filter(DayType == "Weekday") %>%
  group_by(Time) %>%
  summarise(avg_intensity = mean(Global_intensity))

# Weekend avg
weekend_day_avg <- day_time %>%
  filter(DayType == "Weekend") %>%
  group_by(Time) %>%
  summarise(avg_intensity = mean(Global_intensity))

weekend_night_avg <- night_time %>%
  filter(DayType == "Weekend") %>%
  group_by(Time) %>%
  summarise(avg_intensity = mean(Global_intensity))



# Convert all hours and minutes to seconds for regression
weekday_day_avg$TimeAsSeconds <- time_to_sec(weekday_day_avg$Time)
weekday_night_avg$TimeAsSeconds <- time_to_sec(weekday_night_avg$Time)
weekday_night_avg <- night_hack(weekday_night_avg)

weekend_day_avg$TimeAsSeconds <- time_to_sec(weekend_day_avg$Time)
weekend_night_avg$TimeAsSeconds <- time_to_sec(weekend_night_avg$Time)
weekend_night_avg <- night_hack(weekend_night_avg)

# performing fitting
weekday_day_avg <- perform_fitting(weekday_day_avg)
weekday_night_avg <- perform_fitting(weekday_night_avg)

weekend_day_avg <- perform_fitting(weekend_day_avg)
weekend_night_avg <- perform_fitting(weekend_night_avg)

# plot the results
day <- plot_regression_results(weekday_day_avg, weekend_day_avg, label = "Daytime global Intensity", time_period = "day")
night <- plot_regression_results(weekday_night_avg, weekend_night_avg, label = "Nighttime global Intensity", time_period = "night")
print(day)
print(night)


#################################################
# GG Everyone goodwork frfr
