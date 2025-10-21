library(zoo)
library(dplyr)
library(tidyr)
library(ggplot2)
library(depmixS4)
library(lubridate)
library(ggplot2)
library(gridExtra) # For displaying multiple plots on one page
library(factoextra) # Plot PCA
library(classInt) # discretize data
library(future) # parallel calculating
library(doFuture)
library(foreach) # parallel calculating
library(progressr)
## Functions ========== ========== ========== ========== ==========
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

convert_datetime <- function(df) {
  #' convert date and time to datetime
  df$Date <- as.Date(df$Date, format = "%d/%m/%Y")
  df$Datetime <- as.POSIXct(paste(df$Date, df$Time), format = "%Y-%m-%d %H:%M:%S")
  df <- df %>% dplyr::select(-Date, -Time)
  return(df)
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
  
  # interpolate NA linearly
  approx_data <- na.approx(col, maxgap = Inf, rule = 2, na.rm = FALSE)
  return(approx_data)
}

data_cleaning <- function(df) {
  #' use linear approx to impute NA and anomalies
  
  data <- as.data.frame(lapply(df, anomaly_na_approx))
  return(data)
}

half_int_binning <- function(values) {
  #' # round to half-int
  
  return(round(values * 2) / 2)
}

filter_complete_week <- function(data) {
  output <- data %>%
    mutate(
      week = isoweek(Datetime),
      year = isoyear(Datetime)
    ) %>%
    group_by(year, week) %>%
    mutate(days_in_week = n_distinct(date(Datetime))) %>%
    filter(days_in_week == 7) %>%
    ungroup() %>%
    select(-days_in_week)
}

select_time_window <- function(data, start_time, end_time, week_day) {
  start_time <- start_time
  end_time <- end_time
  data_f <- data %>% filter(
    wday(Datetime, week_start = 1) == week_day,
    hour(Datetime) >= start_time,
    hour(Datetime) < end_time
  )
  
  return(data_f)
}

downsampling <- function(data, sample_rate = "10 mins") {
  if (!is.null(sample_rate)) {
    data <- data %>%
      group_by(interval = floor_date(Datetime, unit = sample_rate)) %>%
      summarise(
        Datetime = first(Datetime),
        year = first(year),
        week = first(week),
        across(-c(Datetime, year, week), .fns = mean),
        .groups = "drop"
      )
  }
  
  return(data)
}

smart_binning <- function(data, method = "fisher") {
  #' Bin the data with specified method
  
  #' WHY NOT USE
  #' Quantile Binning / Equal-frequency: multiple intervals point at the same value.
  #' Value contains observation's status information.
  #' Equal-Width Intervals: exist empty intervals.
  #' K-means: reply on the initials, intervals need to match the number of peeks.
  #' Kernel Density Estimation: O(n^2), low performance, hard to
  #' implement,
  #' Jenks Natural Breaks: O(n^2 * k), low performance
  #'
  #' USE
  #' Fisher-Jenks: O(n * k * log(n)), faster Jenks Natural Breaks
  
  # voltage_fisher <- classIntervals(data$Voltage,
  #   n = 7, style = method
  # )
  # voltage_binned <- findInterval(voltage_fisher$var,
  #   voltage_fisher$brks,
  #   rightmost.closed = TRUE
  # )
  
  # too slow, change n from 9 to 5
  reactive_power_fisher <- classIntervals(data$Global_reactive_power,
                                          n = 5, style = method
  )
  reactive_power_binned <- findInterval(reactive_power_fisher$var,
                                        reactive_power_fisher$brks,
                                        rightmost.closed = TRUE
  )
  
  sub_metering_1_fisher <- classIntervals(data$Sub_metering_1,
                                          n = 4, style = method
  )
  sub_metering_1_binned <- findInterval(sub_metering_1_fisher$var,
                                        sub_metering_1_fisher$brks,
                                        rightmost.closed = TRUE
  )
  
  sub_metering_2_fisher <- classIntervals(data$Sub_metering_2,
                                          n = 4, style = method
  )
  sub_metering_2_binned <- findInterval(sub_metering_2_fisher$var,
                                        sub_metering_2_fisher$brks,
                                        rightmost.closed = TRUE
  )
  
  intensity_fisher <- classIntervals(data$Global_intensity,
                                     n = 5, style = method
  )
  intensity_binned <- findInterval(intensity_fisher$var,
                                   intensity_fisher$brks,
                                   rightmost.closed = TRUE
  )
  
  # replace the original data with binned data
  data_binned <- data
  # data_binned$Voltage <- voltage_binned
  data_binned$Global_reactive_power <- reactive_power_binned
  data_binned$Global_intensity <- intensity_binned
  data_binned$Sub_metering_1 <- sub_metering_1_binned
  data_binned$Sub_metering_2 <- sub_metering_2_binned
  
  return(data_binned)
}

rename_lagged_column <- function(col_name) {
  #' rename the lagged column
  
  return(paste(col_name, "lagged", sep = "_"))
}

create_lagged_data <- function(data) {
  # create lagged data
  data_lagged <- data %>%
    mutate(across(everything(), dplyr::lag)) %>%
    select(-Datetime, -week, -year) %>%
    rename_with(rename_lagged_column, .cols = everything())
  
  # Select the last data of the first week to fill the first NA row
  first <- data %>%
    filter(year == min(year)) %>%
    filter(week == min(week)) %>%
    arrange(Datetime) %>%
    slice_tail(n = 1) %>%
    select(-Datetime, -week, -year)
  
  data_lagged[1, ] <- first
  data <- cbind(data, data_lagged)
  
  return(data)
}

create_k_fold_data <- function(data, k, seed = 155, shuffle = TRUE) {
  set.seed(seed)
  
  # get unique week-year combo and shuffle
  unique_weeks <- unique(data[c("week", "year")])
  n_weeks <- nrow(unique_weeks)
  fold_size <- floor(n_weeks / k)
  
  # calculate remaining weeks
  remaining_weeks <- n_weeks - (fold_size * k)
  
  # create fold indices
  fold_indices <- rep(1:k, each = fold_size)
  
  # add extra weeks to each fold averagely
  if (remaining_weeks > 0) {
    extra_folds <- rep(1:remaining_weeks, each = 1)
    fold_indices <- c(fold_indices, extra_folds)
    fold_indices <- sort(fold_indices)
  }
  
  # assign weeks to fold
  if (shuffle) {
    week_with_fold <- unique_weeks %>%
      mutate(random_order = sample(n_weeks)) %>%
      arrange(random_order) %>%
      select(-random_order) %>%
      mutate(fold = fold_indices)
  } else {
    week_with_fold <- unique_weeks %>%
      mutate(fold = fold_indices)
  }
  
  # merge with the original data
  data_with_folds <- data %>%
    arrange(Datetime) %>%
    left_join(week_with_fold, by = c("week", "year"))
  
  # list fold information
  fold_info <- week_with_fold %>%
    group_by(fold) %>%
    summarise(
      size = n(),
      .groups = "drop"
    )
  
  # verify
  check_order <- data_with_folds %>%
    group_by(year, week) %>%
    summarise(
      is_ordered = all(diff(as.numeric(Datetime)) > 0),
      .groups = "drop"
    )
  
  return(list(
    data = data_with_folds,
    fold_info = fold_info,
    order_check = check_order
  ))
}

## Main ========== ========== ========== ========== ==========

# choose preferred functions
handle_conflict()