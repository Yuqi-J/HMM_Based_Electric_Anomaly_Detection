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

## Environment Setting ========== ========== ========== ========== ==========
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

# set working directory to the current directory
set_wd()

# import utility functions
source("./utility_functions.r")

## Functions ========== ========== ========== ========== ==========

detect_anomaly <- function(X_train, X_test, state){
  # calculate ntimes of training data set
  ntimes_train <- X_train %>%
    group_by(year, week) %>%
    summarise(
      ntimes = n(),
      .groups = "drop"
    ) %>%
    pull(ntimes)
  
  # train HMM to detect anomaly
  train_model <- depmix(
    response = list(
      Voltage ~ Global_intensity_lagged,
      Global_reactive_power ~ Sub_metering_1_lagged
      + Sub_metering_2_lagged + Global_intensity_lagged
    ),
    data = X_train,
    family = list(gaussian(), multinomial()),
    nstates = state,
    ntimes = ntimes_train
  )
  
  fit_model <- fit(train_model, method = "EM",
                   emcontrol = em.control(
                     maxit = 1000,
                     tol = 1e-6,
                     crit = "relative",
                     random.start = TRUE
                   ),
                   verbose = TRUE
  )
  
  check_result <- data.frame(
    fold = numeric(),
    logLik_check = numeric()
  )
  
  for (i in 1:10) {
    cat("Start checking fold", i, "\n")
    X_check <- filter(X_test, fold == i)
    
    # calculate ntimes of training data set
    ntimes_check <- X_check %>%
      group_by(year, week) %>%
      summarise(
        ntimes = n(),
        .groups = "drop"
      ) %>%
      pull(ntimes)
    
    # set testing model
    check_model <- depmix(
      response = list(
        Voltage ~ Global_intensity_lagged,
        Global_reactive_power ~ Sub_metering_1_lagged
        + Sub_metering_2_lagged + Global_intensity_lagged
      ),
      data = X_check,
      family = list(gaussian(), multinomial()),
      nstates = state,
      ntimes = ntimes_check
    )
    
    # transfer parameters
    pars <- getpars(fit_model, which = "pars")
    check_model <- setpars(check_model, pars)
    
    # detect anomaly
    result <- forwardbackward(check_model)
    
    # output logLik
    output <- data.frame(
      fold = i,
      logLik_check = as.numeric(result$logLike) / nrow(X_check)
    )
    
    check_result <- check_result %>%
      bind_rows(output)
  }
  
  return(check_result)
}

## Main ========== ========== ========== ========== ==========

# read data
raw_data <- read.csv("TermProjectData.csv")
raw_data$Datetime <- as.POSIXct(raw_data$Datetime,
                                format = "%Y-%m-%d %H:%M:%S",
                                tz = "UTC"
)

# filter out the complete week
data <- filter_complete_week(raw_data)

# Z-score scale
data_z <- scale(data %>% select(-c("Datetime", "week", "year")))
data_z <- as.data.frame(data_z)
data_z <- cbind.data.frame(data_z, data[, c("Datetime", "week", "year")])

# select features based on PCA result
data_p <- data_z %>% select(-c(Sub_metering_3, Global_active_power))

# Select Wednesday morning as the time window
data_f <- select_time_window(data_p,
                             start_time = 9, end_time = 15,
                             week_day = 3
)

# down sampling
data_d <- downsampling(data_f, sample_rate = "10 mins")

# discretize data
cat("Start discretization.\n")
data_binned <- smart_binning(data_f)

# add lagged data
data_binned <- create_lagged_data(data_binned)

# read data that has been perform moving average
data_ma <- read.csv("TermProjectData_ma.csv")
data_ma$Datetime <- as.POSIXct(
  data_ma$Datetime,
  format = "%Y-%m-%d %H:%M:%S",
  tz = "UTC"
)

# filter out complete week
data_ma <- filter_complete_week(data_ma)

# z-score scale
data_ma_z <- scale(data_ma %>% select(-c("Datetime", "week", "year")))
data_ma_z <- as.data.frame(data_ma_z)
data_ma_z <- cbind.data.frame(data_ma_z, data_ma[, c("Datetime", "week", "year")])


# select features based on PCA result
data_ma_p <- data_ma_z %>% select(-c(Sub_metering_3, Global_active_power))

# Select Wednesday morning as the time window
data_ma_f <- select_time_window(data_ma_p,
                             start_time = 9, end_time = 15,
                             week_day = 3
)

# select data that needs to be checked
data_ma_a <- data_ma_f %>%
  filter(year == 2009)

# discretize the anomaly-detecting data
cat("Start discretizing the data that needs to be checked.\n")
data_binned_a <- smart_binning(data_ma_a)

data_binned_a <- create_lagged_data(data_binned_a)

# split into 10 subsets
data_a_fold_result <- create_k_fold_data(data_binned_a, k = 10, shuffle = FALSE)
data_a_fold <- data_a_fold_result$data

# gain train data set
X_train <- data_binned %>%
  filter(
    year >= 2006,
    year <= 2008
  )

check_result <- detect_anomaly(X_train, data_a_fold, state = 12)

# read cross validation result to compare
cv_result <- read.csv("./result/cross_validation/10_folds_full_start_4_end_20.csv")
loglik_base <- cv_result %>%
  filter(state == state) %>%
  summarise(
    loglik_mean = mean(logLik_test)
  ) %>%
  pull()

# extract the start date and end state of each fold
start_end_date <- data_a_fold %>%
  group_by(fold) %>%
  summarise(
    start_datetime = first(Datetime),
    end_datetime = last(Datetime),
    .groups = "drop"
  )

loglik_diff <- check_result %>%
  mutate(
    loglik_base = loglik_base,
    loglik_difference = logLik_check - loglik_base
    ) %>%
  merge(start_end_date, by = "fold") %>%
  select(c(fold, start_datetime, end_datetime, everything())) %>%
  arrange(loglik_difference)


print(loglik_diff)

# create dir and write anomaly detection result
dir.create("./result/anomaly_detection", recursive = TRUE, showWarnings = FALSE)

write.csv(loglik_diff,
          file = "./result/anomaly_detection/state_12_by_week.csv",
          row.names = FALSE)
