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
train_depmix <- function(X_train, X_test, seed = 155, start_state = 4,
                         end_state = 20, state_step = 2, workers = 0) {
  #' train depmix using the given data set

  # calculate ntimes
  ntimes_vec_train <- X_train %>%
    group_by(year, week) %>%
    summarise(
      ntimes = n(),
      .groups = "drop"
    ) %>%
    pull(ntimes)

  ntimes_vec_test <- X_test %>%
    group_by(year, week) %>%
    summarise(
      ntimes = n(),
      .groups = "drop"
    ) %>%
    pull(ntimes)

  state_list <- seq(from = start_state, to = end_state, by = state_step)

  tryCatch(
    {
      # create multiple sessions
      if (workers > 0 && workers <= length(state_list)) {
        plan(multisession, workers = workers)
      } else if (workers == 0 || workers > length(state_list)) {
        plan(multisession, workers = length(state_list))
      }

      # launch progress monitor
      handlers("progress")
      with_progress({
        # initiate progressor
        p <- progressor(along = state_list)

        # parallel training
        fit_result <- foreach(
          state = state_list, .combine = dplyr::bind_rows, .inorder = TRUE,
          .errorhandling = "pass",
          .verbose = FALSE,
          .options.future = list(
            globals = TRUE,
            .packages = c("depmixS4"),
            seed = seed
          )
        ) %dofuture% {
          tryCatch(
            {
              # create log file
              log_file <- paste0("./log/error_log_", state, ".txt")
              output <- train_depmix_inner(
                X_train, X_test, state,
                ntimes_vec_train,
                ntimes_vec_test
              )

              return(output)
            },
            error = function(e) {
              write(paste("Error in state", state, ":", conditionMessage(e)),
                file = log_file
              )
              message(paste("state", state, "error:", conditionMessage(e)))

              output <- data.frame(
                state = state,
                BIC = NA,
                logLik_train = NA,
                logLik_test = NA
              )
              return(output)
            },
            finally = {
              cat("Finish training state", state, "!\n\n")
              p() # update progressor
            }
          )
          return(output)
        }
      })
    },
    error = function(e) {
      message(paste("Depmix trainning error:", conditionMessage(e)))
      fit_result <- data.frame(
        state = NA,
        BIC = NA,
        logLik_train = NA,
        logLik_test = NA
      )
    },
    finally = {
      cat("Finish training depmix!\n")
      print(fit_result)
      future::plan(sequential) # switch to serial mode
      closeAllConnections() # close all connections
      gc() # garbage cleaning
    }
  )
  return(fit_result)
}

train_depmix_inner <- function(X_train, X_test, state,
                               ntimes_vec_train, ntimes_vec_test) {
  # create object cleaning list
  temp_objects <- c()

  # clean objects when exit the function
  on.exit({
    # look up and clean created objects
    existing_objects <- temp_objects[temp_objects %in% ls()]
    if (length(existing_objects) > 0) {
      rm(list = existing_objects)
      gc()
    }
  })

  # set training model
  train_model <- depmix(
    response = list(
      Voltage ~ Global_intensity_lagged,
      Global_reactive_power ~ Sub_metering_1_lagged
        + Sub_metering_2_lagged + Global_intensity_lagged
    ),
    data = X_train,
    family = list(gaussian(), multinomial()),
    nstates = state,
    ntimes = ntimes_vec_train
  )

  temp_objects <- c(temp_objects, "train_model")

  # fit
  fit_model <- fit(train_model,
    method = "EM",
    emcontrol = em.control(
      maxit = 1000,
      tol = 1e-6,
      crit = "relative",
      random.start = TRUE
    ),
    verbose = TRUE
  )

  temp_objects <- c(temp_objects, "fit_model")

  # set testing model
  test_model <- depmix(
    response = list(
      Voltage ~ Global_intensity_lagged,
      Global_reactive_power ~ Sub_metering_1_lagged
        + Sub_metering_2_lagged + Global_intensity_lagged
    ),
    data = X_test,
    family = list(gaussian(), multinomial()),
    nstates = state,
    ntimes = ntimes_vec_test
  )

  temp_objects <- c(temp_objects, "test_model")

  # transfer parameters
  pars <- getpars(fit_model, which = "pars")
  test_model <- setpars(test_model, pars)

  # test model
  test_result <- forwardbackward(test_model)

  # output logLik and BIC
  output <- data.frame(
    state = state,
    BIC = BIC(fit_model),
    logLik_train = as.numeric(logLik(fit_model)) / nrow(X_train),
    logLik_test = as.numeric(test_result$logLike) / nrow(X_test)
  )

  return(output)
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

# PCA
pca_result <- prcomp(select(data_z, -c(Datetime, week, year)),
  center = TRUE,
  scale. = FALSE
)
print(summary(pca_result))

# calculate variables' contribution
loadings <- pca_result$rotation
loadings_sqr <- loadings^2
var_contribution <- rowSums(loadings_sqr[, c(1:5)]) # PC1 to PC5
print(var_contribution)

# plot PCA
pca_p1 <- fviz_pca_var(pca_result) # Variables Plot
pca_p2 <- fviz_eig(pca_result) # Scree Plot
pca_p3 <- fviz_contrib(pca_result, choice = "var", axes = 1:5) # Contribution plot
plot_list <- list(pca_p1, pca_p2, pca_p3)
plot <- lapply(plot_list, print)

# PCA-filtered dataset
data_p <- data_z %>% select(-c(Sub_metering_3, Global_active_power))

# Select Wednesday morning as the time window
data_f <- select_time_window(data_p,
  start_time = 9, end_time = 15,
  week_day = 3
)

# discretize data
cat("Start discretization.\n")
data_binned <- smart_binning(data_f)

## plot ========== ========== ========== ==========
cat("Start plotting. \n")

p1 <- ggplot(data_f, aes(x = Voltage)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Voltage",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p2 <- ggplot(data_f, aes(x = Global_reactive_power)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Global Reactive Power",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p3 <- ggplot(data_f, aes(x = Sub_metering_1)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Sub_metering_1",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p4 <- ggplot(data_f, aes(x = Sub_metering_2)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Sub_metering_2",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p5 <- ggplot(data_f, aes(x = Global_intensity)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Global_intensity",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p6 <- ggplot(data_binned, aes(x = Voltage)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Voltage",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p7 <- ggplot(data_binned, aes(x = Global_reactive_power)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Global Reactive Power",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p8 <- ggplot(data_binned, aes(x = Sub_metering_1)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Sub_metering_1",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p9 <- ggplot(data_binned, aes(x = Sub_metering_2)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Sub_metering_2",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p10 <- ggplot(data_binned, aes(x = Global_intensity)) +
  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black", alpha = 0.7) +
  labs(
    title = "Continuous Data Distribution",
    x = "Global_intensity",
    y = "Frequency"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

plot_list <- list(p1, p2, p3, p4, p5, p6, p7, p8, p9, p10)
plot <- lapply(plot_list, print)
