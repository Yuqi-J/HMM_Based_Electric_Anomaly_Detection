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

cross_validate_depmix <- function(data, seed = 155, start_state = 4,
                                  end_state = 4, state_step = 2,
                                  workers = 8) {
  # determine number of folds
  if ("fold" %in% colnames(data)) {
    k <- max(pull(data, "fold"))
  } else {
    message("Data has no been split into folds.")
    return()
  }

  states_num <- floor((end_state - start_state) / state_step) + 1
  tasks <- k * states_num
  cat("Total tasks:", tasks, "\n")
  tryCatch(
    {
      # create multiple sessions
      if (workers > 0 && workers <= tasks) {
        plan(multisession, workers = workers)
      } else if (workers == 0 || workers > tasks) {
        plan(multisession, workers = tasks)
      }

      # default output
      cv_result <- data.frame(
        fold = NA,
        state = NA,
        BIC = NA,
        logLik_train = NA,
        logLik_test = NA
      )

      handlers("progress")
      with_progress({
        p <- progressor(steps = tasks)

        state_list <- seq(from = start_state, to = end_state, by = state_step)

        # train depmix for each fold
        cv_result <- foreach(
          fold_num = 1:k,
          .combine = dplyr::bind_rows,
          .inorder = TRUE,
          .errorhandling = "pass",
          .verbose = FALSE,
          .options.future = list(
            globals = TRUE,
            .packages = c("depmixS4"),
            seed = seed
          )
        ) %:%
          foreach(
            state = state_list, .combine = dplyr::bind_rows, .inorder = TRUE,
            .errorhandling = "pass",
            .verbose = FALSE,
            .options.future = list(
              globals = TRUE,
              .packages = c("depmixS4"),
              seed = seed
            )
          ) %dofuture% {
            # create dir and write cross validation result
            dir.create("./log", recursive = TRUE, showWarnings = FALSE)
            
            # create log file
            cv_log_file <- paste0(
              "./log/error_log_cross_validate_fold_",
              fold_num, ".txt"
            )

            tryCatch(
              {
                # default output
                output <- data.frame(
                  fold = fold_num,
                  state = NA,
                  BIC = NA,
                  logLik_train = NA,
                  logLik_test = NA
                )

                # Prepare training and testing set
                X_train <- data %>% filter(fold != fold_num)
                X_test <- data %>% filter(fold == fold_num)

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

                # train depmix
                output <- train_depmix_inner(
                  X_train, X_test, state,
                  ntimes_vec_train,
                  ntimes_vec_test
                )

                output <- output %>%
                  mutate(
                    fold = fold_num
                  ) %>%
                  select(fold, everything()) %>%
                  arrange(fold, state)

                return(output)
              },
              error = function(e) {
                # write log
                write(
                  paste(
                    "Error in fold", fold_num,
                    "state", state,
                    ": ", conditionMessage(e)
                  ),
                  file = cv_log_file
                )

                message(paste(
                  "Error in fold", fold_num,
                  "state", state,
                  ": ", conditionMessage(e)
                ))

                # show message
                output <- data.frame(
                  fold = fold_num,
                  state = NA,
                  BIC = NA,
                  logLik_train = NA,
                  logLik_test = NA
                )

                return(output)
              },
              finally = {
                cat(
                  "Finish validating fold", fold_num,
                  "state", state, "!\n\n"
                )
                p() # update progressor
              }
            )
            return(output)
          }
      })
    },
    error = function(e) {
      message(paste("Cross validation error:", conditionMessage(e)))
      cv_result <- data.frame(
        fold = NA,
        state = NA,
        BIC = NA,
        logLik_train = NA,
        logLik_test = NA
      )
    },
    finally = {
      cat("Finish cross validation!\n")
      print(cv_result)
      future::plan(sequential) # switch to serial mode
      closeAllConnections() # close all connections
      gc() # garbage cleaning
    }
  )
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
data_binned <- smart_binning(data_d)

# add lagged data
data_binned <- create_lagged_data(data_binned)

# create folded data
fold_result <- create_k_fold_data(data = data_binned, k = 10, shuffle = TRUE)

# perform cross validation to find the best state number
cat("Start cross validation.\n")
cv_time <- system.time({
  cv_result <- cross_validate_depmix(
    fold_result$data,
    seed = 155,
    start_state = 4, end_state = 8, state_step = 2,
    workers = 11
  )
})

# create dir and write cross validation result
dir.create("./result/cross_validation", recursive = TRUE, showWarnings = FALSE)

write.csv(cv_result,
  file = "./result/cross_validation/test.csv",
  row.names = FALSE
)

# write the run time to a file
time_result <- data.frame(
  user_self = cv_time["user.self"],
  system_self = cv_time["sys.self"],
  user_child = cv_time["user.child"],
  system_child = cv_time["sys.child"],
  elapsed = cv_time["elapsed"],
  total_cpu = sum(cv_time[c(
    "user.self", "sys.self",
    "user.child", "sys.child"
  )])
)

write.csv(
  time_result,
  file = "./result/cross_validation/cv_runtime_test.csv",
  row.names = FALSE
)

## plot ========== ========== ========== ==========
p1 <- ggplot(data = cv_result, aes(
  x = state, y = logLik_test,
  color = as.factor(fold), group = fold
)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", margin = margin(b = 15)),
    axis.title = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.position = "right",
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_line(color = "gray95")
  ) +
  scale_color_brewer(palette = "Spectral") +
  labs(
    title = "Test Log-liklihood of Full Data Cross Validation",
    x = "States",
    y = "logLik of test data set",
    color = "Fold Number"
  )

p2 <- ggplot(data = cv_result, aes(
  x = state, y = BIC,
  color = as.factor(fold), group = fold
)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", margin = margin(b = 15)),
    axis.title = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.position = "right",
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_line(color = "gray95")
  ) +
  scale_color_brewer(palette = "Spectral") +
  labs(
    title = "BIC of Full Data Cross Validation",
    x = "States",
    y = "BIC",
    color = "Fold Number"
  )

plot_list <- c(p1, p2)
out <- lapply(plot_list, print)