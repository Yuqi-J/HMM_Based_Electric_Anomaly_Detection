library(zoo)
library(dplyr)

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

convert_datetime <- function(df) {
  #' convert date and time to datetime
  df$Date <- as.Date(df$Date, format = "%d/%m/%Y")
  df$Datetime <- as.POSIXct(paste(df$Date, df$Time), format = "%Y-%m-%d %H:%M:%S")
  df <- df %>% dplyr::select(-Date, -Time)
  return(df)
}

anomaly_na_approx <- function(col) {
  #' use linear approx to impute NA and anomalies for each column
  
  # if col isn't numeric, do not interpolate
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

## Main ========== ========== ========== ========== ==========
set_wd()
handle_conflict()

# create datetime and clean NA and anomalies
raw_data <- read.table("TermProjectData.txt", header = TRUE, sep = ",")
raw_data <- convert_datetime(raw_data)
raw_data <- data_cleaning(raw_data)

# interpolate NA in datetime
raw_data$Datetime <- na.approx(raw_data$Datetime, maxgap = Inf, 
                               rule = 2, na.rm = FALSE)
raw_data$Datetime <- as.POSIXct(raw_data$Datetime, origin = "1970-01-01", 
                                tz = "UTC")
raw_data$Datetime <- format(raw_data$Datetime, "%Y-%m-%d %H:%M:%S")
write.csv(raw_data, file = "TermProjectData.csv", row.names = FALSE)