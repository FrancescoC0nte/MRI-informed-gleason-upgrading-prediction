
# =====================================================================.
# TRIALS OF RANDOM FOREST MODEL IN VARIOUS DATASETS -
# =====================================================================.


# Load and prepare the imaging datasets (MRI) ---------------------------
df_list <- list(
  readRDS("Data/tempo2_ADC_pirads.rds"),
  readRDS("Data/tempo2_T1_pirads.rds"),
  readRDS("Data/tempo2_T2_pirads.rds")
)

# Remove clinical columns from the imaging data frames, as they 
# will be dynamically merged inside the build_random_forest function.
clinical_cols <- c("upgrading", "ipsa", "psad", "age", "pos_ratio", "aggressiveness", "duration")

for (i in seq_along(df_list)) {
  cols_idx <- which(colnames(df_list[[i]]) %in% clinical_cols)
  df_list[[i]][, cols_idx] <- NULL
}

# Load supporting clinical data ----------------------------------------
df_clinical_data <- readRDS("Data/dati_clinici_num.rds")


# Running a single isolated Random Forest ------------------------------
results_single <- build_random_forest(
  df_list[[1]], df_list[[2]], df_list[[3]], 
  clinical_data       = df_clinical_data,
  all                 = 0, adc = 1, t1 = 0, t2 = 0,
  high_cost           = 2.5, medium_cost = 1.5, low_cost = 1, 
  s                   = 123, 
  use_aggressiveness  = FALSE
)


# Performance matrices: Automation via configurations ------------------

# Initialize empty 4x4 matrices
row_col_names <- c("ALL", "ADC", "T1", "T2")
result_mat_standard      <- matrix(NA, nrow = 4, ncol = 4, dimnames = list(row_col_names, row_col_names))
result_mat_cost          <- matrix(NA, nrow = 4, ncol = 4, dimnames = list(row_col_names, row_col_names))
sensitivity_mat_standard <- matrix(NA, nrow = 4, ncol = 4, dimnames = list(row_col_names, row_col_names))
sensitivity_mat_cost     <- matrix(NA, nrow = 4, ncol = 4, dimnames = list(row_col_names, row_col_names))

# Define the experiments to run cleanly (Mapping: row/col -> parameter flags)
experiment_grid <- list(
  list(r = "ALL", c = "ALL", params = c(all=1, adc=0, t1=0, t2=0)),
  list(r = "ADC", c = "ADC", params = c(all=0, adc=1, t1=0, t2=0)),
  list(r = "T1",  c = "T1",  params = c(all=0, adc=0, t1=1, t2=0)),
  list(r = "T2",  c = "T2",  params = c(all=0, adc=0, t1=0, t2=1)),
  list(r = "ADC", c = "T1",  params = c(all=0, adc=1, t1=1, t2=0)),
  list(r = "ADC", c = "T2",  params = c(all=0, adc=1, t1=0, t2=1)),
  list(r = "T1",  c = "T2",  params = c(all=0, adc=0, t1=1, t2=1))
)

# Iteratively execute experiments to populate the matrices ------------
for (exp in experiment_grid) {
  
  # Execute the function using the configured parameters
  res <- build_random_forest(
    df_list[[1]], df_list[[2]], df_list[[3]], 
    clinical_data      = df_clinical_data,
    all                = exp$params["all"],
    adc                = exp$params["adc"],
    t1                 = exp$params["t1"],
    t2                 = exp$params["t2"],
    high_cost          = 2.5, 
    medium_cost        = 1.5, 
    low_cost           = 1, 
    s                  = 123, 
    use_aggressiveness = FALSE
  )
  
  # Assign results to the corresponding matrix cells
  result_mat_standard[exp$r, exp$c]      <- res$avg_accuracy_standard
  result_mat_cost[exp$r, exp$c]          <- res$avg_accuracy_cost
  sensitivity_mat_standard[exp$r, exp$c] <- res$avg_sensitivity_standard
  sensitivity_mat_cost[exp$r, exp$c]     <- res$avg_sensitivity_cost
}