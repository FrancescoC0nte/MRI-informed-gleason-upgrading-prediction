

######################### FINAL MAIN CODE ####################################

# This is the final script collecting the methodology that lead to the most 
# satisfying results, which are reported in the Final Poster (see Project poster.png)
# displayed in the conference.

# In particular,in the following we have:
# 1) the loading of the definitive datasets, resulting from the 
#     pre-processing made in the previous scripts;
# 
# 2) the definition of the 3 classes categorical variable, denoted "aggressiveness",
#     taking into account the growing velocity of the tumor. 
#     The goal is to define in a meaningful statistical way, a threshold for the 
#     rapidity of growth to be used in order to identify cases with "rapid_growth";
# 
# 3) Evaluation of the ensemble models on the dataset in a k-fold fashion;
# 
# 4) Aggregation and display of the results.

#############################################################################.


library(caret)
library(e1071)
library(dplyr)

# 1. Load data -------------------------------------------------------------
df_list <- list(
  readRDS("Data/tempo2_ADC_pirads.rds"),
  readRDS("Data/tempo2_T1_pirads.rds"),
  readRDS("Data/tempo2_T2_pirads.rds")
)

df_clinical_data <- readRDS("Data/clinical_data/dati_clinici_num.rds")







# 2. Define aggressiveness target variable (3 classes) ---------------------

## 2.1 Hierarchical clustering tree: Choice of AS duration treshold  -----------

# Tree implementation
library(tree)
df_clinical_data$upgrading = factor(df_clinical_data$upgrading)
ALB= tree(upgrading~duration , data = df_clinical_data)
x11()
plot(ALB)
text(ALB,pretty=0)

# Pruning
set.seed(101)
CVTREE = cv.tree(ALB, FUN=prune.misclass)	


# cross-validating the tree in order to find the "best split"
x11()
plot(CVTREE$size , CVTREE$dev , type='b')

PRUNE = prune.misclass(ALB, best=2)
x11()
plot(PRUNE)
text(PRUNE, pretty=0)

plot(df_clinical_data$duration[df_clinical_data$upgrading==1],
     df_clinical_data$age[df_clinical_data$upgrading==1], col = "red",
     pch= 16, xlab='AS duration',ylab = 'Age')
points(df_clinical_data$duration[df_clinical_data$upgrading==0],
       df_clinical_data$age[df_clinical_data$upgrading==0], col = "blue")
abline(v=1798, col = 'black')
abline(v=1003.5, col = 'black')



## 2.2 Feature implementation --------------------------------------------------

# Theoretically the most convenient split is made in duration = 1798 corresponding to the first split
# We will implement 1003.5 (second split) since we want to be restrictive in defining a "rapid growth tumor"
choosen_treshold = 1003.5


df_clinical_data$rapid_growth <- ifelse(df_clinical_data$duration < choosen_threshold, 1, 0)
df_clinical_data$aggressiveness <- ifelse(
  df_clinical_data$upgrading == 0, 0,
  ifelse(
    df_clinical_data$rapid_growth == 0 & df_clinical_data$upgrading == 1, 1,
    ifelse(
      df_clinical_data$rapid_growth == 1 & df_clinical_data$upgrading == 1, 2, NA
    )
  )
)



# 3. Main evaluation --------------------------------------------------

## Helper function for data splitting ------------------------------------
split_data <- function(df, prop = 0.7) {
  idx <- sample(seq_len(nrow(df)), size = floor(prop * nrow(df)))
  list(
    train = df[idx, , drop = FALSE],
    valid = df[-idx, , drop = FALSE]
  )
}

## Initialize metrics storage list ---------------------------------------
metrics <- list(
  accuracy_STDRF_SVM = numeric(0),
  accuracy_COSTRF_SVM = numeric(0),
  sensitivity_class0_STDRF_SVM = numeric(0),
  sensitivity_class1_STDRF_SVM = numeric(0),
  sensitivity_class2_STDRF_SVM = numeric(0),
  sensitivity_class0_COSTRF_SVM = numeric(0),
  sensitivity_class1_COSTRF_SVM = numeric(0),
  sensitivity_class2_COSTRF_SVM = numeric(0)
)

n_iter <- 50  # Number of iterations



## Evaluation loop ---------------------------------------
for (i in 1:n_iter) {
  
  # Data splitting and missing value handling
  split <- split_data(df_list[[1]])
  train <- na.omit(split$train)
  valid <- na.omit(split$valid)
  
  # Merge imaging features with clinical data
  train <- cbind(df_clinical_data[rownames(train), ], train)
  valid <- cbind(df_clinical_data[rownames(valid), ], valid)
  
  # Model training: Random Forest (Standard & Cost-Sensitive)
  source("Code/Utility/Random_forest_function.R")
  results_RF <- new_RF(
    clinical_data = df_clinical_data,
    high_cost = 2.5, medium_cost = 1.5, low_cost = 1,
    s = 86, use_aggressiveness = TRUE, train = train, valid = valid
  )
  
  # Model training: Support Vector Machine (SVM)
  source("Code/Utility/SVM_function.R")
  pred_SVM <- svm_prediction(train_data = train, test_data = valid, target_flag = 1)
  
  # Construct prediction data frame for ensemble evaluation
  pred_df <- data.frame(
    std_RF = results_RF$predictions_standard,
    cost_RF = results_RF$predictions_cost_sensitive,
    SVM = pred_SVM,
    actual_aggressiveness = df_clinical_data[rownames(valid), "aggressiveness"]
  )
  
  # Custom ensemble voting logic function 
  custom_vote <- function(rf_pred, svm_pred) {
    result <- numeric(length(rf_pred))
    for (i in 1:length(rf_pred)) {
      rf <- rf_pred[i]
      svm <- svm_pred[i]
      if (rf == 0 && svm == 0) {
        result[i] <- 0
      } else if ((rf == 0 && svm == 1) || (rf == 1 && svm == 0) || (rf == 1 && svm == 1)) {
        result[i] <- 1
      } else if ((rf == 1 && svm == 2) || (rf == 2 && svm == 1) || (rf == 2 && svm == 2)) {
        result[i] <- 2
      } else if (rf == 0 && svm == 2) {
        result[i] <- 1
      } else if (rf == 2 && svm == 0) {
        result[i] <- 1
      } else {
        result[i] <- NA
      }
    }
    return(result)
  }
  
  # Apply ensemble voting rules
  pred_df$STDRF_SVM <- custom_vote(pred_df$std_RF, pred_df$SVM)
  pred_df$COSTRF_SVM <- custom_vote(pred_df$cost_RF, pred_df$SVM)
  
  # Compute overall accuracy metrics
  metrics$accuracy_STDRF_SVM[i] <- mean(pred_df$STDRF_SVM == pred_df$actual_aggressiveness)
  metrics$accuracy_COSTRF_SVM[i] <- mean(pred_df$COSTRF_SVM == pred_df$actual_aggressiveness)
  
  # Compute class-specific sensitivity metrics
  for (class in 0:2) {
    true_pos_STD <- sum(pred_df$actual_aggressiveness == class & pred_df$STDRF_SVM == class)
    true_pos_COST <- sum(pred_df$actual_aggressiveness == class & pred_df$COSTRF_SVM == class)
    actual_pos <- sum(pred_df$actual_aggressiveness == class)
    
    if (actual_pos > 0) {
      metrics[[paste0("sensitivity_class", class, "_STDRF_SVM")]][i] <- true_pos_STD / actual_pos
      metrics[[paste0("sensitivity_class", class, "_COSTRF_SVM")]][i] <- true_pos_COST / actual_pos
    } else {
      metrics[[paste0("sensitivity_class", class, "_STDRF_SVM")]][i] <- NA
      metrics[[paste0("sensitivity_class", class, "_COSTRF_SVM")]][i] <- NA
    }
  }
}





# 4. Aggregate and display final performance results ---------------------------
results <- lapply(metrics, function(x) {
  if (all(is.na(x))) return(NA)
  mean(x, na.rm = TRUE)
})

# Print formatted final results output 
cat("=== Final Metrics ===\n")
cat(sprintf("Accuracy STDRF+SVM: %.3f\n", results$accuracy_STDRF_SVM))
cat(sprintf("Accuracy COSTRF+SVM: %.3f\n", results$accuracy_COSTRF_SVM))
cat("\nSensitivity per class (STDRF+SVM):\n")
cat(sprintf("Class 0: %.3f\n", results$sensitivity_class0_STDRF_SVM))
cat(sprintf("Class 1: %.3f\n", results$sensitivity_class1_STDRF_SVM))
cat(sprintf("Class 2: %.3f\n", results$sensitivity_class2_STDRF_SVM))
cat("\nSensitivity per class (COSTRF+SVM):\n")
cat(sprintf("Class 0: %.3f\n", results$sensitivity_class0_COSTRF_SVM))
cat(sprintf("Class 1: %.3f\n", results$sensitivity_class1_COSTRF_SVM))
cat(sprintf("Class 2: %.3f\n", results$sensitivity_class2_COSTRF_SVM))



