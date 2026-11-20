

# =====================================================================.
# TRIALS OF SVM MODEL IN VARIOUS DATASETS -
# =====================================================================.


# 1. Initialization ---------------------------------------------------------

graphics.off()
rm(list = ls())
cat("\014")

set.seed(123)           # Ensure reproducibility
library(caret)          # Classification utilities (e.g., createDataPartition and confusionMatrix)
library(e1071)          # Support Vector Machines
library(pROC)           # Compute the Area Under the ROC Curve (AUC)
library(smotefamily)    # Synthetic Minority Over-sampling Technique (SMOTE)
library(dplyr)          # Merge datasets



# 2. Dataset selection ------------------------------------------------------

# Set to TRUE to load PCA-reduced data; set to FALSE to load Varimax-rotated data
choose_dataset <- TRUE  

if (choose_dataset) {
  # Load PCA-reduced datasets
  tempo1_ADC_def <- readRDS("../Data/data_after_pca/tempo1_ADC_def.rds")  
  tempo1_T1_def <- readRDS("../Data/data_after_pca/tempo1_T1_def.rds")    
  tempo1_T2_def <- readRDS("../Data/data_after_pca/tempo1_T2_def.rds")    
  tempo2_ADC_def <- readRDS("../Data/data_after_pca/tempo2_ADC_def.rds")  
  tempo2_T1_def <- readRDS("../Data/data_after_pca/tempo2_T1_def.rds")    
  tempo2_T2_def <- readRDS("../Data/data_after_pca/tempo2_T2_def.rds")   
} else {
  # Load Varimax-rotated datasets
  tempo1_ADC_def <- readRDS("../Data/data_after_varimax/tempo1_ADC_def.rds")
  tempo1_T1_def <- readRDS("../Data/data_after_varimax/tempo1_T1_def.rds")
  tempo1_T2_def <- readRDS("../Data/data_after_varimax/tempo1_T2_def.rds")
  tempo2_ADC_def <- readRDS("../Data/data_after_varimax/tempo2_ADC_def.rds")
  tempo2_T1_def <- readRDS("../Data/data_after_varimax/tempo2_T1_def.rds")
  tempo2_T2_def <- readRDS("../Data/data_after_varimax/tempo2_T2_def.rds")
}



# Store the selected datasets in a named list
datasets <- list(
  T1_ADC = tempo1_ADC_def,
  T1_T1  = tempo1_T1_def,
  T1_T2  = tempo1_T2_def,
  T2_ADC = tempo2_ADC_def,
  T2_T1  = tempo2_T1_def,
  T2_T2  = tempo2_T2_def
)





# 3. Exploratory data analysis ------------------------------------------------

# Remove observations containing missing values
dati <- na.omit(tempo1_ADC_def)

# Select numeric variables for the correlation analysis
dati_numeric <- dati[, sapply(dati, is.numeric)]
cor_matrix <- cor(dati_numeric)

# Display the correlation matrix
print(round(cor_matrix, 2))

# Visualize the correlation matrix
library(corrplot)
corrplot(cor_matrix, method = "color", type = "upper", 
         tl.cex = 0.7, number.cex = 0.7, 
         tl.col = "black", diag = FALSE)








# 4. Data preprocessing ------------------------------------------------------


# Select the dataset to analyze
dati <- tempo2_ADC_def

# Check for missing values and remove incomplete observations
sum(is.na(dati))
dati <- na.omit(dati)

# Separate the target variable from the predictors
X <- dati[, !(names(dati) %in% "upgrading")]
y <- dati$upgrading
y <- as.factor(y)



# 5. Individual models -------------------------------------------------------

## 5.1 SVM with cross-validation ----------------------------------------------

# Combine predictors and target into a single data frame
df <- data.frame(X, upgrading = y)

# Set up the cross-validation procedure
ctrl <- trainControl(
  method = "cv",                # Use k-fold cross-validation
  number = 5,                   # Number of folds
  classProbs = TRUE,            # Required to compute the AUC
  summaryFunction = twoClassSummary,
  savePredictions = "final"     # Retain out-of-fold predictions for further analysis
)

# Rename the target levels to ensure compatibility with twoClassSummary
df$upgrading <- factor(df$upgrading, levels = c(0, 1), labels = c("X0", "X1"))

# Train a linear SVM using cross-validation and tune the cost parameter
svm_cv <- train(
  upgrading ~ .,
  data = df,
  method = "svmLinear",
  trControl = ctrl,
  tuneGrid = expand.grid(C = c(0.01, 0.1, 1, 10)),
  metric = "ROC",       # Use AUC as the optimization metric
  preProcess = c("center", "scale")
)

# Inspect cross-validation results
print(svm_cv)
plot(svm_cv)

# Evaluate predictions on the cross-validation folds
confusionMatrix(svm_cv$pred$pred, svm_cv$pred$obs)

# Compute the Area Under the ROC Curve (AUC)
roc_obj <- roc(svm_cv$pred$obs, svm_cv$pred$X1)
auc(roc_obj)
plot(roc_obj, col = "darkgreen", main = "Cross-Validated ROC Curve")

# Estimate feature importance (applicable to the linear kernel)
importance_df <- varImp(svm_cv)$importance
importance_df <- importance_df[order(-importance_df$X1), , drop = FALSE]
print(head(importance_df, 10))




## 5.2 SVM with SMOTE ---------------------------------------------------------

# Inspect the class distribution in the training set
table(y_train)

# Identify the minority class
minority_class <- names(which.min(table(y_train)))

# Encode the minority class as 1 and the majority class as 0
y_train_bin <- ifelse(y_train == minority_class, 1, 0)

# Apply SMOTE using five nearest neighbors (K = 5)
smote_output <- SMOTE(X_train, y_train_bin, K = 5)

# Extract the synthetic predictors and binary target labels
X_train_smote <- smote_output$data[, 1:(ncol(X_train))]  # Resampled predictor variables
y_train_smote_bin <- smote_output$data$class             # Binary target variable

# Restore the original factor levels in the resampled target
y_train_smote <- factor(ifelse(y_train_smote_bin == 1, minority_class, setdiff(levels(y_train), minority_class)))





## 5.3 SVM fitting and hyperparameter tuning ---------------------------------

# Fit the SVM model to the resampled training data 
svm_model <- svm(
  x = X_train_smote,
  y = y_train_smote,
  kernel = "linear",            # Use a linear decision boundary
  type = "C-classification",    # Perform classification with a factor response
  cost = 1,                     # Penalize classification errors; larger values impose a stronger penalty
  scale = TRUE,                 # Scale predictors internally
  probability = TRUE            # Return class probabilities in addition to predicted labels
)

# Generate predictions for the test set
predictions <- predict(svm_model, X_test)

# Evaluate model performance on the test set
confusionMatrix(predictions, y_test)

# Compute the AUC and plot the ROC curve
svm_probs <- predict(svm_model, X_test, probability = TRUE) # Estimate class probabilities for the test set
prob_values <- attr(svm_probs, "probabilities")[, "1"]      # Extract probabilities for the positive class ("1")
roc_obj <- roc(y_test, prob_values)                         # Construct the ROC curve object
auc(roc_obj)                                                # Report the AUC
plot(roc_obj, col = "blue", main = "ROC Curve")             # Visualize the ROC curve




# Optional: define class weights to address class imbalance
prior <- c(1/3, 2/3)
class_weights <- c('class1' = 1 / prior[1], 'class2' = 1 / prior[2]) 



# Tune the SVM cost parameter using cross-validation
tune_result <- tune(svm, y_train ~ ., data = data.frame(X_train, y_train),
                    kernel = "linear",
                    type = "C-classification",
                    ranges = list(cost = c(0.01, 0.1, 1, 10)),
                    scale = TRUE,
                    probability = TRUE)

best_svm <- tune_result$best.model # Selected cost value: 0.1
best_predictions <- predict(best_svm, X_test)

# Evaluate the tuned model on the test set
confusionMatrix(best_predictions, y_test)

# Compute the AUC and plot the ROC curve
svm_probs <- predict(best_svm, X_test, probability = TRUE) # Estimate class probabilities for the test set
prob_values <- attr(svm_probs, "probabilities")[, "1"]      # Extract probabilities for the positive class ("1")
roc_obj <- roc(y_test, prob_values)                         # Construct the ROC curve object
auc(roc_obj)                                                # Report the AUC
plot(roc_obj, col = "blue", main = "ROC Curve")             # Visualize the ROC curve




## 5.4 Feature importance and model interpretation ----------------------------

# Extract the linear SVM weights to assess feature importance
w <- t(best_svm$coefs) %*% best_svm$SV
feature_importance <- as.vector(w)
names(feature_importance) <- colnames(X_train)
importance_df <- data.frame(Feature = names(feature_importance),
                            Importance = abs(feature_importance))

# Rank features by decreasing importance
importance_df <- importance_df[order(-importance_df$Importance), ]

# Display the ten most important features
print(head(importance_df, 10))







# 6. Ensemble models ---------------------------------------------------------

## 6.1 Mean probability voting ------------------------------------------------

# Train an SVM and generate probability predictions for the test set
train_and_prob_predict <- function(data, name) {
  data <- na.omit(data)
  X <- data[, !(names(data) %in% "upgrading")]
  y <- as.factor(data$upgrading)
  
  set.seed(123)
  train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
  X_train <- X[train_idx, ]
  y_train <- y[train_idx]
  X_test  <- X[-train_idx, ]
  y_test  <- y[-train_idx]
  
  model <- svm(
    x = X_train,
    y = y_train,
    kernel = "linear",
    type = "C-classification",
    probability = TRUE
  )
  
  pred <- predict(model, X_test, probability = TRUE)
  prob <- attr(pred, "probabilities")[, "1"]
  
  result <- data.frame(
    patient_id = rownames(X_test),
    prob = prob,
    true_label = as.numeric(as.character(y_test))
  )
  names(result)[2] <- paste0("prob_", name)
  
  return(result)
}

# Collect test-set predictions from each dataset
results_list <- lapply(names(datasets), function(name) {
  train_and_prob_predict(datasets[[name]], name)
})

# Combine predictions across datasets by patient ID
merged <- Reduce(function(x, y) full_join(x, y, by = "patient_id"), results_list)

# Retrieve the true labels from the first available dataset
label_col <- grep("true_label", names(merged), value = TRUE)[1]
merged$true_label <- merged[[label_col]]

# Average predicted probabilities across the available models
prob_cols <- grep("^prob_", names(merged), value = TRUE)
merged$mean_prob <- rowMeans(merged[, prob_cols], na.rm = TRUE)

# Convert probabilities into class predictions using a 0.5 threshold
merged$final_pred <- ifelse(merged$mean_prob >= 0.5, 1, 0)

# Evaluate the ensemble using a confusion matrix and AUC
conf_mat <- table(Predicted = merged$final_pred, True = merged$true_label)
accuracy <- sum(diag(conf_mat)) / sum(conf_mat)
roc_obj <- roc(merged$true_label, merged$mean_prob)
auc_score <- auc(roc_obj)

# Display evaluation results
print(conf_mat)
cat("Accuracy (test set only):", round(accuracy, 3), "\n")
cat("AUC (test set only):", round(auc_score, 3), "\n")

# Plot the ROC curve
plot(roc_obj, main = "ROC Curve (Test Set Ensemble)", col = "darkgreen", lwd = 2)








## 6.2 Majority voting --------------------------------------------------------

# Train an SVM and return class-label predictions
train_and_predict_label <- function(data, name) {
  data <- na.omit(data)
  X <- data[, !(names(data) %in% "upgrading")]
  y <- as.factor(data$upgrading)
  
  set.seed(123)
  train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
  X_train <- X[train_idx, ]
  y_train <- y[train_idx]
  X_test  <- X[-train_idx, ]
  y_test  <- y[-train_idx]
  
  model <- svm(
    x = X_train,
    y = y_train,
    kernel = "linear",
    type = "C-classification"
  )
  
  pred <- predict(model, X_test)
  
  result <- data.frame(
    patient_id = rownames(X_test),
    pred = as.numeric(as.character(pred)),
    true_label = as.numeric(as.character(y_test))
  )
  names(result)[2] <- paste0("pred_", name)
  return(result)
}

# Apply the procedure to all datasets
results_list <- lapply(names(datasets), function(name) {
  train_and_predict_label(datasets[[name]], name)
})

# Combine predictions from all datasets
merged <- Reduce(function(x, y) full_join(x, y, by = "patient_id"), results_list)

# Retrieve the true labels from the first available dataset
label_col <- grep("true_label", names(merged), value = TRUE)[1]
merged$true_label <- merged[[label_col]]

# Identify the prediction columns
pred_cols <- grep("^pred_", names(merged), value = TRUE)

# Count positive votes for each observation
merged$sum_votes <- rowSums(merged[, pred_cols], na.rm = TRUE)
merged$vote_count <- apply(merged[, pred_cols], 1, function(x) sum(!is.na(x)))

# Assign class 1 only when it receives a strict majority of votes
merged$final_pred <- ifelse(merged$sum_votes > merged$vote_count / 2, 1, 0)

# Compute the confusion matrix and accuracy
conf_mat <- table(Predicted = merged$final_pred, True = merged$true_label)
accuracy <- sum(diag(conf_mat)) / sum(conf_mat)

# Optionally compute the ROC curve and AUC using the positive-vote proportion as a score
vote_proportion <- merged$sum_votes / merged$vote_count
roc_obj <- roc(merged$true_label, vote_proportion)
auc_score <- auc(roc_obj)

# Display evaluation results
print(conf_mat)
cat("Accuracy (majority vote):", round(accuracy, 3), "\n")
cat("AUC (vote proportion as score):", round(auc_score, 3), "\n")

# Plot the ROC curve
plot(roc_obj, main = "ROC Curve (Majority Voting Ensemble)", col = "purple", lwd = 2)








## 6.3 Conservative voting with cost tuning -----------------------------------

# Train the model and generate predictions
train_and_predict_label <- function(data, name) {
  data <- na.omit(data)
  X <- data[, !(names(data) %in% "upgrading")]
  y <- as.factor(data$upgrading)
  
  set.seed(123)
  train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
  X_train <- X[train_idx, ]
  y_train <- y[train_idx]
  X_test  <- X[-train_idx, ]
  y_test  <- y[-train_idx]
  
  train_df <- data.frame(X_train, y_train)
  
  # Tune the cost parameter using cross-validation
  tune_result <- tune(svm, y_train ~ ., data = train_df,
                      kernel = "linear",
                      ranges = list(cost = c(0.01, 0.1, 1, 10)))
  
  best_model <- tune_result$best.model
  print(summary(best_model))
  
  
  # Interpret the fitted model using feature importance
  
  # Extract the linear SVM weights to assess feature importance
  w <- t(best_model$coefs) %*% best_model$SV
  feature_importance <- as.vector(w)
  names(feature_importance) <- colnames(X_train)
  importance_df <- data.frame(Feature = names(feature_importance),
                              Importance = abs(feature_importance))
  
  # Rank features by decreasing importance
  importance_df <- importance_df[order(-importance_df$Importance), ]
  
  # Display the ten most important features
  print(head(importance_df, 10))
  
  
  # Evaluate the fitted model on the test set
  
  # Generate predictions for the test set
  pred <- predict(best_model, X_test)
  
  result <- data.frame(
    patient_id = rownames(X_test),
    pred = as.numeric(as.character(pred)),
    true_label = as.numeric(as.character(y_test))
  )
  names(result)[2] <- paste0("pred_", name)
  return(result)
}


# Generate predictions for each dataset
results_list <- lapply(names(datasets), function(name) {
  train_and_predict_label(datasets[[name]], name)
})

# Combine predictions across datasets
merged <- Reduce(function(x, y) full_join(x, y, by = "patient_id"), results_list)

# Retrieve the first available true-label column
label_col <- grep("true_label", names(merged), value = TRUE)[1]
merged$true_label <- merged[[label_col]]

# Select the prediction columns
pred_cols <- grep("^pred_", names(merged), value = TRUE)

# Conservative rule: predict class 1 if at least one model predicts class 1
merged$final_pred <- apply(merged[, pred_cols], 1, function(row) {
  if (any(row == 1, na.rm = TRUE)) return(1) else return(0)
})

# Evaluate model performance
conf_mat <- table(Predicted = merged$final_pred, True = merged$true_label)
accuracy <- sum(diag(conf_mat)) / sum(conf_mat)

# Compute the Area Under the ROC Curve (AUC): use number of models that voted 1 as "risk score"
merged$sum_votes <- rowSums(merged[, pred_cols] == 1, na.rm = TRUE)
merged$vote_count <- apply(merged[, pred_cols], 1, function(x) sum(!is.na(x)))
vote_proportion <- merged$sum_votes / merged$vote_count

roc_obj <- roc(merged$true_label, vote_proportion)
auc_score <- auc(roc_obj)

# Display evaluation results
print(conf_mat)
cat("Accuracy (conservative rule):", round(accuracy, 3), "\n")
cat("AUC (vote proportion):", round(auc_score, 3), "\n")

# Plot the ROC curve
plot(roc_obj, main = "ROC Curve (Conservative Rule Ensemble)", col = "red", lwd = 2)







## 6.4 Conservative voting with a common test set ----------------------------

# Retain complete observations and identify patients present in every dataset
datasets <- lapply(datasets, function(df) {
  df <- na.omit(df)
  df$patient_id <- rownames(df)
  return(df)
})

# Find the patient IDs shared by all datasets
common_patients <- Reduce(intersect, lapply(datasets, function(df) df$patient_id))

# Create a common training/test split based on the shared patients
set.seed(123)
test_patients <- sample(common_patients, size = round(0.2 * length(common_patients)))
train_patients <- setdiff(common_patients, test_patients)

# Train each model and generate predictions using the same test set
train_and_predict_shared <- function(df, name) {
  df <- df[df$patient_id %in% common_patients, ]
  X <- df[, !(names(df) %in% c("upgrading", "patient_id"))]
  y <- as.factor(df$upgrading)
  pid <- df$patient_id
  
  train_idx <- pid %in% train_patients
  test_idx <- pid %in% test_patients
  
  X_train <- X[train_idx, ]
  y_train <- y[train_idx]
  X_test  <- X[test_idx, ]
  y_test  <- y[test_idx]
  pid_test <- pid[test_idx]
  
  # Tune the cost parameter
  tune_result <- tune(svm, y_train ~ ., data = data.frame(X_train, y_train),
                      kernel = "linear", ranges = list(cost = c(0.01, 0.1, 1, 10)))
  best_model <- tune_result$best.model
  
  # Generate test-set predictions
  pred <- predict(best_model, X_test)
  
  result <- data.frame(
    patient_id = pid_test,
    pred = as.numeric(as.character(pred)),
    true_label = as.numeric(as.character(y_test))
  )
  names(result)[2] <- paste0("pred_", name)
  return(result)
}

# Fit the models across all datasets
results_list <- lapply(names(datasets), function(name) {
  train_and_predict_shared(datasets[[name]], name)
})

# Combine predictions across datasets
merged <- Reduce(function(x, y) full_join(x, y, by = "patient_id"), results_list)

# Retain the true labels (which should be identical across datasets)
merged$true_label <- merged$true_label.x
merged <- merged[, !grepl("true_label\\.", names(merged))]

# Conservative rule: predict class 1 if any model predicts class 1
pred_cols <- grep("^pred_", names(merged), value = TRUE)
merged$final_pred <- apply(merged[, pred_cols], 1, function(row) {
  if (any(row == 1, na.rm = TRUE)) return(1) else return(0)
})

# Evaluate model performance
conf_mat <- table(Predicted = merged$final_pred, True = merged$true_label)
accuracy <- sum(diag(conf_mat)) / sum(conf_mat)

# Compute the Area Under the ROC Curve (AUC) using vote proportion
merged$sum_votes <- rowSums(merged[, pred_cols] == 1, na.rm = TRUE)
merged$vote_count <- apply(merged[, pred_cols], 1, function(x) sum(!is.na(x)))
vote_proportion <- merged$sum_votes / merged$vote_count

roc_obj <- roc(merged$true_label, vote_proportion)
auc_score <- auc(roc_obj)

# Display evaluation results
print(conf_mat)
cat("Accuracy (shared test set):", round(accuracy, 3), "\n")
cat("AUC (vote proportion):", round(auc_score, 3), "\n")

# Plot the ROC curve
plot(roc_obj, main = "ROC Curve (Shared Test Set + Conservative Rule)", col = "darkgreen", lwd = 2)






