
# =====================================================================.
# FUNCTION IMPLEMENTING SVM (for main) -
# =====================================================================.


# SVM prediction function ------------------------------------------------

svm_prediction <- function(train_data, test_data, target_flag = 0) {
  
  # Select target variable name based on the flag ------------------------
  target_name <- ifelse(target_flag == 0, "upgrading", "aggressiveness")
  
  # Handle missing values by omitting rows ------------------------------
  train_data <- na.omit(train_data)
  test_data <- na.omit(test_data)
  
  # Prepare feature matrices and target vectors -------------------------
  X_train <- train_data[, !(names(train_data) %in% target_name)]
  y_train <- train_data[[target_name]]
  y_train <- as.factor(y_train)
  X_test <- test_data[, !(names(test_data) %in% target_name)]
  
  # Compute balanced class weights for handling imbalances --------------
  freq <- table(y_train)
  total <- sum(freq)
  n_classes <- length(freq)
  class_weights <- total / (n_classes * freq)
  names(class_weights) <- levels(y_train)
  
  # Perform hyperparameter tuning on the cost parameter -----------------
  tune_result <- tune(
    svm,
    y_train ~ .,
    data = data.frame(X_train, y_train),
    kernel = "linear",
    type = "C-classification",
    class.weights = class_weights,
    ranges = list(cost = c(0.01, 0.1, 1, 10)),
    scale = TRUE
  )
  
  best_model <- tune_result$best.model
  
  # Generate predictions on the test set --------------------------------
  predictions <- predict(best_model, X_test)
  
  return(predictions)
}