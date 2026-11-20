
# =====================================================================.
# FUNCTION IMPLEMENTING RANDOM FOREST (for main) -
# =====================================================================.


new_RF <- function(num_trees=300, n_split_variables=NULL, s = 123, high_cost=3, medium_cost=2, low_cost=1, use_aggressiveness=FALSE, train, valid, clinical_data) {
  
  set.seed(s)
  library(randomForest)
  library(ranger)
  library(iml)
  library(caret)
  
  choosen_treshold = 1003.5
  
  clinical_data$rapid_growth = ifelse(clinical_data$duration < choosen_treshold, 1, 0)
  clinical_data$aggressiveness = ifelse(clinical_data$upgrading == 0, 0, 
                                        ifelse(clinical_data$rapid_growth == 0 & clinical_data$upgrading == 1, 1, 
                                               ifelse(clinical_data$rapid_growth == 1 & clinical_data$upgrading == 1, 2, NA)))
  
  # Add clinical data to specific train and validation sets
  train <- cbind(clinical_data[rownames(train),], train)
  valid <- cbind(clinical_data[rownames(valid),], valid)
  
  idxs_train <- c(which(colnames(train)=="rapid_growth"), which(colnames(train)=="duration"))
  idxs_valid <- c(which(colnames(valid)=="rapid_growth"), which(colnames(valid)=="duration"))
  
  if(length(idxs_train) > 0) train <- train[, -idxs_train]
  if(length(idxs_valid) > 0) valid <- valid[, -idxs_valid]
  
  train$upgrading <- as.factor(train$upgrading)
  train$aggressiveness <- as.factor(train$aggressiveness)
  valid$upgrading <- as.factor(valid$upgrading)
  valid$aggressiveness <- as.factor(valid$aggressiveness)
  
  # Determine target variable and columns to keep/remove
  if(use_aggressiveness) {
    target_col <- "aggressiveness"
    remove_col <- "upgrading"
    cat("Using 'aggressiveness' as target variable (3 levels: 0, 1, 2)\n")
  } else {
    target_col <- "upgrading"
    remove_col <- "aggressiveness"
    cat("Using 'upgrading' as target variable (2 levels: 0, 1)\n")
  }
  
  
  # Define the weights for cost-sensitive model
  if(use_aggressiveness) {
    # When using aggressiveness as target, assign weights based on class
    train_weights <- ifelse(train$aggressiveness == 0, low_cost, 
                            ifelse(train$aggressiveness == 2, high_cost, 
                                   ifelse(train$aggressiveness == 1, medium_cost, 1)))
  } else {
    # When using upgrading as target, use original logic with aggressiveness for weight calculation
    train_weights <- ifelse(train$upgrading == 0, low_cost, 
                            ifelse(train$aggressiveness == 2, high_cost, 
                                   ifelse(train$aggressiveness == 1, medium_cost, 1)))
  }
  
  train_weights <- train_weights[rownames(train)] 
     
  train <- train[, -which(colnames(train) == remove_col)]
  valid <- valid[, -which(colnames(valid) == remove_col)]
  
  names(train_weights) <- rownames(train)
  
  if(is.null(n_split_variables)){
    n_split_variables = floor(sqrt(ncol(train))) 
  }
  
  # cat("p = ", ncol(train), " n_split_variables = ", n_split_variables, "\n\n\n")
  
  #-----------------------------STANDARD RANDOM FOREST MODEL------------------------------------
  formula_str <- paste(target_col, "~ .")
  model_standard <- randomForest(as.formula(formula_str), data = train, ntree = num_trees, 
                                 proximity = TRUE, mtry = n_split_variables)
  
  # Get predictions from standard model
  preds_standard <- predict(model_standard, newdata = valid)
  
  #-----------------------------COST-SENSITIVE RANDOM FOREST MODEL------------------------------ 
  model_cost <- ranger(
    formula = as.formula(formula_str),
    data = train,
    num.trees = num_trees,
    mtry = n_split_variables,
    importance = "permutation",
    probability = FALSE,
    classification = TRUE,
    case.weights = train_weights,
    sample.fraction = 0.8,
    replace = TRUE,
    verbose = FALSE
  )
  
  # Get predictions from cost-sensitive model
  preds_cost <- predict(model_cost, data = valid)$predictions

  # Print information about predictions
  cat("\n=== PREDICTIONS FOR TARGET VARIABLE:", toupper(target_col), "===\n")
  cat("Number of predictions (Standard RF):", length(preds_standard), "\n")
  cat("Number of predictions (Cost-Sensitive RF):", length(preds_cost), "\n")
  
  # Return the two prediction vectors
  results <- list(
    target_variable = target_col,
    predictions_standard = preds_standard,
    predictions_cost_sensitive = preds_cost,
    model_standard = model_standard,
    model_cost_sensitive = model_cost,
    train_data = train,
    valid_data = valid
  )
  
  return(results)
}
