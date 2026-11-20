

# =====================================================================.
# PCA -
# =====================================================================.


# REQUIRED SCRIPTS: ------------------------------------------------------------

# To run this script you have to have run the following scripts:
# - 1-Project_data_cleaning.R

# SCRIPT OUTPUT: ---------------------------------------------------------------

# This script outputs the following objects:
# - PCA conducted on both tempo1 and tempo2 for all the sequence types

# Load necessary libraries
library(mvtnorm) # to deal with multivariate normal distributions
library(car) # "Companion to Applied Regression" for regression analysis



# 1 PCA ON TEMPO1 T1 -----------------------------------------------------------

## 1.2 Remove columns with zero variance and non-numerical ---------------------

# Logical vector = 1 if variance is different from zero
pca_cols <- sapply(tempo1_T1[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
# How many cols do we remove?
sum(!(pca_cols)) # 3
# Remove zero variance columns
tempo1_T1_pca_ready <- tempo1_T1[, pca_cols]
rm(pca_cols)

## 1.3 PCA ---------------------------------------------------------------------

# We use the function prcomp() rather than princomp() because the numerical method
# uses SVD and hence, it can support n<p.

tempo1_T1.pca <- prcomp(tempo1_T1_pca_ready, scale. = TRUE)
rm(tempo1_T1_pca_ready)
summary(tempo1_T1.pca)

# Note: this pca method returns a maximum of n-1 (or p) components, in our case 107.

## 1.4 Analysis ----------------------------------------------------------------
# Standard deviation of the components
tempo1_T1.pca$sdev
# Proportion of variance explained by each PC
tempo1_T1.pca$sdev^2 / sum(tempo1_T1.pca$sdev^2)
# Cumulative proportion of explained variance
cumsum(tempo1_T1.pca$sdev^2) / sum(tempo1_T1.pca$sdev^2)

# 2 PCA TEMPO1 T2 --------------------------------------------------------------

## 2.1 Remove columns with zero variance and non-numerical ---------------------

pca_cols <- sapply(tempo1_T2[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo1_T2_pca_ready <- tempo1_T2[, pca_cols]
rm(pca_cols)

## 2.2 PCA ---------------------------------------------------------------------

tempo1_T2.pca <- prcomp(tempo1_T2_pca_ready, scale. = TRUE)
rm(tempo1_T2_pca_ready)

# Note: this pca method returns a maximum of n-1 (or p) components, in our case 147.

# 3 PCA TEMPO1 ADC -------------------------------------------------------------

## 3.1 Remove columns with zero variance and non-numerical ---------------------

pca_cols <- sapply(tempo1_ADC[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo1_ADC_pca_ready <- tempo1_ADC[, pca_cols]
rm(pca_cols)

## 3.2 PCA ---------------------------------------------------------------------

tempo1_ADC.pca <- prcomp(tempo1_ADC_pca_ready, scale. = TRUE)
rm(tempo1_ADC_pca_ready)

# 4 PCA TEMPO2 T1 -------------------------------------------------------------

## 4.1 Remove columns with zero variance and non-numerical ---------------------

pca_cols <- sapply(tempo2_T1[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo2_T1_pca_ready <- tempo2_T1[, pca_cols]
rm(pca_cols)

## 4.2 PCA ---------------------------------------------------------------------

tempo2_T1.pca <- prcomp(tempo2_T1_pca_ready, scale. = TRUE)
rm(tempo2_T1_pca_ready)

# 5 PCA TEMPO2 T1 -------------------------------------------------------------

## 5.1 Remove columns with zero variance and non-numerical ---------------------

pca_cols <- sapply(tempo2_T2[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo2_T2_pca_ready <- tempo2_T2[, pca_cols]
rm(pca_cols)

## 5.2 PCA ---------------------------------------------------------------------

tempo2_T2.pca <- prcomp(tempo2_T2_pca_ready, scale. = TRUE)
rm(tempo2_T2_pca_ready)

# 6 PCA TEMPO2 ADC -------------------------------------------------------------

## 6.1 Remove columns with zero variance and non-numerical ---------------------

pca_cols <- sapply(tempo2_ADC[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo2_ADC_pca_ready <- tempo2_ADC[, pca_cols]
rm(pca_cols)

## 6.2 PCA ---------------------------------------------------------------------

tempo2_ADC.pca <- prcomp(tempo2_ADC_pca_ready, scale. = TRUE)
rm(tempo2_ADC_pca_ready)





