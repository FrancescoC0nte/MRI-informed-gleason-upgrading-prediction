# =====================================================================.
# VARIMAX DIMENSIONALITY REDUCTION -
# =====================================================================.


# INTRO:
# Varimax, a rotation method commonly used in Factor Analysis, is a technique
# designed to enhance interpretability in very high-dimensional datasets.


# THEORY BEHIND:
# In high-dimensional cases, we are unable to provide a decent interpretation of 
# the components extracted through PCA. This happens because PCA is designed to 
# guarantee the orthogonality of the principal components and to order them 
# in decreasing order with respect to the amount of variance explained.
# However, the latter property can be a bit restrictive. 

# Varimax stems from the need for a technique
# that improves interpretability, while still guaranteeing the orthogonality of the 
# latent factors. Varimax manages to do so by relaxing the ordering of the latent 
# factors with respect to the variance explained. In particular, it finds a
# rotation of the loadings extracted from PCA, maximizing the variance of their 
# squared values. Effectively, this rotation should produce groups of high- and 
# low-value loadings, therefore enhancing interpretability.



####### READ ME ################################################.

# In the following, we will create varimax-rotated loadings, scores and merged 
# datasets, for each tempo and sequence.

# A template for the plot of loadings is made for each dataset.

################################################################.



graphics.off()
rm(list=ls())
cat("\014")


dati_clinici <- readRDS("Data/clinical_data/dati_clinici.rds")
dati_clinici_num <- readRDS("Data/clinical_data/dati_clinici_num.rds")
tempo1_ADC <- readRDS("Data/radiomic_data/tempo1_ADC.rds")
tempo1_T1 <- readRDS("Data/radiomic_data/tempo1_T1.rds")
tempo1_T2 <- readRDS("Data/radiomic_data/tempo1_T2.rds")
tempo2_ADC <- readRDS("Data/radiomic_data/tempo2_ADC.rds")
tempo2_T1 <- readRDS("Data/radiomic_data/tempo2_T1.rds")
tempo2_T2 <- readRDS("Data/radiomic_data/tempo2_T2.rds")


# 1. VARIMAX t1T1 ------------------------------------------------------

# Remove columns with zero variance and non-numerical
pca_cols <- sapply(tempo1_T1[, 1:165], function(x) var(x, na.rm = TRUE) != 0)

# How many columns do we remove?
sum(!(pca_cols)) # 3

# Remove zero variance columns
tempo1_T1_pca_ready <- tempo1_T1[, pca_cols]
rm(pca_cols)

# PCA
# We use the function prcomp() rather than princomp() because the numerical method
# uses SVD and hence, it can support n < p.
tempo1_T1.pca <- prcomp(tempo1_T1_pca_ready, scale. = TRUE)
summary(tempo1_T1.pca)
load = tempo1_T1.pca$rotation[, 1:12]

# VARIMAX
# Performing the varimax rotation on the PCA loadings (number of loadings to guarantee 90% of variability)
varimax = varimax(load)
varimax$loadings[, 1]
rotated_loadings_t1T1 = varimax$loadings

x11()
par(mfrow = c(2, 1), mar = c(1, 4, 0, 2))
for (i in c(2, 7)) barplot(rotated_loadings_t1T1[, i])

x11()
par(mfrow = c(7, 1), mar = c(1, 4, 0, 2))
for (i in c(1, 3, 4, 5, 6, 10, 11)) barplot(rotated_loadings_t1T1[, i])

# Computing the rotated scores
rotated_scores_t1T1 = data.frame(tempo1_T1.pca$x[, 1:12] %*% varimax$rotmat)
rotated_var_t1T1 <- apply(rotated_scores_t1T1, 2, var)

# Proportion of variance explained RESPECT TO THE TOTAL VARIANCE EXPLAINED BY THE 
# 12 PCs USED (HERE CumVar = 1 CORRESPONDS TO 100% of the variance of the PCs, i.e., 91% of the original dataset)
rotated_prop_var_t1T1 <- rotated_var_t1T1 / sum(rotated_var_t1T1)
cumsum(rotated_prop_var_t1T1)  

# NOTICE THAT varimax rotation preserves the proportion of explained variability
# (using all the components) but we gain a lot in explainability.

# Merging datasets (Tempo 1)
tempo1_T1_def <- merge(dati_clinici_num, rotated_scores_t1T1, by = "row.names")
rownames(tempo1_T1_def) <- tempo1_T1_def$Row.names
tempo1_T1_def$Row.names <- NULL
tempo1_T1_def = na.omit(tempo1_T1_def)
tempo1_T1_def$upgrading = factor(tempo1_T1_def$upgrading)
tempo1_T1_def = tempo1_T1_def[, -5]        # DELETING DURATION





# 2. VARIMAX t1T2 ------------------------------------------------------

# Remove columns with zero variance and non-numerical
pca_cols <- sapply(tempo1_T2[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo1_T2_pca_ready <- tempo1_T2[, pca_cols]
rm(pca_cols)

# PCA
tempo1_T2.pca <- prcomp(tempo1_T2_pca_ready, scale. = TRUE)
rm(tempo1_T2_pca_ready)
load = tempo1_T2.pca$rotation[, 1:11]

# VARIMAX
# Performing the varimax rotation on the PCA loadings (number of loadings to guarantee 90% of variability)
varimax = varimax(load)
varimax$loadings[, 1]
rotated_loadings_t1T2 = varimax$loadings

x11()
par(mfrow = c(11, 1), mar = c(1, 4, 0, 2))
for (i in c(1:11)) barplot(rotated_loadings_t1T2[, i])

# Computing the rotated scores
rotated_scores_t1T2 = data.frame(tempo1_T2.pca$x[, 1:11] %*% varimax$rotmat)
rotated_var_t1T2 <- apply(rotated_scores_t1T2, 2, var)

# Proportion of variance explained RESPECT TO THE TOTAL VARIANCE EXPLAINED BY THE 
# PCs USED (HERE CumVar = 1 CORRESPONDS TO 100% of the variance of the PCs, i.e., 91% of the original dataset)
rotated_prop_var_t1T2 <- rotated_var_t1T2 / sum(rotated_var_t1T2)
cumsum(rotated_prop_var_t1T2)  

# NOTICE THAT varimax rotation preserves the proportion of explained variability
# (using all the components) but we gain a lot in explainability.

# Merging datasets
tempo1_T2_def <- merge(dati_clinici_num, rotated_scores_t1T2, by = "row.names")
rownames(tempo1_T2_def) <- tempo1_T2_def$Row.names
tempo1_T2_def$Row.names <- NULL
tempo1_T2_def = na.omit(tempo1_T2_def)
tempo1_T2_def$upgrading = factor(tempo1_T2_def$upgrading)
tempo1_T2_def = tempo1_T2_def[, -5]        # DELETING DURATION





# 3. VARIMAX t1ADC -----------------------------------------------------

# Remove columns with zero variance and non-numerical
pca_cols <- sapply(tempo1_ADC[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo1_ADC_pca_ready <- tempo1_ADC[, pca_cols]
rm(pca_cols)

# PCA
tempo1_ADC.pca <- prcomp(tempo1_ADC_pca_ready, scale. = TRUE)
rm(tempo1_ADC_pca_ready)
load = tempo1_ADC.pca$rotation[, 1:9]

# VARIMAX
# Performing the varimax rotation on the PCA loadings (number of loadings to guarantee 90% of variability)
varimax = varimax(load)
varimax$loadings[, 1]
rotated_loadings_t1ADC = varimax$loadings

x11()
par(mfrow = c(9, 1), mar = c(1, 4, 0, 2))
for (i in c(1:9)) barplot(rotated_loadings_t1ADC[, i])

# Computing the rotated scores
rotated_scores_t1ADC = data.frame(tempo1_ADC.pca$x[, 1:9] %*% varimax$rotmat)
rotated_var_t1ADC <- apply(rotated_scores_t1ADC, 2, var)

# Proportion of variance explained RESPECT TO THE TOTAL VARIANCE EXPLAINED BY THE 
# PCs USED (HERE CumVar = 1 CORRESPONDS TO 100% of the variance of the PCs, i.e., 91% of the original dataset)
rotated_prop_var_t1ADC <- rotated_var_t1ADC / sum(rotated_var_t1ADC)
cumsum(rotated_prop_var_t1ADC)  

# NOTICE THAT varimax rotation preserves the proportion of explained variability
# (using all the components) but we gain a lot in explainability.

# Merging datasets
tempo1_ADC_def <- merge(dati_clinici_num, rotated_scores_t1ADC, by = "row.names")
rownames(tempo1_ADC_def) <- tempo1_ADC_def$Row.names
tempo1_ADC_def$Row.names <- NULL
tempo1_ADC_def = na.omit(tempo1_ADC_def)
tempo1_ADC_def$upgrading = factor(tempo1_ADC_def$upgrading)
tempo1_ADC_def = tempo1_ADC_def[, -5]        # DELETING DURATION





# 4. VARIMAX t2T1 ------------------------------------------------------

# Remove columns with zero variance and non-numerical
pca_cols <- sapply(tempo2_T1[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo2_T1_pca_ready <- tempo2_T1[, pca_cols]
rm(pca_cols)

# PCA
tempo2_T1.pca <- prcomp(tempo2_T1_pca_ready, scale. = TRUE)
rm(tempo2_T1_pca_ready)
load = tempo2_T1.pca$rotation[, 1:12]

# VARIMAX
# Performing the varimax rotation on the PCA loadings (number of loadings to guarantee 90% of variability)
varimax = varimax(load)
varimax$loadings[, 1]
rotated_loadings_t2T1 = varimax$loadings

x11()
par(mfrow = c(12, 1), mar = c(1, 4, 0, 2))
for (i in c(1:12)) barplot(rotated_loadings_t2T1[, i])

# Computing the rotated scores
rotated_scores_t2T1 = data.frame(tempo2_T1.pca$x[, 1:12] %*% varimax$rotmat)
rotated_var_t2T1 <- apply(rotated_scores_t2T1, 2, var)

# Proportion of variance explained RESPECT TO THE TOTAL VARIANCE EXPLAINED BY THE 
# PCs USED (HERE CumVar = 1 CORRESPONDS TO 100% of the variance of the PCs, i.e., 91% of the original dataset)
rotated_prop_var_t2T1 <- rotated_var_t2T1 / sum(rotated_var_t2T1)
cumsum(rotated_prop_var_t2T1)  

# NOTICE THAT varimax rotation preserves the proportion of explained variability
# (using all the components) but we gain a lot in explainability.

# Merging datasets
tempo2_T1_def <- merge(dati_clinici_num, rotated_scores_t2T1, by = "row.names")
rownames(tempo2_T1_def) <- tempo2_T1_def$Row.names
tempo2_T1_def$Row.names <- NULL
tempo2_T1_def = na.omit(tempo2_T1_def)
tempo2_T1_def$upgrading = factor(tempo2_T1_def$upgrading)
tempo2_T1_def = tempo2_T1_def[, -5]        # DELETING DURATION





# 5. VARIMAX t2T2 ------------------------------------------------------

# Remove columns with zero variance and non-numerical
pca_cols <- sapply(tempo2_T2[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo2_T2_pca_ready <- tempo2_T2[, pca_cols]
rm(pca_cols)

# PCA
tempo2_T2.pca <- prcomp(tempo2_T2_pca_ready, scale. = TRUE)
rm(tempo2_T2_pca_ready)
load = tempo2_T2.pca$rotation[, 1:9]

# VARIMAX
# Performing the varimax rotation on the PCA loadings (number of loadings to guarantee 90% of variability)
varimax = varimax(load)
varimax$loadings[, 1]
rotated_loadings_t2T2 = varimax$loadings

x11()
par(mfrow = c(9, 1), mar = c(1, 4, 0, 2))
for (i in c(1:9)) barplot(rotated_loadings_t2T2[, i])

# Computing the rotated scores
rotated_scores_t2T2 = data.frame(tempo2_T2.pca$x[, 1:9] %*% varimax$rotmat)
rotated_var_t2T2 <- apply(rotated_scores_t2T2, 2, var)

# Proportion of variance explained RESPECT TO THE TOTAL VARIANCE EXPLAINED BY THE 
# PCs USED (HERE CumVar = 1 CORRESPONDS TO 100% of the variance of the PCs, i.e., 91% of the original dataset)
rotated_prop_var_t2T2 <- rotated_var_t2T2 / sum(rotated_var_t2T2)
cumsum(rotated_prop_var_t2T2)  

# NOTICE THAT varimax rotation preserves the proportion of explained variability
# (using all the components) but we gain a lot in explainability.

# Merging datasets
tempo2_T2_def <- merge(dati_clinici_num, rotated_scores_t2T2, by = "row.names")
rownames(tempo2_T2_def) <- tempo2_T2_def$Row.names
tempo2_T2_def$Row.names <- NULL
tempo2_T2_def = na.omit(tempo2_T2_def)
tempo2_T2_def$upgrading = factor(tempo2_T2_def$upgrading)
tempo2_T2_def = tempo2_T2_def[, -5]        # DELETING DURATION





# 6. VARIMAX t2ADC -----------------------------------------------------

# Remove columns with zero variance and non-numerical
pca_cols <- sapply(tempo2_ADC[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo2_ADC_pca_ready <- tempo2_ADC[, pca_cols]
rm(pca_cols)

# PCA
tempo2_ADC.pca <- prcomp(tempo2_ADC_pca_ready, scale. = TRUE)
rm(tempo2_ADC_pca_ready)
load = tempo2_ADC.pca$rotation[, 1:7]

# VARIMAX
# Performing the varimax rotation on the PCA loadings (number of loadings to guarantee 90% of variability)
varimax = varimax(load)
varimax$loadings[, 1]
rotated_loadings_t2ADC = varimax$loadings

x11()
par(mfrow = c(7, 1), mar = c(1, 4, 0, 2))
for (i in c(1:7)) barplot(rotated_loadings_t2ADC[, i])

# Computing the rotated scores
rotated_scores_t2ADC = data.frame(tempo2_ADC.pca$x[, 1:7] %*% varimax$rotmat)
rotated_var_t2ADC <- apply(rotated_scores_t2ADC, 2, var)

# Proportion of variance explained RESPECT TO THE TOTAL VARIANCE EXPLAINED BY THE 
# PCs USED (HERE CumVar = 1 CORRESPONDS TO 100% of the variance of the PCs, i.e., 91% of the original dataset)
rotated_prop_var_t2ADC <- rotated_var_t2ADC / sum(rotated_var_t2ADC)
cumsum(rotated_prop_var_t2ADC)  

# NOTICE THAT varimax rotation preserves the proportion of explained variability
# (using all the components) but we gain a lot in explainability.

# Merging datasets
tempo2_ADC_def <- merge(dati_clinici_num, rotated_scores_t2ADC, by = "row.names")
rownames(tempo2_ADC_def) <- tempo2_ADC_def$Row.names
tempo2_ADC_def$Row.names <- NULL
tempo2_ADC_def = na.omit(tempo2_ADC_def)
tempo2_ADC_def$upgrading = factor(tempo2_ADC_def$upgrading)
tempo2_ADC_def = tempo2_ADC_def[, -5]        # DELETING DURATION





graphics.off()

# Delete non-merged objects
rm(list = setdiff(ls(), c("tempo1_T1_def", "tempo1_T2_def", "tempo1_ADC_def", "tempo2_T1_def", "tempo2_T2_def", "tempo2_ADC_def")))


