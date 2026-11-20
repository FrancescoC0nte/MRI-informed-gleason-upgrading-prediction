# =====================================================================.
# Partial Least Squares Discriminant Analysis -
# =====================================================================.

# INTRO:
# The PLS-DA (Partial Least Squares Discrimintant Analysis) can be uses in our 
# framework either to perform a different kind of dimensionality reduction or 
# to fit a model on the whole datasets. 

# THERORY BEHIND:
# A little description of the method used and the advantages of pls in each "topic" 
# is attached below but for an introduction of the mathematics behind read the 
# 2.1 section of the paper named "PLS-DA" that I uploaded in the "Paper" folder. 
# If you want to go deeper in the topic and watch some (more clear) graphical
# representations read the paper "Partial_least_squares_discriminant_analysis",
# uploaded in "Literature" folder.



graphics.off()
rm(list=ls())
cat("\014")

###### here the code to import the needed datasets (didn't use the PCA features)
dati_clinici <- readRDS("Data/clinical_data/dati_clinici.rds")
dati_clinici_num <- readRDS("Data/clinical_data/dati_clinici_num.rds")
tempo1_ADC <- readRDS("Data/radiomic_data/tempo1_ADC.rds")
tempo1_T1 <- readRDS("Data/radiomic_data/tempo1_T1.rds")
tempo1_T2 <- readRDS("Data/radiomic_data/tempo1_T2.rds")
tempo2_ADC <- readRDS("Data/radiomic_data/tempo2_ADC.rds")
tempo2_T1 <- readRDS("Data/radiomic_data/tempo2_T1.rds")
tempo2_T2 <- readRDS("Data/radiomic_data/tempo2_T2.rds")
###########.

library(mdatools)# partial least squares DA

tempo1_T1_pro <- merge(dati_clinici_num, tempo1_T1, by = "row.names")
rownames(tempo1_T1_pro) <- tempo1_T1_pro$Row.names
tempo1_T1_pro$Row.names <- NULL
tempo1_T1_pro = na.omit(tempo1_T1_pro)
tempo1_T1_pro$upgrading = factor(tempo1_T1_pro$upgrading)


## 1.1 VARIABLE SELECTION ------------------------------------------------------

# Performing PLS DISCRIMINANT ANALYSIS on the dataset of extracted features 
# in order to do dimensionality reduction

# THE GOAL is to detect directions (in the extracted features space) of maximum 
# correlation between tempo1_t1 and upgrading, the so called 'latent components'.

# THE IDEA is to perform a 'mix of PCA and FDA' in order to take into account the 
# 'correlation' with the target variable in the choice of the components. 
# Notice that correlation is not the correct in our case since our target is dichotomous.
# For this reason I've defined it as a 'mix of PCA and FDA'


# TO VERIFY IF THIS METHOD IT'S DUABLE

x_sel = tempo1_T1_pro[,-c(1:6)]
y_sel = tempo1_T1_pro[,1]

sample <- sample.int(n = nrow(x_sel), size = floor(.75*nrow(x_sel)), replace = F)

modelsel = plsda(x_sel,y_sel, cv = list('rand', 20, 5),scale = T)
summary(modelsel)

x11()
plot(modelsel)

# Plot of performance indexes
x11()
par(mfrow = c(2, 2))
plotSpecificity(modelsel)
plotSensitivity(modelsel)
plotMisclassified(modelsel,nc=1)
plotMisclassified(modelsel,nc=2)
par(mfrow = c(1, 1))

# plot of loadings
x11()
par(mar = c(1,4,0,2),mfrow = c(10,1))
for (i in 1:10){
  barplot(modelsel$xloadings[,i])
}


## 1.2 PREDICTION MODEL ON THE WHOLE DATASET -----------------------------------

# THE GOAL in this case is to create a prediction model based on the informations of 
# both the extracted feaures dataset and the clinical features dataset.

# The PLS-DA method perfectly fit our framework since can manage the p>n and 
# collinearity issues (because uses the SVD to decompose the matrix of the data)

### 1.2.1 Dataset split and training -------------------------------------------
x = tempo1_T1_pro[,-1]
y = tempo1_T1_pro[,1]

set.seed(101) # Set Seed so that same sample can be reproduced in future also
# Now Selecting 75% of data as sample from total 'n' rows of the data  
sample <- sample.int(n = nrow(x), size = floor(.75*nrow(x)), replace = F)
x_train <- x[sample, ]
x_test  <- x[-sample, ]
y_train <- y[sample]
y_test <- y[-sample]

model = plsda(x_train,y_train, cv = list('rand', 20, 5),scale = T)
summary(model)


x11()
plot(model)

x11()
par(mfrow = c(2, 2))
plotSpecificity(model)
plotSensitivity(model)
plotMisclassified(model,nc=1)
plotMisclassified(model,nc=2)
par(mfrow = c(1, 1))

x11()
par(mar = c(1,4,0,2),mfrow = c(10,1))
for (i in 1:10){
  barplot(model$xloadings[,i])
}

### 1.2.2 Prediction on the test set -------------------------------------------
pred = predict(model, x_test, y_test)
summary(pred)

# As we can see (previous summary) the best accuracy is reached including 6 
# components in the model and from the next summary we can notice that with 6 
# components the model explains the 74% of variability
summary(model, ncomp=6)

x11()
plotPredictions(pred)

x11()
par(mfrow = c(2, 2))
plotSpecificity(pred)
plotSensitivity(pred)
plotMisclassified(pred,nc=1)
plotMisclassified(pred,nc=2)
par(mfrow = c(1, 1))

