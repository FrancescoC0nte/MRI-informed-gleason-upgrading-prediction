
# =====================================================================.
# ANALYSIS OF PCA RESULTS -
# =====================================================================.

# REQUIRED SCRIPTS: ------------------------------------------------------------

# To run this script you have to have run the following scripts:
# - 1-Project_data_cleaning.R
# - 2-Project_PCA.R

# SCRIPT OUTPUT: ---------------------------------------------------------------

# This script outputs the following objects:
# - plots representing a graphical analysis of the variance contribution of PCs
# - returns data.frames with name pc.tempo#_SEQUENCE with the 12 first PCs which
#   capture 90% of the variability in the data.


# 0 POSSIBLE ISSUES WITH THE PCA -----------------------------------------------

## 0.1 Scaling and centering ---------------------------------------------------

# Quick visual inspection, by using the scale() function on the
# data before running the PCA:

pca_cols <- sapply(tempo1_T1[, 1:165], function(x) var(x, na.rm = TRUE) != 0)
tempo1_T1_pca_ready <- tempo1_T1[, pca_cols]
rm(pca_cols)

scaled_t1_T1 <- scale(tempo1_T1_pca_ready)
scaled_pca_t1_T1 <-prcomp(scaled_t1_T1)
load_scaled <- scaled_pca_t1_T1$rotation
#Make a plot with the version where you scale first
a <- max(abs(tempo1_T1.pca$rotation[,1]))
max(abs(load_scaled[,1]))
par(mfrow = c(2,1))
barplot(load_scaled[,1], ylim = c(-a,a), xlab = "Scale first, PCA later")
barplot(tempo1_T1.pca$rotation[,1], ylim = c(-a,a), xlab = "Scale directly during PCA")


# 1. DECIDING HOW MANY PCs TO KEEP ---------------------------------------------

## 1.1 Tempo1 T1 ---------------------------------------------------------------

### 1.1.1 Graphical Analysis ---------------------------------------------------

# Plot contribution to the total variance by number of components
x11()
par(mfrow = c(1,1))
plot(cumsum(tempo1_T1.pca$sdev^2) / sum(tempo1_T1.pca$sdev^2),
     type = 'b',
     axes = FALSE, 
     xlab = 'Number of components',
     ylab = 'Contribution to the total variance',
     ylim = c(0, 1))
abline(h = 1, col = 'blue')
abline(h = 0.8, lty = 2, col = 'blue')
box()
axis(2, at = 0:10/10, labels = 0:10/10)
axis(1, at = 1:ncol(tempo1_T1.pca$rotation),
     labels = 1:ncol(tempo1_T1.pca$rotation),
     las = 2)

### 1.1.2 Reduced graphical analysis -------------------------------------------

# Proportion of variance explained by each PC
par(mfrow = c(1, 2))
exp_var <- tempo1_T1.pca$sdev^2 / sum(tempo1_T1.pca$sdev^2)

# Cumulative proportion of explained variance
cum_exp_var <- cumsum(tempo1_T1.pca$sdev^2) / sum(tempo1_T1.pca$sdev^2)

# Cumulative contribution to variance plot
plot(cum_exp_var[1:30],
     main = "Cumulative Explained Variance",
     xlab = "# Components",
     ylab = "Explained Variance %",
     ylim = c(0,1))

abline(h = 1, col = 'black')
abline(h = 0.8, lty = 2, col = 'blue')
abline(h = 0.9, lty = 2, col = 'red')
legend('bottomright',
       legend = c("80%", "90%"),
       col = c("blue", "red"),
       lty = 1,
       bty = 'n',
       cex = 0.8)

# Single contrbution to variance plot
barplot(exp_var[1:30],
        main = "Variance Explained by component",
        xlab = "Component",
        ylab = "Explained Variance %")

## 1.2 Reduced graphical analysis on all tempos --------------------------------

dataset_names <- c('tempo1_T1.pca', 'tempo1_T2.pca', 'tempo1_ADC.pca',
                   'tempo2_T1.pca', 'tempo2_T2.pca', 'tempo2_ADC.pca')

par( mfrow = c(2, 6),
     cex.lab = 0.8,
     cex.main = 0.8)

for(name in dataset_names){
  name <- get(name)
  exp_var <- name$sdev^2 / sum(name$sdev^2)
  cum_exp_var <- cumsum(name$sdev^2) / sum(name$sdev^2)
  plot(cum_exp_var[1:30],
       main = "Cumulative Explained Variance",
       xlab = "# Components",
       ylab = "Explained Variance %",
       ylim = c(0,1))
  abline(h = 1, col = 'blue')
  abline(h = 0.8, lty = 2, col = 'blue')
  abline(h = 0.9, lty = 2, col = 'red')
  barplot(exp_var[1:30],
          main = "Variance Explained by component",
          xlab = "Component",
          ylab = "Explained Variance %")
}

## 1.3 Numerical analysis on all tempos ----------------------------------------
rm(cum_exp_var)
rm(exp_var)

# Define function: 
# - function to be used on vectors containing the cumulative sum of explained
#   variability.
# - needs to return the first position in the vector such that the value in the
#   vector is greater than the threshold, say 0.8 or 0.9 for example.
# - therefore, the function tells us how many PCs are needed to explain
#   threshold-% of the variance in the dataset.

first_greater_than <- function(vec, threshold) {
  for ( pos in 1:length(vec) ){
    if( vec[pos] > threshold ) return(pos)
  }
}

# Note: function is rudimentary, does not work with exceptions. So be mindful if
# try to extend to other plot or task.

# Cumulative explained variance
par(mfrow = c(2,3))
for( i in dataset_names){
  n <- get(i)
  cum_exp_var <- cumsum(n$sdev^2) / sum(n$sdev^2)
  plot(cum_exp_var[1:20],
       main = i,
       xlab = "# Components",
       ylab = "Explained Variance %",
       ylim = c(0,1),
       cex.axis = 0.9)
  abline( v = first_greater_than(cum_exp_var, 0.8), col = "blue")
  abline( v = first_greater_than(cum_exp_var, 0.9), col = "red")
  legend('bottomright',
         legend = c("80%", "90%"),
         col = c("blue", "red"),
         lty = 1,
         bty = 'n',
         cex = 0.8)
  axis(side = 1,
       at = c(first_greater_than(cum_exp_var, 0.8)),
       labels = c(first_greater_than(cum_exp_var, 0.8)))
  axis(side = 1,
       at = c(first_greater_than(cum_exp_var, 0.9)),
       labels = c(first_greater_than(cum_exp_var, 0.9)))
}

rm(first_greater_than)
rm(cum_exp_var)
rm(dataset_names)
rm(i)
rm(n)
rm(name)

# From the above graph we see that by using the first 7 PCs we can capture above 
# 80% of the variability in all of the different sequences. Moreover, using 12 
# PCs we can capture above 90% of the variability.

# 2. CREATE PCs dataset with the 12 variable reduction -------------------------


# From the analysis above, we are sure that selecting 12 PCs we capture at least
# 90% of the variability.

pc.tempo1_T1 <- tempo1_T1.pca$x[, 1:12]
pc.tempo1_T2 <- tempo1_T2.pca$x[, 1:11]
pc.tempo1_ADC <- tempo1_ADC.pca$x[, 1:9]

pc.tempo2_T1 <- tempo2_T1.pca$x[, 1:12]
pc.tempo2_T2 <- tempo2_T2.pca$x[, 1:9]
pc.tempo2_ADC <- tempo2_ADC.pca$x[, 1:7]

#now we can remove the PCA objects if we want

# rm(tempo1_T1.pca)
# rm(tempo1_T2.pca)
# rm(tempo1_ADC.pca)
# 
# rm(tempo2_T1.pca)
# rm(tempo2_T2.pca)
# rm(tempo2_ADC.pca)

# and we can also remove the original dataset which is unusable

# rm(tempo1_T1)
# rm(tempo1_T2)
# rm(tempo1_ADC)
# 
# rm(tempo2_T1)
# rm(tempo2_T2)
# rm(tempo2_ADC)

# 3. COMPARING THE PRINCIPAL COMPONENTS BETWEEN AND AMONG TEMPOs ---------------

# In this section we look at how the loadings vary from one tempo to another, it
# would indeed be relevant if for the same type of scan, the loadings remain
# relatively similar as this would allow us to justify the loadings as actually

# 4. TRANSFORMING IN DATA FRAMES THE MATRICES OUTPUT OF PCA --------------------

pc.tempo1_T1 <- data.frame(pc.tempo1_T1)
pc.tempo1_T2 <- data.frame(pc.tempo1_T2)
pc.tempo1_ADC <- data.frame(pc.tempo1_ADC)

pc.tempo2_T1 <- data.frame(pc.tempo2_T1)
pc.tempo2_T2 <- data.frame(pc.tempo2_T2)
pc.tempo2_ADC <- data.frame(pc.tempo2_ADC)

# 5. MERGE DATI CLINICI AND PCA ------------------------------------------------

# Tempo1 
tempo1_T1_def <- merge(dati_clinici_num, pc.tempo1_T1, by = "row.names")
rownames(tempo1_T1_def) <- tempo1_T1_def$Row.names
tempo1_T1_def$Row.names <- NULL

tempo1_T2_def <- merge(dati_clinici_num, pc.tempo1_T2, by = "row.names")
rownames(tempo1_T2_def) <- tempo1_T2_def$Row.names
tempo1_T2_def$Row.names <- NULL

tempo1_ADC_def <- merge(dati_clinici_num, pc.tempo1_ADC, by = "row.names")
rownames(tempo1_ADC_def) <- tempo1_ADC_def$Row.names
tempo1_ADC_def$Row.names <- NULL

# Tempo2
tempo2_T1_def <- merge(dati_clinici_num, pc.tempo2_T1, by = "row.names")
rownames(tempo2_T1_def) <- tempo2_T1_def$Row.names
tempo2_T1_def$Row.names <- NULL

tempo2_T2_def <- merge(dati_clinici_num, pc.tempo2_T2, by = "row.names")
rownames(tempo2_T2_def) <- tempo2_T2_def$Row.names
tempo2_T2_def$Row.names <- NULL

tempo2_ADC_def <- merge(dati_clinici_num, pc.tempo2_ADC, by = "row.names")
rownames(tempo2_ADC_def) <- tempo2_ADC_def$Row.names
tempo2_ADC_def$Row.names <- NULL

# 6. SAVE THE NEW DATASETS (RDS FORMAT) ----------------------------------------

# saveRDS(tempo1_T1_def, "../Data/data_after_pca/tempo1_T1_def.rds")
# saveRDS(tempo1_T2_def, "../Data/data_after_pca/tempo1_T2_def.rds")
# saveRDS(tempo1_ADC_def, "../Data/data_after_pca/tempo1_ADC_def.rds")
# saveRDS(tempo2_T1_def, "../Data/data_after_pca/tempo2_T1_def.rds")
# saveRDS(tempo2_T2_def, "../Data/data_after_pca/tempo2_T2_def.rds")
# saveRDS(tempo2_ADC_def, "../Data/data_after_pca/tempo2_ADC_def.rds")
