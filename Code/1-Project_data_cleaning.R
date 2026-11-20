
# =====================================================================.
# CLEANING OF DATASETS -
# =====================================================================.


graphics.off()
rm(list=ls())
cat("\014")

# Import clinical data dataset -----------------------------------------

## Solve date issue: importing -----------------------------------------
library(readxl)
dati_clinici_senza_date <- read_excel("Data/clinical_data/SENZA_DATE_MA_GIUSTO_clean_all_info_dati_clinici.xlsx", 
                                      col_types = c("text", "text", "text",
                                                    "text", "numeric", "date", "date", 
                                                    "numeric", "numeric", "date", "numeric", 
                                                    "numeric", "numeric", "text", "text", 
                                                    "text", "numeric"))

dati_clinici_con_date <- read_excel("Data/clinical_data/CON_DATE_clean_all_info_dati_clinici.xlsx", 
                                    col_types = c("text", "text", "text", 
                                                  "text", "date", "date", "numeric", 
                                                  "date", "date", "numeric", "numeric", 
                                                  "date", "numeric", "numeric", "numeric", 
                                                  "text", "text", "text", "numeric"))

## Solve date issue: merging the two datasets --------------------------
col_con_date <- names(dati_clinici_con_date)
col_senza_date <- names(dati_clinici_senza_date)
missing_col <- col_con_date[ !(col_con_date %in% col_senza_date)]
missing_col <- c("ID", missing_col)
dati_clinici_con_date <- dati_clinici_con_date[, (names(dati_clinici_con_date) 
                                                  %in% missing_col)]
dati_clinici <- merge(dati_clinici_senza_date, dati_clinici_con_date, by = "ID")

rm(dati_clinici_con_date)
rm(dati_clinici_senza_date)
rm(missing_col)
rm(col_con_date)
rm(col_senza_date)


# Transform character strings to structured vectors --------------------

## Define vector parsing function for numeric string vectors -----------
parse_vector1 <- function(x) {
  lapply(x, function(s) as.numeric(strsplit(gsub("\\[|\\]", "", s), ",\\s*")[[1]]))
}

## Apply numeric vector parsing ----------------------------------------
dati_clinici$n_lesion <- parse_vector1(dati_clinici$n_lesion)
dati_clinici$pirads_per_lesion <- parse_vector1(dati_clinici$pirads_per_lesion)
dati_clinici$volumes <- parse_vector1(dati_clinici$volumes)
dati_clinici$pirads_max <- parse_vector1(dati_clinici$pirads_max)

## Define date vector parsing function ("DD/MM/YYYY") -------------------
parse_vector2 <- function(x) {
  lapply(x, function(s) as.Date(strsplit(s, ",\\s*")[[1]], format = "%d/%m/%Y"))
}

dati_clinici$Date_MRI_info_lesion <- parse_vector2(dati_clinici$Date_MRI_info_lesion)

## Define date vector parsing function ("YYYY-MM-DD") -------------------
parse_vector3 <- function(x) {
  lapply(x, function(s) as.Date(strsplit(s, ",\\s*")[[1]]))
}

dati_clinici$Date_MRI <- parse_vector3(dati_clinici$Date_MRI)

rm(parse_vector1)
rm(parse_vector2)
rm(parse_vector3)


# Import radiomic feature Excel files ----------------------------------
tempo1_T1 <- read_excel("Data/radiomic_data/tempo1_T1.xlsx")
tempo1_T2 <- read_excel("Data/radiomic_data/tempo1_T2.xlsx")
tempo1_ADC <- read_excel("Data/radiomic_data/tempo1_ADC.xlsx")

tempo2_T1 <- read_excel("Data/radiomic_data/Feature_tempo2_T1.xlsx")
tempo2_T2 <- read_excel("Data/radiomic_data/Feature_tempo2_T2.xlsx")
tempo2_ADC <- read_excel("Data/radiomic_data/Feature_tempo2_ADC.xlsx")

## Remove 'StructureName' column ---------------------------------------
tempo1_T1 <- subset(tempo1_T1, select = -StructureName)
tempo1_T2 <- subset(tempo1_T2, select = -StructureName)
tempo1_ADC <- subset(tempo1_ADC, select = -StructureName)

tempo2_T1 <- subset(tempo2_T1, select = -StructureName)
tempo2_T2 <- subset(tempo2_T2, select = -StructureName)
tempo2_ADC <- subset(tempo2_ADC, select = -StructureName)


# Creation of 'Duration', 'PosRatio', and 'Age' variables --------------

## Run checks on missing drop-out dates --------------------------------
sum(is.na(dati_clinici$start_date)) 
sum(is.na(dati_clinici$drop_out_date)) 
sum(!(dati_clinici$upgrading == 1)) 

sum(dati_clinici$upgrading == 0 & !is.na(dati_clinici$drop_out_date))

## Substitute NA in drop-out date --------------------------------------
last_date <- function(x) {
  if (is.na(x)) 
    return(as.Date("2025-03-04"))
  else
    return(as.Date(x))  
}

vector_last_date <- function(x) {
  result <- sapply(x, last_date)
  return(result)
}

dati_clinici$drop_out_date <- vector_last_date(dati_clinici$drop_out_date)
dati_clinici$drop_out_date <- as.Date(dati_clinici$drop_out_date)
dati_clinici$start_date <- as.Date(dati_clinici$start_date)

sum(dati_clinici$drop_out_date == as.Date("2025-03-04"))
sum(dati_clinici$drop_out_date != as.Date("2025-03-04") & dati_clinici$upgrading != 1)

rm(last_date)
rm(vector_last_date)

## Compute duration, positive ratio, and age ---------------------------
dati_clinici$duration <- as.numeric(dati_clinici$drop_out_date - dati_clinici$start_date)
dati_clinici <- dati_clinici[, -c(18, 19)] # Remove start and dropout columns

dati_clinici$pos_ratio <- dati_clinici$pos_core / dati_clinici$tot_core
dati_clinici <- dati_clinici[, -c(8, 9)]

library(lubridate)
dati_clinici$age <- as.numeric(interval(dati_clinici$dob, as.Date("2025-03-04 UTC")) / years(1))
dati_clinici <- dati_clinici[, -6] # Remove dob column


# Set row names across datasets ----------------------------------------
rownames(dati_clinici) <- dati_clinici$ID
dati_clinici <- dati_clinici[, !(names(dati_clinici) %in% "ID")]

tempo1_T1 <- as.data.frame(tempo1_T1)
rownames(tempo1_T1) <- tempo1_T1$PatientID
tempo1_T1 <- tempo1_T1[, !(names(tempo1_T1) %in% "PatientID")]

tempo1_T2 <- as.data.frame(tempo1_T2)
rownames(tempo1_T2) <- tempo1_T2$PatientID
tempo1_T2 <- tempo1_T2[, !(names(tempo1_T2) %in% "PatientID")]

tempo1_ADC <- as.data.frame(tempo1_ADC)
rownames(tempo1_ADC) <- tempo1_ADC$PatientID
tempo1_ADC <- tempo1_ADC[, !(names(tempo1_ADC) %in% "PatientID")]

tempo2_T1 <- as.data.frame(tempo2_T1)
rownames(tempo2_T1) <- tempo2_T1$PatientID
tempo2_T1 <- tempo2_T1[, !(names(tempo2_T1) %in% "PatientID")]

tempo2_T2 <- as.data.frame(tempo2_T2)
rownames(tempo2_T2) <- tempo2_T2$PatientID
tempo2_T2 <- tempo2_T2[, !(names(tempo2_T2) %in% "PatientID")]

tempo2_ADC <- as.data.frame(tempo2_ADC)
rownames(tempo2_ADC) <- tempo2_ADC$PatientID
tempo2_ADC <- tempo2_ADC[, !(names(tempo2_ADC) %in% "PatientID")]


# Create numerical clinical dataset subset -----------------------------
dati_clinici_num <- dati_clinici[, c("upgrading", "ipsa", "psad", "age", "duration", "pos_ratio")]


# Save new datasets (RDS format) ---------------------------------------
# saveRDS(dati_clinici, "../Data/clinical_data/dati_clinici.rds")
# saveRDS(dati_clinici_num, "../Data/clinical_data/dati_clinici_num.rds")
# saveRDS(tempo1_ADC, "../Data/radiomic_data/tempo1_ADC.rds")
# saveRDS(tempo1_T1, "../Data/radiomic_data/tempo1_T1.rds")
# saveRDS(tempo1_T2, "../Data/radiomic_data/tempo1_T2.rds")
# saveRDS(tempo2_ADC, "../Data/radiomic_data/tempo2_ADC.rds")
# saveRDS(tempo2_T1, "../Data/radiomic_data/tempo2_T1.rds")
# saveRDS(tempo2_T2, "../Data/radiomic_data/tempo2_T2.rds")