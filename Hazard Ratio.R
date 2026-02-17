# STEP 1: Install necessary packages (run once)
install.packages("survival")
install.packages("survminer")
install.packages("readxl")

# STEP 2: Load libraries
library(survival)
library(survminer)
library(readxl)

# STEP 3: Load your metadata Excel file
metadata <- read_excel("sample_metadata.xlsx")

# STEP 4: Check column names
names(metadata)

# STEP 5: Make sure required columns are correctly named
# Ensure your file has columns: time, status, age, sex, BMI, comorbidity_count

# STEP 6: Convert 'sex' and 'status' to numeric (if needed)
metadata$sex <- as.numeric(metadata$sex)
metadata$status <- as.numeric(metadata$status)

# STEP 7: Fit the Cox proportional-hazards model
cox_model <- coxph(Surv(time, status) ~ age + sex + BMI + comorbidity_count, data = metadata)

# STEP 8: View model summary
summary(cox_model)

# STEP 9: Optional – Plot hazard ratios (HR with confidence intervals)
ggforest(cox_model, data = metadata)
