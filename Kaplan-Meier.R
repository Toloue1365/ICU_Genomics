# Kaplan–Meier survival analysis by Group

# ------------------------------
# 0) Packages
# ------------------------------
req_pkgs <- c("tidyverse","lubridate","readxl","survival","survminer","janitor")
new_pkgs <- req_pkgs[!(req_pkgs %in% installed.packages()[,"Package"])]
if (length(new_pkgs)) install.packages(new_pkgs, dependencies = TRUE)

library(tidyverse)
library(lubridate)
library(readxl)
library(survival)
library(survminer)
library(janitor)

# ------------------------------
# 1) Input
# ------------------------------
# Place this script in the same folder as the Excel file, or change the path below.
excel_path <- "Final - First Timepoint.xlsx"
sheet_name <- "All"

# ------------------------------
# 2) Read & clean
# ------------------------------
# Robust date parser for mixed formats & Excel serials
smart_to_date <- function(x) {
  # try Excel serials first
  suppressWarnings({
    as_num <- suppressWarnings(as.numeric(x))
    out <- janitor::excel_numeric_to_date(as_num)
  })
  # fallback to flexible text parsing where still NA
  idx <- is.na(out) & !is.na(x)
  if (any(idx)) {
    out[idx] <- suppressWarnings(lubridate::parse_date_time(
      x[idx],
      orders = c("Ymd","mdY","dmY","Y-m-d","m/d/Y","d/m/Y",
                 "Ymd HMS","mdY HMS","dmY HMS","Y-m-d H:M:S"),
      tz = "UTC"
    ))
  }
  as.Date(out)
}

raw <- read_excel(excel_path, sheet = sheet_name, col_types = "text", guess_max = 10000) |>
  clean_names()

# Expecting columns:
# patient_id, group, hospital_admission_date, icu_admission_date,
# icu_discharge_date, discharge_to, hospital_discharge_date,
# hospital_length_of_stay, icu_length_of_stay, patient_status

date_cols <- c("hospital_admission_date","icu_admission_date",
               "icu_discharge_date","hospital_discharge_date")

raw <- raw |>
  mutate(across(all_of(date_cols), smart_to_date)) |>
  mutate(
    hospital_length_of_stay = suppressWarnings(as.numeric(hospital_length_of_stay)),
    icu_length_of_stay      = suppressWarnings(as.numeric(icu_length_of_stay)),
    group           = str_squish(as.character(group)),
    patient_status  = str_to_lower(str_squish(as.character(patient_status))),
    discharge_to    = str_squish(as.character(discharge_to))
  ) |>
  # fix small label inconsistency
  mutate(group = if_else(group == "Septic Shock +COVID-19",
                         "Septic Shock + COVID-19", group))

# ------------------------------
# 3) Derive time-to-event (days) and event indicator
# ------------------------------
# Event: in-hospital death (patient_status == "died") -> 1; otherwise 0
# Time origin: ICU admission
# Event/censoring time: hospital discharge (or death) relative to ICU admission
# Fallbacks to use all available information:
#   a) hospital_discharge_date - icu_admission_date
#   b) (hospital_admission_date + hospital_length_of_stay) - icu_admission_date
#   c) icu_discharge_date - icu_admission_date
#   d) icu_length_of_stay
km_df <- raw |>
  mutate(
    event = if_else(patient_status == "died", 1L, 0L),
    
    t_a = as.numeric(hospital_discharge_date - icu_admission_date),
    hosp_discharge_est = if_else(!is.na(hospital_length_of_stay) & !is.na(hospital_admission_date),
                                 hospital_admission_date + days(as.integer(hospital_length_of_stay)),
                                 as.Date(NA)),
    t_b = as.numeric(hosp_discharge_est - icu_admission_date),
    t_c = as.numeric(icu_discharge_date - icu_admission_date),
    t_d = suppressWarnings(as.numeric(icu_length_of_stay)),
    
    time_days = coalesce(t_a, t_b, t_c, t_d),
    time_days = pmax(time_days, 0, na.rm = TRUE)
  ) |>
  select(patient_id, group, event, time_days) |>
  drop_na(time_days) |>
  filter(group != "Bacteremia") |>
  mutate(
    group = factor(group,
                   levels = c("Sepsis","Sepsis + COVID-19",
                              "Septic Shock","Septic Shock + COVID-19"))
  )

# ------------------------------
# 4) Fit KM & tests
# ------------------------------
fit <- survfit(Surv(time_days, event) ~ group, data = km_df)

# Log-rank test (global)
logrank <- survdiff(Surv(time_days, event) ~ group, data = km_df)
print(logrank)

# Median survival by group (NA if not reached)
med_tbl <- surv_median(fit)
print(med_tbl)

# ------------------------------
# 5) Plot (publication-ready)
# ------------------------------
theme_pub <- theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    plot.title  = element_text(face = "bold", hjust = 0.5)
  )

# Fixed palette for consistent colors
pal <- c("#1b9e77","#d95f02","#7570b3","#e7298a")

g <- ggsurvplot(
  fit,
  data                 = km_df,
  pval                 = TRUE,
  conf.int             = FALSE,
  risk.table           = TRUE,
  risk.table.title     = "Number at risk",
  risk.table.height    = 0.22,
  risk.table.y.text.col= TRUE,
  risk.table.y.text    = FALSE,
  surv.median.line     = "none",
  break.time.by        = 50,
  xlim                 = c(0, 160),
  xlab                 = "Days",
  ylab                 = "Survival probability",
  censor.shape         = 124,
  censor.size          = 3.5,
  linetype             = "solid",
  ggtheme              = theme_pub,
  palette              = pal
)

# Optional horizontal reference at 0.5
g$plot <- g$plot + geom_hline(yintercept = 0.5, linetype = "dashed")

# Save outputs
dir.create("km_outputs", showWarnings = FALSE)
png("km_outputs/km_by_group_no_bacteremia.png", width = 3000, height = 2200, res = 300)
print(g)
dev.off()

pdf("km_outputs/km_by_group_no_bacteremia.pdf", width = 8.5, height = 6.5)
print(g)
dev.off()

# Also save the tidy input used
write_csv(km_df, "km_outputs/km_input_no_bacteremia.csv")

# ------------------------------
# 6) Optional: pairwise log-rank tests (BH-adjusted)
# ------------------------------
pw <- pairwise_survdiff(Surv(time_days, event) ~ group, data = km_df, p.adjust.method = "BH")
print(pw)

message("Done. Files written to km_outputs/")
