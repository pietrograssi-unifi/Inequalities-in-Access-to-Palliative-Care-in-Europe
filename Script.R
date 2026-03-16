# ==============================================================================
# SCRIPT: Social Determinants of Palliative Care Access in Europe
# DATA SOURCE: Survey of Health, Ageing and Retirement in Europe (SHARE)
# AUTHORS: Pietro Grassi; Arianna Bellini, MD; Chiara Seghieri, PhD; Daniele Vignoli, PhD
# LAST UPDATED: March 13, 2026
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. ENVIRONMENT SETUP & LIBRARIES
# ------------------------------------------------------------------------------
rm(list=ls())
gc()

if(!require(pacman)) install.packages("pacman")
pacman::p_load(
  tidyverse,    # Data manipulation & visualization
  haven,        # Import Stata (.dta) files
  fs,           # File system operations
  gtsummary,    # Descriptive statistics tables
  gt,           # Table formatting
  lme4,         # Multilevel Mixed-Effects Models
  sjPlot,       # Model visualization (Odds Ratios)
  performance,  # Model performance metrics (ICC, R2)
  mice,         # Multiple Imputation by Chained Equations
  broom.mixed,  # Tidy model summaries
  mitml         # Tools for multilevel imputation
)

# SET WORKING DIRECTORY
setwd("SHARE Data")

# ------------------------------------------------------------------------------
# 1. OUTCOME EXTRACTION: END-OF-LIFE MODULE (XT)
# ------------------------------------------------------------------------------
# Objective: Identify the study population (deceased respondents in Waves 7-9)
# and extract key end-of-life variables (Hospitalization, Palliative Care, Place of Death).

files_xt <- fs::dir_ls("Dati", regexp = "sharew.*_xt\\.dta$")

message(">>> Importing End-of-Life (XT) modules...")

df_eol <- map_dfr(files_xt, function(f) {
  # Extract wave number from filename
  w <- as.numeric(str_extract(f, "(?<=sharew)\\d+"))
  
  # Filter for relevant waves (7, 8, 9) containing the specific End-of-Life items
  if (!is.na(w) && w %in% c(7, 8, 9)) {
    d <- read_dta(f)
    
    # --- Variable Identification ---
    # Identify variable names which may vary across waves (e.g., xt615 vs xt615_)
    col_palliative <- names(d)[grepl("xt757", names(d))][1] # Palliative care access
    col_place      <- names(d)[grepl("xt014", names(d))][1] # Place of death
    col_cod        <- names(d)[grepl("xt011", names(d))][1] # Cause of death
    col_pain       <- names(d)[grepl("xt758", names(d))][1] # Pain in the last month
    col_breath     <- names(d)[grepl("xt760", names(d))][1] # Difficulty breathing in the last month
    col_mental     <- names(d)[grepl("xt762", names(d))][1] # Depression/anxiety sadness in the last month
    col_adl        <- names(d)[grepl("xt020", names(d))][1] # Difficulties in ADL in the last month
    
    # Select and harmonize variables
    d_sel <- d %>%
      select(
        mergeid, country,
        any_of("xt757_"), any_of("xt757"),
        raw_place      = any_of(col_place),
        raw_cod        = any_of(col_cod),
        raw_pall_col   = any_of(col_palliative),
        raw_pain       = any_of(col_pain), 
        raw_breath     = any_of(col_breath),  
        raw_mental     = any_of(col_mental),
        raw_adl        = any_of(col_adl)  
      ) %>%
      mutate(wave_death = w)
    
    return(d_sel)
  } else { return(tibble()) }
}) %>%
  # Data Cleaning: Remove Stata labels to prevent type conflicts
  mutate(across(-mergeid, ~as.numeric(haven::zap_labels(.)))) %>%
  
  # Missing Value Handling: Convert SHARE-specific negative codes (e.g., -1, -2) to NA
  # Note: 'mergeid' is excluded to preserve identifier integrity
  mutate(across(-mergeid, ~if_else(. < 0, NA_real_, .))) %>%
  
  mutate(
    
    # --- 2. Palliative Care Access ---
    # Source: XT757. Coding: 1 = Yes, 5 = No.
    palliative_access = case_when(
      raw_pall_col == 1 ~ 1, 
      raw_pall_col == 5 ~ 0, 
      TRUE ~ NA_real_),
    
    # --- 3. Place of Death ---
    place_death_raw = raw_place,
    
    # --- 4. Trajectory/Cause of Death ---
    cod_trajectory = case_when(
      raw_cod == 1 ~ "1. Cancer",
      raw_cod %in% c(2, 3, 4, 5) ~ "2. Organ Failure", # Includes respiratory disease (5)
      TRUE ~ "3. Other" 
    ),
    # --- 5. Pain ---
    # Source: XT758. Coding: 1 = Yes, 5 = No.
    symptom_pain = case_when(
      raw_pain == 1 ~ 1, 
      raw_pain == 5 ~ 0, 
      TRUE ~ NA_real_),
    
    # --- 6. Breath ---
    # Source: XT760. Coding: 1 = Yes, 5 = No.
    symptom_breath = case_when(
      raw_breath == 1 ~ 1, 
      raw_breath == 5 ~ 0, 
      TRUE ~ NA_real_),
    
    # --- 7. Anxiety/Sadness ---
    # Source: XT762. Coding: 1 = Yes, 5 = No.
    symptom_mental = case_when(
      raw_mental == 1 ~ 1, 
      raw_mental == 5 ~ 0, 
      TRUE ~ NA_real_),
    
    # --- 8. Symptom Dummy ---
    # Source: XT758, XT760, XT762
    symptom_dummy = case_when(
      symptom_pain   == 1 | symptom_breath == 1 | symptom_mental == 1 ~ 1,
      symptom_pain   == 0 & symptom_breath == 0 & symptom_mental == 0 ~ 0,
      TRUE ~ NA_real_),
    
    adl_eol = factor(if_else(raw_adl > 0, 1, 0))
  )

# Exclusion Criteria: Remove cases with missing outcome variable
df_eol <- df_eol %>% 
  filter(!is.na(palliative_access))

# Exclusion Criteria: Remove cases that do not require PC based on cause of death
df_eol <- df_eol %>%
  filter(!is.na(cod_trajectory)) %>%
  filter(cod_trajectory != "3. Other")


# ------------------------------------------------------------------------------
# 2. CLINICAL PROFILE RECONSTRUCTION (PH MODULE)
# ------------------------------------------------------------------------------
# Objective: Reconstruct the clinical history (comorbidities) using the 
# Physical Health (PH) module from the last interview performed while alive.

files_ph <- fs::dir_ls("Dati", regexp = "sharew.*_ph\\.dta$")
message(">>> Importing Physical Health (PH) modules (Waves 6-8)...")

df_health_raw <- map_dfr(files_ph, function(f) {
  w <- as.numeric(str_extract(f, "(?<=sharew)\\d+"))
  
  # Limit import to Waves 6, 7, and 8 to match the temporal window of deaths
  if (!is.na(w) && w %in% c(6, 7, 8)) {
    read_dta(f) %>%
      select(mergeid, matches("ph006"), matches("ph084")) %>%
      mutate(wave_interview = w)
  } else {
    return(tibble())
  }
})

# Variable Harmonization:
# Define expected columns to handle questionnaire version changes between waves.
# Codes: 1=Heart, 2=Stroke, 4=Cancer, 11=Lung, 16=Dementia
expected_cols <- c(
  "ph006_1", "ph006d1",   # Heart Attack / Problems
  "ph006_4", "ph006d4",   # Stroke
  "ph006_10", "ph006d10", # Cancer
  "ph006_6", "ph006d6",   # Lung Disease
  "ph006_16", "ph006d16", # Alzheimer/Dementia
  "ph006_21", "ph006d21", # Chronic Kidney Disease
  "ph084_", "ph084"       # Pain
)

# Initialize missing columns to ensure consistent dataframe structure
for(col in expected_cols) {
  if(!col %in% names(df_health_raw)) df_health_raw[[col]] <- NA
}

df_health_clean <- df_health_raw %>%
  mutate(across(where(is.labelled), ~as.numeric(zap_labels(.)))) %>% 
  mutate(
    # --- Comorbidity Definitions ---
    # Logic: Combine main variables and dummy variables (d-variants) used in different waves
    has_cancer = case_when(
      (!is.na(ph006_10) & ph006_10 == 1) | (!is.na(ph006d10) & ph006d10 == 1) ~ 1, 
      TRUE ~ 0),
    
    has_alzheimer = case_when(
      (!is.na(ph006_16) & ph006_16 == 1) | (!is.na(ph006d16) & ph006d16 == 1) | (!is.na(ph006d12) & ph006d12 == 1) ~ 1, 
      TRUE ~ 0),
    
    has_heart_stroke_lung = case_when(
      (!is.na(ph006_1) & ph006_1 == 1) | (!is.na(ph006d1) & ph006d1 == 1) ~ 1, 
      (!is.na(ph006_4) & ph006_4 == 1) | (!is.na(ph006d4) & ph006d4 == 1) ~ 1, 
      (!is.na(ph006_6) & ph006_6 == 1) | (!is.na(ph006d6) & ph006d6 == 1) ~ 1,
      (!is.na(ph006d21) & ph006d21 == 1) ~ 1,  
      TRUE ~ 0),
    
    simple_pain = case_when(
      (!is.na(ph084_) & ph084_ == 1) | (!is.na(ph084) & ph084 == 1) ~ 1,
      TRUE ~ 0)
  ) %>% 
  # --- TEMPORAL CONSISTENCY CHECK ---
  # Merge with End-of-Life data to compare interview wave vs. death wave.
  # We strictly select clinical data from the last interview *prior* to death.
  inner_join(select(df_eol, mergeid, wave_death), by = "mergeid") %>%
  filter(wave_interview < wave_death) %>% 
  group_by(mergeid) %>%
  arrange(wave_interview) %>%
  slice_tail(n = 1) %>% # Keep only the most recent valid interview
  ungroup() %>%
  select(mergeid, has_cancer, has_alzheimer, has_heart_stroke_lung, simple_pain)

df_health_clean <- df_health_clean %>% 
  select(mergeid, has_alzheimer, has_cancer, has_heart_stroke_lung)

# ------------------------------------------------------------------------------
# 3. SOCIO-ECONOMIC & CONTEXTUAL DATA EXTRACTION
# ------------------------------------------------------------------------------
# Objective: Retrieve socio-economic status (SES) and social support variables.
# Methodological Note: To establish temporal precedence and minimize reverse causality, 
# covariates are extracted from the interview wave immediately preceding the respondent's death.

message(">>> Importing SHARE Multiple Imputation datasets (Waves 6-8)...")

# 1. IMPUTED SOCIO-ECONOMIC VARIABLES (gv_imputations)
# Source: SHARE generated variables for income, wealth, and education (handling item non-response).
files_gv_imp <- fs::dir_ls("Dati", regexp = "sharew.*_gv_imputations\\.dta$")

df_imputations <- map_dfr(files_gv_imp, function(f) {
  w <- as.numeric(str_extract(f, "(?<=sharew)\\d+"))
  
  if (!is.na(w) && w %in% c(6, 7, 8)) {
    read_dta(f) %>%
      select(mergeid, implicat, thinc2, hnetw, isced, age, gender) %>% 
      mutate(wave = w)
  } else { return(tibble()) }
}) %>%
  # Filter for the 5 standard imputation sets provided by SHARE
  filter(implicat >= 1 & implicat <= 5)

# 2. SOCIAL NETWORK & ENVIRONMENTAL VARIABLES (Raw Modules)
# Helper function to extract specific variables across waves

extract_module_var <- function(path, file_pattern, vars_to_keep) {
  files <- fs::dir_ls(path, regexp = file_pattern)
  map_dfr(files, function(f) {
    w <- as.numeric(stringr::str_extract(basename(f), "(?<=sharew)\\d+"))
    if (!is.na(w) && w %in% c(6, 7, 8)) {
      read_dta(f) %>%
        select(mergeid, any_of(vars_to_keep)) %>%
        mutate(wave = w)
    } else {
      tibble()
    }
  })
}

message(">>> Extracting social and environmental context (Waves 6-8)...")

df_iv <- extract_module_var(path = "Dati", file_pattern = "sharew.*_iv\\.dta$", vars_to_keep = c("iv009_")) # Area of residence
df_dn <- extract_module_var("Dati", "sharew.*_dn\\.dta$", c("dn014_"))            # Household composition 

# HOUSEHOLD SIZE
files_hh <- fs::dir_ls("Dati", regexp = "sharew.*_cv_r\\.dta$")

df_hh <- map_dfr(files_hh, function(f) {
  w <- as.numeric(str_extract(f, "(?<=sharew)\\d+"))
  
  # Limit import to Waves 6, 7, and 8 to match the temporal window of deaths
  if (!is.na(w) && w %in% c(6, 7, 8)) {
    read_dta(f) %>%
      select(mergeid, matches("hhsize")) %>%
      mutate(wave = w)
  } else {
    return(tibble())
  }
})

# 3. DATA LINKAGE AND HARMONIZATION
df_context_raw <- df_iv %>%
  full_join(df_dn, by = c("mergeid", "wave")) %>% 
  full_join(df_hh, by = c("mergeid", "wave")) 


df_context_clean <- df_context_raw %>%
  # Data Cleaning: Recode SHARE negative values (missing/refusal) to NA
  mutate(
    across(c(iv009_, dn014_, hhsize), ~ ifelse(. < 0, NA, .)),    
    area_clean = iv009_, 
    partnerinhh = case_when(dn014_ == 1 ~ 1, TRUE ~ 0)
  ) %>%
  
  # --- TEMPORAL LINKAGE ---
  # Link context data to the End-of-Life dataset.
  # Filter: Keep only the last valid observation recorded *before* the death wave.
  inner_join(select(df_eol, mergeid, wave_death), by = "mergeid") %>%
  filter(wave < wave_death) %>% 
  group_by(mergeid) %>%
  arrange(wave) %>%
  slice_tail(n = 1) %>% 
  ungroup() %>%
  select(mergeid, area_clean, partnerinhh, hhsize) 

# ------------------------------------------------------------------------------
# 3b. MACRO-LEVEL INDICATORS: PALLIATIVE CARE SPECIALISED SERVICES (EAPC ATLAS)
# ------------------------------------------------------------------------------
# Source: Garralda et al. (2025) - EAPC Atlas.
# Indicator: Total Specialized Palliative Care (SPC) Services per 100,000 inhabitants.
# (Includes: Home Care Teams, Hospital Support Teams, Inpatient Hospices).

# Note: Country names must align with SHARE numbering system
df_pc_coverage <- tibble(
  country_name = c("Austria", "Germany", "Sweden", "Netherlands", "Spain", "Italy",
                   "France", "Denmark", "Greece", "Switzerland", "Belgium", "Israel",
                   "Czech Republic", "Poland",  "Luxembourg", "Hungary",
                   "Portugal", "Slovenia", "Estonia", "Croatia", "Lithuania", "Bulgaria",
                   "Cyprus", "Finland", "Latvia", "Malta", "Romania", "Slovakia"),
  pc_coverage = c(3.68, 1.13, 1.90, 1.85, 0.96, 1.00, 0.90, 1.06, 0.04, 2.10, 1.54, 1.16, 1.68, 1.42,
                  1.50, 0.96, 1.42, 0.47, 0.22, 1.06, 2.51, 0.39, 0.97, 1.52, 0.96, 0.72, 0.56, 0.64), 
  ics= c(34, 43, 19, 51, 35, 36, 33, 36, 17, 40, 38, 20, 36, 35, 17, 25, 25, 15, 8, 8, 19, 8, 10, 13, 10, 11, 21, 10),
  gds = c(3.821, 3.923, 3.679, 3.885, 3.286, 3.607, 3.607, 3.429, 2.393, 3.679, 3.464, 3.214, 3.107, 3.179, 3.393, 3.179, 3.357, 2.821, 2.179, 2.679, 3.036, 1.929, 1.964, 3.071, 2.577, 2.821, 2.750, 2.714)
) %>%
  mutate(
    pc_coverage_score = as.numeric(scale(pc_coverage)),
    ics_score = as.numeric(scale(ics)),
    gds_score = as.numeric(scale(gds)) 
  )

# ICS Categorization
df_pc_coverage <- df_pc_coverage %>%
  mutate(
    ics_cat = case_when(
      ics > 39 ~ "High",
      ics > 30 ~ "Intermediate",
      ics > 13 ~ "Low",
      TRUE     ~ "Very Low"
    ),
    ics_cat = relevel(
      factor(
        ics_cat,
        levels = c("Very Low", "Low", "Intermediate", "High")
      ),
      ref = "Very Low"
    )
  )

# GDS Categorization
df_pc_coverage <- df_pc_coverage %>%
  mutate(
    gds_cat = case_when(
      gds > 3.240 ~ "Advanced",
      gds > 2.465 ~ "Established",
      gds > 1.740 ~ "Progressing",
      TRUE     ~ "Emerging"
    ),
    gds_cat = relevel(
      factor(
        gds_cat,
        levels = c("Advanced", "Established", "Progressing")
      ),
      ref = "Progressing"
    )
  ) 
# Note: The 'Emerging' category is omitted because no countries in the analytical sample meet this criteria.

# ------------------------------------------------------------------------------
# 4. DATA INTEGRATION AND VARIABLE DEFINITION
# ------------------------------------------------------------------------------
message(">>> Merging Micro-level and Macro-level datasets...")

# --- A. COUNTRY IDENTIFIER MAPPING ---
# Decoding SHARE numeric country codes to standardized country names.
df_country_map <- tibble(
  country = c(
    11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 
    23, 25, 28, 29, 31, 32, 33, 34, 
    35, 47, 48, 51, 53, 55, 57, 59, 61, 63
  ),
  country_name = c(
    "Austria", "Germany", "Sweden", "Netherlands", "Spain", "Italy", "France", "Denmark", "Greece", "Switzerland",
    "Belgium", "Israel", "Czech Republic", "Poland", "Luxembourg", "Hungary", "Portugal", "Slovenia",
    "Estonia", "Croatia", "Lithuania", "Bulgaria", "Cyprus", "Finland", "Latvia", "Malta", "Romania", "Slovakia"
  )
) %>% distinct(country, .keep_all = TRUE)

# 1. STATIC MERGE
# Combine End-of-Life outcome data with Clinical History and Socio-Environmental Context.
df_static_combined <- df_eol %>%
  left_join(df_health_clean, by = "mergeid") %>%
  left_join(df_context_clean, by = "mergeid") %>%
  left_join(df_country_map, by = "country") %>%
  # Append Macro-level PC indicators based on country name
  left_join(df_pc_coverage, by = "country_name")


# 2. IMPUTATION MERGE
# Link the appropriate imputation wave (matching the last interview wave) to the static data.
last_wave_imp <- df_imputations %>%
  inner_join(select(df_eol, mergeid, wave_death), by = "mergeid") %>%
  filter(wave < wave_death) %>% 
  group_by(mergeid) %>%
  summarise(max_wave = max(wave))

df_imputations_last <- df_imputations %>%
  inner_join(last_wave_imp, by = c("mergeid", "wave" = "max_wave"))

# 3. FINAL DATASET CONSTRUCTION
df_final_expanded <- df_static_combined %>%
  left_join(df_imputations_last, by = "mergeid") %>%
  # Ensure only valid imputation replicates (1-5) are retained
  filter(!is.na(implicat))

# --- VARIABLE OPERATIONALIZATION ---

df_analysis <- df_final_expanded %>%
  group_by(country) %>% 
  mutate(
    income_tertile = ntile(thinc2, 3),
    wealth_tertile = ntile(hnetw, 3)
  ) %>%
  ungroup() %>%
  mutate(
    
    # --- Covariate Definitions ---
    age = as.numeric(age),
    female = factor(if_else(gender == 2, "Female", "Male"), levels = c("Male", "Female")),
    wave_death_factor = factor(wave_death),
    country_lab = factor(country_name), 
    has_partner = factor(if_else(partnerinhh == 1, "Yes", "No")),
    
    # Socio-economic Status (Education & Wealth/Income Tertiles)
    education = factor(case_when(
      isced <= 2 ~ "Low", isced <= 4 ~ "Medium", isced >= 5 ~ "High"
    ), levels = c("Low", "Medium", "High")),
    
    income_group = factor(case_when(
      income_tertile == 1 ~ "Low", income_tertile == 2 ~ "Medium", income_tertile == 3 ~ "High"
    ), levels = c("Low", "Medium", "High")),
    
    wealth_group = factor(case_when(
      wealth_tertile == 1 ~ "Low", wealth_tertile == 2 ~ "Medium", wealth_tertile == 3 ~ "High"
    ), levels = c("Low", "Medium", "High")),
    
    # Urbanicity
    living_area = factor(case_when(
      area_clean %in% c(1, 2) ~ "Urban/City",
      area_clean %in% c(3, 4) ~ "Town",
      area_clean == 5 ~ "Rural",
      is.na(area_clean) ~ "Missing"
    ), levels = c("Urban/City", "Town", "Rural", "Missing")),
    
    # --- Symptom Dummy as Factor ---
    symptom_dummy = factor(symptom_dummy,
                           levels = c(0, 1),
                           labels = c("No", "Yes")),
    
    # --- Cause of Death ---
    disease_trajectory = factor(cod_trajectory,
                                levels = c("1. Cancer",
                                           "2. Organ Failure")),
    
    # --- Outcome Variable ---
    palliative_access = factor(palliative_access,
                               levels = c(0, 1),
                               labels = c("No Access", "Access"))
  )

cols_to_drop <- c(
  "raw_pall_col",
  "raw_place",
  "raw_cod",
  "raw_pain",
  "raw_breath",
  "raw_mental",
  "raw_adl",
  "place_death_raw",
  "symptom_pain",
  "symptom_breath",
  "symptom_mental",
  "has_alzheimer",
  "has_cancer",
  "has_heart_stroke_lung"
)

df_analysis <- df_analysis %>%
  select(-all_of(cols_to_drop))

df_analysis <- df_analysis %>%
  mutate(
    welfare_group = case_when(
      country %in% c(13, 18, 55, 14) ~ "Nordic", 
      country %in% c(11, 12, 17, 20, 23, 31, 25) ~ "Continental", 
      country %in% c(15, 16, 19, 33, 53, 59) ~ "Southern", 
      country %in% c(28, 29, 34, 35, 47, 48, 32, 51, 57, 61, 63) ~ "Eastern",
      TRUE ~ NA_character_ 
    )
  ) %>%
  filter(!is.na(welfare_group)) %>%
  mutate(welfare_group = factor(welfare_group, levels = c("Nordic", "Continental", "Southern", "Eastern")))

df_analysis <- df_analysis %>%
  filter(country != 25) # Exclude Israel for European focus

# EXPORT PROCESSED DATA
write_csv(df_analysis, "share_palliative_analysis_data.csv")
message(">>> Processed analytical dataset exported successfully.")

# ------------------------------------------------------------------------------
# 5. DESCRIPTIVE STATISTICS (TABLE 1)
# ------------------------------------------------------------------------------
message(">>> Generating Descriptive Characteristics Table...")

# Note: For descriptive purposes, statistics are derived from the first imputation set (m=1).
# Statistical inference in subsequent models will utilize Rubin's rules on pooled data.

table1 <- df_analysis %>%
  filter(implicat == 1) %>%
  select(
    palliative_access,  
    welfare_group, hhsize,         
    living_area, income_group, wealth_group,
    age, female, education, disease_trajectory, adl_eol, symptom_dummy  
  ) %>%
  mutate(across(where(is.factor), droplevels)) %>% 
  tbl_summary(
    by = palliative_access,
    type = list(
      age ~ "continuous",
      hhsize ~ "continuous"
    ),
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = all_continuous() ~ 1,
    label = list(
      living_area ~ "Area of Residence",
      income_group ~ "Income Tertile",
      wealth_group ~ "Net Wealth Tertile",
      adl_eol ~ "Difficulties in ADL at EoL",
      age ~ "Age at Death",
      female ~ "Gender",
      education ~ "Education Level",
      disease_trajectory ~ "Cause of Death",
      symptom_dummy ~ "Symptom at EoL",
      welfare_group ~ "Welfare Group",
      hhsize ~ "Household Size"
    ),
    missing = "no" 
  ) %>%
  add_overall() %>% 
  add_p() %>%       
  bold_labels() %>%
  modify_header(label = "**Variable**") %>%
  modify_caption("**Table 1. Descriptive Characteristics of the Deceased Population by Access to PC**")

# Output Table
print(table1)

# Save high-resolution image for publication
table1 %>%
  as_gt() %>%
  gtsave(filename = "Table1.png", path = getwd())


# ------------------------------------------------------------------------------
# 6. HYBRID IMPUTATION STRATEGY (SPLIT-APPLY-COMBINE APPROACH)
# ------------------------------------------------------------------------------
# Methodological Rationale: 
# The SHARE dataset provides 5 pre-imputed replicates (m=1...5) for SES variables.
# However, our specific outcome variables (e.g., 'living_area', 'hospital_user') 
# contain missing values. To preserve the variance structure of the original 
# SHARE imputations, we adopt a "Split-Apply-Combine" strategy:
# 1. Split the data into the 5 original replicates.
# 2. Apply MICE (Predictive Mean Matching) separately to each replicate to fill our specific missing data.
# 3. Combine the results into a single 'mids' object for pooled analysis.

message(">>> Setting up Direct Imputation Strategy...")

# 1. VARIABLE SELECTION AND PRE-PROCESSING
vars_for_model <- c("mergeid", "implicat", "palliative_access", 
                    "education", "income_group", "living_area", 
                    "adl_eol", "symptom_dummy", 
                    "hhsize", "wealth_group",
                    "age", "female", "wave_death_factor",
                    "disease_trajectory", "welfare_group", "country_lab" ) 

# Dataset preparation
data_base <- df_analysis %>%
  select(all_of(vars_for_model)) %>%
  filter(!is.na(palliative_access)) %>%
  # Critical Formatting: Convert all character vectors to factors.
  # This prevents internal S3 method dispatch errors within the MICE algorithm.
  mutate(across(where(is.character), as.factor)) %>%
  mutate(implicat = as.numeric(implicat))

# 2. SAMPLE BALANCING
# Objective: Ensure a "rectangular" dataset where every respondent is present 
# in all 5 SHARE imputation replicates. This is requisite for valid pooling.
valid_ids <- data_base %>%
  count(mergeid) %>%
  filter(n == 5) %>%
  pull(mergeid)

df_clean <- data_base %>%
  filter(mergeid %in% valid_ids) %>%
  # Strict ordering is required for the subsequent 'mids' object reconstruction
  arrange(implicat, mergeid) 

message(paste("Subjects retained for imputation (Complete Replicates):", length(valid_ids)))

# 3. SPLIT PHASE
# Decompose the dataset into a list of 5 independent dataframes.
imp_list_raw <- split(df_clean, df_clean$implicat)

message(">>> Initiating secondary imputation on separated replicates (1-5)...")

# 4. APPLY PHASE (IMPUTATION LOOP)
# Apply MICE to each replicate individually. 
# We use Single Imputation (m=1) inside the loop because we are creating 
# one completed dataset for each of the 5 existing SHARE replicates.

imp_list_filled <- lapply(imp_list_raw, function(d_sub) {
  
  # A. Matrix Setup
  dummy_run <- mice(d_sub, maxit = 0, printFlag = FALSE)
  pred <- dummy_run$predictorMatrix
  meth <- dummy_run$method
  
  # B. Predictor Exclusion
  # Identifiers and stratification variables must not be used as predictors.
  vars_ignore <- c("mergeid", "implicat")
  pred[, vars_ignore] <- 0
  pred[vars_ignore, ] <- 0
  
  # C. Method Specification: Predictive Mean Matching (PMM)
  meth["adl_eol"]     <- "pmm"
  meth["symptom_dummy"] <- "pmm"
  
  # D. Execution
  imp_single <- mice(d_sub, 
                     m = 1,              # Single pass per replicate
                     maxit = 5,          # Iterations for convergence
                     method = meth, 
                     predictorMatrix = pred, 
                     printFlag = FALSE,
                     seed = 123)
  
  return(complete(imp_single))
})

message(">>> Secondary imputation completed successfully across all replicates.")


# 5. COMBINE PHASE (RECONSTRUCTION)
# Reassemble the 5 completed datasets into a 'mids' (Multiple Imputation Data Set) object
# compatible with Rubin's Rules pooling functions.

message(">>> Reconstructing 'mids' object for pooled analysis...")

# A. Create the "Original" Template (Imputation 0)
df_imp0 <- imp_list_raw[[1]] %>%
  mutate(.imp = 0) %>%
  select(-implicat) 

# B. Process Imputed Replicates (1-5)
df_filled_list <- lapply(seq_along(imp_list_filled), function(i) {
  imp_list_filled[[i]] %>%
    mutate(.imp = i) %>%
    select(-implicat)
})
df_filled_all <- bind_rows(df_filled_list)

# C. Final Assembly
data_long_final <- bind_rows(df_imp0, df_filled_all) %>%
  arrange(.imp, mergeid) %>%   # Crucial sorting: By Imputation, then by ID
  group_by(.imp) %>%
  mutate(.id = 1:n()) %>%      # Generate row identifiers
  ungroup() %>%
  select(.imp, .id, everything()) %>% 
  as.data.frame()              # Force pure data.frame class (removes tibble attributes)

# D. Object Conversion
imp_data <- as.mids(data_long_final, .imp = ".imp", .id = ".id")

message(">>> MICE Object 'imp_data' successfully created.")
message(paste("Final Object Class:", class(imp_data)))


# ------------------------------------------------------------------------------
# 7. POOLED MULTILEVEL LOGISTIC REGRESSION MODELS
# ------------------------------------------------------------------------------
# Analytic Strategy:
# We employ a stepwise modeling approach to disentangle individual and contextual determinants.
# - Model 0 (Null): Unconditional model to assess between-country variance (ICC).
# - Model 1 (Micro): Adjusts for individual sociodemographic and clinical characteristics.
# - Model 2 (Contextual): Adds macro-regional Welfare Regimes and micro-environmental factors.
# - Model 3 (Interaction): Investigates effect modification (Symptom Burden x Cause of Death).

message(">>> Initiating Multilevel Modeling on Imputed Data (Rubin's Rules)...")

# Optimization Control:
# Use 'bobyqa' optimizer with increased functional evaluations (2e5) to ensure 
# convergence for complex binomial mixed-effects models.
glmer_opts_robust <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# ------------------------------------------------------------------------------
# A. DIAGNOSTIC BASELINE: NULL MODEL (INTERCEPT-ONLY)
# ------------------------------------------------------------------------------
# Objective: Quantify the proportion of variance attributable to the country level (ICC)
# and formally test the necessity of a multilevel structure via Likelihood Ratio Test (LRT).

message(">>> Running Baseline Null Model (Model 0)...")

# Note: For the LRT and initial ICC, we utilize the first completed dataset (m=1).
# The clustering structure (Country) is constant across imputations.
df_m0_check <- complete(imp_data, 1) 

# 1. Random Intercept Model
m0_null <- glmer(
  palliative_access ~ 1 + (1 | country_lab), 
  data = df_m0_check, 
  family = binomial,
  control = glmer_opts_robust
)

# 2. Fixed Effects Logistic Model (Comparison)
m0_fixed <- glm(
  palliative_access ~ 1, 
  data = df_m0_check, 
  family = binomial
)

# 3. Likelihood Ratio Test (LRT)
lrt_test <- anova(m0_null, m0_fixed)

message(">>> Likelihood Ratio Test for Country Clustering (LRT):")
print(lrt_test)

# 4. Intraclass Correlation Coefficient (ICC)
icc0 <- performance::icc(m0_null)$ICC_adjusted
message(paste(">>> Baseline Intraclass Correlation Coefficient (ICC):", round(icc0, 4)))

# ------------------------------------------------------------------------------
# B. MODEL 1: INDIVIDUAL DETERMINANTS (MICRO-LEVEL)
# ------------------------------------------------------------------------------

fit_m1_imp <- with(imp_data, 
                   glmer(palliative_access ~ 
                           # Clinical Factors
                           disease_trajectory + adl_eol + symptom_dummy + 
                           # Sociodemographic Factors
                           I(age/10) + female + hhsize + education + living_area + income_group + wealth_group +
                           # Temporal Control
                           wave_death_factor + 
                           # Random Intercept
                           (1 | country_lab), 
                         family = binomial,
                         control = glmer_opts_robust)
)

# ------------------------------------------------------------------------------
# C. MODEL 2: SOCIO-ECONOMIC & WELFARE REGIMES (FULL MODEL)
# ------------------------------------------------------------------------------

fit_m2_imp <- with(imp_data, 
                   glmer(palliative_access ~ 
                           # Contextual & SES Factors
                           welfare_group +
                           # Micro-level Controls (from Model 1)
                           disease_trajectory + adl_eol + symptom_dummy + 
                           I(age/10) + female + hhsize + education + living_area + income_group + wealth_group + wave_death_factor +
                           # Random Intercept
                           (1 | country_lab), 
                         family = binomial,
                         control = glmer_opts_robust)
)

# ------------------------------------------------------------------------------
# D. MODEL 3: INTERACTION ANALYSIS
# ------------------------------------------------------------------------------

fit_m3_interaction <- with(imp_data, 
                           glmer(palliative_access ~ 
                                   # Contextual & SES Factors
                                   welfare_group +
                                   # Micro-level Controls (Interaction terms included)
                                   symptom_dummy*disease_trajectory + adl_eol +  
                                   I(age/10) + female + hhsize + education + living_area + income_group + wealth_group + wave_death_factor +
                                   # Random Intercept
                                   (1 | country_lab), 
                                 family = binomial,
                                 control = glmer_opts_robust)
)

# Extract and display only interaction terms (p-values < 0.05 indicate effect modification)
pool_interact <- pool(fit_m3_interaction)
summary(pool_interact) %>% 
  select(term, estimate, p.value) %>% 
  filter(str_detect(term, ":")) 

# ------------------------------------------------------------------------------
# 8. EXPORT RESULTS & POOLED METRICS
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# A. HELPER FUNCTION: POOLED ICC CALCULATION
# ------------------------------------------------------------------------------
get_pooled_icc <- function(pooled_model) {
  vars <- sapply(pooled_model$analyses, function(x) {
    as.data.frame(VarCorr(x))[1, "vcov"]
  })
  mean_var <- mean(vars)
  icc <- mean_var / (mean_var + (pi^2/3))
  return(sprintf("%.2f", icc)) 
}

# Compute ICCs
icc_m1 <- get_pooled_icc(fit_m1_imp)
icc_m2 <- get_pooled_icc(fit_m2_imp)

# ------------------------------------------------------------------------------
# B. DEFINITION OF VARIABLE LABELS
# ------------------------------------------------------------------------------

var_labels <- list(
  # Dependent Variable
  palliative_access = "Access to Palliative Care",
  
  # Macro/Contextual Factors
  ics_score = "Integration Capacity Score",
  pc_coverage_score = "PC Specialised Services",
  welfare_group     = "Welfare Regime",
  living_area       = "Living Area",
  
  # Micro/Individual Factors
  age               = "Age (per 10-year increase)", 
  "I(age/10)"       = "Age (per 10-year increase)",
  female            = "Gender: Female",
  education         = "Education Level",
  wealth_group      = "Household Wealth",
  income_group      = "Household Income",
  hhsize            = "Household Size",
  adl_eol           = "EoL Difficulties in ADL",
  "wave_death_factor" = "Wave of the Death",
  
  # Health Status
  symptom_dummy              = "Symptom at EoL",
  disability_status          = "Disability Status",
  disease_trajectory         = "Cause of Death",
  gds_score                  = "Global Development Score (GDS)",
  gds_cat                    = "Global Development Score (categorical)"
)

imp_data$disease_trajectory <- factor(
  imp_data$disease_trajectory,
  levels = c("1. Cancer", "2. Organ Failure"),
  labels = c("Cancer", "Organ Failure")
)

# ------------------------------------------------------------------------------
# C. HELPER FUNCTION: TABLE STANDARDIZATION
# ------------------------------------------------------------------------------

prepare_model_table <- function(model) {
  tbl_regression(
    model, 
    exponentiate = TRUE,
    label = var_labels
  ) %>%
    bold_labels() %>% 
    
    # Custom String Construction for "OR (CI)"
    modify_table_body(~ .x %>% 
                        mutate(
                          # Assign position based on desired order
                          order_id = match(variable),
                          # Unlisted variables default to the bottom
                          order_id = if_else(is.na(order_id), Inf, order_id)
                        ) %>%
                        mutate(
                          label = case_when(
                            variable == "disease_trajectory" & label == "1. Cancer" ~ "Cancer",
                            variable == "disease_trajectory" & label == "2. Organ Failure" ~ "Organ Failure",
                            TRUE ~ label
                          )) %>% 
                        mutate(
                          est_txt = style_number(estimate, digits = 2),
                          low_txt = style_number(conf.low, digits = 2),
                          high_txt = style_number(conf.high, digits = 2),
                          combined_str = paste0(est_txt, " (", low_txt, ", ", high_txt, ")"),
                          estimate = ifelse(!is.na(estimate), combined_str, NA_character_)
                        )
    ) %>%
    # Reset formatting to allow text string printing
    modify_fmt_fun(estimate ~ function(x) x) %>%
    # Cleanup
    modify_column_hide(columns = c(conf.low, conf.high, p.value, est_txt, low_txt, high_txt)) %>%
    modify_header(estimate = "**OR (95% CI)**")
}

t1_ready <- prepare_model_table(fit_m1_imp)
t2_ready <- prepare_model_table(fit_m2_imp)
ts2_ready <- prepare_model_table(fit_m3_interaction)

# ------------------------------------------------------------------------------
# D. FINAL MERGED TABLE (Main Results)
# ------------------------------------------------------------------------------

table_final_comparison <- tbl_merge(
  tbls = list(t1_ready, t2_ready),
  tab_spanner = c("**Model 1**", "**Model 2**")
) %>%
  modify_fmt_fun(starts_with("estimate") ~ function(x) x) %>%
  modify_table_body(~ .x %>% 
                      mutate(across(starts_with("estimate"), as.character)) %>% 
                      add_row(
                        label = "ICC (Country)", 
                        estimate_1 = icc_m1,
                        estimate_2 = icc_m2,
                        row_type = "label"
                      )
  ) %>%
  bold_labels() %>% 
  modify_caption("**Table 2. Multilevel Logistic Regression: Determinants of Access to Palliative Care**")

# Print and Export Main Table
print(table_final_comparison)

table_final_comparison %>%
  as_gt() %>%
  gtsave("Table2.docx")

# Export Appendix Table
ts2_ready %>%
  as_gt() %>%
  gt::tab_header(
    title = md("**Appendix B. Interaction Analysis: Symptom Burden by Cause of Death**"),
  ) %>%
  gtsave("TableS2.docx")


# ------------------------------------------------------------------------------
# 9. VISUALIZATION OF REGRESSION RESULTS
# ------------------------------------------------------------------------------
# Methodological Note:
# While statistical inference (Section 6) relies on pooled estimates from all 5 
# imputations using Rubin's rules, visualizations are generated using the first 
# completed dataset (m=1). This is a standard procedure to ensure compatibility 
# with plotting functions while maintaining representativeness of the coefficients.

message(">>> Generating Plots...")

df_plot <- complete(imp_data, 1)

# Re-fitting Model 2 on the single dataset for 'sjPlot' compatibility
m2_plot <- glmer(
  palliative_access ~ 
    welfare_group + disease_trajectory + adl_eol + symptom_dummy + income_group + wealth_group +
    education + living_area + hhsize + 
    I(age/10) + female + wave_death_factor + 
    (1 | country_lab), 
  data = df_plot, 
  family = binomial,
  control = glmerControl(optimizer = "bobyqa")
)


# Variable Label Mapping for Publication-Quality Figures
my_labels <- c(
  # --- Socio-Demographics ---
  "femaleFemale"                     = "Gender: F (ref: M)",
  "I(age/10)"                        = "Age (per 10-year increase)",
  "living_areaRural"                 = "Area: Rural (ref: Urban)",
  "living_areaTown"                  = "Area: Town (ref: Urban)",
  "living_areaMissing"               = "Area: Missing (ref: Urban)",
  "educationMedium"                  = "Education: Medium (ref: Low)",
  "educationHigh"                    = "Education: High (ref: Low)",
  
  # --- Socio-Economic Status ---
  "wealth_groupHigh"                 = "Wealth: High (ref: Low)",
  "wealth_groupMedium"               = "Wealth: Medium (ref: Low)",
  "income_groupHigh"                 = "Income: High (ref: Low)",
  "income_groupMedium"               = "Income: Medium (ref: Low)",
  
  # --- Health & Support ---
  "symptom_dummyYes"                 = "Symptom Burden (EoL): Yes (ref: No)",
  "hhsize"                           = "Household Size",
  "adl_eol1"                         = "Difficulties in ADL (EoL): Yes (ref: No)",
  "disease_trajectory2. Organ Failure" = "Cause of Death: Organ Failure (ref: Cancer)",
  
  # --- Macro Context (EAPC Atlas Groups) ---
  "welfare_groupSouthern"            = "Welfare Group: Southern (ref: Nordic)",
  "welfare_groupContinental"         = "Welfare Group: Continental (ref: Nordic)",
  "welfare_groupEastern"             = "Welfare Group: Eastern (ref: Nordic)"
)

# --- FIGURE 1: FOREST PLOT (FIXED EFFECTS) ---
# Objective: Visualize Odds Ratios (OR) and 95% Confidence Intervals for Model 2.
p1_base <- plot_model(
  m2_plot, 
  type = "est", 
  sort.est = TRUE,  
  transform = "exp", 
  show.values = FALSE,  
  show.p = FALSE,       
  # Exclude nuisance parameters (time fixed effects) from the visualization
  rm.terms = c("wave_death_factor7", "wave_death_factor8", "wave_death_factor9",
               "wave_death_factor[7-9]", "Intercept"), 
  vline.color = "black",
  colors = c("firebrick", "grey50", "#0072B2"),
  title = "",
  axis.title = "Odds Ratio (95% CI)"
)

# Apply styling and custom labels
p1_final <- p1_base +
  scale_x_discrete(labels = my_labels) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 11, color = "black"), 
    axis.title.x = element_text(face = "bold", margin = margin(t = 10)),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(linetype = "dotted")
  ) +
  geom_hline(yintercept = 1, linetype = "solid", color = "black") +
  labs(y = "Odds Ratio (Log Scale)")

print(p1_final)
ggsave("Figure1.png", plot = p1_final, width = 10, height = 8)

# --- FIGURE 2: CATERPILLAR PLOT (RANDOM EFFECTS) ---
# Objective: Visualize the variation in palliative care access across countries (Level 2).
p2 <- plot_model(m2_plot, type = "re", 
                 title = " ",
                 sort.est = TRUE, 
                 grid = FALSE) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  theme_sjplot()

print(p2)
ggsave("Figure2.png", plot = p2, width = 8, height = 6)