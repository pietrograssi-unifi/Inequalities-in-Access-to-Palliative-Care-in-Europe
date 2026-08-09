# ==============================================================================
# SCRIPT: Social Determinants of Palliative Care Access in Europe
# DATA SOURCE: Survey of Health, Ageing and Retirement in Europe (SHARE)
# AUTHORS: Pietro Grassi, MD; Arianna Bellini, PhD; Chiara Seghieri, PhD; Daniele Vignoli, PhD
# TARGET JOURNAL: Health Policy
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. ENVIRONMENT SETUP & REPRODUCIBILITY
# ------------------------------------------------------------------------------
# Ensure exact reproducibility for multiple imputation and mixed-model optimizers
set.seed(2026) 

if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  here,         # For reproducible path management
  tidyverse,    
  haven,        
  fs,           
  gtsummary,    
  gt,           
  lme4,         
  sjPlot,       
  performance,  
  mice,         
  broom.mixed,  
  mitml,
  marginaleffects,
  flextable
)

# Set base path relative to the project root directory using here()
# Ensure the R project is situated in the root folder containing the data
data_dir <- here("DatiMulti") 

# ------------------------------------------------------------------------------
# 1. OUTCOME EXTRACTION & PRISMA FLOWCHART COUNTERS 
# ------------------------------------------------------------------------------
files_xt <- fs::dir_ls(path = data_dir, regexp = "sharew.*_xt\\.dta$")
message("Importing End-of-Life (XT) modules...")

df_eol_raw <- map_dfr(files_xt, function(f) {
  w <- as.numeric(str_extract(f, "(?<=sharew)\\d+"))
  if (!is.na(w) && w %in% 7:9) {
    d <- read_dta(f)
    
    col_palliative <- names(d)[grepl("xt757", names(d))][1] 
    col_place      <- names(d)[grepl("xt014", names(d))][1] 
    col_cod        <- names(d)[grepl("xt011", names(d))][1] 
    col_pain       <- names(d)[grepl("xt758", names(d))][1] 
    col_breath     <- names(d)[grepl("xt760", names(d))][1] 
    col_mental     <- names(d)[grepl("xt762", names(d))][1] 
    col_adl        <- names(d)[grepl("xt020", names(d))][1] 
    
    d %>%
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
  } else { tibble() }
}) %>%
  mutate(across(-mergeid, ~as.numeric(haven::zap_labels(.)))) %>%
  mutate(across(-mergeid, ~if_else(. < 0, NA_real_, .))) %>%
  mutate(
    palliative_access = case_when(
      raw_pall_col == 1 ~ 1, 
      raw_pall_col == 5 ~ 0, 
      TRUE ~ NA_real_
    ),
    place_death_raw = raw_place,
    cod_trajectory = case_when(
      raw_cod == 1 ~ "1. Cancer",
      raw_cod %in% 2:5 ~ "2. Organ Failure", 
      TRUE ~ "3. Other" 
    ),
    symptom_pain   = if_else(raw_pain == 1, 1, if_else(raw_pain == 5, 0, NA_real_)),
    symptom_breath = if_else(raw_breath == 1, 1, if_else(raw_breath == 5, 0, NA_real_)),
    symptom_mental = if_else(raw_mental == 1, 1, if_else(raw_mental == 5, 0, NA_real_)),
    symptom_dummy  = case_when(
      symptom_pain == 1 | symptom_breath == 1 | symptom_mental == 1 ~ 1,
      symptom_pain == 0 & symptom_breath == 0 & symptom_mental == 0 ~ 0,
      TRUE ~ NA_real_
    ),
    adl_eol = factor(if_else(raw_adl > 0, 1, 0))
  )

# PRISMA flowchart extraction
n_initial <- nrow(df_eol_raw)
df_eol <- df_eol_raw %>% filter(!is.na(palliative_access))
n_missing_outcome <- n_initial - nrow(df_eol)

n_before_cod <- nrow(df_eol)
df_eol <- df_eol %>% filter(!is.na(cod_trajectory) & cod_trajectory != "3. Other")
n_excluded_cod <- n_before_cod - nrow(df_eol)

message(sprintf(
  "PRISMA Flowchart:\nInitial respondents: %d\nMissing outcome: %d\nIncompatible CoD: %d\nEligible for merge: %d",
  n_initial, n_missing_outcome, n_excluded_cod, nrow(df_eol)
))

# ------------------------------------------------------------------------------
# 2. CLINICAL PROFILE RECONSTRUCTION (PH MODULE)
# ------------------------------------------------------------------------------
files_ph <- fs::dir_ls(path = data_dir, regexp = "sharew.*_ph\\.dta$")
message("Importing Physical Health (PH) modules (Waves 6-8)...")

df_health_raw <- map_dfr(files_ph, function(f) {
  w <- as.numeric(str_extract(f, "(?<=sharew)\\d+"))
  if (!is.na(w) && w %in% 6:8) {
    read_dta(f) %>% 
      select(mergeid, matches("ph006"), matches("ph084")) %>% 
      mutate(wave_interview = w)
  } else { tibble() }
})

# Standardize expected columns to handle structural changes across waves
expected_cols <- c("ph006_1", "ph006d1", "ph006_4", "ph006d4", "ph006_10", "ph006d10", 
                   "ph006_6", "ph006d6", "ph006_16", "ph006d16", "ph006_21", "ph006d21", "ph084_", "ph084")
for(col in expected_cols) if(!col %in% names(df_health_raw)) df_health_raw[[col]] <- NA

df_health_clean <- df_health_raw %>%
  mutate(across(where(is.labelled), ~as.numeric(zap_labels(.)))) %>% 
  mutate(
    has_cancer = if_else(coalesce(ph006_10, 0) == 1 | coalesce(ph006d10, 0) == 1, 1, 0),
    has_alzheimer = if_else(coalesce(ph006_16, 0) == 1 | coalesce(ph006d16, 0) == 1, 1, 0),
    has_heart_stroke_lung = if_else(
      coalesce(ph006_1, 0) == 1 | coalesce(ph006d1, 0) == 1 | 
        coalesce(ph006_4, 0) == 1 | coalesce(ph006d4, 0) == 1 | 
        coalesce(ph006_6, 0) == 1 | coalesce(ph006d6, 0) == 1 |
        coalesce(ph006d21, 0) == 1, 1, 0),
    simple_pain = if_else(coalesce(ph084_, 0) == 1 | coalesce(ph084, 0) == 1, 1, 0)
  ) %>% 
  inner_join(select(df_eol, mergeid, wave_death), by = "mergeid") %>%
  filter(wave_interview < wave_death) %>% 
  group_by(mergeid) %>% 
  arrange(wave_interview) %>% 
  slice_tail(n = 1) %>% 
  ungroup() %>%
  select(mergeid, has_alzheimer, has_cancer, has_heart_stroke_lung)

# ------------------------------------------------------------------------------
# 3. SOCIO-ECONOMIC & CONTEXTUAL DATA EXTRACTION
# ------------------------------------------------------------------------------
message("Importing SHARE Multiple Imputation datasets (Waves 6-8)...")
files_gv_imp <- fs::dir_ls(path = data_dir, regexp = "sharew.*_gv_imputations\\.dta$")

df_imputations <- map_dfr(files_gv_imp, function(f) {
  w <- as.numeric(str_extract(f, "(?<=sharew)\\d+"))
  if (!is.na(w) && w %in% 6:8) {
    read_dta(f) %>% 
      select(mergeid, implicat, thinc2, hnetw, isced, age, gender) %>% 
      mutate(wave = w)
  } else { tibble() }
}) %>% filter(implicat >= 1 & implicat <= 5)

extract_module_var <- function(path, file_pattern, vars_to_keep) {
  files <- fs::dir_ls(path, regexp = file_pattern)
  map_dfr(files, function(f) {
    w <- as.numeric(str_extract(basename(f), "(?<=sharew)\\d+"))
    if (!is.na(w) && w %in% 6:8) {
      read_dta(f) %>% select(mergeid, any_of(vars_to_keep)) %>% mutate(wave = w)
    } else { tibble() }
  })
}

df_iv <- extract_module_var(data_dir, "sharew.*_iv\\.dta$", c("iv009_")) 
df_dn <- extract_module_var(data_dir, "sharew.*_dn\\.dta$", c("dn014_"))           
df_hh <- extract_module_var(data_dir, "sharew.*_cv_r\\.dta$", c("hhsize"))

df_context_clean <- df_iv %>%
  full_join(df_dn, by = c("mergeid", "wave")) %>% 
  full_join(df_hh, by = c("mergeid", "wave")) %>%
  mutate(
    across(c(iv009_, dn014_, hhsize), ~ ifelse(. < 0, NA, .)),    
    area_clean = iv009_, 
    partnerinhh = if_else(dn014_ == 1, 1, 0)
  ) %>%
  inner_join(select(df_eol, mergeid, wave_death), by = "mergeid") %>%
  filter(wave < wave_death) %>% 
  group_by(mergeid) %>% 
  arrange(wave) %>% 
  slice_tail(n = 1) %>% 
  ungroup() %>%
  select(mergeid, area_clean, partnerinhh, hhsize)

# ------------------------------------------------------------------------------
# 4. DATA INTEGRATION AND VARIABLE DEFINITION
# ------------------------------------------------------------------------------
df_country_map <- tibble(
  country = c(11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 23, 25, 28, 29, 31, 32, 33, 34, 35, 47, 48, 51, 53, 55, 57, 59, 61, 63),
  country_name = c("Austria", "Germany", "Sweden", "Netherlands", "Spain", "Italy", "France", "Denmark", "Greece", "Switzerland", "Belgium", "Israel", "Czech Republic", "Poland", "Luxembourg", "Hungary", "Portugal", "Slovenia", "Estonia", "Croatia", "Lithuania", "Bulgaria", "Cyprus", "Finland", "Latvia", "Malta", "Romania", "Slovakia")
)

# Extract terminal observations for longitudinal variables
last_wave_imp <- df_imputations %>%
  inner_join(select(df_eol, mergeid, wave_death), by = "mergeid") %>%
  filter(wave < wave_death) %>% 
  group_by(mergeid) %>% 
  summarise(max_wave = max(wave), .groups = 'drop')

df_analysis <- df_eol %>%
  left_join(df_health_clean, by = "mergeid") %>%
  left_join(df_context_clean, by = "mergeid") %>%
  left_join(df_country_map, by = "country") %>%
  left_join(
    df_imputations %>% inner_join(last_wave_imp, by = c("mergeid", "wave" = "max_wave")),
    by = "mergeid"
  ) %>%
  filter(!is.na(implicat)) %>%
  group_by(country) %>% 
  mutate(income_tertile = ntile(thinc2, 3), wealth_tertile = ntile(hnetw, 3)) %>%
  ungroup() %>%
  mutate(
    age = as.numeric(age),
    female = factor(if_else(gender == 2, "Female", "Male"), levels = c("Male", "Female")),
    wave_death_factor = factor(wave_death),
    country_lab = factor(country_name), 
    has_partner = factor(if_else(partnerinhh == 1, "Yes", "No")),
    education = factor(case_when(
      isced <= 2 ~ "Low", isced <= 4 ~ "Medium", isced >= 5 ~ "High"
    ), levels = c("Low", "Medium", "High")),
    income_group = factor(case_when(
      income_tertile == 1 ~ "Low", income_tertile == 2 ~ "Medium", income_tertile == 3 ~ "High"
    ), levels = c("Low", "Medium", "High")),
    wealth_group = factor(case_when(
      wealth_tertile == 1 ~ "Low", wealth_tertile == 2 ~ "Medium", wealth_tertile == 3 ~ "High"
    ), levels = c("Low", "Medium", "High")),
    living_area = factor(case_when(
      area_clean %in% 1:2 ~ "Urban/City", 
      area_clean %in% 3:4 ~ "Town", 
      area_clean == 5 ~ "Rural", 
      is.na(area_clean) ~ "Missing"
    ), levels = c("Urban/City", "Town", "Rural", "Missing")),
    symptom_dummy = factor(symptom_dummy, levels = c(0, 1), labels = c("No", "Yes")),
    disease_trajectory = factor(cod_trajectory, levels = c("1. Cancer", "2. Organ Failure")),
    
    # Exclude stroke from Organ Failure (R2 Minor 3)
    disease_trajectory_no_stroke = factor(case_when(
      raw_cod == 1 ~ "1. Cancer",
      raw_cod %in% c(2, 4, 5) ~ "2. Organ Failure",
      TRUE ~ NA_character_
    ), levels = c("1. Cancer", "2. Organ Failure")),
    
    # Alternative trajectory based on lifetime PH diagnoses (Sensitivity Analysis)
    disease_trajectory_sens = factor(case_when(
      has_cancer == 1 ~ "1. Cancer",
      has_heart_stroke_lung == 1 ~ "2. Organ Failure",
      TRUE ~ NA_character_
    ), levels = c("1. Cancer", "2. Organ Failure")),
    palliative_access = factor(palliative_access, levels = c(0, 1), labels = c("No Access", "Access")),
    welfare_group = factor(case_when(
      country %in% c(13, 18, 55, 14) ~ "Nordic", 
      country %in% c(11, 12, 17, 20, 23, 31, 25) ~ "Continental", 
      country %in% c(15, 16, 19, 33, 53, 59) ~ "Southern", 
      country %in% c(28, 29, 34, 35, 47, 48, 32, 51, 57, 61, 63) ~ "Eastern",
      TRUE ~ NA_character_ 
    ), levels = c("Nordic", "Continental", "Southern", "Eastern"))
  ) %>%
  filter(country != 25) # Exclude Israel

message("Final Analytic Sample (implicat 1): ", nrow(filter(df_analysis, implicat == 1)))

# ------------------------------------------------------------------------------
# 5. DESCRIPTIVE STATISTICS
# ------------------------------------------------------------------------------
table1 <- df_analysis %>%
  filter(implicat == 1) %>%
  select(palliative_access, welfare_group, hhsize, living_area, wealth_group, 
         age, female, education, disease_trajectory, adl_eol, symptom_dummy) %>%
  mutate(across(where(is.factor), droplevels)) %>% 
  tbl_summary(
    by = palliative_access,
    type = list(age ~ "continuous", hhsize ~ "continuous"),
    statistic = list(all_continuous() ~ "{mean} ({sd})", all_categorical() ~ "{n} ({p}%)"),
    digits = all_continuous() ~ 1,
    missing = "no" 
  ) %>%
  add_overall() %>% 
  add_p() %>% 
  bold_labels()

table1 %>%
  as_gt() %>%
  gtsave(here("Revision", "Table1.docx"))

# ------------------------------------------------------------------------------
# 6. HYBRID MULTIPLE IMPUTATION STRATEGY
# ------------------------------------------------------------------------------
vars_for_model <- c("mergeid", "implicat", "palliative_access", "education", 
                    "living_area", "adl_eol", "symptom_dummy", "hhsize", "wealth_group",
                    "age", "female", "wave_death_factor", "disease_trajectory", 
                    "disease_trajectory_no_stroke", "disease_trajectory_sens", 
                    "welfare_group", "country_lab" ) 

data_base <- df_analysis %>%
  select(all_of(vars_for_model)) %>% 
  filter(!is.na(palliative_access)) %>%
  mutate(across(where(is.character), as.factor), implicat = as.numeric(implicat))

valid_ids <- data_base %>% count(mergeid) %>% filter(n == 5) %>% pull(mergeid)
df_clean <- data_base %>% filter(mergeid %in% valid_ids) %>% arrange(implicat, mergeid) 

imp_list_raw <- split(df_clean, df_clean$implicat)

imp_list_filled <- lapply(imp_list_raw, function(d_sub) {
  dummy_run <- mice(d_sub, maxit = 0, printFlag = FALSE)
  pred <- dummy_run$predictorMatrix
  meth <- dummy_run$method
  
  pred[, c("mergeid", "implicat")] <- 0
  pred[c("mergeid", "implicat"), ] <- 0
  
  meth["adl_eol"] <- "pmm"
  meth["symptom_dummy"] <- "pmm"
  
  imp_single <- mice(d_sub, m = 1, maxit = 5, method = meth, predictorMatrix = pred, printFlag = FALSE, seed = 123)
  complete(imp_single)
})

df_imp0 <- imp_list_raw[[1]] %>% mutate(.imp = 0) %>% select(-implicat) 
df_filled_list <- lapply(seq_along(imp_list_filled), function(i) {
  imp_list_filled[[i]] %>% mutate(.imp = i) %>% select(-implicat)
})

data_long_final <- bind_rows(df_imp0, bind_rows(df_filled_list)) %>%
  arrange(.imp, mergeid) %>% 
  group_by(.imp) %>% 
  mutate(.id = row_number()) %>% 
  ungroup() %>%
  select(.imp, .id, everything()) %>% 
  as.data.frame()              

imp_data <- as.mids(data_long_final, .imp = ".imp", .id = ".id")

# ------------------------------------------------------------------------------
# 7. POOLED MULTILEVEL LOGISTIC REGRESSION MODELS (GLMM)
# ------------------------------------------------------------------------------
glmer_opts <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# Model 1: Null Model
fit_m1_imp <- with(imp_data, glmer(palliative_access ~ 1 + (1 | country_lab), family = binomial, control = glmer_opts))

# Model 2: Social & Demographic Factors
fit_m2_imp <- with(imp_data, glmer(palliative_access ~ I(age/10) + female + hhsize + education + wealth_group + living_area + wave_death_factor + (1 | country_lab), family = binomial, control = glmer_opts))

# Model 3: Clinical Need Factors Included
fit_m3_imp <- with(imp_data, glmer(palliative_access ~ disease_trajectory + adl_eol + symptom_dummy + I(age/10) + female + hhsize + education + wealth_group + living_area + wave_death_factor + (1 | country_lab), family = binomial, control = glmer_opts))

# Model 4: Fully Adjusted Model (Inclusion of Macro Context)
fit_m4_imp <- with(imp_data, glmer(palliative_access ~ welfare_group + disease_trajectory + adl_eol + symptom_dummy + I(age/10) + female + hhsize + education + wealth_group + living_area + wave_death_factor + (1 | country_lab), family = binomial, control = glmer_opts))

# Sensitivity: Trajectory from lifetime diagnoses
fit_sens_imp <- with(imp_data, glmer(palliative_access ~ disease_trajectory_sens + adl_eol + symptom_dummy + welfare_group + I(age/10) + female + hhsize + education + wealth_group + living_area + wave_death_factor + (1 | country_lab), family = binomial, control = glmer_opts))

# Interaction Analysis
fit_interact_imp <- with(imp_data, glmer(palliative_access ~ disease_trajectory * symptom_dummy + adl_eol + welfare_group + I(age/10) + female + hhsize + education + wealth_group + living_area + wave_death_factor + (1 | country_lab), family = binomial, control = glmer_opts))

# Sensitivity: Excluding Wave 9 (Covid-19 period, R2 Minor 1)
imp_data_no_covid <- as.mids(subset(data_long_final, wave_death_factor != "9"), .imp = ".imp", .id = ".id")
fit_m4_no_covid <- with(imp_data_no_covid, glmer(palliative_access ~ welfare_group + disease_trajectory + adl_eol + symptom_dummy + I(age/10) + female + hhsize + education + wealth_group + living_area + (1 | country_lab), family = binomial, control = glmer_opts))

# Sensitivity: Excluding Stroke from Organ Failure (R2 Minor 3)
fit_m4_no_stroke <- with(imp_data, glmer(palliative_access ~ welfare_group + disease_trajectory_no_stroke + adl_eol + symptom_dummy + I(age/10) + female + hhsize + education + wealth_group + living_area + wave_death_factor + (1 | country_lab), family = binomial, control = glmer_opts))


# ------------------------------------------------------------------------------
# 7.1. FORMAL TEST FOR WELFARE REGIMES (R2, Major 2)
# ------------------------------------------------------------------------------
message("Performing D1 Likelihood Ratio Test for Welfare Regimes...")

# Fallback to native mice::D1() if mitml encounters structural issues
lrt_welfare <- tryCatch({
  mitml::testModels(fit_m4_imp$analyses, fit_m3_imp$analyses, method = "D1")
}, error = function(e) {
  mice::D1(fit_m4_imp, fit_m3_imp)
})

capture.output(print(lrt_welfare), file = here("Revision", "LRT_Welfare_Regimes_D1.txt"))


# ------------------------------------------------------------------------------
# 7.2. EXPLORATORY ANALYSIS: MISSING AREA OF RESIDENCE (R2, Major 4)
# ------------------------------------------------------------------------------
missing_area_dist <- df_analysis %>%
  filter(implicat == 1) %>%
  group_by(country_lab) %>%
  summarise(
    total = n(),
    missing_area = sum(living_area == "Missing", na.rm = TRUE),
    prop_missing = missing_area / total
  ) %>%
  arrange(desc(prop_missing))

write_csv(missing_area_dist, here("Revision", "Missing_Area_by_Country.csv"))


# ------------------------------------------------------------------------------
# 8. STRATIFIED ANALYSIS BY AGE GROUP (<65 vs >=65)
# ------------------------------------------------------------------------------
imp_data_under65 <- as.mids(subset(data_long_final, age < 65), .imp = ".imp", .id = ".id")
imp_data_over65  <- as.mids(subset(data_long_final, age >= 65), .imp = ".imp", .id = ".id")

# Computed via standard GLM due to cluster variance collapsing in smaller strata
fit_sub_under65 <- with(imp_data_under65, glm(palliative_access ~ disease_trajectory + adl_eol + symptom_dummy + welfare_group + I(age/10) + female + hhsize + education + wealth_group + living_area + wave_death_factor, family = binomial))

fit_sub_over65 <- with(imp_data_over65, glmer(palliative_access ~ disease_trajectory + adl_eol + symptom_dummy + welfare_group + I(age/10) + female + hhsize + education + wealth_group + living_area + wave_death_factor + (1 | country_lab), family = binomial, control = glmer_opts))


# ------------------------------------------------------------------------------
# 9. EXTRACTING RANDOM EFFECTS (BLUPs)
# ------------------------------------------------------------------------------
m4_base <- glmer(
  palliative_access ~ welfare_group + disease_trajectory + adl_eol + symptom_dummy + 
    I(age/10) + female + hhsize + education + wealth_group + living_area + wave_death_factor + 
    (1 | country_lab), 
  data = complete(imp_data, 1), family = binomial, control = glmer_opts
)

re_country <- ranef(m4_base)$country_lab %>% rownames_to_column("country")
write_csv(re_country, here("Revision", "Appendix_Country_Random_Effects.csv"))


# ------------------------------------------------------------------------------
# 10. AVERAGE MARGINAL EFFECTS (AME)
# ------------------------------------------------------------------------------
ames_m4 <- avg_slopes(
  m4_base, 
  variables = c("disease_trajectory", "symptom_dummy", "welfare_group", "wealth_group"),
  re.form = NA
)
write_csv(as.data.frame(ames_m4), here("Revision", "Average_Marginal_Effects_Table.csv"))


# ------------------------------------------------------------------------------
# 11. EXPORTING REGRESSION TABLES AND VARIANCE COMPONENTS
# ------------------------------------------------------------------------------
# Extract country-level random variance (tau^2) and average across imputations
get_pooled_tau2 <- function(pooled_model) {
  tau2_vals <- sapply(pooled_model$analyses, function(x) as.data.frame(VarCorr(x))[1, "vcov"])
  sprintf("%.3f", mean(tau2_vals)) 
}

tau2_m1 <- get_pooled_tau2(fit_m1_imp)
tau2_m2 <- get_pooled_tau2(fit_m2_imp)
tau2_m3 <- get_pooled_tau2(fit_m3_imp)
tau2_m4 <- get_pooled_tau2(fit_m4_imp)

var_labels <- list(
  palliative_access = "Access to Palliative Care",
  welfare_group     = "Welfare Regime",
  living_area       = "Living Area",
  "I(age/10)"       = "Age (per 10-year increase)",
  female            = "Gender: Female",
  education         = "Education Level",
  wealth_group      = "Household Wealth",
  hhsize            = "Household Size",
  adl_eol           = "EoL Difficulties in ADL",
  symptom_dummy     = "Symptom at EoL",
  disease_trajectory= "Cause of death",
  disease_trajectory_no_stroke = "Cause of death (No Stroke)",
  disease_trajectory_sens = "Cause of death (from PH)"
)

prepare_model_table <- function(model) {
  tbl_regression(model, exponentiate = TRUE, label = var_labels) %>%
    bold_labels() %>% 
    modify_header(estimate = "**OR (95% CI)**")
}

table_final_stepwise <- tbl_merge(
  tbls = list(prepare_model_table(fit_m2_imp), prepare_model_table(fit_m3_imp), prepare_model_table(fit_m4_imp)),
  tab_spanner = c("**Model 2 (Social)**", "**Model 3 (+ Clinical)**", "**Model 4 (+ Macro)**")
) %>% bold_labels() 

table_final_stepwise %>% 
  as_gt() %>% 
  gt::tab_source_note(
    source_note = sprintf(
      "Country-level Variance (\u03c4\u00b2): Model 1 (Null) = %s; Model 2 = %s; Model 3 = %s; Model 4 = %s. Note: ICC comparisons across nested logistic models are omitted due to latent scale rescaling artifacts.", 
      tau2_m1, tau2_m2, tau2_m3, tau2_m4
    )
  ) %>%
  gtsave(here("Revision", "Table2_Stepwise.docx"))

tbl_merge(
  tbls = list(prepare_model_table(fit_sub_under65), prepare_model_table(fit_sub_over65)), 
  tab_spanner = c("**Age < 65**", "**Age >= 65**")
) %>% bold_labels() %>% as_gt() %>% gtsave(here("Revision", "TableS3_AgeSubgroups.docx"))

prepare_model_table(fit_sens_imp) %>% as_gt() %>% gtsave(here("Revision", "TableS1_Sensitivity.docx"))
prepare_model_table(fit_interact_imp) %>% as_gt() %>% gtsave(here("Revision", "TableS2_Interaction.docx"))

tbl_merge(
  list(prepare_model_table(fit_m4_no_covid), prepare_model_table(fit_m4_no_stroke)), 
  tab_spanner = c("**No Wave 9 (Covid)**", "**No Stroke**")
) %>% as_gt() %>% gtsave(here("Revision", "TableS_Reviewer_Sensitivities.docx"))


# ------------------------------------------------------------------------------
# 12. VISUALIZATION OF REGRESSION RESULTS
# ------------------------------------------------------------------------------
df_plot <- complete(imp_data, 1)
df_plot$living_area <- factor(df_plot$living_area, levels = c("Urban/City", "Town", "Rural", "Missing"))

# --- FIGURE 1: Forest Plot ---
my_labels <- c(
  "femaleFemale" = "Gender: F (ref: M)",
  "I(age/10)" = "Age (per 10-year increase)",
  "living_areaRural" = "Area: Rural (ref: Urban)",
  "living_areaTown" = "Area: Town (ref: Urban)",
  "living_areaMissing" = "Area: Missing (ref: Urban)",
  "educationMedium" = "Education: Medium (ref: Low)",
  "educationHigh" = "Education: High (ref: Low)",
  "wealth_groupMedium" = "Wealth: Medium (ref: Low)",
  "wealth_groupHigh" = "Wealth: High (ref: Low)",
  "symptom_dummyYes" = "Symptom Burden (EoL): Yes (ref:No)",
  "hhsize" = "Household Size",
  "adl_eol1" = "Difficulties in ADL (EoL): Yes (ref: No)",
  "disease_trajectory2. Organ Failure" = "Cause of Death: Organ Failure (ref: Cancer)",
  "welfare_groupContinental" = "Welfare Group: Continental (ref: Nordic)",
  "welfare_groupSouthern" = "Welfare Group: Southern (ref: Nordic)",
  "welfare_groupEastern" = "Welfare Group: Eastern (ref: Nordic)"
)

df_res <- broom.mixed::tidy(m4_base, conf.int = TRUE, exponentiate = TRUE, effects = "fixed") %>% 
  filter(!term %in% c("(Intercept)", "wave_death_factor8", "wave_death_factor9")) %>%
  mutate(
    sig_color = case_when(
      p.value < 0.05 & estimate > 1 ~ "Positive Effect (p<0.05)",
      p.value < 0.05 & estimate < 1 ~ "Negative Effect (p<0.05)",
      TRUE ~ "Not Significant"
    )
  )

desired_order <- rev(c(
  "disease_trajectory2. Organ Failure", "symptom_dummyYes", "adl_eol1",
  "welfare_groupContinental", "welfare_groupSouthern", "welfare_groupEastern",
  "educationMedium", "educationHigh", "wealth_groupMedium", "wealth_groupHigh",
  "living_areaTown", "living_areaRural", "living_areaMissing", 
  "I(age/10)", "femaleFemale", "hhsize"
))

df_res$term <- factor(df_res$term, levels = desired_order)

p1_final <- ggplot(df_res, aes(x = estimate, y = term, color = sig_color)) +
  geom_vline(xintercept = 1, linetype = "solid", color = "black") +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high), size = 0.5, linewidth = 1) +
  scale_y_discrete(labels = function(x) my_labels[x]) +
  scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8)) + 
  theme_minimal(base_size = 14) +
  scale_color_manual(
    name = "Significance", 
    values = c("Negative Effect (p<0.05)" = "#D55E00", # Colorblind-friendly red/orange
               "Positive Effect (p<0.05)" = "#0072B2", 
               "Not Significant" = "grey50")
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(color = "black")
  ) +
  labs(y = "", x = "Odds Ratio (Log Scale)")

ggsave(here("Revision", "Figure1_Revised.png"), plot = p1_final, width = 10, height = 8)

# --- FIGURE 2: Caterpillar Plot (Random Effects) ---
p2 <- plot_model(m4_base, type = "re", sort.est = TRUE, grid = FALSE, title = "") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") + 
  theme_sjplot(base_size = 12)
ggsave(here("Revision", "Figure2.png"), plot = p2, width = 8, height = 6)

# --- FIGURE S1: Interaction Probabilities ---
m_interact_viz <- glmer(
  palliative_access ~ disease_trajectory * symptom_dummy + adl_eol + welfare_group + 
    education + wealth_group + living_area + I(age/10) + female + hhsize + wave_death_factor + 
    (1 | country_lab), data = df_plot, family = binomial, control = glmer_opts
)

p3 <- plot_model(
  m_interact_viz, 
  type = "pred", 
  terms = c("disease_trajectory", "symptom_dummy"),
  title = "", 
  axis.title = c("Cause of Death", "Probability of Access"),
  bias_correction = TRUE
) + 
  theme_minimal(base_size = 14) +
  labs(color = "Symptom Burden", fill = "Symptom Burden")

ggsave(here("Revision", "FigureS1.png"), plot = p3, width = 8, height = 6)