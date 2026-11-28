# ------------------------------------------------------------------------------
# Script to create cleaned EFGH dataset
# ------------------------------------------------------------------------------

library(tidyverse)
library(here)
library(lubridate)

here::i_am("code/prep_data/prep_efgh.R")

#############################DEFINING TREATMENT#################################

#--- WHO-recommended antibiotics
  # Step 1. Load data, filter for receipt of any WHO-recommended antibiotics
  treat_context <- readRDS(here::here("data/raw_data/all_abx.rds")) %>%
    select(pid, treatment, drug) %>%
    filter(drug=="azithromycin" | drug=="ciprofloxacin" |
             drug=="ceftriaxone" | drug=="pivmecillinam")
  
  # Step 2. Categorize highest level of treatment assigned
  treat_context <- treat_context %>%
    mutate(treatment_type = case_when(
      treatment == "Administered" ~ 1,
      treatment == "Prescribed" ~ 2,
      treatment == "Light Contact" ~ 3,
      treatment == "Received pre-enrollment" ~ 4)) %>%
    group_by(pid) %>%
    mutate(highest_treatment = min(treatment_type)) %>%
    mutate(highest_treatment = case_when(
      highest_treatment == 1 ~ "Administered",
      highest_treatment == 2 ~ "Prescribed",
      highest_treatment == 3 ~ "Light Contact",
      highest_treatment == 4 ~ "Received pre-enrollment"
    )) %>%
    ungroup()
  
  treat_context <- treat_context %>%
    group_by(pid) %>%
    dplyr::slice(1) %>%   # Keep first row in each group
    ungroup() %>%
    select(pid, highest_treatment)
  
  # Step 3. Assign treatment variables
  treat_who <- treat_context %>%
    mutate(
      treat_any = case_when(
        highest_treatment == "Administered" ~ 1,
        highest_treatment == "Prescribed" ~ 1,
        highest_treatment == "Light Contact" ~ 1,
        highest_treatment == "Received pre-enrollment" ~ 99
      ),
      treat_limited = case_when(
        highest_treatment == "Administered" ~ 1,
        highest_treatment == "Prescribed" ~ 1,
        highest_treatment == "Light Contact" ~ 99,
        highest_treatment == "Received pre-enrollment" ~ 99
      )
    )
  
#--- Az treatment
  #Step 1. Treatment Context for az
  treat_context_az <- readRDS(here::here("data/raw_data/all_abx.rds")) %>%
      select(pid, treatment, drug) %>%
      filter(drug=="azithromycin")
  
  # Step 2. Categorize highest level of treatment assigned
  treat_context_az <- treat_context_az %>%
    mutate(treatment_type_az = case_when(
      treatment == "Administered" ~ 1,
      treatment == "Prescribed" ~ 2,
      treatment == "Light Contact" ~ 3,
      treatment == "Received pre-enrollment" ~ 4)) %>%
    group_by(pid) %>%
    mutate(highest_treatment_az = min(treatment_type_az)) %>%
    mutate(highest_treatment_az = case_when(
      highest_treatment_az == 1 ~ "Administered",
      highest_treatment_az == 2 ~ "Prescribed",
      highest_treatment_az == 3 ~ "Light Contact",
      highest_treatment_az == 4 ~ "Received pre-enrollment"
    )) %>%
    ungroup()
  
  treat_context_az <- treat_context_az %>%
    group_by(pid) %>%
    dplyr::slice(1) %>%   # Keep first row in each group
    ungroup() %>%
    select(pid, highest_treatment_az)
  
  # Step 3. Assign az treatment
  treat_az <- treat_context_az %>%
    mutate(
      treat_any_az = case_when(
        highest_treatment_az == "Administered" ~ 1,
        highest_treatment_az == "Prescribed" ~ 1,
        highest_treatment_az == "Light Contact" ~ 1,
        highest_treatment_az == "Received pre-enrollment" ~ 99
      ),
      treat_limited_az = case_when(
        highest_treatment_az == "Administered" ~ 1,
        highest_treatment_az == "Prescribed" ~ 1,
        highest_treatment_az == "Light Contact" ~ 99,
        highest_treatment_az == "Received pre-enrollment" ~ 99
      )
    )

#--- Ciprofloxacin treatment

  #Step 1. Treatment Context for cipro
  treat_context_cipro <- readRDS(here::here("data/raw_data/all_abx.rds")) %>%
    select(pid, treatment, drug) %>%
    filter(drug=="ciprofloxacin")

  # Step 2. Categorize highest level of treatment assigned
  treat_context_cipro <- treat_context_cipro %>%
    mutate(treatment_type_cipro = case_when(
      treatment == "Administered" ~ 1,
      treatment == "Prescribed" ~ 2,
      treatment == "Light Contact" ~ 3,
      treatment == "Received pre-enrollment" ~ 4)) %>%
    group_by(pid) %>%
    mutate(highest_treatment_cipro = min(treatment_type_cipro)) %>%
    mutate(highest_treatment_cipro = case_when(
      highest_treatment_cipro == 1 ~ "Administered",
      highest_treatment_cipro == 2 ~ "Prescribed",
      highest_treatment_cipro == 3 ~ "Light Contact",
      highest_treatment_cipro == 4 ~ "Received pre-enrollment"
    )) %>%
    ungroup()
  
  treat_context_cipro <- treat_context_cipro %>%
    group_by(pid) %>%
    dplyr::slice(1) %>%   # Keep first row in each group
    ungroup() %>%
    select(pid, highest_treatment_cipro)

  #Step 3. Assign cipro treatment
  treat_cipro <- treat_context_cipro %>%
    mutate(
      treat_any_cipro = case_when(
        highest_treatment_cipro == "Administered" ~ 1,
        highest_treatment_cipro == "Prescribed" ~ 1,
        highest_treatment_cipro == "Light Contact" ~ 1,
        highest_treatment_cipro == "Received pre-enrollment" ~ 99
      ),
      treat_limited_cipro = case_when(
        highest_treatment_cipro == "Administered" ~ 1,
        highest_treatment_cipro == "Prescribed" ~ 1,
        highest_treatment_cipro == "Light Contact" ~ 99,
        highest_treatment_cipro == "Received pre-enrollment" ~ 99
      )
    )
  
#--- Ceftriaxone treatment
  #Step 1. Treatment Context for ceftriaxone
  treat_context_cef <- readRDS(here::here("data/raw_data/all_abx.rds")) %>%
    select(pid, treatment, drug) %>%
    filter(drug=="ceftriaxone")
  
  # Step 2. Categorize highest level of treatment assigned
  treat_context_cef <- treat_context_cef %>%
    mutate(treatment_type_cef = case_when(
      treatment == "Administered" ~ 1,
      treatment == "Prescribed" ~ 2,
      treatment == "Light Contact" ~ 3,
      treatment == "Received pre-enrollment" ~ 4)) %>%
    group_by(pid) %>%
    mutate(highest_treatment_cef = min(treatment_type_cef)) %>%
    mutate(highest_treatment_cef = case_when(
      highest_treatment_cef == 1 ~ "Administered",
      highest_treatment_cef == 2 ~ "Prescribed",
      highest_treatment_cef == 3 ~ "Light Contact",
      highest_treatment_cef == 4 ~ "Received pre-enrollment"
    )) %>%
    ungroup()
  
  treat_context_cef <- treat_context_cef %>%
    group_by(pid) %>%
    dplyr::slice(1) %>%   # Keep first row in each group
    ungroup() %>%
    select(pid, highest_treatment_cef)
  
  #Step 3. Assign cef treatment
  treat_cef <- treat_context_cef %>%
    mutate(
      treat_any_cef = case_when(
        highest_treatment_cef == "Administered" ~ 1,
        highest_treatment_cef == "Prescribed" ~ 1,
        highest_treatment_cef == "Light Contact" ~ 1,
        highest_treatment_cef == "Received pre-enrollment" ~ 99
      ),
      treat_limited_cef = case_when(
        highest_treatment_cef == "Administered" ~ 1,
        highest_treatment_cef == "Prescribed" ~ 1,
        highest_treatment_cef == "Light Contact" ~ 99,
        highest_treatment_cef == "Received pre-enrollment" ~ 99
      )
    )

  
#--- Piv treatment (for counts only)
  #Step 1. Treatment Context for pivmecillinam
  treat_context_piv <- readRDS(here::here("data/raw_data/all_abx.rds")) %>%
    select(pid, treatment, drug) %>%
    filter(drug=="pivmecillinam")
  
  # Step 2. Categorize highest level of treatment assigned
  treat_context_piv <- treat_context_piv %>%
    mutate(treatment_type_piv = case_when(
      treatment == "Administered" ~ 1,
      treatment == "Prescribed" ~ 2,
      treatment == "Light Contact" ~ 3,
      treatment == "Received pre-enrollment" ~ 4)) %>%
    group_by(pid) %>%
    mutate(highest_treatment_piv = min(treatment_type_piv)) %>%
    mutate(highest_treatment_piv = case_when(
      highest_treatment_piv == 1 ~ "Administered",
      highest_treatment_piv == 2 ~ "Prescribed",
      highest_treatment_piv == 3 ~ "Light Contact",
      highest_treatment_piv == 4 ~ "Received pre-enrollment"
    )) %>%
    ungroup()
  
  treat_context_piv <- treat_context_piv %>%
    group_by(pid) %>%
    dplyr::slice(1) %>%   # Keep first row in each group
    ungroup() %>%
    select(pid, highest_treatment_piv)
  
  #Step 3. Assign piv treatment
  treat_piv <- treat_context_piv %>%
    mutate(
      treat_any_piv = case_when(
        highest_treatment_piv == "Administered" ~ 1,
        highest_treatment_piv == "Prescribed" ~ 1,
        highest_treatment_piv == "Light Contact" ~ 1,
        highest_treatment_piv == "Received pre-enrollment" ~ 99
      ),
      treat_limited_piv = case_when(
        highest_treatment_piv == "Administered" ~ 1,
        highest_treatment_piv == "Prescribed" ~ 1,
        highest_treatment_piv == "Light Contact" ~ 99,
        highest_treatment_piv == "Received pre-enrollment" ~ 99
      )
    )
  
#--- Combine treatment datasets
  # Combine with full pid to account for NAs
  DCS_enrollment <- readRDS(here::here("data/raw_data/DCS_04_enrollment.rds")) %>%
    select(pid, enroll_diar_blood, enroll_site)

  df_treatment <- list(DCS_enrollment, treat_who, treat_az, treat_cipro, treat_cef, treat_piv)

  treat <- Reduce(function(x,y) merge(x, y, by = "pid", all =TRUE), df_treatment) %>%
    select(pid, enroll_diar_blood, enroll_site, treat_any, treat_limited, treat_any_az, treat_limited_az,
           treat_any_cipro, treat_limited_cipro, treat_any_cef, treat_limited_cef, treat_any_piv, treat_limited_piv)

  # Clean NAs
  treatment_final <- treat %>%
    select(-c(enroll_diar_blood, enroll_site)) %>%
    
    # Primary treatment assignment
    mutate(treat_any = ifelse(is.na(treat_any)==TRUE, 0, treat_any),
           treat_limited = ifelse(is.na(treat_limited)==TRUE, 0, treat_limited)) %>%

    mutate(treat_any_az =    ifelse(treat_any==0, 0, treat_any_az),
           treat_any_cipro = ifelse(treat_any==0, 0, treat_any_cipro),
           treat_any_cef =   ifelse(treat_any==0, 0, treat_any_cef),
           treat_any_piv =   ifelse(treat_any==0, 0, treat_any_piv)) %>%
    
    mutate(treat_limited_az =    ifelse(treat_limited==0, 0, treat_limited_az),
           treat_limited_cipro = ifelse(treat_limited==0, 0, treat_limited_cipro),
           treat_limited_cef =   ifelse(treat_limited==0, 0, treat_limited_cef),
           treat_limited_piv =   ifelse(treat_limited==0, 0, treat_limited_piv)) %>%
    
    # Excludes people with pre-enrollment antibiotics
    mutate(treat_any_az =    ifelse(treat_any==99, NA, treat_any_az),
           treat_any_cipro = ifelse(treat_any==99, NA, treat_any_cipro),
           treat_any_cef =   ifelse(treat_any==99, NA, treat_any_cef),
           treat_any_piv =   ifelse(treat_any==99, NA, treat_any_piv)) %>%
    
    # Excludes people with pre-enrollment or light contact antibiotics
    mutate(treat_limited_az =    ifelse(treat_limited==99, NA, treat_limited_az),
           treat_limited_cipro = ifelse(treat_limited==99, NA, treat_limited_cipro),
           treat_limited_cef =   ifelse(treat_limited==99, NA, treat_limited_cef),
           treat_limited_piv =   ifelse(treat_limited==99, NA, treat_limited_piv)) %>%
    
    # Excludes people with other WHO-rec abx
    mutate(treat_any_az =    ifelse(treat_any==1 & treat_any_az==99, NA, treat_any_az),
           treat_any_cipro = ifelse(treat_any==1 & treat_any_cipro==99, NA, treat_any_cipro),
           treat_any_cef =   ifelse(treat_any==1 & treat_any_cef==99, NA, treat_any_cef),
           treat_any_piv =   ifelse(treat_any==1 & treat_any_piv==99, NA, treat_any_piv)) %>%
    
    # Excludes people with other WHO-rec abx
    mutate(treat_limited_az =    ifelse(treat_limited==1 & treat_limited_az==99, NA, treat_limited_az),
           treat_limited_cipro = ifelse(treat_limited==1 & treat_limited_cipro==99, NA, treat_limited_cipro),
           treat_limited_cef =   ifelse(treat_limited==1 & treat_limited_cef==99, NA, treat_limited_cef),
           treat_limited_piv =   ifelse(treat_limited==1 & treat_limited_piv==99, NA, treat_limited_piv)) %>%
    
    mutate(treat_any = ifelse(treat_any==99, NA, treat_any),
           treat_limited = ifelse(treat_limited==99, NA, treat_limited))

#--- Match data types to ABCD
treatment_final$treat_any <- as.integer(treatment_final$treat_any)
treatment_final$treat_limited <- as.integer(treatment_final$treat_limited)
treatment_final$treat_any_az <- as.integer(treatment_final$treat_any_az)
treatment_final$treat_limited_az <- as.integer(treatment_final$treat_limited_az)
treatment_final$treat_any_cipro <- as.integer(treatment_final$treat_any_cipro)
treatment_final$treat_limited_cipro <- as.integer(treatment_final$treat_limited_cipro)
treatment_final$treat_any_cef <- as.integer(treatment_final$treat_any_cef)
treatment_final$treat_limited_cef <- as.integer(treatment_final$treat_limited_cef)
treatment_final$treat_any_piv <- as.integer(treatment_final$treat_any_piv)
treatment_final$treat_limited_piv <- as.integer(treatment_final$treat_limited_piv)

############################DEFINING COVARIATES#################################

#Load data for covariates
  DCS_enrollment <- readRDS(here::here("data/raw_data/DCS_04_enrollment.rds")) %>%
    select(pid, enroll_site, enroll_date,
           enroll_diar_vom, enroll_cond_dehyd, 
           enroll_diar_blood, enroll_diar_blood_days, enroll_diar_loose_num,
           enroll_diar_vom_days, enroll_diar_vom_num, enroll_diar_fever,
           enroll_diar_fever_days, enroll_cond_comor___1:enroll_cond_comor___18,
           enroll_ai_num_child, enroll_cg_moth_ed)

  DCS_screening <- readRDS(here::here("data/raw_data/DCS_02_screening.rds")) %>%
    select(serial_id, scr_diar_blood)
  
  DCS_anthro <- readRDS(here::here("data/raw_data/DCS_anthro.rds")) %>%
    select(serial_id, pid, enr_muac_before_cm, enr_waz, enr_haz, enr_whz, sex,
           enr_age_months)
  
    DCS_anthro <- DCS_screening %>% inner_join(DCS_anthro, by = "serial_id") %>%
      mutate(fac_id=substr(serial_id,1,2), # recode Bangladesh additional IDs for icddr,b
             fac_id=ifelse(fac_id %in% c(16,17,18,19,81,82,83),14,fac_id))
  
  DCS_wealth <- readRDS(here::here("data/raw_data/DCS_wealth_index.rds")) %>%
    select(pid, final_quintile)
  
  DCS_derived <- readRDS(here::here("data/raw_data/DCS_derived_variables.rds")) %>%
    select(pid, water_drink_level, sanitation_level)
  
  tac <- readRDS(here::here("data/raw_data/tac_processed.rds"))%>%
    select(pid, shigella_sample_type,
           #pathogen_ct - for use in nuisance parameters
           shigella_ct, adenovirus_40_41_ct, aeromonas_ct, astrovirus_ct,
           c_jejuni_coli_ct, cryptosporidium_ct, cyclospora_ct, EAEC_ct,
           e_bieneusi_ct, e_histolytica_ct, tEPEC_ct, aEPEC_ct, ST.ETEC_ct,
           LT.ETEC_ct, giardia_ct, h_pylori_ct, isospora_ct, norovirus_gi_ct,
           norovirus_gii_ct, rotavirus_ct, salmonella_ct, sapovirus_ct,
           v_cholerae_ct,
           #pathogen_detect - for use in nuisance parameters
           shigella_detect, adenovirus_40_41_detect, aeromonas_detect,
           astrovirus_detect, c_jejuni_coli_detect, cryptosporidium_detect,
           cyclospora_detect, EAEC_detect, e_bieneusi_detect, 
           e_histolytica_detect, tEPEC_detect, aEPEC_detect, ST.ETEC_detect,
           LT.ETEC_detect, giardia_detect, h_pylori_detect, isospora_detect,
           norovirus_gi_detect, norovirus_gii_detect, rotavirus_detect,
           salmonella_detect, sapovirus_detect, v_cholerae_detect,
           #pathogen_attributable - for use in etiology rule; bacterial only
           shigella_attributable, aeromonas_attributable,
           c_jejuni_coli_attributable, tEPEC_attributable, ST.ETEC_attributable,
           salmonella_attributable, v_cholerae_attributable)

  
# Combine all relevant variables from datasets
  dfs <- list(DCS_enrollment, DCS_anthro, DCS_wealth, DCS_derived, tac)
  
  covariates <- Reduce(function(x,y) merge(x, y, by = "pid", all =TRUE), dfs)
  

#---Enrollment characteristics
  
  #Defining fac_id as a set of binary variables
  covariates <- covariates %>%
    mutate(
      fac_12 = case_when(fac_id == 12 ~ 1, TRUE ~ 0),
      fac_14 = case_when(fac_id == 14 ~ 1, TRUE ~ 0),
      fac_15 = case_when(fac_id == 15 ~ 1, TRUE ~ 0),
      fac_21 = case_when(fac_id == 21 ~ 1, TRUE ~ 0),
      fac_22 = case_when(fac_id == 22 ~ 1, TRUE ~ 0),
      fac_24 = case_when(fac_id == 24 ~ 1, TRUE ~ 0),
      fac_25 = case_when(fac_id == 25 ~ 1, TRUE ~ 0),
      fac_27 = case_when(fac_id == 27 ~ 1, TRUE ~ 0),
      fac_29 = case_when(fac_id == 29 ~ 1, TRUE ~ 0),
      fac_31 = case_when(fac_id == 31 ~ 1, TRUE ~ 0),
      fac_41 = case_when(fac_id == 41 ~ 1, TRUE ~ 0),
      fac_42 = case_when(fac_id == 42 ~ 1, TRUE ~ 0),
      fac_43 = case_when(fac_id == 43 ~ 1, TRUE ~ 0),
      fac_44 = case_when(fac_id == 44 ~ 1, TRUE ~ 0),
      fac_51 = case_when(fac_id == 51 ~ 1, TRUE ~ 0),
      fac_52 = case_when(fac_id == 52 ~ 1, TRUE ~ 0),
      fac_53 = case_when(fac_id == 53 ~ 1, TRUE ~ 0),
      fac_54 = case_when(fac_id == 54 ~ 1, TRUE ~ 0),
      fac_55 = case_when(fac_id == 55 ~ 1, TRUE ~ 0),
      fac_56 = case_when(fac_id == 56 ~ 1, TRUE ~ 0),
      fac_61 = case_when(fac_id == 61 ~ 1, TRUE ~ 0),
      fac_62 = case_when(fac_id == 62 ~ 1, TRUE ~ 0),
      fac_63 = case_when(fac_id == 63 ~ 1, TRUE ~ 0),
      fac_64 = case_when(fac_id == 64 ~ 1, TRUE ~ 0),
      fac_65 = case_when(fac_id == 65 ~ 1, TRUE ~ 0),
      fac_71 = case_when(fac_id == 71 ~ 1, TRUE ~ 0),
      fac_72 = case_when(fac_id == 72 ~ 1, TRUE ~ 0)
    )
  
  #Calculating month_en
  covariates <- covariates %>%
    mutate(month_en = month(ymd(covariates$enroll_date)))
  
  covariates %>% select(month_en, enroll_date) %>% slice_head(n=50)
  
  #Calculating rotaseason
  covariates <- covariates %>%
    mutate(
      rotaseason1 = case_when(enroll_site == 1 & (month_en %in% 11:12 | month_en %in% 1:2) ~ 1),
      rotaseason2 = case_when(enroll_site == 2 & (month_en %in% 1:3 | month_en %in% 6:9) ~ 1),
      rotaseason3 = case_when(enroll_site == 3 &  month_en %in% 5:10 ~ 1),
      rotaseason4 = case_when(enroll_site == 4 &  month_en %in% 3:6 ~ 1),
      rotaseason5 = case_when(enroll_site == 5 & (month_en %in% 11:12 | month_en %in% 1:3) ~ 1),
      rotaseason6 = case_when(enroll_site == 6 &  month_en %in% 6:9 ~ 1),
      rotaseason7 = case_when(enroll_site == 7 & (month_en %in% 11:12 | month_en %in% 1:5) ~ 1)
    )
  
  table(covariates$rotaseason7, covariates$month_en, useNA="always")
  
  vars <- c("rotaseason1", "rotaseason2", "rotaseason3", "rotaseason4",
            "rotaseason5", "rotaseason6", "rotaseason7")
  
  df <- covariates
  
  df$sum <- apply(df[,vars], 1, sum, na.rm=TRUE)
  table(df$sum)
  
  covariates <- covariates %>%
    mutate(rotaseason = ifelse(rotaseason1 == 1 | rotaseason2 == 1 | rotaseason3 == 1 |
                                 rotaseason4 == 1 | rotaseason5 == 1 | rotaseason6 == 1 |
                                 rotaseason7 == 1, 1, 0),
           rotaseason = as.integer(ifelse(is.na(rotaseason)==TRUE, 0, 1)))
  
  table(covariates$rotaseason, covariates$rotaseason1, useNA="always")
  table(covariates$rotaseason, useNA="always")
  
  # Citations:
  # bangladesh (1) november - february https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5242217/#:~:text=Rotavirus%20was%20detected%20year%2Dround,6%E2%80%9323%20months%20of%20age.
  # kenya (2) january- march and june-september https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6814910/#:~:text=In%20the%20Kenyan%20pre%2Dvaccine,June%2DSeptember%20%5B15%5D.
  # malawi (3) may - october https://academic.oup.com/jid/article/202/Supplement_1/S168/832497
  # mali (4) march - june https://climateknowledgeportal.worldbank.org/country/mali/climate-data-historical#:~:text=The%20Malian%20climate%20is%20characterized,35%C2%B0C%20in%20May.
  # pakistan (5) november - march https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0108221#:~:text=Rotavirus%20Seasonality,in%20Pakistan%20from%202006%E2%80%932008.
  # peru (6) june-august https://pmc.ncbi.nlm.nih.gov/articles/PMC4426590/
  # The Gambia (7) november - may https://climateknowledgeportal.worldbank.org/country/gambia/climate-data-historical
  
  
#---Illness characteristics

  #Generate dummy variables unavailable in EFGH (n=3)
  covariates <- covariates %>%
    mutate(dy1_scrn_lstools = as.numeric(0),
           dy1_scrn_sstools = as.numeric(0),
           dy1_scrn_diardays = as.numeric(0))
  
  #enroll_diar_blood, enroll_diar_blood_days
  covariates <- covariates %>%
    mutate(enroll_diar_bloodnew = ifelse(enroll_diar_blood==3, NA, enroll_diar_blood),
           enroll_diar_bloodnew = ifelse(scr_diar_blood==1, 1, enroll_diar_blood),
           enroll_diar_blood_days = ifelse(enroll_diar_blood==2, 0, enroll_diar_blood_days))
  
  #enroll_diar_vom_days
  covariates <- covariates %>%
    mutate(enroll_diar_vom_days = ifelse(enroll_diar_vom==0, 0, enroll_diar_vom_days))
  
  #enroll_diar_vom_num
  covariates <- covariates %>%
    mutate(enroll_diar_vom_num = ifelse(enroll_diar_vom==0, 0, enroll_diar_vom_num))
  
  #enroll_diar_fever_days
  covariates <- covariates %>%
    mutate(enroll_diar_fever_days = ifelse(enroll_diar_fever==0, 0, enroll_diar_fever_days))

  
#---Host characteristics  
  #comorbid_bin
  covariates <- covariates %>%
    mutate(comorbid_bin = ifelse(enroll_cond_comor___1==1  | enroll_cond_comor___2==1  |
                                 enroll_cond_comor___3==1  | enroll_cond_comor___4==1  |
                                 enroll_cond_comor___5==1  | enroll_cond_comor___6==1  |
                                 enroll_cond_comor___7==1  | enroll_cond_comor___8==1  |
                                 enroll_cond_comor___9==1  | enroll_cond_comor___10==1 |
                                 enroll_cond_comor___11==1 | enroll_cond_comor___12==1 |
                                 enroll_cond_comor___13==1 | enroll_cond_comor___14==1 |
                                 enroll_cond_comor___15==1 | enroll_cond_comor___16==1 |
                                 enroll_cond_comor___17==1 | enroll_cond_comor___18==1, 1, 0))
    
  # covariates %>%
  #   summarise(across(enroll_cond_comor___1:enroll_cond_comor___18, ~ sum(. == 1, na.rm = TRUE)))
  
  #comorbid_count
  covariates <- covariates %>%
    mutate(comorbid_count = enroll_cond_comor___1  + enroll_cond_comor___2  + 
                            enroll_cond_comor___3  + enroll_cond_comor___4  +
                            enroll_cond_comor___5  + enroll_cond_comor___6  +
                            enroll_cond_comor___7  + enroll_cond_comor___8  +
                            enroll_cond_comor___9  + enroll_cond_comor___10 +
                            enroll_cond_comor___11 + enroll_cond_comor___12 +
                            enroll_cond_comor___13 + enroll_cond_comor___14 +
                            enroll_cond_comor___15 + enroll_cond_comor___16 +
                            enroll_cond_comor___17 + enroll_cond_comor___18)
  
#---Sociodemographics  
  
  #enroll_cg_moth_ed_cat
  covariates <- covariates %>%
    mutate(enroll_cg_moth_ed_cat = as.integer(ifelse(enroll_cg_moth_ed==1 |
                                                       enroll_cg_moth_ed==2 |
                                                       enroll_cg_moth_ed==3 |
                                                       enroll_cg_moth_ed==7, 0,
                                                     ifelse(enroll_cg_moth_ed==4 | 
                                                              enroll_cg_moth_ed==5, 1, NA))))  
  
  table(covariates$enroll_cg_moth_ed_cat, covariates$enroll_cg_moth_ed, useNA="always")
  
  
#---Laboratory data
  
  #Transform CT values
  covariates <- covariates %>%
    mutate (shigella_new = (35 - shigella_ct)/3.322,
            adenovirus_new = (35 - adenovirus_40_41_ct)/3.322, 
            aeromonas_new = (35 - aeromonas_ct)/3.322, 
            astrovirus_new = (35 - astrovirus_ct)/3.322, 
            campylobacter_new = (35 - c_jejuni_coli_ct)/3.322,
            cryptosporidium_new = (35 - cryptosporidium_ct)/3.322,
            cyclospora_new = (35 - cyclospora_ct)/3.322,
            eaec_new = (35 - EAEC_ct)/3.322,
            e_bieneusi_new = (35 - e_bieneusi_ct)/3.322,
            e_histolytica_new = (35 - e_histolytica_ct)/3.322,
            tepec_new = (35 - tEPEC_ct)/3.322,
            aepec_new = (35 - aEPEC_ct)/3.322,
            st_etec_new = (35 - ST.ETEC_ct)/3.322,
            lt_etec_new = (35 - LT.ETEC_ct)/3.322,
            giardia_new = (35 - giardia_ct)/3.322,
            h_pylori_new = (35 - h_pylori_ct)/3.322,
            isospora_new = (35 - isospora_ct)/3.322,
            norovirus_gi_new = (35 - norovirus_gi_ct)/3.322,
            norovirus_gii_new = (35 - norovirus_gii_ct)/3.322,
            norovirus_new = norovirus_gii_new,
            rotavirus_new = (35 - rotavirus_ct)/3.322,
            salmonella_new = (35 - salmonella_ct)/3.322,
            sapovirus_new = (35 - sapovirus_ct)/3.322,
            v_cholerae_new = (35 - v_cholerae_ct)/3.322)
  
#---Align variables for ABCD analysis
  
  #Re-code variables from EFGH to match ABCD
  
  covariates <- covariates %>%
    mutate(dy1_scrn_vomitall = enroll_diar_vom,
           dy1_scrn_vomitall = ifelse(dy1_scrn_vomitall==0, 2, 1),
           dy1_scrn_dehydr = as.factor(0),
           dy1_scrn_dehydr = ifelse(enroll_cond_dehyd==3, 1,
                             ifelse(enroll_cond_dehyd==2, 2, 3)),
           dy1_ant_sex = as.numeric(sex),
           an_ses_quintile = as.numeric(final_quintile))
  
  
  #Rename correctly coded covariates to match ABCD
  covariates <- covariates %>%
    rename(site = enroll_site,
           agemchild = enr_age_months,
           an_tothhlt5 = enroll_ai_num_child,
           avemuac = enr_muac_before_cm,
           wfazscore = enr_waz,
           lfazscore = enr_haz,
           wflzscore = enr_whz,
           shigella_bin = shigella_detect,
           adenovirus_bin = adenovirus_40_41_detect,
           aeromonas_bin = aeromonas_detect,
           astrovirus_bin = astrovirus_detect,
           campylobacter_bin = c_jejuni_coli_detect,
           cryptosporidium_bin = cryptosporidium_detect,
           cyclospora_bin = cyclospora_detect,
           eaec_bin = EAEC_detect,
           e_bieneusi_bin = e_bieneusi_detect, 
           e_histolytica_bin = e_histolytica_detect,
           tepec_bin = tEPEC_detect,
           aepec_bin = aEPEC_detect,
           st_etec_bin = ST.ETEC_detect,
           lt_etec_bin = LT.ETEC_detect,
           giardia_bin = giardia_detect,
           h_pylori_bin = h_pylori_detect,
           isospora_bin = isospora_detect,
           norovirus_gi_bin = norovirus_gi_detect,
           norovirus_gii_bin = norovirus_gii_detect,
           rotavirus_bin = rotavirus_detect,
           salmonella_bin = salmonella_detect,
           sapovirus_bin = sapovirus_detect,
           v_cholerae_bin = v_cholerae_detect,
           campylobacter_attributable = c_jejuni_coli_attributable,
           tepec_attributable = tEPEC_attributable,
           st_etec_attributable = ST.ETEC_attributable) %>%
    mutate(norovirus_bin = norovirus_gii_bin)

  #Update variable types (check with Sara if these are meant to match ABCD or OTR code)
  covariates$site <- as.factor(covariates$site)
  covariates$fac_id <- as.factor(covariates$fac_id)
  covariates$month_en <- as.factor(covariates$month_en)
  covariates$dy1_scrn_vomitall <- as.factor(covariates$dy1_scrn_vomitall)
  covariates$dy1_scrn_dehydr <- as.factor(covariates$dy1_scrn_dehydr)
  covariates$dy1_ant_sex <- as.factor(covariates$dy1_ant_sex)
  covariates$agemchild <- as.integer(covariates$agemchild)
  covariates$an_ses_quintile <- as.factor(covariates$an_ses_quintile)

#Final covariates dataset
  covariates_final <- covariates %>%
    select(pid,
           #Enrollment characteristics
           site, fac_id, fac_12:fac_72, month_en, rotaseason,
           #Illness/clinical characteristics
           dy1_scrn_vomitall, dy1_scrn_lstools, dy1_scrn_sstools,
           dy1_scrn_diardays, dy1_scrn_dehydr, enroll_diar_blood,
           enroll_diar_blood_days, enroll_diar_loose_num, enroll_diar_vom_days,
           enroll_diar_vom_num, enroll_diar_fever, enroll_diar_fever_days,
           #Host characteristics
           comorbid_bin, comorbid_count,
           avemuac, wfazscore, lfazscore, wflzscore,
           #Sociodemographics
           dy1_ant_sex, agemchild, an_ses_quintile, an_tothhlt5,
           enroll_cg_moth_ed_cat, water_drink_level, sanitation_level,
           #pathogen_new - for use in nuisance parameters
           shigella_new, adenovirus_new, aeromonas_new, astrovirus_new,
           campylobacter_new, cryptosporidium_new, cyclospora_new, eaec_new,
           e_bieneusi_new, e_histolytica_new, tepec_new, aepec_new, st_etec_new,
           lt_etec_new, giardia_new, h_pylori_new, isospora_new,
           norovirus_gi_new, norovirus_gii_new, norovirus_new,
           rotavirus_new, salmonella_new, sapovirus_new, v_cholerae_new,
           #pathogen_detect - for use in nuisance parameters
           shigella_bin, adenovirus_bin, aeromonas_bin,
           astrovirus_bin, campylobacter_bin, cryptosporidium_bin,
           cyclospora_bin, eaec_bin, e_bieneusi_bin, 
           e_histolytica_bin, tepec_bin, aepec_bin, st_etec_bin,
           lt_etec_bin, giardia_bin, h_pylori_bin, isospora_bin,
           norovirus_gi_bin, norovirus_gii_bin, norovirus_bin,
           rotavirus_bin, salmonella_bin, sapovirus_bin, v_cholerae_bin,
           #pathogen_attributable - for use in etiology rule; bacterial only
           shigella_attributable, aeromonas_attributable,
           campylobacter_attributable, tepec_attributable, st_etec_attributable,
           salmonella_attributable, v_cholerae_attributable,
           enroll_cond_comor___16) #ABCD Exclusion

  
#############################DEFINING OUTCOMES##################################

# ----- day3diar
  DCS_diary <- readRDS(here::here("data/raw_data/DCS_06_diarrhea_diary.rds")) %>%
    select(pid, dd_days___2:dd_days___5, dd_num_stool_2:dd_num_stool_5)
  
  #Assigns outcome to those with >2 stools on any follow-up day 2-5
  #Assigns no outcome to those with <3 stools every day 2-3
  DCS_diar <- DCS_diary %>%
    mutate(day3diar = NA,
           
           day3diar = ifelse(dd_num_stool_2<3 &
                             dd_num_stool_3<3, 0, day3diar),

           day3diar = ifelse(is.na(dd_num_stool_2)==FALSE &
                             is.na(dd_num_stool_3)==FALSE, 0, day3diar))
  
  DCS_diar <- DCS_diar %>%
    mutate(day3diar = ifelse(dd_num_stool_2>2 |
                       dd_num_stool_3>2 |
                       dd_num_stool_4>2 |
                       dd_num_stool_5>2, 1, day3diar))
  
  DCS_diar <- DCS_diar %>%
    mutate(day3diar = ifelse(is.na(day3diar)==TRUE &
                             is.na(dd_num_stool_2)==FALSE &
                             is.na(dd_num_stool_3)==FALSE, 0, day3diar)) %>%
    mutate(day3diar = ifelse(is.na(day3diar)==TRUE &
                               is.na(dd_num_stool_3)==FALSE &
                               is.na(dd_num_stool_4)==FALSE, 0, day3diar))
  
  #Check values
  diar_0 <- DCS_diar %>%
    filter(day3diar==0) #2692 - 28.4%
  
  diar_1 <- DCS_diar %>%
    filter(day3diar==1) #6249 - 65.9%
  
  diar_na <- DCS_diar %>%
    filter(is.na(day3diar)==TRUE) #n=91; **Assign NAs for remaining 444 pids, total 5.6%
  
  day3diar <- DCS_diar %>%
    select(pid, day3diar)
  
# ----- laz90 - calculated 3 month length for age z score minus baseline
  DCS_anthro <- readRDS(here::here("data/raw_data/DCS_anthro.rds")) %>%
    select(pid, mo3_haz, enr_haz)
  
  DCS_anthro <- DCS_anthro %>%
    mutate(lazd90 = mo3_haz-enr_haz)
  
  summary(DCS_anthro$lazd90)
  sd(DCS_anthro$lazd90, na.rm=TRUE)
    #Mean 0.326, sd 0.44
    #7.5% missing, n=709

  lazd90 <- DCS_anthro %>%
    select (pid, lazd90)
  
# ----- an_hosp90death
  DCS_follow <- readRDS(here::here("data/raw_data/DCS_07_follow_up.rds")) %>%
    select(pid, foll_visit, foll_new_dia_adm, foll_new_ill_adm,
           foll_new_dia_adv_adm, foll_new_ill_adv_adm)
  
  DCS_follow <- DCS_follow %>%
    mutate(foll_visit = case_when(
      foll_visit == 1 ~ "1mo",
      foll_visit == 2 ~ "3mo"
    ))
  
  DCS_follow <- pivot_wider(DCS_follow, 
                            names_from = foll_visit, 
                            values_from = c(foll_new_dia_adm, foll_new_ill_adm, foll_new_dia_adv_adm, foll_new_ill_adv_adm))
  
  DCS_hosp_record <- readRDS(here::here("data/raw_data/DCS_09_hospital_record_abstraction.rds")) %>%
    select(pid, hosp_ward, hosp_efgh_out)
  
  DCS_unwell <- readRDS(here::here("data/raw_data/DCS_08_unwell_child.rds")) %>%
    select(pid, uv_outcome, uv_outcome_oth)
  
  DCS_mortality <- readRDS(here::here("data/raw_data/DCS_10a_mortality.rds")) %>%
    select(pid, mort_date)
  
  #Combine datasets
  dfs <- list(day3diar, lazd90, DCS_follow, DCS_hosp_record, DCS_unwell, DCS_mortality)
  
  hosp90death <- Reduce(function(x,y) merge(x, y, by = "pid", all =TRUE), dfs)
  
  #Check one copy of distinct observations
  
  hosp90death <- hosp90death %>%
    distinct()
  
  #Create hierarchy to prioritize relevant uv_outcome observations
  
  hosp90death <- hosp90death %>%
    group_by(pid) %>%
    mutate(priority_uv_outcome = min(uv_outcome)) %>%
    ungroup()
  
  hosp90death <- hosp90death %>%
    distinct( pid, day3diar, lazd90, foll_new_dia_adm_1mo, foll_new_dia_adm_3mo, 
              foll_new_ill_adm_1mo, foll_new_ill_adm_3mo,
              foll_new_dia_adv_adm_1mo, foll_new_dia_adv_adm_3mo,
              foll_new_ill_adv_adm_1mo, foll_new_ill_adv_adm_3mo, mort_date,
              priority_uv_outcome, .keep_all = TRUE) %>%
    select(-uv_outcome, -uv_outcome_oth)
  
  #Completed second follow-up
  follow <- readRDS(here::here("data/raw_data/DCS_07_follow_up.rds")) %>%
    select(pid, foll_visit) %>%
    filter(foll_visit==2)
  
  pid_complete <- unique(follow$pid)
  
  
  hosp90death <- hosp90death %>%
    mutate(hosp90 = NA,
           hosp90 = ifelse(priority_uv_outcome==1 |
                             hosp_ward==1 | #short-stay wards excluded from outcome
                             foll_new_dia_adm_1mo==1 |
                             foll_new_dia_adm_3mo==1 |
                             foll_new_ill_adm_1mo==1 |
                             foll_new_ill_adm_3mo==1, 1, hosp90),
           
           death90 = NA,
           death90 = ifelse(hosp_efgh_out==3 |
                              is.na(mort_date)==FALSE, 1, death90))
  
  
  hosp90death <- hosp90death %>%
    mutate(an_hosp90death = NA,
           an_hosp90death = ifelse(hosp90==1 | death90==1, 1, an_hosp90death),
           
           an_hosp90death = if_else(is.na(an_hosp90death)==TRUE &
                                    pid %in% pid_complete, 0, an_hosp90death))

  outcomes_final <- hosp90death %>%
    select(pid, day3diar, lazd90, an_hosp90death)
  
  #Prevalence and missingness of outcomes
  table(outcomes_final$day3diar, useNA="always")
  summary(outcomes_final$lazd90, useNA="always")
  sd(outcomes_final$lazd90, na.rm=TRUE)
  table(outcomes_final$an_hosp90death, useNA="always")
  
#############################COMBINE DATASETS###################################
  
  treatment_final #Fix NAs for treatment
  covariates_final
  outcomes_final
  
  # ----- Combine datasets
  df_all <- list(treatment_final, outcomes_final, covariates_final)
  
  efgh <- Reduce(function(x,y) merge(x, y, by = "pid", all =TRUE), df_all)
  
  # ----- Match data types to ABCD
  efgh$pid <- as.integer(efgh$pid)
  
  # Filter for watery diarrhea only
  efgh_all_cleaned <- efgh %>%
    filter(enroll_diar_blood!=1) %>%
    select(pid,
          #Treatment
           treat_any, treat_limited, treat_any_az, treat_limited_az, treat_any_cipro,
           treat_limited_cipro, treat_any_cef, treat_limited_cef, treat_any_piv, treat_limited_piv,
          #Outcomes
           day3diar, an_hosp90death, lazd90,
          #Covariates
           #Enrollment characteristics
           site, fac_id, fac_12:fac_72, month_en, rotaseason,
           #Illness/clinical characteristics
           dy1_scrn_vomitall, dy1_scrn_lstools, dy1_scrn_sstools,
           dy1_scrn_diardays, dy1_scrn_dehydr, enroll_diar_blood,
           enroll_diar_blood_days, enroll_diar_loose_num, enroll_diar_vom_days,
           enroll_diar_vom_num, enroll_diar_fever, enroll_diar_fever_days,
           #Host characteristics
           comorbid_bin, comorbid_count,
           avemuac, wfazscore, lfazscore, wflzscore,
           #Sociodemographics
           dy1_ant_sex, agemchild, an_ses_quintile, an_tothhlt5,
           enroll_cg_moth_ed_cat, water_drink_level, sanitation_level,
           #pathogen_new - for use in nuisance parameters
           shigella_new, adenovirus_new, aeromonas_new, astrovirus_new,
           campylobacter_new, cryptosporidium_new, cyclospora_new, eaec_new,
           e_bieneusi_new, e_histolytica_new, tepec_new, aepec_new, st_etec_new,
           lt_etec_new, giardia_new, h_pylori_new, isospora_new,
           norovirus_gi_new, norovirus_gii_new, norovirus_new,
           rotavirus_new, salmonella_new, sapovirus_new, v_cholerae_new,
           #pathogen_detect - for use in nuisance parameters
           shigella_bin, adenovirus_bin, aeromonas_bin,
           astrovirus_bin, campylobacter_bin, cryptosporidium_bin,
           cyclospora_bin, eaec_bin, e_bieneusi_bin, 
           e_histolytica_bin, tepec_bin, aepec_bin, st_etec_bin,
           lt_etec_bin, giardia_bin, h_pylori_bin, isospora_bin,
           norovirus_gi_bin, norovirus_gii_bin, norovirus_bin,
           rotavirus_bin, salmonella_bin, sapovirus_bin, v_cholerae_bin,
           #pathogen_attributable - for use in etiology rule; bacterial only
           shigella_attributable, aeromonas_attributable,
           campylobacter_attributable, tepec_attributable, st_etec_attributable,
           salmonella_attributable, v_cholerae_attributable,
           #prior_abx, # No longer included in unrestricted analysis
           enroll_cond_comor___16) #ABCD Exclusion)
  
  
###########################MISSINGNESS IMPUTATION##############################
  #Impute the mean for (non-tac) variables with <5% missingness (n=5)
  efgh <- efgh_all_cleaned
  
  table(efgh$enroll_diar_blood, useNA="always")
  
  efgh <- efgh %>%
    mutate(enroll_diar_blood = ifelse(is.na(enroll_diar_blood)==TRUE, 2, enroll_diar_blood))
  
  table(efgh$enroll_diar_blood, useNA="always")
  
  table(efgh$enroll_diar_blood_days, useNA="always")
  
  efgh <- efgh %>%
    mutate(enroll_diar_blood_days = ifelse(is.na(enroll_diar_blood_days)==TRUE, 0, enroll_diar_blood_days))
  
  table(efgh$enroll_diar_blood_days, useNA="always")
  
  #avemuac
  summary(efgh$avemuac)
  
  efgh <- efgh %>%
    mutate(avemuac = ifelse(is.na(avemuac)==TRUE, mean(avemuac, na.rm=TRUE), avemuac))
  
  summary(efgh$avemuac)
  
  #wfazscore
  summary(efgh$wfazscore)
  
  efgh <- efgh %>%
    mutate(wfazscore = ifelse(is.na(wfazscore)==TRUE, mean(wfazscore, na.rm=TRUE), wfazscore))
  
  summary(efgh$wfazscore)
  
  #lfazscore
  summary(efgh$lfazscore)
  
  efgh <- efgh %>%
    mutate(lfazscore = ifelse(is.na(lfazscore)==TRUE, mean(lfazscore, na.rm=TRUE), lfazscore))
  
  summary(efgh$lfazscore)
  
  #wflzscore
  summary(efgh$wflzscore)
  
  efgh <- efgh %>%
    mutate(wflzscore = ifelse(is.na(wflzscore)==TRUE, mean(wflzscore, na.rm=TRUE), wflzscore))
  
  summary(efgh$wflzscore)
  
  #enroll_cg_moth_ed_cat
  table(efgh$enroll_cg_moth_ed_cat, useNA="always")
  summary(efgh$enroll_cg_moth_ed_cat)
  
  efgh <- efgh %>%
    mutate(enroll_cg_moth_ed_cat = ifelse(is.na(enroll_cg_moth_ed_cat)==TRUE, 0, enroll_cg_moth_ed_cat))
  
  table(efgh$enroll_cg_moth_ed_cat, useNA="always")
  summary(efgh$enroll_cg_moth_ed_cat)
  
  
  # ----- Impute the median for pathogen variables with missingness (range 0.834-4.59%)
  num_summary <- efgh %>%
    select(where(is.numeric)) %>%
    summary()
  
  num_summary
  
  #EAEC only pathogen without 0 median
  eaec_new_med <- median(efgh$eaec_new, na.rm=TRUE)
  eaec_bin_med <- median(efgh$eaec_bin, na.rm=TRUE)
  
  efgh <- efgh %>%
    mutate(across(c(#pathogen_new - for use in nuisance parameters
      shigella_new, adenovirus_new, aeromonas_new, astrovirus_new,
      campylobacter_new, cryptosporidium_new, cyclospora_new,
      e_bieneusi_new, e_histolytica_new, tepec_new, aepec_new, st_etec_new,
      lt_etec_new, giardia_new, h_pylori_new, isospora_new,
      norovirus_gi_new, norovirus_gii_new, norovirus_new,
      rotavirus_new, salmonella_new, sapovirus_new, v_cholerae_new),
      ~ ifelse(is.na(.), 0, .))) %>%
    mutate(across(c(#pathogen_detect - for use in nuisance parameters
      shigella_bin, adenovirus_bin, aeromonas_bin,
      astrovirus_bin, campylobacter_bin, cryptosporidium_bin,
      cyclospora_bin, e_bieneusi_bin, 
      e_histolytica_bin, tepec_bin, aepec_bin, st_etec_bin,
      lt_etec_bin, giardia_bin, h_pylori_bin, isospora_bin,
      norovirus_gi_bin, norovirus_gii_bin, norovirus_bin,
      rotavirus_bin, salmonella_bin, sapovirus_bin, v_cholerae_bin),
      ~ ifelse(is.na(.), 0, .))) %>%
    mutate(across(c(#pathogen_attributable - for use in etiology rule; bacterial only
      shigella_attributable, aeromonas_attributable,
      campylobacter_attributable, tepec_attributable, st_etec_attributable,
      salmonella_attributable, v_cholerae_attributable),
      ~ ifelse(is.na(.), 0, .))) %>%
    mutate(eaec_new = ifelse(is.na(eaec_new)==TRUE, eaec_new_med, eaec_new),
           eaec_bin = ifelse(is.na(eaec_bin)==TRUE, eaec_bin_med, eaec_bin))

  # ----- Save Data
  saveRDS(efgh, here::here("data/clean_data/efgh_all_imputed.Rds"))
  