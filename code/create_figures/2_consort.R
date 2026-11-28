# ------------------------------------------------------------------------------
# Consort Diagram
# ------------------------------------------------------------------------------

library(tidyverse)
library(here)

here::i_am("code/create_figures/2_consort.R")

#--- DEFINE WHO-RECOMMENDED TREATMENT

  # Import and filter for receipt of any WHO-recommended antibiotics
  treat_context <- readRDS(here::here("data/raw_data/all_abx.rds")) %>%
    select(pid, treatment, drug) %>%
    filter(drug=="azithromycin" | drug=="ciprofloxacin" |
             drug=="ceftriaxone" | drug=="pivmecillinam")

  #Step 1. Categorize highest level of treatment assigned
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
  
  # Step 2. Assign treatment variables
  treat_assign <- treat_context %>%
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

  # Step 3. Combine with full pid to account for NAs
  DCS_enrollment <- readRDS(here::here("data/raw_data/DCS_04_enrollment.rds")) %>%
    select(pid, enroll_diar_blood)
  
  treat_who <- merge(DCS_enrollment, treat_assign, by = "pid", all = TRUE) %>%
    mutate(treat_any = ifelse(is.na(treat_any)==TRUE, 0, treat_any)) %>%
    mutate(treat_any = ifelse(treat_any==99, NA, treat_any)) %>%
    mutate(treat_limited = ifelse(is.na(treat_limited)==TRUE, 0, treat_limited)) %>%
    mutate(treat_limited = ifelse(treat_limited==99, NA, treat_limited))

  
#--- Values for Consort  
  
  # All EFGH
  nrow(treat_who)
  # 9476
  
  # Watery diarrhea
  watery <- treat_who %>%
    filter(enroll_diar_blood!=1)
  
    nrow(watery)
    # 8607
  
  # Any treatment with WHO antibiotics
    # NA values indicate pre-enrollment antibiotics
  table(watery$treat_any, useNA = "always")
  
  # Treatment excluding light contact visit
    # NA values = pre-enrollment +  light contact antibiotics
  table(watery$treat_limited, useNA="always")
  
  # Drug by treatment type (among watery diarrhea)
  efgh <- readRDS(here::here("data/clean_data/efgh_all_imputed.Rds"))

    table(efgh$treat_any_az, useNA="always")
    table(efgh$treat_any_cipro, useNA="always")
    table(efgh$treat_any_cef, useNA="always")
    table(efgh$treat_any_piv, useNA="always")
    
    table(efgh$treat_limited_az, useNA="always")
    table(efgh$treat_limited_cipro, useNA="always")
    table(efgh$treat_limited_cef, useNA="always")
    table(efgh$treat_limited_piv, useNA="always")
    
#--- DEFINE ANY ABX TREATMENT
    treat_abx <- readRDS(here::here("data/raw_data/all_abx.rds")) %>%
      group_by(pid) %>%
      dplyr::slice(1) %>%   # Keep first row in each group
      ungroup() %>%
      mutate(any_abx = 1) %>%
      select(pid, any_abx)
    
    any_abx <- merge(treat_abx, treat_who, by = "pid", all = TRUE) %>% filter(enroll_diar_blood!=1)
    
    table(any_abx$any_abx, useNA="always")
  