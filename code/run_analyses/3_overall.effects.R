# ------------------------------------------------------------------------------
# Average treatment effects by WHO-recommended antibiotic treatment groups
# ------------------------------------------------------------------------------

# ----- Load library
.libPaths("~/Rlibs")

library(SuperLearner)
library(dplyr)
library(drotr)
library(ranger)
library(earth)
library(glmnet)
library(stats)
library(xgboost)
library(here)

here::i_am("code/run_analyses/3_overall.effects.R")

# ------------------------------------------------------------------------------
# Source Files
# ------------------------------------------------------------------------------

# ----- Load wrappers
source(here::here("code/run_analyses/1_wrappers.R"))

#-------------------------------------------------------------------------------
# Look up table - defines the seed/threshold/outcome
#-------------------------------------------------------------------------------
  all_treatments <- c("who", "az", "cipro", "cef")
  
  all_settings_diar <- expand.grid(
    treatment = all_treatments,
    outcome = "day3diar",
    threshold = c("-0.07")
  )
  all_settings_hosp <- expand.grid(
    treatment = all_treatments,
    outcome = "an_hosp90death",
    threshold = c("-0.02")
  )
  all_settings_laz <- expand.grid(
    treatment = all_treatments,
    outcome = "lazd90",
    threshold = c("0.07")
  )
  
  lookup_table <- rbind(
    all_settings_diar,
    all_settings_hosp,
    all_settings_laz
  )
  
  # Expand.grid does not default to characters
  lookup_table <- lookup_table %>%
    mutate(outcome = as.character(outcome),
           treatment = as.character(treatment),
           threshold = as.character(threshold))


# ------------------------------------------------------------------------------
# Assign commandArgs
# ------------------------------------------------------------------------------
cargs <- commandArgs(TRUE)
lookup_row <- as.integer(cargs[[1]])
setting <- lookup_table[lookup_row, , drop = FALSE]

set.seed(123)

# ------------------------------------------------------------------------------
# Load data and assign treatment according to outcome
# ------------------------------------------------------------------------------

efgh <- readRDS(here::here("data/clean_data/efgh_all_imputed.Rds")) %>%
    mutate(treat_all = 1)

  # Select treatment type according to outcome
  treat_var <- if (setting$outcome == "day3diar") {
    switch(setting$treatment,
           "who"   = "treat_limited",
           "az"    = "treat_limited_az",
           "cipro" = "treat_limited_cipro",
           "cef"   = "treat_limited_cef"
    )
  } else {
    switch(setting$treatment,
           "who"   = "treat_any",
           "az"    = "treat_any_az",
           "cipro" = "treat_any_cipro",
           "cef"   = "treat_any_cef"
    )
  }

  # Apply treatment
  efgh <- efgh %>%
    filter(!is.na(.data[[treat_var]])) %>%
    mutate(an_grp_01 = .data[[treat_var]])

# ------------------------------------------------------------------------------
# Define covariate list and SuperLearner libraries
# ------------------------------------------------------------------------------

# ----- Load W List (all EFGH covariates, does not have to match ABCD)
W_list <- c("site",  
            "fac_12", "fac_14", "fac_15", "fac_21", "fac_22",
            "fac_24", "fac_25", "fac_27", "fac_29", "fac_31", 
            "fac_41", "fac_42", "fac_43", "fac_44", "fac_51",
            "fac_52", "fac_53", "fac_54", "fac_55", "fac_56",
            "fac_61", "fac_62", "fac_63", "fac_64", "fac_65",
            "fac_71", "fac_72", "month_en", "rotaseason",
            "dy1_scrn_vomitall", 
            "dy1_scrn_dehydr", "enroll_diar_blood",
            "enroll_diar_blood_days", "enroll_diar_loose_num", "enroll_diar_vom_days",
            "enroll_diar_vom_num", "enroll_diar_fever", "enroll_diar_fever_days",
            "comorbid_bin", "comorbid_count",
            "avemuac", "wfazscore", "lfazscore", "wflzscore",
            "dy1_ant_sex", "agemchild", "an_ses_quintile", "an_tothhlt5",
            "enroll_cg_moth_ed_cat", "water_drink_level", "sanitation_level",
            "shigella_new", "adenovirus_new", "aeromonas_new", "astrovirus_new",
            "campylobacter_new", "cryptosporidium_new", "cyclospora_new", "eaec_new",
            "e_bieneusi_new", "e_histolytica_new", "tepec_new", "aepec_new", "st_etec_new",
            "lt_etec_new", "giardia_new", "h_pylori_new", "isospora_new",
            "norovirus_gi_new", "norovirus_gii_new", "rotavirus_new", "salmonella_new",
            "sapovirus_new", "v_cholerae_new",
            "shigella_bin", "adenovirus_bin", "aeromonas_bin",
            "astrovirus_bin", "campylobacter_bin", "cryptosporidium_bin",
            "cyclospora_bin", "eaec_bin", "e_bieneusi_bin", 
            "e_histolytica_bin", "tepec_bin", "aepec_bin", "st_etec_bin",
            "lt_etec_bin", "giardia_bin", "h_pylori_bin", "isospora_bin",
            "norovirus_gi_bin", "norovirus_gii_bin", "rotavirus_bin",
            "salmonella_bin", "sapovirus_bin", "v_cholerae_bin")


# ----- define super learner libraries
sl.library.outcome <- c("SL.glm", "SL.glmnet", "SL.ranger", "SL.earth",
                        "SL.xgboost", "SL.outcome.1", "SL.outcome.2", "SL.outcome.3",
                        "SL.outcome.11", "SL.outcome.4", "SL.outcome.5", "SL.outcome.6",
                        "SL.outcome.7", "SL.outcome.8", "SL.outcome.9", "SL.outcome.10")

sl.library.treatment <- c("SL.mean", "SL.glm", "SL.glmnet", "SL.ranger", "SL.earth",
                          "SL.xgboost", "SL.treatment")

sl.library.missingness <- c("SL.mean", "SL.glm", "SL.glmnet", "SL.ranger", "SL.earth",
                            "SL.xgboost", "SL.missing")


# ------------------------------------------------------------------------------
# Calculate overall effects
# ------------------------------------------------------------------------------

  Y_name <- setting$outcome
  A_name <- "an_grp_01"
  
  apply_all <- apply_OTR( df = efgh,                           # new dataset applying rule to (ex GEMS, EFGH)
                          CATE_models = NULL,                  # CATE models from old rule (ex CATE models from ABCD rule)
                          d_pred = efgh$treat_all,
                          Y_name = Y_name,                     # name of outcome variable of interest (ex. lazd90)
                          A_name = A_name,                     # name of treatment variable (ex azithromycin, an_grp_01)
                          W_list = W_list,                     # covariates to use for nuisance models in new data
                          Z_list = NULL,                       # covariate(s) used to define rule (ex. gold standard rule = all covariates, pathogen quantity rule = just pathogens, etc)
                          threshold = setting$threshold,       # treatment threshold(s) for recommending abx
                          nuisance_models = NULL,              # blank or NULL for fitting nuisance models internally
                          sl.library.outcome = sl.library.outcome,  # character vectors of nuisance models
                          sl.library.treatment = sl.library.treatment,
                          sl.library.missingness = sl.library.missingness,
                          k_folds = 5,                         # number of folds for nuisance models
                          ps_trunc_level = 0.01,               # truncation level for propensity score model (i don't remember details, not important, ignore)
                            # gaussian for continuous outcomes, binomial for categorical
                          outcome_type = ifelse(setting$outcome == "lazd90", "gaussian", "binomial"),
                          truncate_CATE = "TRUE",              # truncate extreme CATE predictions at -1 or 1 (sometimes happens with overfitting ML models)
                          id_name = "pid")                     # Keeps study ID for later matching
  apply_all
  
# ----- Save results
  saveRDS(apply_all$results, 
          here::here(paste0(
          "/projects/entericsepi/Allison/drotr_analysis/results/overall_",
          setting$treatment, "_", setting$outcome,".RData")))