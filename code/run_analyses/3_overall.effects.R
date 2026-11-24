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