# ------------------------------------------------------------------------------
# Nuisance functions for EFGH-learned rules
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

here::i_am("code/run_analyses/6a_denovo_nuisance.all.R")

# ------------------------------------------------------------------------------
# Source Files
# ------------------------------------------------------------------------------

# ----- Load wrappers
source(here::here("code/run_analyses/1_wrappers.R"))

#-------------------------------------------------------------------------------
# Look up table - defines the seed/threshold/outcome
#-------------------------------------------------------------------------------
  all_seeds <- c(150, 300, 450, 600, 750)
  
  all_settings_diar <- expand.grid(
    seed = all_seeds,
    outcome = "day3diar"
  )
  all_settings_hosp <- expand.grid(
    seed = all_seeds,
    outcome = "an_hosp90death"
  )
  all_settings_laz <- expand.grid(
    seed = all_seeds,
    outcome = "lazd90"
  )
  
  lookup_table <- rbind(
    all_settings_diar,
    all_settings_hosp,
    all_settings_laz
  )
  
  # Expand.grid does not default to characters
  lookup_table <- lookup_table %>%
    mutate(outcome = as.character(outcome))

# ------------------------------------------------------------------------------
# Assign commandArgs
# ------------------------------------------------------------------------------
  cargs <- commandArgs(TRUE)
  lookup_row <- as.integer(cargs[[1]])
  setting <- lookup_table[lookup_row, , drop = FALSE]
  
  set.seed(setting$seed)


# ------------------------------------------------------------------------------
# Load data and assign treatment according to outcome
# ------------------------------------------------------------------------------
  efgh <- readRDS(here::here("data/clean_data/efgh_all_imputed.Rds"))
  
  if(setting$outcome == "day3diar"){
    efgh <- efgh %>%
      filter(is.na(treat_limited)==FALSE) %>%
      mutate(an_grp_01 = treat_limited)
  }else{
    efgh <- efgh %>%
      filter(is.na(treat_any)==FALSE) %>%
      mutate(an_grp_01 = treat_any)
  }

  
# ----- Run nuisance models to get pseudo-outcomes
nuisance_output <- learn_nuisance(df = efgh,
                                  Y_name = setting$outcome,
                                  A_name = "an_grp_01",
                                  W_list = W_list,
                                  id_name = "pid", 
                                  sl.library.outcome = sl.library.outcome,
                                  sl.library.treatment = sl.library.treatment,
                                  sl.library.missingness = sl.library.missingness,
                                  outcome_type = ifelse(setting$outcome == "lazd90", "gaussian", "binomial"),
                                  k_folds = 10,
                                  ps_trunc_level = 0.01)

# Save nuisance output
saveRDS(nuisance_output, paste0(
  "/projects/entericsepi/Allison/drotr_analysis/nuisance/
  nuisance_", setting$outcome, "_", setting$seed, ".RData"))