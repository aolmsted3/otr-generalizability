# ------------------------------------------------------------------------------
# CATE Models for EFGH-learned rules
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

here::i_am("code/run_analyses/6b_denovo_cate.all.R")

# ------------------------------------------------------------------------------
# Source Files (HPC)
# ------------------------------------------------------------------------------

# ----- Load wrappers
source(here::here("code/run_analyses/1_wrappers.R"))

# ----- Load ABCD CATE Models
source(here::here("code/run_analyses/6_CATE_EFGH_comp.R"))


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
  
  threshold_lookup <- list(
    day3diar       = c(-0.06, -0.07, -0.08),
    an_hosp90death = c(-0.01, -0.02, -0.03),
    lazd90         = c(0.05, 0.06, 0.07)
  )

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

# ----- Run estimation for child level expected benefit for seed
nuisance_file <- paste0("/projects/entericsepi/Allison/drotr_analysis/nuisance/nuisance_", setting$outcome, "_", setting$seed, ".RData")
# nuisance_file <- paste0("results/nuisance_", setting$outcome, "_", setting$seed, ".RData")
nuisance_output <- readRDS(nuisance_file)

nuisance_models <- nuisance_output$nuisance_models
k_fold_assign_and_CATE <- nuisance_output$k_fold_assign_and_CATE
validRows <- nuisance_output$validRows


results <- estimate_OTR(df = efgh,
                        Y_name = setting$outcome,
                        A_name = "an_grp_01",
                        W_list = W_list,
                        Z_list = Z_lists,
                        id_name = "pid",
                        sl.library.CATE = sl.library.CATE,
                        nuisance_models = nuisance_models,
                        validRows = validRows,
                        k_fold_assign_and_CATE = k_fold_assign_and_CATE,
                        threshold = threshold_lookup[[setting$outcome]],
                        k_folds = 10,
                        ps_trunc_level = 0.01,
                        outcome_type = ifelse(setting$outcome == "lazd90", "gaussian", "binomial"))


# ----- Save results
saveRDS(results$results, paste0(
  "/projects/entericsepi/Allison/drotr_analysis/results/results_", setting$outcome, "_", setting$seed, ".RData"))

saveRDS(results$CATE_models, paste0(
  "/projects/entericsepi/Allison/drotr_analysis/cate/catemodels_", setting$outcome, "_", setting$seed, ".RData"))
