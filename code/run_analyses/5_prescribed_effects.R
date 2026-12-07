# ------------------------------------------------------------------------------
# Clinician-prescribed effects based on observed treatment decisions in EFGH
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

here::i_am("code/run_analyses/5_prescribed_effects.R")

# ------------------------------------------------------------------------------
# Source Files
# ------------------------------------------------------------------------------

# ----- Load wrappers
source(here::here("code/run_analyses/1_wrappers.R"))

# ------------------------------------------------------------------------------
# Day 3 Diarrhea
# ------------------------------------------------------------------------------
#Must change treatment assignment to exclude light contact abx
efgh <- readRDS(here::here("data/clean_data/efgh_all_imputed.Rds")) %>%
  filter(is.na(treat_limited)==FALSE) %>%
  mutate(an_grp_01 = treat_limited)

set.seed(123)

Y_name <- "day3diar"
A_name <- "an_grp_01"

apply_all <- apply_OTR( df = efgh,                           # new dataset applying rule to (ex GEMS, EFGH)
                        CATE_models = NULL,                  # CATE models from old rule (ex CATE models from ABCD rule)
                        d_pred = efgh$treat_limited,
                        Y_name = Y_name,                     # name of outcome variable of interest (ex. lazd90)
                        A_name = A_name,                     # name of treatment variable (ex azithromycin, an_grp_01)
                        W_list = W_list,                     # covariates to use for nuisance models in new data
                        Z_list = NULL,                       # covariate(s) used to define rule (ex. gold standard rule = all covariates, pathogen quantity rule = just pathogens, etc)
                        threshold = c("-0.07"),              # treatment threshold(s) for recommending abx
                        nuisance_models = NULL,              # blank or NULL for fitting nuisance models internally
                        sl.library.outcome = sl.library.outcome,  # character vectors of nuisance models
                        sl.library.treatment = sl.library.treatment,
                        sl.library.missingness = sl.library.missingness,
                        k_folds = 5,                         # number of folds for nuisance models
                        ps_trunc_level = 0.01,               # truncation level for propensity score model (i don't remember details, not important, ignore)
                        outcome_type = "binomial",           # gaussian for continuous outcomes, binomial for categorical
                        truncate_CATE = "TRUE",              # truncate extreme CATE predictions at -1 or 1 (sometimes happens with overfitting ML models)
                        id_name = "pid")                     # Keeps study ID for later matching
apply_all

# ----- Save results
saveRDS(apply_all$results, 
        here::here(paste0(
        "/projects/entericsepi/Allison/drotr_analysis/results/treat_prescribed_who_diar.RData")))


# ----- hosp90death
efgh <- readRDS(here::here("data/clean_data/efgh_all_imputed.Rds")) %>%
  filter(is.na(treat_any)==FALSE) %>%
  mutate(an_grp_01 = treat_any)

set.seed(123)

Y_name <- "an_hosp90death"
A_name <- "an_grp_01"

apply_all <- apply_OTR( df = efgh,                           # new dataset applying rule to (ex GEMS, EFGH)
                        CATE_models = NULL,                  # CATE models from old rule (ex CATE models from ABCD rule)
                        d_pred = efgh$treat_any,
                        Y_name = Y_name,                     # name of outcome variable of interest (ex. lazd90)
                        A_name = A_name,                     # name of treatment variable (ex azithromycin, an_grp_01)
                        W_list = W_list,                     # covariates to use for nuisance models in new data
                        Z_list = NULL,                       # covariate(s) used to define rule (ex. gold standard rule = all covariates, pathogen quantity rule = just pathogens, etc)
                        threshold = c("-0.02"),              # treatment threshold(s) for recommending abx
                        nuisance_models = NULL,              # blank or NULL for fitting nuisance models internally
                        sl.library.outcome = sl.library.outcome,  # character vectors of nuisance models
                        sl.library.treatment = sl.library.treatment,
                        sl.library.missingness = sl.library.missingness,
                        k_folds = 5,                         # number of folds for nuisance models
                        ps_trunc_level = 0.01,               # truncation level for propensity score model (i don't remember details, not important, ignore)
                        outcome_type = "binomial",           # gaussian for continuous outcomes, binomial for categorical
                        truncate_CATE = "TRUE",              # truncate extreme CATE predictions at -1 or 1 (sometimes happens with overfitting ML models)
                        id_name = "pid")                     # Keeps study ID for later matching
apply_all

# ----- Save results
saveRDS(apply_all$results, 
        here::here(paste0(
        "/projects/entericsepi/Allison/drotr_analysis/results/treat_prescribed_who_hosp.RData")))


# ----- lazd90
efgh <- readRDS(here::here("data/clean_data/efgh_all_imputed.Rds")) %>%
  filter(is.na(treat_any)==FALSE) %>%
  mutate(an_grp_01 = treat_any)

set.seed(123)

Y_name <- "lazd90"
A_name <- "an_grp_01"

# ----- Apply the rule

apply_all <- apply_OTR( df = efgh,                           # new dataset applying rule to (ex GEMS, EFGH)
                        CATE_models = NULL,                  # CATE models from old rule (ex CATE models from ABCD rule)
                        d_pred = efgh$treat_any,
                        Y_name = Y_name,                     # name of outcome variable of interest (ex. lazd90)
                        A_name = A_name,                     # name of treatment variable (ex azithromycin, an_grp_01)
                        W_list = W_list,                     # covariates to use for nuisance models in new data
                        Z_list = NULL,                       # covariate(s) used to define rule (ex. gold standard rule = all covariates, pathogen quantity rule = just pathogens, etc)
                        threshold = c("0.06"),              # treatment threshold(s) for recommending abx
                        nuisance_models = NULL,              # blank or NULL for fitting nuisance models internally
                        sl.library.outcome = sl.library.outcome,  # character vectors of nuisance models
                        sl.library.treatment = sl.library.treatment,
                        sl.library.missingness = sl.library.missingness,
                        k_folds = 5,                         # number of folds for nuisance models
                        ps_trunc_level = 0.01,               # truncation level for propensity score model (i don't remember details, not important, ignore)
                        outcome_type = "gaussian",           # gaussian for continuous outcomes, binomial for categorical
                        truncate_CATE = "TRUE",              # truncate extreme CATE predictions at -1 or 1 (sometimes happens with overfitting ML models)
                        id_name = "pid")                     # Keeps study ID for later matching
apply_all

# ----- Save results
saveRDS(apply_all$results, 
        here::here(paste0(
        "/projects/entericsepi/Allison/drotr_analysis/results/treat_prescribed_who_laz.RData")))