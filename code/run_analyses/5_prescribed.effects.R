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

here::i_am("code/run_analyses/5_prescribed.effects.R")

# ------------------------------------------------------------------------------
# Source Files
# ------------------------------------------------------------------------------

# ----- Load wrappers
source(here::here("code/run_analyses/1_wrappers.R"))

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
        "/projects/entericsepi/Allison/drotr_analysis/results/
        treat_prescribed_who_diar.RData")))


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
        "/projects/entericsepi/Allison/drotr_analysis/results/
        treat_prescribed_who_hosp.RData")))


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
        "/projects/entericsepi/Allison/drotr_analysis/results/
        treat_prescribed_who_laz.RData")))