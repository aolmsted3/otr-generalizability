# ------------------------------------------------------------------------------
# ABCD applied to EFGH for a given seed/threshold/outcome
# Sensitivity analysis in a dataset restricted by ABCD enrollment criteria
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

here::i_am("code/run_analyses/7_apply_restricted.R")

# ------------------------------------------------------------------------------
# Source Files (HPC)
# ------------------------------------------------------------------------------

# ----- Load wrappers
source(here::here("code/run_analyses/1_wrappers.R"))

# ----- Load ABCD CATE Models
source(here::here("code/run_analyses/2_CATE_ABCD_comp.R"))

#-------------------------------------------------------------------------------
# Look up table - defines the seed/threshold/outcome
#-------------------------------------------------------------------------------
all_seeds <- c(150, 300, 450, 600, 750)

diar_thresh = c(-0.06, -0.07, -0.08)
hosp_thresh = c(-0.01, -0.02, -0.03)
laz_thresh  = c(0.05, 0.06, 0.07)

all_settings_diar <- expand.grid(
  seed = all_seeds,
  outcome = "day3diar",
  threshold = diar_thresh
)
all_settings_hosp <- expand.grid(
  seed = all_seeds,
  outcome = "an_hosp90death",
  threshold = hosp_thresh
)
all_settings_laz <- expand.grid(
  seed = all_seeds,
  outcome = "lazd90",
  threshold = laz_thresh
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

# ------------------------------------------------------------------------------
# Restrict EFGH dataset to match ABCD inclusion/exclusion criteria
# ------------------------------------------------------------------------------

efgh_restr <- efgh %>%
  filter(agemchild>1 & agemchild<24) %>%               #Aged 2-23 months
  filter((dy1_scrn_dehydr==2 | dy1_scrn_dehydr==3) |   #Some/severe dehydration or
           (wflzscore>-3 & wflzscore<=-2) |            #Moderate wasting or
           (avemuac>=11.5 & avemuac<12.5) |
           (lfazscore<=-3)) %>%                        #Severe stunting
  filter(enroll_diar_blood!=1) %>%                     #No dysentary
  filter(enroll_cond_comor___16!=1)                    #No severe acute malnutrition
# filter(prior_abx!=1)                                 #No prior antibiotics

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
# Apply ABCD OTR to EFGH
# ------------------------------------------------------------------------------
# 1) Load results object and extract CATE models

CATE_file <- ifelse(setting$outcome == "day3diar", 
                    paste0("/projects/entericsepi/Allison/ABCD CATE Models/cate_diar_all", setting$seed, "_07.RData"),
             ifelse (setting$outcome == "an_hosp90death", 
                    paste0("/projects/entericsepi/Allison/ABCD CATE Models/cate_hosp_all", setting$seed, ".RData"),
                    paste0("/projects/entericsepi/Allison/ABCD CATE Models/cate_laz_all", setting$seed, "_06.RData")))

CATE_models <- readRDS(CATE_file)

# 2) Set parameters
Y_name <- setting$outcome
A_name <- "an_grp_01"
Z_list_all <- c("rotavirus_new", "rotavirus_bin", "norovirus_new", "norovirus_bin", "adenovirus_new", "adenovirus_bin",
                "astrovirus_new", "astrovirus_bin", "sapovirus_new", "sapovirus_bin", "st_etec_new", "st_etec_bin",
                "shigella_new", "shigella_bin", "campylobacter_new", "campylobacter_bin", "tepec_new", "tepec_bin",
                "v_cholerae_new", "v_cholerae_bin", "salmonella_new", "salmonella_bin", "cryptosporidium_new", "cryptosporidium_bin",
                "dy1_scrn_vomitall", "dy1_scrn_lstools", "dy1_scrn_sstools", "dy1_scrn_diardays",
                "dy1_scrn_dehydr", "avemuac", "wfazscore", "lfazscore", "wflzscore",
                "dy1_ant_sex", "agemchild", "an_ses_quintile", "an_tothhlt5")
# change the z_list depending on what rule you are running. these variables MUST match that of ABCD

# ----- Apply the rule
apply_all <- apply_OTR(df = efgh,                          # new dataset applying rule to (ex GEMS, EFGH)
                       CATE_models = CATE_models,          # CATE models from old rule (ex CATE models from ABCD rule)
                       Y_name = Y_name,                    # name of outcome variable of interest (ex. lazd90)
                       A_name = A_name,                    # name of treatment variable (ex azithromycin, an_grp_01)
                       W_list = W_list,                    # covariates to use for nuisance models in new data
                       Z_list = Z_list_all,                # covariate(s) used to define rule (ex. gold standard rule = all covariates, pathogen quantity rule = just pathogens, etc)
                       # treatment threshold(s) for recommending abx
                       threshold = setting$threshold,
                       nuisance_models = NULL,             # blank or NULL for fitting nuisance models internally
                       sl.library.outcome = sl.library.outcome,  # character vectors of nuisance models
                       sl.library.treatment = sl.library.treatment,
                       sl.library.missingness = sl.library.missingness,
                       k_folds = 5,                        # number of folds for nuisance models
                       ps_trunc_level = 0.01,              # truncation level for propensity score model (i don't remember details, not important, ignore)
                       
                       # gaussian for continuous outcomes, binomial for dichotomous
                       outcome_type = ifelse(setting$outcome == "lazd90", "gaussian", "binomial"),       
                       
                       truncate_CATE = "TRUE",             # truncate extreme CATE predictions at -1 or 1 (sometimes happens with overfitting ML models)
                       id_name = "pid")                    # Keeps study ID for later matching
apply_all

#--- Save results
saveRDS(apply_all$results, 
        here::here(paste0(
        "/projects/entericsepi/Allison/drotr_analysis/results/restr_", 
        setting$outcome, "_", setting$threshold, "_", setting$seed, ".RData")))