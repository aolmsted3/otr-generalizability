# ------------------------------------------------------------------------------
# Child characteristics by EFGH-Learned Treatment Recommendation 
# ------------------------------------------------------------------------------

library(dplyr)
library(drotr)
library(here)
library(gtsummary)

here::i_am("code/create_figures/5_efgh_characteristics.R")

cat_vars <- c("bacterial_etiology",
              "aeromonas_attributable", "campylobacter_attributable",
              "salmonella_attributable", "shigella_attributable",
              "st_etec_attributable", "tepec_attributable", "v_cholerae_attributable",
              "aeromonas_bin", "campylobacter_bin", "salmonella_bin",
              "shigella_bin", "st_etec_bin", "tepec_bin", "v_cholerae_bin",
              "enroll_cg_moth_ed_cat", "water_drink_level", "sanitation_level",
              "comorbid_bin", "enroll_diar_fever", "rotaseason")

# ------------------------------------------------------------------------------
# Day3diar
# ------------------------------------------------------------------------------

#--- Bacterial etiology
efgh <- readRDS(here::here("data/clean_data/efgh_all_imputed.Rds")) %>%
  filter(is.na(treat_limited)==FALSE) #Filter for analytical sample (i.e., no pre-enrollment abx)

efgh <- efgh %>%
  mutate(bacterial_etiology = NA,
         
         bacterial_etiology = ifelse(st_etec_attributable==1 |
                                       shigella_attributable==1 |
                                       campylobacter_attributable==1 |
                                       tepec_attributable==1 |
                                       v_cholerae_attributable==1 |
                                       salmonella_attributable==1 |
                                       aeromonas_attributable==1, 1, 0))

#---Read in individual seed results
s1 <- readRDS(here::here("results/results_diar_comp150.RData"))
s2 <- readRDS(here::here("results/results_diar_comp300.RData"))
s3 <- readRDS(here::here("results/results_diar_comp450.RData"))
s4 <- readRDS(here::here("results/results_diar_comp600.RData"))
s5 <- readRDS(here::here("results/results_diar_comp750.RData"))

#---Save decision dfs and merge across seeds
s1 <- s1$`threshold =  -0.07`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s1 = CATE_pred, d_pred_s1 = decision)

s2 <- s2$`threshold =  -0.07`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s2 = CATE_pred, d_pred_s2 = decision)

s3 <- s3$`threshold =  -0.07`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s3 = CATE_pred, d_pred_s3 = decision)

s4 <- s4$`threshold =  -0.07`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s4 = CATE_pred, d_pred_s4 = decision)

s5 <- s5$`threshold =  -0.07`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s5 = CATE_pred, d_pred_s5 = decision)

dfs <- list(s1, s2, s3, s4, s5)

all_seeds <- Reduce(function(x,y) merge(x, y, by = "id", all =TRUE), dfs) %>%
  select (id, CATE_s1, CATE_s2, CATE_s3, CATE_s4, CATE_s5,
          d_pred_s1, d_pred_s2, d_pred_s3, d_pred_s4, d_pred_s5)

#---Select decision based on median of individual effects across seeds
all_seeds <- all_seeds %>%
  rowwise() %>%
  mutate(median_val = median(c_across(CATE_s1:CATE_s5), na.rm = TRUE)) %>%
  ungroup()

median <- all_seeds %>%
  mutate(
    final_pred = NA,
    final_pred = ifelse(CATE_s1==median_val, d_pred_s1,
                        ifelse(CATE_s2==median_val, d_pred_s2,
                               ifelse(CATE_s3==median_val, d_pred_s3,
                                      ifelse(CATE_s4==median_val, d_pred_s4,
                                             ifelse(CATE_s5==median_val, d_pred_s5, final_pred))))))

final <- median %>% rename (pid = id) %>%
  select(pid, final_pred)

#---Merge decision with EFGH dataset to feed into Table 1
efgh_denovo <- merge(final, efgh, by="pid")

#---Explore characteristics
efgh_denovo$final_pred <- factor( efgh_denovo$final_pred,
                                  levels=c(0, 1),
                                  labels=c("Not Recommended",
                                           "Recommended"))

#---Make table
efgh_denovo |>
  mutate(across(all_of(cat_vars), factor)) |>
  select(final_pred,
         bacterial_etiology,
         
         aeromonas_attributable, campylobacter_attributable,
         salmonella_attributable, shigella_attributable,
         st_etec_attributable, tepec_attributable, v_cholerae_attributable,
         
         aeromonas_bin, campylobacter_bin, salmonella_bin,
         shigella_bin, st_etec_bin, tepec_bin, v_cholerae_bin,
         
         agemchild, dy1_ant_sex, site, an_ses_quintile, an_tothhlt5,
         enroll_cg_moth_ed_cat,
         water_drink_level, sanitation_level,
         
         lfazscore, wfazscore, wflzscore, avemuac, comorbid_bin,
         
         enroll_diar_loose_num, dy1_scrn_dehydr, dy1_scrn_vomitall, 
         enroll_diar_fever, rotaseason) |>
  tbl_summary(
    by = final_pred,
    digits = list(
      c(wfazscore, lfazscore, wflzscore) ~ c(2, 1),
      c(agemchild, avemuac, an_tothhlt5, enroll_diar_loose_num) ~ 1
    ),
    percent = "row",
    statistic = all_continuous() ~ "{mean} ({sd})"
  )


# ------------------------------------------------------------------------------
# Hosp90death
# ------------------------------------------------------------------------------

#--- Bacterial etiology
efgh <- readRDS(here::here("data/clean_data/efgh_all_imputed.Rds")) %>%
  filter(is.na(treat_any)==FALSE) #Filter for analytical sample (i.e., no pre-enrollment abx)

efgh <- efgh %>%
  mutate(bacterial_etiology = NA,
         
         bacterial_etiology = ifelse(st_etec_attributable==1 |
                                       shigella_attributable==1 |
                                       campylobacter_attributable==1 |
                                       tepec_attributable==1 |
                                       v_cholerae_attributable==1 |
                                       salmonella_attributable==1 |
                                       aeromonas_attributable==1, 1, 0))

#---Read in individual seed results
s1 <- readRDS(here::here("results/results_hosp_comp150.RData"))
s2 <- readRDS(here::here("results/results_hosp_comp300.RData"))
s3 <- readRDS(here::here("results/results_hosp_comp450.RData"))
s4 <- readRDS(here::here("results/results_hosp_comp600.RData"))
s5 <- readRDS(here::here("results/results_hosp_comp750.RData"))

#---Save decision dfs and merge across seeds
s1 <- s1$`threshold =  -0.02`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s1 = CATE_pred, d_pred_s1 = decision)

s2 <- s2$`threshold =  -0.02`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s2 = CATE_pred, d_pred_s2 = decision)

s3 <- s3$`threshold =  -0.02`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s3 = CATE_pred, d_pred_s3 = decision)

s4 <- s4$`threshold =  -0.02`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s4 = CATE_pred, d_pred_s4 = decision)

s5 <- s5$`threshold =  -0.02`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s5 = CATE_pred, d_pred_s5 = decision)

dfs <- list(s1, s2, s3, s4, s5)

all_seeds <- Reduce(function(x,y) merge(x, y, by = "id", all =TRUE), dfs) %>%
  select (id, CATE_s1, CATE_s2, CATE_s3, CATE_s4, CATE_s5,
          d_pred_s1, d_pred_s2, d_pred_s3, d_pred_s4, d_pred_s5)

#---Select decision based on median of individual effects across seeds
all_seeds <- all_seeds %>%
  rowwise() %>%
  mutate(median_val = median(c_across(CATE_s1:CATE_s5), na.rm = TRUE)) %>%
  ungroup()

median <- all_seeds %>%
  mutate(
    final_pred = NA,
    final_pred = ifelse(CATE_s1==median_val, d_pred_s1,
                        ifelse(CATE_s2==median_val, d_pred_s2,
                               ifelse(CATE_s3==median_val, d_pred_s3,
                                      ifelse(CATE_s4==median_val, d_pred_s4,
                                             ifelse(CATE_s5==median_val, d_pred_s5, final_pred))))))

final <- median %>% rename (pid = id) %>%
  select(pid, final_pred)

#---Merge decision with EFGH dataset to feed into Table 1
efgh_denovo <- merge(final, efgh, by="pid")

#---Explore characteristics
efgh_denovo$final_pred <- factor( efgh_denovo$final_pred,
                                  levels=c(0, 1),
                                  labels=c("Not Recommended",
                                           "Recommended"))
#---Make table
efgh_denovo |>
  mutate(across(all_of(cat_vars), factor)) |>
  select(final_pred,
         bacterial_etiology,
         
         aeromonas_attributable, campylobacter_attributable,
         salmonella_attributable, shigella_attributable,
         st_etec_attributable, tepec_attributable, v_cholerae_attributable,
         
         aeromonas_bin, campylobacter_bin, salmonella_bin,
         shigella_bin, st_etec_bin, tepec_bin, v_cholerae_bin,
         
         agemchild, dy1_ant_sex, site, an_ses_quintile, an_tothhlt5,
         enroll_cg_moth_ed_cat,
         water_drink_level, sanitation_level,
         
         lfazscore, wfazscore, wflzscore, avemuac, comorbid_bin,
         
         enroll_diar_loose_num, dy1_scrn_dehydr, dy1_scrn_vomitall, 
         enroll_diar_fever, rotaseason) |>
  tbl_summary(
    by = final_pred,
    digits = list(
      c(wfazscore, lfazscore, wflzscore) ~ c(2, 1),
      c(agemchild, avemuac, an_tothhlt5, enroll_diar_loose_num) ~ 1
    ),
    percent = "row",
    statistic = all_continuous() ~ "{mean} ({sd})"
  )


# ------------------------------------------------------------------------------
# Lazd90
# ------------------------------------------------------------------------------

#---Read in individual seed results
s1 <- readRDS(here::here("results/results_laz_comp150.RData"))
s2 <- readRDS(here::here("results/results_laz_comp300.RData"))
s3 <- readRDS(here::here("results/results_laz_comp450.RData"))
s4 <- readRDS(here::here("results/results_laz_comp600.RData"))
s5 <- readRDS(here::here("results/results_laz_comp750.RData"))

#---Save decision dfs and merge across seeds
s1 <- s1$`threshold =  0.06`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s1 = CATE_pred, d_pred_s1 = decision)

s2 <- s2$`threshold =  0.06`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s2 = CATE_pred, d_pred_s2 = decision)

s3 <- s3$`threshold =  0.06`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s3 = CATE_pred, d_pred_s3 = decision)

s4 <- s4$`threshold =  0.06`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s4 = CATE_pred, d_pred_s4 = decision)

s5 <- s5$`threshold =  0.06`$decision_df %>% select(id, CATE_pred, decision) %>%
  rename(CATE_s5 = CATE_pred, d_pred_s5 = decision)

dfs <- list(s1, s2, s3, s4, s5)

all_seeds <- Reduce(function(x,y) merge(x, y, by = "id", all =TRUE), dfs) %>%
  select (id, CATE_s1, CATE_s2, CATE_s3, CATE_s4, CATE_s5,
          d_pred_s1, d_pred_s2, d_pred_s3, d_pred_s4, d_pred_s5)

#---Select decision based on median of individual effects across seeds
all_seeds <- all_seeds %>%
  rowwise() %>%
  mutate(median_val = median(c_across(CATE_s1:CATE_s5), na.rm = TRUE)) %>%
  ungroup()

median <- all_seeds %>%
  mutate(
    final_pred = NA,
    final_pred = ifelse(CATE_s1==median_val, d_pred_s1,
                        ifelse(CATE_s2==median_val, d_pred_s2,
                               ifelse(CATE_s3==median_val, d_pred_s3,
                                      ifelse(CATE_s4==median_val, d_pred_s4,
                                             ifelse(CATE_s5==median_val, d_pred_s5, final_pred))))))

final <- median %>% rename (pid = id) %>%
  select(pid, final_pred)

#---Merge decision with EFGH dataset to feed into Table 1
efgh_denovo <- merge(final, efgh, by="pid")

#---Explore characteristics
efgh_denovo$final_pred <- factor( efgh_denovo$final_pred,
                                  levels=c(0, 1),
                                  labels=c("Not Recommended",
                                           "Recommended"))

#---Make table
efgh_denovo |>
  mutate(across(all_of(cat_vars), factor)) |>
  select(final_pred,
         bacterial_etiology,
         
         aeromonas_attributable, campylobacter_attributable,
         salmonella_attributable, shigella_attributable,
         st_etec_attributable, tepec_attributable, v_cholerae_attributable,
         
         aeromonas_bin, campylobacter_bin, salmonella_bin,
         shigella_bin, st_etec_bin, tepec_bin, v_cholerae_bin,
         
         agemchild, dy1_ant_sex, site, an_ses_quintile, an_tothhlt5,
         enroll_cg_moth_ed_cat,
         water_drink_level, sanitation_level,
         
         lfazscore, wfazscore, wflzscore, avemuac, comorbid_bin,
         
         enroll_diar_loose_num, dy1_scrn_dehydr, dy1_scrn_vomitall, 
         enroll_diar_fever, rotaseason) |>
  tbl_summary(
    by = final_pred,
    digits = list(
      c(wfazscore, lfazscore, wflzscore) ~ c(2, 1),
      c(agemchild, avemuac, an_tothhlt5, enroll_diar_loose_num) ~ 1
    ),
    percent = "row",
    statistic = all_continuous() ~ "{mean} ({sd})"
  )