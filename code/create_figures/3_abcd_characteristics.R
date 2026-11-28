# ------------------------------------------------------------------------------
# Child characteristics by ABCD-Learned Treatment Recommendation 
# ------------------------------------------------------------------------------

library(dplyr)
library(drotr)
library(here)
library(gtsummary)

here::i_am("code/create_figures/3_abcd_characteristics.R")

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
s1 <- readRDS(here::here("results/unrestr_day3diar_diarCATES150.RData"))
s2 <- readRDS(here::here("results/unrestr_day3diar_diarCATES300.RData"))
s3 <- readRDS(here::here("results/unrestr_day3diar_diarCATES450.RData"))
s4 <- readRDS(here::here("results/unrestr_day3diar_diarCATES600.RData"))
s5 <- readRDS(here::here("results/unrestr_day3diar_diarCATES750.RData"))

#---Save decision dfs and merge across seeds
s1 <- s1$`threshold =  -0.07`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s1 = avg_CATE, d_pred_s1 = d_pred)

s2 <- s2$`threshold =  -0.07`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s2 = avg_CATE, d_pred_s2 = d_pred)

s3 <- s3$`threshold =  -0.07`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s3 = avg_CATE, d_pred_s3 = d_pred)

s4 <- s4$`threshold =  -0.07`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s4 = avg_CATE, d_pred_s4 = d_pred)

s5 <- s5$`threshold =  -0.07`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s5 = avg_CATE, d_pred_s5 = d_pred)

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

#---Merge decision with EFGH dataset
efgh_apply_unrestr <- merge(final, efgh, by="pid")

efgh_apply_unrestr$final_pred <- factor(efgh_apply_unrestr$final_pred,
                                        levels=c(0, 1),
                                        labels=c("Not Recommended",
                                                 "Recommended"))

#---Make table
efgh_apply_unrestr |>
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
s1 <- readRDS(here::here("results/unrestr_hosp90death_hospCATES150.RData"))
s2 <- readRDS(here::here("results/unrestr_hosp90death_hospCATES300.RData"))
s3 <- readRDS(here::here("results/unrestr_hosp90death_hospCATES450.RData"))
s4 <- readRDS(here::here("results/unrestr_hosp90death_hospCATES600.RData"))
s5 <- readRDS(here::here("results/unrestr_hosp90death_hospCATES750.RData"))

#---Save decision dfs and merge across seeds
s1 <- s1$`threshold =  -0.02`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s1 = avg_CATE, d_pred_s1 = d_pred)

s2 <- s2$`threshold =  -0.02`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s2 = avg_CATE, d_pred_s2 = d_pred)

s3 <- s3$`threshold =  -0.02`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s3 = avg_CATE, d_pred_s3 = d_pred)

s4 <- s4$`threshold =  -0.02`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s4 = avg_CATE, d_pred_s4 = d_pred)

s5 <- s5$`threshold =  -0.02`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s5 = avg_CATE, d_pred_s5 = d_pred)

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

#---Merge decision with EFGH dataset
efgh_apply_unrestr <- merge(final, efgh, by="pid")

efgh_apply_unrestr$final_pred <- factor(efgh_apply_unrestr$final_pred,
                                        levels=c(0, 1),
                                        labels=c("Not Recommended",
                                                 "Recommended"))
#---Make table
efgh_apply_unrestr |>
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
s1 <- readRDS(here::here("results/unrestr_lazd90_lazCATES150.RData"))
s2 <- readRDS(here::here("results/unrestr_lazd90_lazCATES300.RData"))
s3 <- readRDS(here::here("results/unrestr_lazd90_lazCATES450.RData"))
s4 <- readRDS(here::here("results/unrestr_lazd90_lazCATES600.RData"))
s5 <- readRDS(here::here("results/unrestr_lazd90_lazCATES750.RData"))

#---Save decision dfs and merge across seeds
s1 <- s1$`threshold =  0.06`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s1 = avg_CATE, d_pred_s1 = d_pred)

s2 <- s2$`threshold =  0.06`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s2 = avg_CATE, d_pred_s2 = d_pred)

s3 <- s3$`threshold =  0.06`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s3 = avg_CATE, d_pred_s3 = d_pred)

s4 <- s4$`threshold =  0.06`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s4 = avg_CATE, d_pred_s4 = d_pred)

s5 <- s5$`threshold =  0.06`$decision_df %>% select(id, avg_CATE, d_pred) %>%
  rename(CATE_s5 = avg_CATE, d_pred_s5 = d_pred)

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

#---Merge decision with EFGH dataset
efgh_apply_unrestr <- merge(final, efgh, by="pid")

efgh_apply_unrestr$final_pred <- factor(efgh_apply_unrestr$final_pred,
                                        levels=c(0, 1),
                                        labels=c("Not Recommended",
                                                 "Recommended"))
#---Make table
efgh_apply_unrestr |>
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