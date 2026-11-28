# -------------------------------------------------------------------------------------------
# Define CATE models for de novo EFGH estimation
# ------------------------------------------------------------------------------------------

# Note inclusions from SL
# Note: site, month_en, and rotaseason are excluded

# ----- Define CATE models to estimate child level expected benefit for the comprehensive rule

# --- Include "nested" models (pathogen quantities rule, symptoms rule, host rule, etc) that contain variables in the comprehensive rule 

# Includes shigella rule, pathogen quantities rule, and host+symptoms/POC rule
# Note: As in ABCD, site, month_en, and rotaseason are excluded

# shigella pathogen quantity 
SL.cate.shig.glm <- function(Y, X, newX, family, ...){
  sl.cate.shig.glm_fit <- glm(Y ~ shigella_new + shigella_bin,
                              data = X,
                              family = family)
  pred <- predict(
    sl.cate.shig.glm_fit, newdata = newX, type = 'response'
  )
  fit <- list(fitted_model.cate.shig.glm = sl.cate.shig.glm_fit)
  out <- list(fit = fit, pred = pred)
  class(out$fit) <- "SL.cate.shig.glm"
  return(out)
}
predict.SL.cate.shig.glm <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.shig.glm, newdata = newdata, type = 'response')
  return(pred)
}

# pathogen quantities
SL.cate.path <- function(Y, X, newX, family, ...){
  sl.cate.path_fit <- glm(Y ~   #pathogen_new (transformed CT value)
                            shigella_new + adenovirus_new + aeromonas_new + 
                            astrovirus_new + campylobacter_new + 
                            cryptosporidium_new + cyclospora_new + eaec_new +
                            e_bieneusi_new + e_histolytica_new + tepec_new + 
                            aepec_new + st_etec_new + lt_etec_new + giardia_new + 
                            h_pylori_new + isospora_new + norovirus_gi_new +
                            norovirus_gii_new + rotavirus_new + salmonella_new + 
                            sapovirus_new + v_cholerae_new +
                            
                            #pathogen_detect (binary)
                            shigella_bin + adenovirus_bin + 
                            aeromonas_bin + astrovirus_bin + 
                            campylobacter_bin + cryptosporidium_bin +
                            cyclospora_bin + eaec_bin + e_bieneusi_bin + 
                            e_histolytica_bin + tepec_bin + aepec_bin + 
                            st_etec_bin + lt_etec_bin + giardia_bin + 
                            h_pylori_bin + isospora_bin + 
                            norovirus_gi_bin + norovirus_gii_bin +
                            rotavirus_bin + salmonella_bin +
                            sapovirus_bin + v_cholerae_bin, 
                          data = X,
                          family = family)
  pred <- predict(
    sl.cate.path_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.path = sl.cate.path_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.path"
  # return the output
  return(out)
}
predict.SL.cate.path <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.path, newdata = newdata, type = 'response')
  return(pred)
}

# pathogen quantities with pairwise interaction
SL.cate.path2 <- function(Y, X, newX, family, ...){
  sl.cate.path2_fit <- glm(Y ~ (#pathogen_new (transformed CT value)
    shigella_new + adenovirus_new + aeromonas_new + 
      astrovirus_new + campylobacter_new + 
      cryptosporidium_new + cyclospora_new + eaec_new +
      e_bieneusi_new + e_histolytica_new + tepec_new + 
      aepec_new + st_etec_new + lt_etec_new + giardia_new + 
      h_pylori_new + isospora_new + norovirus_gi_new +
      norovirus_gii_new + rotavirus_new + salmonella_new + 
      sapovirus_new + v_cholerae_new +
      
      #pathogen_detect (binary)
      shigella_bin + adenovirus_bin + 
      aeromonas_bin + astrovirus_bin + 
      campylobacter_bin + cryptosporidium_bin +
      cyclospora_bin + eaec_bin + e_bieneusi_bin + 
      e_histolytica_bin + tepec_bin + aepec_bin + 
      st_etec_bin + lt_etec_bin + giardia_bin + 
      h_pylori_bin + isospora_bin + 
      norovirus_gi_bin + norovirus_gii_bin +
      rotavirus_bin + salmonella_bin +
      sapovirus_bin + v_cholerae_bin)^2, 
    data = X,
    family = family)
  pred <- predict(
    sl.cate.path2_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.path2 = sl.cate.path2_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.path2"
  # return the output
  return(out)
}
predict.SL.cate.path2 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.path2, newdata = newdata, type = 'response')
  return(pred)
}

# clinical symptoms
SL.cate.clin <- function(Y, X, newX, family, ...){
  sl.cate.clin_fit <- glm(Y ~ dy1_scrn_vomitall +  
                            dy1_scrn_dehydr + enroll_diar_blood +
                            enroll_diar_blood_days + enroll_diar_loose_num +
                            enroll_diar_vom_days + enroll_diar_vom_num +
                            enroll_diar_fever + enroll_diar_fever_days, 
                          data = X,
                          family = family)
  # get predictions on newX
  pred <- predict(
    sl.cate.clin_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.clin = sl.cate.clin_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.clin"
  # return the output
  return(out)
}
predict.SL.cate.clin <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.clin, newdata = newdata, type = 'response')
  return(pred)
}

# clinical symptoms with pairwise interaction
SL.cate.clin2 <- function(Y, X, newX, family, ...){
  sl.cate.clin2_fit <- glm(Y ~ (dy1_scrn_vomitall + 
                                  dy1_scrn_dehydr + enroll_diar_blood +
                                  enroll_diar_blood_days + enroll_diar_loose_num +
                                  enroll_diar_vom_days + enroll_diar_vom_num +
                                  enroll_diar_fever + enroll_diar_fever_days)^2, 
                           data = X,
                           family = family)
  # get predictions on newX
  pred <- predict(
    sl.cate.clin2_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.clin2 = sl.cate.clin2_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.clin2"
  # return the output
  return(out)
}
predict.SL.cate.clin2 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.clin2, newdata = newdata, type = 'response')
  return(pred)
}

# malnutrition and sociodemographics (host characteristics)
SL.cate.malsoc <- function(Y, X, newX, family, ...){
  sl.cate.malsoc_fit <- glm(Y ~ #Host characteristics
                              comorbid_bin + comorbid_count +
                              avemuac + wfazscore + lfazscore + wflzscore +
                              
                              #Sociodemographics
                              dy1_ant_sex + agemchild + an_ses_quintile +
                              an_tothhlt5 + enroll_cg_moth_ed_cat +
                              water_drink_level + sanitation_level, 
                            data = X,
                            family = family)
  # get predictions on newX
  pred <- predict(
    sl.cate.malsoc_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.malsoc = sl.cate.malsoc_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.malsoc"
  # return the output
  return(out)
}
predict.SL.cate.malsoc <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.malsoc, newdata = newdata, type = 'response')
  return(pred)
}

# malnutrition and sociodemographic with pairwise interaction (host characteristics)
SL.cate.malsoc2 <- function(Y, X, newX, family, ...){
  sl.cate.malsoc2_fit <- glm(Y ~ (#Host characteristics
    comorbid_bin + comorbid_count +
      avemuac + wfazscore + lfazscore + wflzscore +
      
      #Sociodemographics
      dy1_ant_sex + agemchild + an_ses_quintile +
      an_tothhlt5 + enroll_cg_moth_ed_cat +
      water_drink_level + sanitation_level)^2, 
    data = X,
    family = family)
  # get predictions on newX
  pred <- predict(
    sl.cate.malsoc2_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.malsoc2 = sl.cate.malsoc2_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.malsoc2"
  # return the output
  return(out)
}
predict.SL.cate.malsoc2 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.malsoc2, newdata = newdata, type = 'response')
  return(pred)
}

# clinical symptoms, malnutrition, and sociodemographic (host) 
SL.cate.nopath <- function(Y, X, newX, family, ...){
  sl.cate.nopath_fit <- glm(Y ~ #Illness characteristics
                              dy1_scrn_vomitall + 
                              dy1_scrn_dehydr + enroll_diar_blood +
                              enroll_diar_blood_days + enroll_diar_loose_num +
                              enroll_diar_vom_days + enroll_diar_vom_num +
                              enroll_diar_fever + enroll_diar_fever_days +
                              
                              #Host characteristics
                              comorbid_bin + comorbid_count +
                              avemuac + wfazscore + lfazscore + wflzscore +
                              
                              #Sociodemographics
                              dy1_ant_sex + agemchild + an_ses_quintile +
                              an_tothhlt5 + enroll_cg_moth_ed_cat +
                              water_drink_level + sanitation_level, 
                            data = X,
                            family = family)
  # get predictions on newX
  pred <- predict(
    sl.cate.nopath_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.nopath = sl.cate.nopath_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.nopath"
  # return the output
  return(out)
}
predict.SL.cate.nopath <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.nopath, newdata = newdata, type = 'response')
  return(pred)
}

# illness characteristics, malnutrition, and sociodemographic (host) with pairwise interaction 
SL.cate.nopath2 <- function(Y, X, newX, family, ...){
  sl.cate.nopath2_fit <- glm(Y ~ (#Illness characteristics
    dy1_scrn_vomitall + 
      dy1_scrn_dehydr + enroll_diar_blood +
      enroll_diar_blood_days + enroll_diar_loose_num +
      enroll_diar_vom_days + enroll_diar_vom_num +
      enroll_diar_fever + enroll_diar_fever_days +
      
      #Host characteristics
      comorbid_bin + comorbid_count +
      avemuac + wfazscore + lfazscore + wflzscore +
      
      #Sociodemographics
      dy1_ant_sex + agemchild + an_ses_quintile +
      an_tothhlt5 + enroll_cg_moth_ed_cat +
      water_drink_level + sanitation_level)^2, 
    data = X,
    family = family)
  # get predictions on newX
  pred <- predict(
    sl.cate.nopath2_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.nopath2 = sl.cate.nopath2_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.nopath2"
  # return the output
  return(out)
}
predict.SL.cate.nopath2 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.nopath2, newdata = newdata, type = 'response')
  return(pred)
}

# pathogen quantity, illness characteristics, malnutrition, and sociodemographic  
SL.cate.all <- function(Y, X, newX, family, ...){
  sl.cate.all_fit <- glm(Y ~ #Illness characteristics
                           dy1_scrn_vomitall + 
                           dy1_scrn_dehydr + enroll_diar_blood +
                           enroll_diar_blood_days + enroll_diar_loose_num +
                           enroll_diar_vom_days + enroll_diar_vom_num +
                           enroll_diar_fever + enroll_diar_fever_days +
                           
                           #Host characteristics
                           comorbid_bin + comorbid_count +
                           avemuac + wfazscore + lfazscore + wflzscore +
                           
                           #Sociodemographics
                           dy1_ant_sex + agemchild + an_ses_quintile +
                           an_tothhlt5 + enroll_cg_moth_ed_cat +
                           water_drink_level + sanitation_level +
                           
                           #pathogen_new (transformed CT value)
                           shigella_new + adenovirus_new + aeromonas_new + 
                           astrovirus_new + campylobacter_new + 
                           cryptosporidium_new + cyclospora_new + eaec_new +
                           e_bieneusi_new + e_histolytica_new + tepec_new + 
                           aepec_new + st_etec_new + lt_etec_new + giardia_new + 
                           h_pylori_new + isospora_new + norovirus_gi_new +
                           norovirus_gii_new + rotavirus_new + salmonella_new + 
                           sapovirus_new + v_cholerae_new +
                           
                           #pathogen_detect (binary)
                           shigella_bin + adenovirus_bin + 
                           aeromonas_bin + astrovirus_bin + 
                           campylobacter_bin + cryptosporidium_bin +
                           cyclospora_bin + eaec_bin + e_bieneusi_bin + 
                           e_histolytica_bin + tepec_bin + aepec_bin + 
                           st_etec_bin + lt_etec_bin + giardia_bin + 
                           h_pylori_bin + isospora_bin + 
                           norovirus_gi_bin + norovirus_gii_bin +
                           rotavirus_bin + salmonella_bin +
                           sapovirus_bin + v_cholerae_bin, 
                         data = X,
                         family = family)
  # get predictions on newX
  pred <- predict(
    sl.cate.all_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.all = sl.cate.all_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.all"
  # return the output
  return(out)
}
predict.SL.cate.all <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.all, newdata = newdata, type = 'response')
  return(pred)
}

# pathogen quantity, illness characteristics, malnutrition, and sociodemographic with pairwise interaction
SL.cate.all2 <- function(Y, X, newX, family, ...){
  sl.cate.all2_fit <- glm(Y ~ (#Illness characteristics
    dy1_scrn_vomitall + 
      dy1_scrn_dehydr + enroll_diar_blood +
      enroll_diar_blood_days + enroll_diar_loose_num +
      enroll_diar_vom_days + enroll_diar_vom_num +
      enroll_diar_fever + enroll_diar_fever_days +
      
      #Host characteristics
      comorbid_bin + comorbid_count +
      avemuac + wfazscore + lfazscore + wflzscore +
      
      #Sociodemographics
      dy1_ant_sex + agemchild + an_ses_quintile +
      an_tothhlt5 + enroll_cg_moth_ed_cat +
      water_drink_level + sanitation_level +
      
      #pathogen_new (transformed CT value)
      shigella_new + adenovirus_new + aeromonas_new + 
      astrovirus_new + campylobacter_new + 
      cryptosporidium_new + cyclospora_new + eaec_new +
      e_bieneusi_new + e_histolytica_new + tepec_new + 
      aepec_new + st_etec_new + lt_etec_new + giardia_new + 
      h_pylori_new + isospora_new + norovirus_gi_new +
      norovirus_gii_new + rotavirus_new + salmonella_new + 
      sapovirus_new + v_cholerae_new +
      
      #pathogen_detect (binary)
      shigella_bin + adenovirus_bin + 
      aeromonas_bin + astrovirus_bin + 
      campylobacter_bin + cryptosporidium_bin +
      cyclospora_bin + eaec_bin + e_bieneusi_bin + 
      e_histolytica_bin + tepec_bin + aepec_bin + 
      st_etec_bin + lt_etec_bin + giardia_bin + 
      h_pylori_bin + isospora_bin + 
      norovirus_gi_bin + norovirus_gii_bin +
      rotavirus_bin + salmonella_bin +
      sapovirus_bin + v_cholerae_bin)^2, 
    data = X,
    family = family)
  # get predictions on newX
  pred <- predict(
    sl.cate.all2_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.cate.all2 = sl.cate.all2_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.cate.all2"
  # return the output
  return(out)
}
predict.SL.cate.all2 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.cate.all2, newdata = newdata, type = 'response')
  return(pred)
}


# ------ Define CATE model superlearner library
sl.library.CATE <- c("SL.glm", "SL.glmnet", "SL.ranger", "SL.earth", "SL.xgboost", #"SL.glmnet.twoway",
                     "SL.cate.shig.glm",
                     "SL.cate.path", "SL.cate.path2",
                     "SL.cate.clin", "SL.cate.clin2",
                     "SL.cate.malsoc", "SL.cate.malsoc2",
                     "SL.cate.nopath", "SL.cate.nopath2",
                     "SL.cate.all", "SL.cate.all2")


# ------ Define variables in the comprehensive rule 
Z_lists <- c("dy1_scrn_vomitall", 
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