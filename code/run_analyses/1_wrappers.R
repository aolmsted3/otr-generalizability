# ------------------------------------------------------------------------------
# SuperLearner wrappers for OTR generalizability analysis
# ------------------------------------------------------------------------------

#--- Dropped in SL wrappers due to computation limitations
.SL.require <- function(package, message = paste('loading required package (', package, ') failed', sep = '')) {
  if(!requireNamespace(package, quietly = FALSE)) {
    stop(message, call. = FALSE)
  }
  invisible(TRUE)
}

SL.glmnet.twoway <- function (
    Y, X, newX, family, obsWeights, id, alpha = 1, nfolds = 10,
    nlambda = 100, useMin = TRUE, loss = "deviance", ...
){
  .SL.require("glmnet")
  if (!is.matrix(X)) {
    X <- model.matrix(~-1 + .^2, X)
    newX <- model.matrix(~-1 + .^2, newX)
  }
  fitCV <- glmnet::cv.glmnet(x = X, y = Y, weights = obsWeights,
                             lambda = NULL, type.measure = loss, nfolds = nfolds,
                             family = family$family, alpha = alpha, nlambda = nlambda,
                             ...)
  pred <- predict(fitCV, newx = newX, type = "response", s = ifelse(useMin,
                                                                    "lambda.min", "lambda.1se"))
  fit <- list(object = fitCV, useMin = useMin)
  class(fit) <- "SL.glmnet.twoway"
  out <- list(pred = pred, fit = fit)
  return(out)
}
predict.SL.glmnet.twoway <- function (
    object, newdata, remove_extra_cols = TRUE,
    add_missing_cols = TRUE, ...
){
  .SL.require("glmnet")
  if (!is.matrix(newdata)) {
    newdata <- model.matrix(~-1 + .^2, newdata)
  }
  original_cols = rownames(object$object$glmnet.fit$beta)
  if (remove_extra_cols) {
    extra_cols = setdiff(colnames(newdata), original_cols)
    if (length(extra_cols) > 0) {
      warning(paste("Removing extra columns in prediction data:",
                    paste(extra_cols, collapse = ", ")))
      newdata = newdata[, !colnames(newdata) %in% extra_cols,
                        drop = FALSE]
    }
  }
  if (add_missing_cols) {
    missing_cols = setdiff(original_cols, colnames(newdata))
    if (length(missing_cols) > 0) {
      warning(paste("Adding missing columns in prediction data:",
                    paste(missing_cols, collapse = ", ")))
      new_cols = matrix(0, nrow = nrow(newdata), ncol = length(missing_cols))
      colnames(new_cols) = missing_cols
      newdata = cbind(newdata, new_cols)
      newdata = newdata[, original_cols, drop = FALSE]
    }
  }
  pred <- predict(object$object, newx = newdata, type = "response",
                  s = ifelse(object$useMin, "lambda.min", "lambda.1se"))
  return(pred)
}

# ------------------------------------------------------------------------------
# Define outcome models
# ------------------------------------------------------------------------------

# interaction for site and rotavirus
SL.outcome.1 <- function(Y, X, newX, family, obsWeights, ...){
  sl.outcome.1_fit <- glm(Y ~ an_grp_01 +
                            #Enrollment characteristics
                            site +  
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 +
                            month_en + rotaseason +
                            
                            #Illness characteristics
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
                            sapovirus_bin + v_cholerae_bin +
                            
                            #Intxn terms
                            an_grp_01*site +
                            an_grp_01*rotavirus_new + an_grp_01*rotavirus_bin, 
                          data = X,
                          family = family,
                          weights = obsWeights)
  pred <- predict(sl.outcome.1_fit, newdata = newX, type = 'response')
  fit <- list(fitted_model.outcome.1 = sl.outcome.1_fit)
  out <- list(pred = pred, fit = fit)
  class(out$fit) <- "SL.outcome.1"
  return(out)
}
predict.SL.outcome.1 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.1, newdata = newdata, type = 'response')
  return(pred)
}

# interaction for site and shigella 
SL.outcome.2 <- function(Y, X, newX, family, ...){
  sl.outcome.2_fit <- glm(Y ~  an_grp_01 +
                            
                            #Enrollment characteristics
                            site + 
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 +
                            month_en + rotaseason +
                            
                            #Illness characteristics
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
                            sapovirus_bin + v_cholerae_bin +
                            
                            #Intxn terms
                            an_grp_01*site +
                            an_grp_01*shigella_new + an_grp_01*shigella_bin,
                          
                          data = X,
                          family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.2_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.2 = sl.outcome.2_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.2"
  # return the output
  return(out)
}
predict.SL.outcome.2 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.2, newdata = newdata, type = 'response')
  return(pred)
}

# interaction for site and rotavirus SEASON 
SL.outcome.3 <- function(Y, X, newX, family, ...){
  sl.outcome.3_fit <- glm(Y ~  an_grp_01 +
                            
                            #Enrollment characteristics
                            site +  
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 +
                            month_en + rotaseason +
                            
                            #Illness characteristics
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
                            sapovirus_bin + v_cholerae_bin +
                            
                            #Intxn terms
                            an_grp_01*site +
                            an_grp_01*rotaseason, 
                          data = X,
                          family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.3_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.3 = sl.outcome.3_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.3"
  # return the output
  return(out)
}
predict.SL.outcome.3 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.3, newdata = newdata, type = 'response')
  return(pred)
}
# rotaseason through interaction by month 
SL.outcome.11 <- function(Y, X, newX, family, ...){
  sl.outcome.11_fit <- glm(Y ~  an_grp_01 +
                             
                             #Enrollment characteristics
                             site +  
                             fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                             fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                             fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                             fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                             fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                             fac_71 + fac_72 +
                             month_en + rotaseason +
                             
                             #Illness characteristics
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
                             sapovirus_bin + v_cholerae_bin +
                             
                             #Intxn terms
                             an_grp_01*site +
                             an_grp_01*month_en, 
                           data = X,
                           family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.11_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.11 = sl.outcome.11_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.11"
  # return the output
  return(out)
}
predict.SL.outcome.11 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.11, newdata = newdata, type = 'response')
  return(pred)
}

# interaction for site, rotavirus, and shigella 
SL.outcome.4 <- function(Y, X, newX, family, ...){
  sl.outcome.4_fit <- glm(Y ~  an_grp_01 +
                            
                            #Enrollment characteristics
                            site +  
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 +
                            month_en + rotaseason +
                            
                            #Illness characteristics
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
                            sapovirus_bin + v_cholerae_bin +
                            
                            #Intxn terms
                            an_grp_01*site +
                            an_grp_01*rotavirus_new + an_grp_01*rotavirus_bin + 
                            an_grp_01*shigella_new + an_grp_01*shigella_bin, 
                          data = X,
                          family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.4_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.4 = sl.outcome.4_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.4"
  # return the output
  return(out)
}
predict.SL.outcome.4 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.4, newdata = newdata, type = 'response')
  return(pred)
}

# interaction for site and pathogen quantities (ct/detection) 
SL.outcome.5 <- function(Y, X, newX, family, ...){
  sl.outcome.5_fit <- glm(Y ~  an_grp_01 +
                            
                            #Enrollment characteristics
                            site +  
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 + 
                            month_en + rotaseason +
                            
                            #Illness characteristics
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
                            sapovirus_bin + v_cholerae_bin +
                            
                            #Intxn terms
                            an_grp_01*site +
                            
                            an_grp_01*shigella_new + an_grp_01*adenovirus_new + an_grp_01*aeromonas_new + 
                            an_grp_01*astrovirus_new + an_grp_01*campylobacter_new + 
                            an_grp_01*cryptosporidium_new + an_grp_01*cyclospora_new + an_grp_01*eaec_new +
                            an_grp_01*e_bieneusi_new + an_grp_01*e_histolytica_new + an_grp_01*tepec_new + 
                            an_grp_01*aepec_new + an_grp_01*st_etec_new + an_grp_01*lt_etec_new + an_grp_01*giardia_new + 
                            an_grp_01*h_pylori_new + an_grp_01*isospora_new + an_grp_01*norovirus_gi_new +
                            an_grp_01*norovirus_gii_new + an_grp_01*rotavirus_new + an_grp_01*salmonella_new + 
                            an_grp_01*sapovirus_new + an_grp_01*v_cholerae_new +
                            
                            an_grp_01*shigella_bin + an_grp_01*adenovirus_bin + 
                            an_grp_01*aeromonas_bin + an_grp_01*astrovirus_bin + 
                            an_grp_01*campylobacter_bin + an_grp_01*cryptosporidium_bin +
                            an_grp_01*cyclospora_bin + an_grp_01*eaec_bin + an_grp_01*e_bieneusi_bin + 
                            an_grp_01*e_histolytica_bin + an_grp_01*tepec_bin + an_grp_01*aepec_bin + 
                            an_grp_01*st_etec_bin + an_grp_01*lt_etec_bin + an_grp_01*giardia_bin + 
                            an_grp_01*h_pylori_bin + an_grp_01*isospora_bin + 
                            an_grp_01*norovirus_gi_bin + an_grp_01*norovirus_gii_bin +
                            an_grp_01*rotavirus_bin + an_grp_01*salmonella_bin +
                            an_grp_01*sapovirus_bin + an_grp_01*v_cholerae_bin,
                          data = X,
                          family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.5_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.5 = sl.outcome.5_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.5"
  # return the output
  return(out)
}
predict.SL.outcome.5 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.5, newdata = newdata, type = 'response')
  return(pred)
}

# interaction for site and vomiting 
SL.outcome.6 <- function(Y, X, newX, family, ...){
  sl.outcome.6_fit <- glm(Y ~  an_grp_01 +
                            
                            #Enrollment characteristics
                            site +  
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 + 
                            month_en + rotaseason +
                            
                            #Illness characteristics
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
                            sapovirus_bin + v_cholerae_bin +
                            
                            #Intxn terms
                            an_grp_01*site +
                            an_grp_01*dy1_scrn_vomitall, 
                          data = X,
                          family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.6_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.6 = sl.outcome.6_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.6"
  # return the output
  return(out)
}
predict.SL.outcome.6 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.6, newdata = newdata, type = 'response')
  return(pred)
}

# interaction for site, pathogens, and illness characteristics 
SL.outcome.7 <- function(Y, X, newX, family, ...){
  sl.outcome.7_fit <- glm(Y ~  an_grp_01 +
                            
                            #Enrollment characteristics
                            site +  
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 +
                            month_en + rotaseason +
                            
                            #Illness characteristics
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
                            sapovirus_bin + v_cholerae_bin +
                            
                            #Intxn terms
                            an_grp_01*site +
                            
                            an_grp_01*shigella_new + an_grp_01*adenovirus_new + an_grp_01*aeromonas_new + 
                            an_grp_01*astrovirus_new + an_grp_01*campylobacter_new + 
                            an_grp_01*cryptosporidium_new + an_grp_01*cyclospora_new + an_grp_01*eaec_new +
                            an_grp_01*e_bieneusi_new + an_grp_01*e_histolytica_new + an_grp_01*tepec_new + 
                            an_grp_01*aepec_new + an_grp_01*st_etec_new + an_grp_01*lt_etec_new + an_grp_01*giardia_new + 
                            an_grp_01*h_pylori_new + an_grp_01*isospora_new + an_grp_01*norovirus_gi_new +
                            an_grp_01*norovirus_gii_new + an_grp_01*rotavirus_new + an_grp_01*salmonella_new + 
                            an_grp_01*sapovirus_new + an_grp_01*v_cholerae_new +
                            
                            an_grp_01*shigella_bin + an_grp_01*adenovirus_bin + 
                            an_grp_01*aeromonas_bin + an_grp_01*astrovirus_bin + 
                            an_grp_01*campylobacter_bin + an_grp_01*cryptosporidium_bin +
                            an_grp_01*cyclospora_bin + an_grp_01*eaec_bin + an_grp_01*e_bieneusi_bin + 
                            an_grp_01*e_histolytica_bin + an_grp_01*tepec_bin + an_grp_01*aepec_bin + 
                            an_grp_01*st_etec_bin + an_grp_01*lt_etec_bin + an_grp_01*giardia_bin + 
                            an_grp_01*h_pylori_bin + an_grp_01*isospora_bin + 
                            an_grp_01*norovirus_gi_bin + an_grp_01*norovirus_gii_bin +
                            an_grp_01*rotavirus_bin + an_grp_01*salmonella_bin +
                            an_grp_01*sapovirus_bin + an_grp_01*v_cholerae_bin +
                            
                            an_grp_01*dy1_scrn_vomitall + 
                            an_grp_01*dy1_scrn_dehydr + an_grp_01*enroll_diar_blood +
                            an_grp_01*enroll_diar_blood_days + an_grp_01*enroll_diar_loose_num +
                            an_grp_01*enroll_diar_vom_days + an_grp_01*enroll_diar_vom_num +
                            an_grp_01*enroll_diar_fever + an_grp_01*enroll_diar_fever_days,
                          data = X,
                          family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.7_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.7 = sl.outcome.7_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.7"
  # return the output
  return(out)
}
predict.SL.outcome.7 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.7, newdata = newdata, type = 'response')
  return(pred)
}

# interaction for site, host/malnutrition, and sociodemographics 
SL.outcome.8 <- function(Y, X, newX, family, ...){
  sl.outcome.8_fit <- glm(Y ~  an_grp_01 +
                            #Enrollment characteristics
                            site +  
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 + 
                            month_en + rotaseason +
                            
                            #Illness characteristics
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
                            sapovirus_bin + v_cholerae_bin +
                            
                            #Intxn terms
                            an_grp_01*site +
                            
                            an_grp_01*comorbid_bin + an_grp_01*comorbid_count +
                            an_grp_01*avemuac + an_grp_01*wfazscore + an_grp_01*lfazscore +
                            an_grp_01*wflzscore + 
                            
                            an_grp_01*dy1_ant_sex + an_grp_01*agemchild +
                            an_grp_01*an_ses_quintile + an_grp_01*an_tothhlt5 +
                            an_grp_01*enroll_cg_moth_ed_cat + an_grp_01*water_drink_level + 
                            an_grp_01*sanitation_level,
                          
                          data = X,
                          family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.8_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.8 = sl.outcome.8_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.8"
  # return the output
  return(out)
}
predict.SL.outcome.8 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.8, newdata = newdata, type = 'response')
  return(pred)
}

# interaction for site, illness characteristics, host/malnutrition, and sociodemographics 
SL.outcome.9 <- function(Y, X, newX, family, ...){
  sl.outcome.9_fit <- glm(Y ~  an_grp_01 +
                            
                            #Enrollment characteristics
                            site +  
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 +
                            month_en + rotaseason +
                            
                            #Illness characteristics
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
                            sapovirus_bin + v_cholerae_bin +
                            
                            #Intxn terms
                            an_grp_01*site +
                            
                            an_grp_01*dy1_scrn_vomitall + 
                            an_grp_01*dy1_scrn_dehydr + an_grp_01*enroll_diar_blood +
                            an_grp_01*enroll_diar_blood_days + an_grp_01*enroll_diar_loose_num +
                            an_grp_01*enroll_diar_vom_days + an_grp_01*enroll_diar_vom_num +
                            an_grp_01*enroll_diar_fever + an_grp_01*enroll_diar_fever_days +
                            
                            an_grp_01*comorbid_bin + an_grp_01*comorbid_count +
                            an_grp_01*avemuac + an_grp_01*wfazscore + an_grp_01*lfazscore +
                            an_grp_01*wflzscore +
                            
                            an_grp_01*dy1_ant_sex + an_grp_01*agemchild +
                            an_grp_01*an_ses_quintile + an_grp_01*an_tothhlt5 +
                            an_grp_01*enroll_cg_moth_ed_cat + an_grp_01*water_drink_level + 
                            an_grp_01*sanitation_level,
                          
                          data = X,
                          family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.9_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.9 = sl.outcome.9_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.9"
  # return the output
  return(out)
}
predict.SL.outcome.9 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.9, newdata = newdata, type = 'response')
  return(pred)
}

# interaction for site, pathogens, illness characteristics, host/malnutrition, and sociodemographics 
SL.outcome.10 <- function(Y, X, newX, family, ...){
  sl.outcome.10_fit <- glm(Y ~  an_grp_01 +
                             
                             #Enrollment characteristics
                             site +  
                             fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                             fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                             fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                             fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                             fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                             fac_71 + fac_72 +
                             month_en + rotaseason +
                             
                             #Illness characteristics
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
                             sapovirus_bin + v_cholerae_bin +
                             
                             #Intxn terms
                             an_grp_01*site +
                             
                             an_grp_01*shigella_new + an_grp_01*adenovirus_new + an_grp_01*aeromonas_new + 
                             an_grp_01*astrovirus_new + an_grp_01*campylobacter_new + 
                             an_grp_01*cryptosporidium_new + an_grp_01*cyclospora_new + an_grp_01*eaec_new +
                             an_grp_01*e_bieneusi_new + an_grp_01*e_histolytica_new + an_grp_01*tepec_new + 
                             an_grp_01*aepec_new + an_grp_01*st_etec_new + an_grp_01*lt_etec_new + an_grp_01*giardia_new + 
                             an_grp_01*h_pylori_new + an_grp_01*isospora_new + an_grp_01*norovirus_gi_new +
                             an_grp_01*norovirus_gii_new + an_grp_01*rotavirus_new + an_grp_01*salmonella_new + 
                             an_grp_01*sapovirus_new + an_grp_01*v_cholerae_new +
                             
                             an_grp_01*shigella_bin + an_grp_01*adenovirus_bin + 
                             an_grp_01*aeromonas_bin + an_grp_01*astrovirus_bin + 
                             an_grp_01*campylobacter_bin + an_grp_01*cryptosporidium_bin +
                             an_grp_01*cyclospora_bin + an_grp_01*eaec_bin + an_grp_01*e_bieneusi_bin + 
                             an_grp_01*e_histolytica_bin + an_grp_01*tepec_bin + an_grp_01*aepec_bin + 
                             an_grp_01*st_etec_bin + an_grp_01*lt_etec_bin + an_grp_01*giardia_bin + 
                             an_grp_01*h_pylori_bin + an_grp_01*isospora_bin + 
                             an_grp_01*norovirus_gi_bin + an_grp_01*norovirus_gii_bin +
                             an_grp_01*rotavirus_bin + an_grp_01*salmonella_bin +
                             an_grp_01*sapovirus_bin + an_grp_01*v_cholerae_bin +
                             
                             an_grp_01*dy1_scrn_vomitall + 
                             an_grp_01*dy1_scrn_dehydr + an_grp_01*enroll_diar_blood +
                             an_grp_01*enroll_diar_blood_days + an_grp_01*enroll_diar_loose_num +
                             an_grp_01*enroll_diar_vom_days + an_grp_01*enroll_diar_vom_num +
                             an_grp_01*enroll_diar_fever + an_grp_01*enroll_diar_fever_days +
                             
                             an_grp_01*comorbid_bin + an_grp_01*comorbid_count +
                             an_grp_01*avemuac + an_grp_01*wfazscore + an_grp_01*lfazscore +
                             an_grp_01*wflzscore +
                             
                             an_grp_01*dy1_ant_sex + an_grp_01*agemchild +
                             an_grp_01*an_ses_quintile + an_grp_01*an_tothhlt5 +
                             an_grp_01*enroll_cg_moth_ed_cat + an_grp_01*water_drink_level + 
                             an_grp_01*sanitation_level,
                           
                           data = X,
                           family = family)
  # get predictions on newX
  pred <- predict(
    sl.outcome.10_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.outcome.10 = sl.outcome.10_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.outcome.10"
  # return the output
  return(out)
}
predict.SL.outcome.10 <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.outcome.10, newdata = newdata, type = 'response')
  return(pred)
}

# ------------------------------------------------------------------------------
# Define treatment models (0. wrappers)
# ------------------------------------------------------------------------------

SL.treatment <- function(Y, X, newX, family, ...){
  sl.treatment_fit <- glm(Y ~ 
                            #Enrollment characteristics
                            site +   
                            fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                            fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                            fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                            fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                            fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                            fac_71 + fac_72 + month_en + rotaseason +
                            
                            #Illness characteristics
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
    sl.treatment_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.treatment = sl.treatment_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.treatment"
  # return the output
  return(out)
}
predict.SL.treatment <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.treatment, newdata = newdata, type = 'response')
  return(pred)
}

# ------------------------------------------------------------------------------
# Define missingness models (for outcome) (0. wrappers)
# ------------------------------------------------------------------------------

SL.missing <- function(Y, X, newX, family, ...){
  sl.missing_fit <- glm(Y ~ 
                          #Enrollment characteristics
                          site +   
                          fac_12 + fac_14 + fac_15 + fac_21 + fac_22 +
                          fac_24 + fac_25 + fac_27 + fac_29 + fac_31 +  
                          fac_41 + fac_42 + fac_43 + fac_44 + fac_51 + 
                          fac_52 + fac_53 + fac_54 + fac_55 + fac_56 + 
                          fac_61 + fac_62 + fac_63 + fac_64 + fac_65 + 
                          fac_71 + fac_72 + month_en + rotaseason +
                          
                          #Illness characteristics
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
    sl.missing_fit, newdata = newX, type = 'response'
  )
  # format the output as named list
  fit <- list(fitted_model.missing = sl.missing_fit)
  out <- list(fit = fit, pred = pred)
  # give the object a class
  class(out$fit) <- "SL.missing"
  # return the output
  return(out)
}
predict.SL.missing <- function(object, newdata, ...){
  pred <- predict(object$fitted_model.missing, newdata = newdata, type = 'response')
  return(pred)
}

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