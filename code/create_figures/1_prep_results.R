# ------------------------------------------------------------------------------
# Read in results and to prepare visualization data frames
# ------------------------------------------------------------------------------

library(dplyr)
library(drotr)
library(here)
library(data.table)
library(stringr)
library(tidyr)

here::i_am("code/create_figures/1_prep_results.R")

# ------------------------------------------------------------------------------
# Overall Effects
# ------------------------------------------------------------------------------

  who_diar <- readRDS(here::here("results/overall_who_day3diar.RData"))
  who_hosp <- readRDS(here::here("results/overall_who_an_hosp90death.RData"))
  who_laz <- readRDS(here::here("results/overall_who_lazd90.RData"))
  
  who_effects <- list(who_diar, who_hosp, who_laz)
  
  az_diar <- readRDS(here::here("results/overall_az_day3diar.RData"))
  az_hosp <- readRDS(here::here("results/overall_az_an_hosp90death.RData"))
  az_laz <- readRDS(here::here("results/overall_az_lazd90.RData"))
  
  az_effects <- list(az_diar, az_hosp, az_laz)
  
  cipro_diar <- readRDS(here::here("results/overall_cipro_day3diar.RData"))
  cipro_hosp <- readRDS(here::here("results/overall_cipro_an_hosp90death.RData"))
  cipro_laz <- readRDS(here::here("results/overall_cipro_lazd90.RData"))
  
  cipro_effects <- list(cipro_diar, cipro_hosp, cipro_laz)
  
  cef_diar <- readRDS(here::here("results/overall_cef_day3diar.RData"))
  cef_hosp <- readRDS(here::here("results/overall_cef_an_hosp90death.RData"))
  cef_laz <- readRDS(here::here("results/overall_cef_lazd90.RData"))
  
  cef_effects <- list(cef_diar, cef_hosp, cef_laz)
  
  # Helper to extract the aggregated_results df from each otr_results object
  get_aggregated <- function(obj, antibiotic, outcome) {
    df <- obj[[1]]$aggregated_results
    df$antibiotic <- antibiotic
    df$outcome    <- outcome
    df
  }
  
  # Extract, label, and store subgroup effects
  overall_effects <- bind_rows(
    get_aggregated(who_diar,   "who",   "diar"),
    get_aggregated(who_hosp,   "who",   "hosp"),
    get_aggregated(who_laz,    "who",   "laz"),
    get_aggregated(az_diar,    "az",    "diar"),
    get_aggregated(az_hosp,    "az",    "hosp"),
    get_aggregated(az_laz,     "az",    "laz"),
    get_aggregated(cipro_diar, "cipro", "diar"),
    get_aggregated(cipro_hosp, "cipro", "hosp"),
    get_aggregated(cipro_laz,  "cipro", "laz"),
    get_aggregated(cef_diar,   "cef",   "diar"),
    get_aggregated(cef_hosp,   "cef",   "hosp"),
    get_aggregated(cef_laz,    "cef",   "laz")
  ) %>%
    select(antibiotic, outcome, threshold, subgroup_effect, se_subgroup_effect) %>%
    mutate(
      ci_lower = subgroup_effect - 1.96 * se_subgroup_effect,
      ci_upper = subgroup_effect + 1.96 * se_subgroup_effect
    )
  
  saveRDS(overall_effects, here::here("results/overall_effects.rds"))

# ------------------------------------------------------------------------------
# ABCD-learned Effects
# ------------------------------------------------------------------------------

  seeds <- c(150, 300, 450, 600, 750)
  allefgh_results <- list()
  
  # --- day3diar
  diar_results <- list()
  thresholds <- c("-0.06", "-0.07", "-0.08")
  
  for (th in thresholds) {
    for (seed in seeds) {
      key <- paste0(seed, "_", th)
      allefgh_results[[key]] <- readRDS(here::here("results/", paste0("unrestr_day3diar_",th,"_",seed,".RData")))
    }
    
    list_all_efgh <- lapply(seeds, function(s) allefgh_results[[paste0(s, "_", th)]])
    diar_results[[th]] <- average_across_seeds(list_all_efgh, as.numeric(th))
    
  }
  
  diar_df <- rbindlist(lapply(names(diar_results), function(th) {
    df <- diar_results[[th]]$results_table
    data.frame(
      outcome   = "diar",
      threshold = as.numeric(th),
      label     = rownames(df),
      estimate  = df$Estimate,
      se        = df$`Standard Error`,
      ci_lower  = df$`95% CI: Lower`,
      ci_upper  = df$`95% CI: Upper`
    )
  }))
  
  # --- hosp90death
  hosp_results <- list()
  thresholds <- c("-0.01", "-0.02", "-0.03")
  
  for (th in thresholds) {
    for (seed in seeds) {
      key <- paste0(seed, "_", th)
      allefgh_results[[key]] <- readRDS(here::here("results/", paste0("unrestr_an_hosp90death_",th,"_",seed,".RData")))
    }
    
    list_all_efgh <- lapply(seeds, function(s) allefgh_results[[paste0(s, "_", th)]])
    hosp_results[[th]] <- average_across_seeds(list_all_efgh, as.numeric(th))
    
  }
  
  hosp_df <- rbindlist(lapply(names(hosp_results), function(th) {
    df <- hosp_results[[th]]$results_table
    data.frame(
      outcome   = "hosp",
      threshold = as.numeric(th),
      label     = rownames(df),
      estimate  = df$Estimate,
      se        = df$`Standard Error`,
      ci_lower  = df$`95% CI: Lower`,
      ci_upper  = df$`95% CI: Upper`
    )
  }))
  
  # --- lazd90
  laz_results <- list()
  thresholds <- c("0.05", "0.06", "0.07")
  
  for (th in thresholds) {
    for (seed in seeds) {
      key <- paste0(seed, "_", th)
      allefgh_results[[key]] <- readRDS(here::here("results/", paste0("unrestr_lazd90_",th,"_",seed,".RData")))
    }
    
    list_all_efgh <- lapply(seeds, function(s) allefgh_results[[paste0(s, "_", th)]])
    laz_results[[th]] <- average_across_seeds(list_all_efgh, as.numeric(th))
    
  }
  
  laz_df <- rbindlist(lapply(names(laz_results), function(th) {
    df <- laz_results[[th]]$results_table
    data.frame(
      outcome   = "laz",
      threshold = as.numeric(th),
      label     = rownames(df),
      estimate  = df$Estimate,
      se        = df$`Standard Error`,
      ci_lower  = df$`95% CI: Lower`,
      ci_upper  = df$`95% CI: Upper`
    )
  }))
  
  # --- Combine results
  abcd_learned_effects <- rbind(diar_df, hosp_df, laz_df)
  
  abcd_learned_effects <- abcd_learned_effects %>%
    mutate(label = ifelse(label == "E[Y(1) | d(Z) = 1]", "y1_among_rec",
                   ifelse(label == "E[Y(0) | d(Z) = 1]", "y0_among_rec",
                   ifelse(label == "E[d(Z) = 1]", "prop_rec",
                   ifelse(label == "E[Y(1) - Y(0) | d(Z) = 1]", "avg_benefit_among_rec",
                   ifelse(label == "E[Y(1) - Y(0) | d(Z) = 0]", "avg_benefit_among_not",
                   ifelse(label == "E[Y(d) - Y(0)]", "avg_benefit_of_rule",
                   ifelse(label == "E[Y(1) - Y(0) | d(Z) = 1] - E[Y(1) - Y(0) | d(Z) = 0]", "diff_in_benefit", label))))))))
  
  saveRDS(abcd_learned_effects, here::here("results/abcd_learned_effects.rds"))


# ------------------------------------------------------------------------------
# Clinician-prescribed Effects
# ------------------------------------------------------------------------------
"yellow"
  prescribed_diar <- readRDS(here::here("results/treat_prescribed_who_diar.RData"))
  prescribed_hosp <- readRDS(here::here("results/treat_prescribed_who_hosp.RData"))
  prescribed_laz <- readRDS(here::here("results/treat_prescribed_who_laz.RData"))
  
  objects <- list(
    diar = prescribed_diar,
    laz  = prescribed_laz,
    hosp = prescribed_hosp
  )
  
  output_dfs <- list(
    diar = NULL,
    laz  = NULL,
    hosp = NULL
  )
  
  for (obj_name in names(objects)) {
    for (thresh in names(objects[[obj_name]])) {
      
      agg <- objects[[obj_name]][[thresh]]$aggregated_results
      
      # Build long format manually, one row per label
      rows <- data.frame(
        outcome   = obj_name,
        threshold = agg$threshold,
        label = c(
          "y1_among_rec",
          "y0_among_rec",
          "prop_rec",
          "avg_benefit_among_rec",
          "avg_benefit_among_not",
          "avg_benefit_of_rule",
          "diff_in_benefit"
        ),
        estimate = c(
          agg$aiptw_EY_Ad_dZ1,
          agg$aiptw_EY_A0_dZ1,
          agg$E_dZ1,
          agg$subgroup_effect,
          agg$subgroup_effect_dZ0,
          agg$treatment_effect,
          agg$compare_subgroup_effect
        ),
        se = c(
          agg$se_aiptw_EY_Ad_dZ1,
          agg$se_aiptw_EY_A0_dZ1,
          agg$se_E_dZ1,
          agg$se_subgroup_effect,
          agg$se_subgroup_effect_dZ0,
          agg$se_treatment_effect,
          agg$se_compare_subgroup_effect
        ),
        stringsAsFactors = FALSE
      )
      
      rows$ci_lower <- rows$estimate - 1.96 * rows$se
      rows$ci_upper <- rows$estimate + 1.96 * rows$se
      
      output_dfs[[obj_name]] <- rbind(output_dfs[[obj_name]], rows)
    }
  }
  
  # --- Combine results
  prescribed_effects <- rbind(output_dfs$diar, output_dfs$hosp, output_dfs$laz)
  
  saveRDS(prescribed_effects, here::here("results/prescribed_effects.rds"))
  
  
# ------------------------------------------------------------------------------
# EFGH-learned Effects
# ------------------------------------------------------------------------------
  
  # Day 3 Diarrhea
  seeds <- c(150, 300, 450, 600, 750)
  efgh_result <- list()
  
  for (seed in seeds) {
    efgh_result[[as.character(seed)]] <- readRDS(here::here("results/", paste0("results_day3diar_", seed, ".RData")))
  }
    
  allefgh_150 <- efgh_result[["150"]]
  allefgh_300 <- efgh_result[["300"]]
  allefgh_450 <- efgh_result[["450"]]
  allefgh_600 <- efgh_result[["600"]]
  allefgh_750 <- efgh_result[["750"]]
  
  list_all_efgh <- list(allefgh_150, allefgh_300, allefgh_450, allefgh_600, allefgh_750)
  
  thresholds <- c(-0.06, -0.07, -0.08)
  
  diar_results <- list()
  
  for (th in thresholds) {
    diar_results[[as.character(th)]] <- average_across_seeds(list_all_efgh, th)
  }
  
  diar_df <- rbindlist(lapply(names(diar_results), function(th) {
    df <- diar_results[[th]]$results_table
    data.frame(
      outcome   = "diar",
      threshold = as.numeric(th),
      label     = rownames(df),
      estimate  = df$Estimate,
      se        = df$`Standard Error`,
      ci_lower  = df$`95% CI: Lower`,
      ci_upper  = df$`95% CI: Upper`
    )
  }))
  
  # Hosp90Death
  seeds <- c(150, 300, 450, 600, 750)
  efgh_result <- list()
  
  for (seed in seeds) {
    efgh_result[[as.character(seed)]] <- readRDS(here::here("results/", paste0("results_an_hosp90death_", seed, ".RData")))
  }
  
  allefgh_150 <- efgh_result[["150"]]
  allefgh_300 <- efgh_result[["300"]]
  allefgh_450 <- efgh_result[["450"]]
  allefgh_600 <- efgh_result[["600"]]
  allefgh_750 <- efgh_result[["750"]]
  
  list_all_efgh <- list(allefgh_150, allefgh_300, allefgh_450, allefgh_600, allefgh_750)
  
  thresholds <- c(-0.01, -0.02, -0.03)
  
  hosp_results <- list()
  
  for (th in thresholds) {
    hosp_results[[as.character(th)]] <- average_across_seeds(list_all_efgh, th)
  }
  
  hosp_df <- rbindlist(lapply(names(hosp_results), function(th) {
    df <- hosp_results[[th]]$results_table
    data.frame(
      outcome   = "hosp",
      threshold = as.numeric(th),
      label     = rownames(df),
      estimate  = df$Estimate,
      se        = df$`Standard Error`,
      ci_lower  = df$`95% CI: Lower`,
      ci_upper  = df$`95% CI: Upper`
    )
  }))
  
  
  # Lazd90
  seeds <- c(150, 300, 450, 600, 750)
  efgh_result <- list()
  
  for (seed in seeds) {
    efgh_result[[as.character(seed)]] <- readRDS(here::here("results/", paste0("results_lazd90_", seed, ".RData")))
  }
  
  allefgh_150 <- efgh_result[["150"]]
  allefgh_300 <- efgh_result[["300"]]
  allefgh_450 <- efgh_result[["450"]]
  allefgh_600 <- efgh_result[["600"]]
  allefgh_750 <- efgh_result[["750"]]
  
  list_all_efgh <- list(allefgh_150, allefgh_300, allefgh_450, allefgh_600, allefgh_750)
  
  thresholds <- c(0.05, 0.06, 0.07)
  
  laz_results <- list()
  
  for (th in thresholds) {
    laz_results[[as.character(th)]] <- average_across_seeds(list_all_efgh, th)
  }
  
  laz_df <- rbindlist(lapply(names(laz_results), function(th) {
    df <- laz_results[[th]]$results_table
    data.frame(
      outcome   = "laz",
      threshold = as.numeric(th),
      label     = rownames(df),
      estimate  = df$Estimate,
      se        = df$`Standard Error`,
      ci_lower  = df$`95% CI: Lower`,
      ci_upper  = df$`95% CI: Upper`
    )
  }))
  
  # --- Combine results (as df)
  efgh_denovo_effects <- rbind(diar_df, hosp_df, laz_df)
  
  efgh_denovo_effects <- efgh_denovo_effects %>%
    mutate(label = ifelse(label == "E[Y(1) | d(Z) = 1]", "y1_among_rec",
                          ifelse(label == "E[Y(0) | d(Z) = 1]", "y0_among_rec",
                                 ifelse(label == "E[d(Z) = 1]", "prop_rec",
                                        ifelse(label == "E[Y(1) - Y(0) | d(Z) = 1]", "avg_benefit_among_rec",
                                               ifelse(label == "E[Y(1) - Y(0) | d(Z) = 0]", "avg_benefit_among_not",
                                                      ifelse(label == "E[Y(d) - Y(0)]", "avg_benefit_of_rule",
                                                             ifelse(label == "E[Y(1) - Y(0) | d(Z) = 1] - E[Y(1) - Y(0) | d(Z) = 0]", "diff_in_benefit", label))))))))
  
  
  saveRDS(efgh_denovo_effects, here::here("results/efgh_denovo_effects.rds"))
  
  
# ------------------------------------------------------------------------------
# ABCD-learned Effects, restricted dataset
# ------------------------------------------------------------------------------
  
  seeds <- c(150, 300, 450, 600, 750)
  allefgh_results <- list()
  
  # --- day3diar
  diar_results <- list()
  thresholds <- c("-0.06", "-0.07", "-0.08")
  
  for (th in thresholds) {
    for (seed in seeds) {
      key <- paste0(seed, "_", th)
      allefgh_results[[key]] <- readRDS(here::here("results/", paste0("restr_day3diar_",th,"_",seed,".RData")))
    }
    
    list_all_efgh <- lapply(seeds, function(s) allefgh_results[[paste0(s, "_", th)]])
    diar_results[[th]] <- average_across_seeds(list_all_efgh, as.numeric(th))
    
  }
  
  diar_df <- rbindlist(lapply(names(diar_results), function(th) {
    df <- diar_results[[th]]$results_table
    data.frame(
      outcome   = "diar",
      threshold = as.numeric(th),
      label     = rownames(df),
      estimate  = df$Estimate,
      se        = df$`Standard Error`,
      ci_lower  = df$`95% CI: Lower`,
      ci_upper  = df$`95% CI: Upper`
    )
  }))
  
  # --- hosp90death
  hosp_results <- list()
  thresholds <- c("-0.01", "-0.02", "-0.03")
  
  for (th in thresholds) {
    for (seed in seeds) {
      key <- paste0(seed, "_", th)
      allefgh_results[[key]] <- readRDS(here::here("results/", paste0("restr_an_hosp90death_",th,"_",seed,".RData")))
    }
    
    list_all_efgh <- lapply(seeds, function(s) allefgh_results[[paste0(s, "_", th)]])
    hosp_results[[th]] <- average_across_seeds(list_all_efgh, as.numeric(th))
    
  }
  
  hosp_df <- rbindlist(lapply(names(hosp_results), function(th) {
    df <- hosp_results[[th]]$results_table
    data.frame(
      outcome   = "hosp",
      threshold = as.numeric(th),
      label     = rownames(df),
      estimate  = df$Estimate,
      se        = df$`Standard Error`,
      ci_lower  = df$`95% CI: Lower`,
      ci_upper  = df$`95% CI: Upper`
    )
  }))
  
  # --- lazd90
  laz_results <- list()
  thresholds <- c("0.05", "0.06", "0.07")
  
  for (th in thresholds) {
    for (seed in seeds) {
      key <- paste0(seed, "_", th)
      allefgh_results[[key]] <- readRDS(here::here("results/", paste0("restr_lazd90_",th,"_",seed,".RData")))
    }
    
    list_all_efgh <- lapply(seeds, function(s) allefgh_results[[paste0(s, "_", th)]])
    laz_results[[th]] <- average_across_seeds(list_all_efgh, as.numeric(th))
    
  }
  
  laz_df <- rbindlist(lapply(names(laz_results), function(th) {
    df <- laz_results[[th]]$results_table
    data.frame(
      outcome   = "laz",
      threshold = as.numeric(th),
      label     = rownames(df),
      estimate  = df$Estimate,
      se        = df$`Standard Error`,
      ci_lower  = df$`95% CI: Lower`,
      ci_upper  = df$`95% CI: Upper`
    )
  }))
  
  # --- Combine results
  abcd_restricted_effects <- rbind(diar_df, hosp_df, laz_df)
  
  abcd_restricted_effects <- abcd_restricted_effects %>%
    mutate(label = ifelse(label == "E[Y(1) | d(Z) = 1]", "y1_among_rec",
                          ifelse(label == "E[Y(0) | d(Z) = 1]", "y0_among_rec",
                                 ifelse(label == "E[d(Z) = 1]", "prop_rec",
                                        ifelse(label == "E[Y(1) - Y(0) | d(Z) = 1]", "avg_benefit_among_rec",
                                               ifelse(label == "E[Y(1) - Y(0) | d(Z) = 0]", "avg_benefit_among_not",
                                                      ifelse(label == "E[Y(d) - Y(0)]", "avg_benefit_of_rule",
                                                             ifelse(label == "E[Y(1) - Y(0) | d(Z) = 1] - E[Y(1) - Y(0) | d(Z) = 0]", "diff_in_benefit", label))))))))
  
  saveRDS(abcd_restricted_effects, here::here("results/abcd_restricted_effects.rds"))
