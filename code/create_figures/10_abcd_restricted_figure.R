# ------------------------------------------------------------------------------
# Average treatment effects in EFGH under ABCD-learned antibiotic treatment
# rules, restricted by ABCD trial enrollment criteria
# ------------------------------------------------------------------------------

library(dplyr)
library(here)
library(ggplot2)
library(stringr)
library(patchwork)
library(ggtext)
library(ggh4x)

here::i_am("code/create_figures/10_abcd_restricted_figure.R")

abcd_restricted <- readRDS(here::here("results/abcd_restricted_effects.rds")) %>%
  filter(
      (outcome == "diar" & threshold == -0.07) |
      (outcome == "hosp" & threshold == -0.02) |
      (outcome == "laz"  & threshold ==  0.06)
  ) %>%
  filter(label %in% c("avg_benefit_among_rec", "avg_benefit_among_not", "prop_rec")) %>%
  pivot_wider(names_from = label, values_from = c(estimate, se, ci_lower, ci_upper)) %>%
  mutate(
    Rule_outcome = case_when(
      outcome == "diar" ~ "Day 3 Diarrhea",
      outcome == "hosp" ~ "Day 90 Hospitalization or Death",
      outcome == "laz"  ~ "Day 90 Length-for-Age Z-Score"
    ),
    prop_label_rec = estimate_prop_rec,
    prop_label_not = 1 - estimate_prop_rec
  ) %>%
  bind_rows(
    transmute(.,
              Rule_outcome,
              Subcategory = "Recommended",
              te_outcome  = estimate_avg_benefit_among_rec,
              lower_ci    = ci_lower_avg_benefit_among_rec,
              upper_ci    = ci_upper_avg_benefit_among_rec,
              prop_label  = prop_label_rec),
    transmute(.,
              Rule_outcome,
              Subcategory = "Not",
              te_outcome  = estimate_avg_benefit_among_not,
              lower_ci    = ci_lower_avg_benefit_among_not,
              upper_ci    = ci_upper_avg_benefit_among_not,
              prop_label  = prop_label_not)
  ) %>%
  filter(!is.na(Subcategory)) %>%
  arrange(Rule_outcome, Subcategory) %>%
  select(Rule_outcome, Subcategory, te_outcome, lower_ci, upper_ci, prop_label)

te_data <- abcd_restricted %>%
  mutate(prop_label = round(prop_label * 100, 0)) %>%
  mutate(prop_label = paste0("(", prop_label, "%)")) %>%
  mutate(Subcategory_label = paste0(Subcategory, "\n", prop_label)) %>%
  filter(Rule_outcome == "Day 3 Diarrhea")

diar <- 
  ggplot(te_data, aes(x = Subcategory, y = te_outcome)) +
  
  geom_point(size = 1,
             aes(group = Subcategory),
             position = position_dodge(width = 0.5)) + # point estimate
  
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, group = Subcategory),
                width = 0.15,
                position = position_dodge(width = 0.5)) + # CIs for point estimate
  
  
  scale_y_continuous(
    limits = c(-0.12, 0.08),
    breaks = seq(-0.12, 0.08, by = 0.04)  # adjust tick marks as needed
  ) +
  
  # Horizontal line (Overall Effects)
  geom_hline(yintercept = 0.0235, linetype = "longdash") +
  
  # Shaded CI band (Overall Effects)
  geom_rect(aes(xmin = -Inf, xmax = Inf,
                ymin = -0.0082, ymax = 0.0552),
            inherit.aes = TRUE,
            alpha = 0.2) +
  
  theme_minimal(base_size = 8) +  # Base font size
  
  labs(
    y = "Average Risk Difference, 95% CI",
    title = "Day 3 Diarrhea"
  ) +
  theme(
    axis.title.x = element_blank(),
    axis.text = element_text(face="bold"),
    plot.title = element_text(hjust =0.5),
    panel.grid.minor = element_blank()
  )

te_data <- abcd_restricted %>%
  mutate(prop_label = round(prop_label * 100, 0)) %>%
  mutate(prop_label = paste0("(", prop_label, "%)")) %>%
  mutate(Subcategory_label = paste0(Subcategory, "\n", prop_label)) %>%
  filter(Rule_outcome == "Day 90 Hospitalization or Death")

hosp <- 
  ggplot(te_data, aes(x = Subcategory, y = te_outcome)) +
  
  geom_point(size = 1,
             aes(group = Subcategory),
             position = position_dodge(width = 0.5)) + # point estimate
  
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, group = Subcategory),
                width = 0.15,
                position = position_dodge(width = 0.5)) + # CIs for point estimate
  
  
  scale_y_continuous(
    limits = c(-0.12, 0.08),
    breaks = seq(-0.12, 0.08, by = 0.04)  # adjust tick marks as needed
  ) +
  
  # Horizontal lines (mapped to linetype for legend)
  geom_hline(yintercept = 0.0056, linetype = "longdash") +
  
  # Shaded CI band (mapped to fill for legend)
  geom_rect(aes(xmin = -Inf, xmax = Inf,
                ymin = -0.0063, ymax = 0.0175),
            alpha = 0.2) +
  
  theme_minimal(base_size = 8) +  # Base font size
  
  labs(
    y = NULL,
    # title = "Day 90 Hospitalization or Death"
    title = stringr::str_wrap("Day 90 Hospitalization or Death", width = 22)
  ) +
  theme(
    axis.title.x = element_blank(),
    axis.text = element_text(face="bold"),
    plot.title = element_text(hjust =0.5),
    panel.grid.minor = element_blank()
  )

te_data <- abcd_restricted %>%
  mutate(prop_label = round(prop_label * 100, 0)) %>%
  mutate(prop_label = paste0("(", prop_label, "%)")) %>%
  mutate(Subcategory_label = paste0(Subcategory, "\n", prop_label)) %>%
  filter(Rule_outcome == "Day 90 Length-for-Age Z-Score")

laz <- 
  ggplot(te_data, aes(x = Subcategory, y = te_outcome)) +
  
  geom_point(size = 1,
             aes(group = Subcategory),
             position = position_dodge(width = 0.5)) + # point estimate
  
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, group = Subcategory),
                width = 0.15,
                position = position_dodge(width = 0.5)) + # CIs for point estimate
  
  
  scale_y_continuous(
    limits = c(-0.12, 0.08),
    breaks = seq(-0.12, 0.08, by = 0.04)  # adjust tick marks as needed
  ) +
  
  # Horizontal lines (mapped to linetype for legend)
  geom_hline(yintercept = -0.0023, linetype = "longdash") +
  
  # Shaded CI band (mapped to fill for legend)
  geom_rect(aes(xmin = -Inf, xmax = Inf,
                ymin = -0.0329, ymax = 0.0284),
            alpha = 0.2) +
  
  theme_minimal(base_size = 8) +  # Base font size
  
  labs(
    y = "Change in units, 95% CI",
    # title = "Day 90 Length-for-Age Z-Score"
    title = stringr::str_wrap("Day 90 Length-for-Age Z-Score", width = 22)
  ) +
  theme(
    axis.title.x = element_blank(),
    axis.text = element_text(face="bold"),
    plot.title = element_text(hjust =0.5),
    panel.grid.minor = element_blank()
  )

#--- Combine panels
abcd_restr <- diar + hosp + laz

(abcd_restr) +
  plot_annotation(
    title = "Average Antibiotic Treatment Effects and Proportion Treated by ABCD-Learned Rule Recommendation, Restricted Dataset",
    caption = 'Average Treatment Effects, 95% CI',
    
    theme = theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      plot.caption = element_text(size = 8,  hjust = 0.60)
    )
  ) &
  
  theme(
    axis.text = element_text(face="bold", color="black"),
    strip.text = element_text(face="bold"),
    text = element_text(family = "sans")  # or "mono", "serif"
  )

ggsave(here::here("figures", "SF.abcd-restr_10x4.tiff"), width = 10, height = 4, units = "in", dpi = 300)
