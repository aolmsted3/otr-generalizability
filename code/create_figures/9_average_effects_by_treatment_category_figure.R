# ------------------------------------------------------------------------------
# Average effects by antibiotic treatment category among children enrolled in
# EFGH
# ------------------------------------------------------------------------------

library(dplyr)
library(tibble)
library(ggplot2)
library(here)
library(data.table)
library(patchwork)

here::i_am("code/create_figures/9_average_effects_by_treatment_category_figure.R")

#--- Load overall effects data
overall_data <- readRDS(here::here("results/overall_effects.rds")) %>%
  mutate(
    Rule_outcome = case_when(
      outcome == "diar" ~ "Day 3 Diarrhea",
      outcome == "hosp" ~ "Day 90 Hospitalization or Death",
      outcome == "laz"  ~ "Day 90 Length-for-Age Z-Score"
    )
  ) %>%
  transmute(
    Rule_outcome,
    te_outcome = subgroup_effect,
    lower_ci   = ci_lower,
    upper_ci   = ci_upper,
    antibiotic
  ) %>%
  mutate(Subcategory = "Recommended")

#--- Assign sample size per antibiotic treatment
efgh <- readRDS(here::here("data/clean_data/efgh_all_imputed.Rds"))

n_3day_who <- sum(!is.na(efgh$treat_limited))
n_3day_az <- sum(!is.na(efgh$treat_limited_az))
n_3day_cipro <- sum(!is.na(efgh$treat_limited_cipro))
n_3day_cef <- sum(!is.na(efgh$treat_limited_cef))

n_90day_who <- sum(!is.na(efgh$treat_any))
n_90day_az <- sum(!is.na(efgh$treat_any_az))
n_90day_cipro <- sum(!is.na(efgh$treat_any_cipro))
n_90day_cef <- sum(!is.na(efgh$treat_any_cef))

overall_data <- overall_data %>%
  mutate(n = case_when(
    Rule_outcome == "Day 3 Diarrhea" & antibiotic == "who"   ~ n_3day_who,
    Rule_outcome == "Day 3 Diarrhea" & antibiotic == "az"    ~ n_3day_az,
    Rule_outcome == "Day 3 Diarrhea" & antibiotic == "cipro" ~ n_3day_cipro,
    Rule_outcome == "Day 3 Diarrhea" & antibiotic == "cef"   ~ n_3day_cef,
    Rule_outcome %in% c("Day 90 Hospitalization or Death", 
                        "Day 90 Length-for-Age Z-Score") & antibiotic == "who"   ~ n_90day_who,
    Rule_outcome %in% c("Day 90 Hospitalization or Death", 
                        "Day 90 Length-for-Age Z-Score") & antibiotic == "az"    ~ n_90day_az,
    Rule_outcome %in% c("Day 90 Hospitalization or Death", 
                        "Day 90 Length-for-Age Z-Score") & antibiotic == "cipro" ~ n_90day_cipro,
    Rule_outcome %in% c("Day 90 Hospitalization or Death", 
                        "Day 90 Length-for-Age Z-Score") & antibiotic == "cef"   ~ n_90day_cef
  ))

#--- Build figure
te_data <- overall_data %>% 
  mutate(Rule_outcome = ifelse(Rule_outcome=="Day 3 Diarrhea", "Day 3 Diarrhea", Rule_outcome))

te_data$Rule_outcome <- as.factor(te_data$Rule_outcome)
te_data$Rule_outcome <- factor(te_data$Rule_outcome, levels=c("Day 3 Diarrhea",
                                                              "Day 90 Hospitalization or Death",
                                                              "Day 90 Length-for-Age Z-Score"))


whodf <- te_data %>% filter(antibiotic =="who")

n_labels <- whodf %>%
  group_by(Rule_outcome) %>%
  summarise(n = max(n), .groups = "drop") %>%
  mutate(label = paste0(str_wrap(Rule_outcome, width = 16), "\nn=", n))

label_vec <- setNames(n_labels$label, n_labels$Rule_outcome)

who <- 
  ggplot(whodf, aes(x = Subcategory, y = te_outcome, group = Rule_outcome)) +
  geom_point(size = 1, position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.15) +
  facet_wrap(~ Rule_outcome, scales = "free_x", ncol = 4,
             labeller = as_labeller(label_vec)) +
  force_panelsizes(cols = unit(2, "cm"), rows = unit(3, "cm")) +
  scale_y_continuous(
    limits = c(-0.08, 0.08),  # sets fixed axis limits
    breaks = seq(-0.08, 0.08, by = 0.04)  # adjust tick marks as needed
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  theme_minimal(base_size = 8) +  # Base font size
  labs(
    y = "Average Risk Difference, 95% CI",
    title = "All-WHO Recommended Antibiotics"
  ) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    legend.position = "none",  # change to "none" if you want to hide it
    #  aspect.ratio = 0.8,  # <1 makes each panel shorter/wider, compressing the y-axis visually
    panel.spacing.x = unit(0.5, "lines")
  )

azdf <- te_data %>% filter(antibiotic =="az")

n_labels <- azdf %>%
  group_by(Rule_outcome) %>%
  summarise(n = max(n), .groups = "drop") %>%
  mutate(label = paste0(str_wrap(Rule_outcome, width = 16), "\nn=", n))

label_vec <- setNames(n_labels$label, n_labels$Rule_outcome)

az <- ggplot(azdf, aes(x = Subcategory, y = te_outcome, group = Rule_outcome)) +
  geom_point(size = 1, position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.15) +
  facet_wrap(~ Rule_outcome, scales = "free_x", ncol = 4,
             labeller = as_labeller(label_vec)) +
  force_panelsizes(cols = unit(2, "cm"), rows = unit(3, "cm")) +
  scale_y_continuous(
    limits = c(-0.08, 0.08),  # sets fixed axis limits
    breaks = seq(-0.08, 0.08, by = 0.04)  # adjust tick marks as needed
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  theme_minimal(base_size = 8) +  # Base font size
  labs(
    y = element_blank(),
    title = "Azithromycin"
  ) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    plot.title = element_text(face = "bold", color="black", hjust = 0.5),
    legend.position = "none",  # change to "none" if you want to hide it
    #   aspect.ratio = 0.8,  # <1 makes each panel shorter/wider, compressing the y-axis visually
    panel.spacing.x = unit(0.5, "lines")
  )

ciprodf <- te_data %>% filter(antibiotic =="cipro")

n_labels <- azdf %>%
  group_by(Rule_outcome) %>%
  summarise(n = max(n), .groups = "drop") %>%
  mutate(label = paste0(str_wrap(Rule_outcome, width = 16), "\nn=", n))

label_vec <- setNames(n_labels$label, n_labels$Rule_outcome)

cipro <- ggplot(ciprodf, aes(x = Subcategory, y = te_outcome, group = Rule_outcome)) +
  geom_point(size = 1, position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.15) +
  facet_wrap(~ Rule_outcome, scales = "free_x", ncol = 4,
             labeller = as_labeller(label_vec)) +
  force_panelsizes(cols = unit(2, "cm"), rows = unit(3, "cm")) +
  scale_y_continuous(
    limits = c(-0.08, 0.08),  # sets fixed axis limits
    breaks = seq(-0.08, 0.08, by = 0.04)  # adjust tick marks as needed
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  theme_minimal(base_size = 8) +  # Base font size
  labs(
    y = element_blank(),
    title = "Ciprofloxacin"
  ) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    plot.title = element_text(face = "bold", color="black", hjust = 0.5),
    legend.position = "none",  # change to "none" if you want to hide it
    #    aspect.ratio = 0.8,  # <1 makes each panel shorter/wider, compressing the y-axis visually
    panel.spacing.x = unit(0.5, "lines")
  )

cefdf <- te_data %>% filter(antibiotic =="cef")

n_labels <- azdf %>%
  group_by(Rule_outcome) %>%
  summarise(n = max(n), .groups = "drop") %>%
  mutate(label = paste0(str_wrap(Rule_outcome, width = 16), "\nn=", n))

label_vec <- setNames(n_labels$label, n_labels$Rule_outcome)

cef <- ggplot(cefdf, aes(x = Subcategory, y = te_outcome, group = Rule_outcome)) +
  geom_point(size = 1, position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.15) +
  facet_wrap(~ Rule_outcome, scales = "free_x", ncol = 4,
             labeller = as_labeller(label_vec)) +
  force_panelsizes(cols = unit(2, "cm"), rows = unit(3, "cm")) +
  scale_y_continuous(
    limits = c(-0.08, 0.08),  # sets fixed axis limits
    breaks = seq(-0.08, 0.08, by = 0.04)  # adjust tick marks as needed
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  theme_minimal(base_size = 8) +  # Base font size
  labs(
    y = element_blank(),
    title = "Ceftriaxone"
  ) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    plot.title = element_text(face = "bold", color="black", hjust = 0.5),
    legend.position = "none",  # change to "none" if you want to hide it
    #    aspect.ratio = 0.8,  # <1 makes each panel shorter/wider, compressing the y-axis visually
    panel.spacing.x = unit(0.5, "lines")
  )



patchwork <- (who | az | cipro | cef) + plot_layout(guides="collect")

(patchwork) +
  plot_annotation(
    #  title = "Overall Treatment Effects by Antibiotic Treatment",
  ) &
  theme(
    plot.title = element_text(face = "bold", color="black", hjust = 0.5),
    text = element_text(family = "sans")  # or "mono", "serif"
  )

ggsave(here::here("figures", "SF.overalleffects_12x4.tiff"), width = 12, height = 4, units = "in", dpi = 300)
