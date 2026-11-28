# ------------------------------------------------------------------------------
# Aggregated Results for Supplemental Table
# ------------------------------------------------------------------------------

library(dplyr)
library(tibble)
library(ggplot2)
library(here)
library(data.table)
library(patchwork)
library(gt)

here::i_am("code/create_figures/6_all_results_table.R")

#--- Import data
abcd <- readRDS(here::here("results/abcd_learned_effects.rds"))
efgh <- readRDS(here::here("results/efgh_denovo_effects.rds"))
prescribed <- readRDS(here::here("results/prescribed_effects.rds"))

#--- Filter thresholds
abcd <- abcd %>%
  filter((outcome == "diar" & threshold == -0.07) |
           (outcome == "hosp" & threshold == -0.02) |
           (outcome == "laz"  & threshold ==  0.06))

efgh <- efgh %>%
  filter((outcome == "diar" & threshold == -0.07) |
           (outcome == "hosp" & threshold == -0.02) |
           (outcome == "laz"  & threshold ==  0.06))

#--- Label rules
abcd$rule       <- "ABCD-learned"
efgh$rule       <- "EFGH-learned"
prescribed$rule <- "Prescribed"

# Combine and filter to needed labels
all_df <- rbind(abcd, efgh, prescribed) %>%
  filter(label %in% c(
    "prop_rec",
    "avg_benefit_among_rec",
    "avg_benefit_among_not",
    "diff_in_benefit",
    "avg_benefit_of_rule"
  )) %>%
  mutate(
    cell = case_when(
      outcome %in% c("diar", "hosp") ~ sprintf("%.1f%% (%.1f%%, %.1f%%)",
                                               estimate * 100, ci_lower * 100, ci_upper * 100),
      label == "prop_rec" ~ sprintf("%.1f%% (%.1f%%, %.1f%%)",
                                    estimate * 100, ci_lower * 100, ci_upper * 100),
      TRUE                           ~ sprintf("%.2f (%.2f, %.2f) units", estimate, ci_lower, ci_upper)
    ),
    outcome_label = case_when(
      outcome == "diar" ~ "Day 3 Diarrhea",
      outcome == "hosp" ~ "Day 90 Hospitalization or Death",
      outcome == "laz"  ~ "Change in Linear Growth"
    ),
    rule = factor(rule, levels = c("ABCD-learned", "Prescribed", "EFGH-learned")),
    outcome_label = factor(outcome_label, levels = c("Day 3 Diarrhea", "Day 90 Hospitalization or Death", "Change in Linear Growth"))
  ) %>%
  select(outcome_label, rule, label, cell) %>%
  pivot_wider(names_from = label, values_from = cell) %>%
  select(
    outcome_label,
    rule,
    prop_rec,
    avg_benefit_among_rec,
    avg_benefit_among_not,
    diff_in_benefit,
    avg_benefit_of_rule
  )

# Build gt table
all_df %>%
  arrange(outcome_label, rule) %>%
  gt(groupname_col = "outcome_label", rowname_col = "rule") %>%
  cols_label(
    prop_rec              = md("Proportion Treated"),
    avg_benefit_among_rec = md("Average Benefit among<br>Recommended for<br>Treatment"),
    avg_benefit_among_not = md("Average Benefit among<br>Not Recommended for<br>Treatment"),
    diff_in_benefit       = md("Difference in Average<br>Benefit Among<br>Recommended vs Not"),
    avg_benefit_of_rule   = md("Average Benefit of<br>Treatment Rule")
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_row_groups()
  ) %>%
  tab_style(
    style = cell_fill(color = "#F2F2F2"),
    locations = cells_row_groups()
  ) %>%
  tab_options(
    table.font.size = px(11),
    column_labels.font.weight = "bold",
    row_group.as_column = FALSE
  )
