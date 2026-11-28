# ------------------------------------------------------------------------------
# Proportion of children recommended antibiotic treatment and average treatment
# effects by recommendation group under varied thresholds for machine-learned
# rules
# ------------------------------------------------------------------------------

library(dplyr)
library(tibble)
library(ggplot2)
library(here)
library(data.table)
library(patchwork)

here::i_am("code/create_figures/8_varied_treatment_thresholds_figure.R")

#--- Import data
#--- Note: Select results frame for which you want to generate plots
te_data <- readRDS(here::here("results/abcd_learned_effects.rds"))
te_data <- readRDS(here::here("results/efgh_denovo_effects.rds"))

#--- Transform data to match Sara's file
threshold_data <- dcast(te_data, outcome + threshold ~ label,
                        value.var = c("estimate", "se", "ci_lower", "ci_upper")) %>%
  select(outcome, threshold, estimate_prop_rec, ci_lower_prop_rec, ci_upper_prop_rec,
         estimate_avg_benefit_among_rec, ci_lower_avg_benefit_among_rec, ci_upper_avg_benefit_among_rec,
         estimate_avg_benefit_among_not, ci_lower_avg_benefit_among_not, ci_upper_avg_benefit_among_not)

threshold_data[, thresh_rank := rank(threshold), by = outcome]

threshold_wide <- dcast(
  threshold_data,
  thresh_rank ~ outcome,
  value.var = c("threshold",
                "estimate_prop_rec", "ci_lower_prop_rec", "ci_upper_prop_rec",
                "estimate_avg_benefit_among_rec", "ci_lower_avg_benefit_among_rec", "ci_upper_avg_benefit_among_rec",
                "estimate_avg_benefit_among_not", "ci_lower_avg_benefit_among_not", "ci_upper_avg_benefit_among_not")
)

threshold_data <- threshold_wide %>%
  select(-thresh_rank) %>%
  mutate(threshold_diar = ifelse(threshold_diar == "-0.06", "-6%",
                                 ifelse(threshold_diar == "-0.07", "-7%", "-8%")),
         threshold_hosp = ifelse(threshold_hosp == "-0.01", "-1%",
                                 ifelse(threshold_hosp == "-0.02", "-2%", "-3%")))
str(threshold_data)

# ----- Figure 3

# -- Panel A: day 3 diarrhea
threshold_data <- threshold_data[order(threshold_data$threshold_diar), ]
threshold_data$threshold_diar <- as.factor(threshold_data$threshold_diar)
threshold_data$threshold_diar <- factor(threshold_data$threshold_diar, levels=c("-6%","-7%","-8%"))

# plot
thresh.diar1 <- ggplot(data=threshold_data, aes(x=threshold_diar, y=estimate_prop_rec_diar)) + 
  geom_point(aes(y=estimate_prop_rec_diar), color = "#4477AA") + 
  geom_line(aes(y=estimate_prop_rec_diar), color = "#4477AA", group=1) +
  geom_ribbon(aes(x = 1:length(threshold_diar), ymin=ci_lower_prop_rec_diar, ymax=ci_upper_prop_rec_diar), 
              alpha=0.1, fill = "#4477AA",  
              color = "#4477AA", linetype = NA) +
  theme_minimal() +
  theme(panel.grid.minor.y = element_blank()) +
  xlab("Threshold (RD)") + ylab("Proportion treated, 95% CI") +
  ggtitle("A: Day 3 Diarrhea Outcome") +
  scale_y_continuous(labels = scales::percent, limits=c(0.14, 0.56))

thresh.diar2 <- ggplot(data=threshold_data, aes(x=threshold_diar)) +
  # Recommended
  geom_point(aes(y=estimate_avg_benefit_among_rec_diar, color="Recommended")) +
  geom_line(aes(y=estimate_avg_benefit_among_rec_diar, color="Recommended", linetype="Recommended"), group=1) +
  geom_ribbon(aes(ymin=ci_lower_avg_benefit_among_rec_diar, ymax=ci_upper_avg_benefit_among_rec_diar, group=1),
              alpha=0.1, fill="#4477AA", color=NA) +
  # Not recommended
  geom_point(aes(y=estimate_avg_benefit_among_not_diar, color="Not recommended")) +
  geom_line(aes(y=estimate_avg_benefit_among_not_diar, color="Not recommended", linetype="Not recommended"), group=1) +
  geom_ribbon(aes(ymin=ci_lower_avg_benefit_among_not_diar, ymax=ci_upper_avg_benefit_among_not_diar, group=1),
              alpha=0.1, fill="#CC6677", color=NA) +
  # Scales
  scale_color_manual(name=NULL, values=c("Recommended"="#4477AA", "Not recommended"="#CC6677")) +
  scale_linetype_manual(name=NULL, values=c("Recommended"="solid", "Not recommended"="solid")) +
  # Theme
  theme_minimal() +
  theme(panel.grid.minor.y=element_blank(), legend.position="none") +
  xlab("Threshold (RD)") +
  ylab("Average RD, 95% CI") +
  scale_y_continuous(limits=c(-0.12, 0.06))



# -- Panel B: day 90 hospitalization/death
# plot
thresh.hosp1 <- ggplot(data=threshold_data, aes(x=threshold_hosp, y=estimate_prop_rec_hosp)) + 
  geom_point(aes(y=estimate_prop_rec_hosp), color = "#4477AA") + 
  geom_line(aes(y=estimate_prop_rec_hosp), color = "#4477AA", group=1) +
  geom_ribbon(aes(x = 1:length(threshold_hosp), ymin=ci_lower_prop_rec_hosp, ymax=ci_upper_prop_rec_hosp), 
              alpha=0.1, fill = "#4477AA",  
              color = "#4477AA", linetype = NA) +
  theme_minimal() +
  theme(panel.grid.minor.y = element_blank()) +
  xlab("Threshold (RD)") + ylab("Proportion treated, 95% CI") +
  ggtitle("B: Day 90 Hospitalization or Death") +
  scale_y_continuous(labels = scales::percent, limits=c(0.14, 0.56))

thresh.hosp2 <- ggplot(data=threshold_data, aes(x=threshold_hosp)) +
  # Recommended
  geom_point(aes(y=estimate_avg_benefit_among_rec_hosp, color="Recommended")) +
  geom_line(aes(y=estimate_avg_benefit_among_rec_hosp, color="Recommended", linetype="Recommended"), group=1) +
  geom_ribbon(aes(ymin=ci_lower_avg_benefit_among_rec_hosp, ymax=ci_upper_avg_benefit_among_rec_hosp, group=1),
              alpha=0.1, fill="#4477AA", color=NA) +
  # Not recommended
  geom_point(aes(y=estimate_avg_benefit_among_not_hosp, color="Not recommended")) +
  geom_line(aes(y=estimate_avg_benefit_among_not_hosp, color="Not recommended", linetype="Not recommended"), group=1) +
  geom_ribbon(aes(ymin=ci_lower_avg_benefit_among_not_hosp, ymax=ci_upper_avg_benefit_among_not_hosp, group=1),
              alpha=0.1, fill="#CC6677", color=NA) +
  # Scales
  scale_color_manual(name=NULL, values=c("Recommended"="#4477AA", "Not recommended"="#CC6677")) +
  scale_linetype_manual(name=NULL, values=c("Recommended"="solid", "Not recommended"="solid")) +
  # Theme
  theme_minimal() +
  theme(panel.grid.minor.y=element_blank(), legend.position="right") +
  xlab("Threshold (RD)") +
  ylab("Average RD, 95% CI") + 
  scale_y_continuous(limits=c(-0.035, 0.06))

# -- Panel C: change in growth

threshold_data <- threshold_data[order(threshold_data$threshold_laz), ]
threshold_data$threshold_laz <- as.factor(threshold_data$threshold_laz)

# plot
thresh.laz1 <- ggplot(data=threshold_data, aes(x=threshold_laz, y=estimate_prop_rec_laz)) + 
  geom_point(aes(y=estimate_prop_rec_laz), color = "#4477AA") + 
  geom_line(aes(y=estimate_prop_rec_laz), color = "#4477AA", group=1) +
  geom_ribbon(aes(x = 1:length(threshold_laz), ymin=ci_lower_prop_rec_laz, ymax=ci_upper_prop_rec_laz), 
              alpha=0.1, fill = "#4477AA",  
              color = "#4477AA", linetype = NA) +
  theme_minimal() +
  theme(panel.grid.minor.y = element_blank()) +
  xlab("Threshold (change in LAZ)") + ylab("Proportion treated, 95% CI") +
  ggtitle("C: Change in Linear Growth Outcome") +
  scale_y_continuous(labels = scales::percent, limits=c(0.14, 0.56)) +
  #labs(caption = "Abbreviation: Risk difference (RD); Confidence interval (CI); Length-for-Age Z-Score (LAZ)") +
  theme(plot.caption = element_text(hjust = 0, vjust = 1, size = 8),
        plot.caption.position = "plot")

thresh.laz2 <- ggplot(data=threshold_data, aes(x=threshold_laz)) +
  # Recommended
  geom_point(aes(y=estimate_avg_benefit_among_rec_laz, color="Recommended")) +
  geom_line(aes(y=estimate_avg_benefit_among_rec_laz, color="Recommended", linetype="Recommended"), group=1) +
  geom_ribbon(aes(ymin=ci_lower_avg_benefit_among_rec_laz, ymax=ci_upper_avg_benefit_among_rec_laz, group=1),
              alpha=0.1, fill="#4477AA", color=NA) +
  # Not recommended
  geom_point(aes(y=estimate_avg_benefit_among_not_laz, color="Not recommended")) +
  geom_line(aes(y=estimate_avg_benefit_among_not_laz, color="Not recommended", linetype="Not recommended"), group=1) +
  geom_ribbon(aes(ymin=ci_lower_avg_benefit_among_not_laz, ymax=ci_upper_avg_benefit_among_not_laz, group=1),
              alpha=0.1, fill="#CC6677", color=NA) +
  # Scales
  scale_color_manual(name=NULL, values=c("Recommended"="#4477AA", "Not recommended"="#CC6677")) +
  scale_linetype_manual(name=NULL, values=c("Recommended"="solid", "Not recommended"="solid")) +
  # Theme
  theme_minimal() +
  theme(panel.grid.minor.y=element_blank(), legend.position="none") +
  xlab("Threshold (change in LAZ)") +
  ylab("Average change in LAZ, 95% CI") +
  scale_y_continuous(limits=c(-0.025, 0.08))


thresh.diar1 + thresh.diar2 + 
  thresh.hosp1 + thresh.hosp2 +
  thresh.laz1 + thresh.laz2 +
  plot_layout(ncol=2) +
  plot_annotation(
    title = "ABCD-Learned Effects under Varied Treatment Thresholds",
    caption = "Abbreviation: Risk difference (RD); Confidence interval (CI); Length-for-age z-score (LAZ)",
    theme = theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.caption = element_text(hjust = 0)
    )
  )

#--- Update with name of dataframe selected
ggsave(here::here("figures", "SF.abcd_varied_12x10.tiff"), width = 12, height = 10, units = "in", dpi = 300)
