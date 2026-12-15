################################################################################
# Bluebird Neophobia Project Figure __
# Date edited: 11/27/26
# Objective: Regression of Noise * Trial type
# Author: Eva Moylan
################################################################################

# Load packages
library(tidyverse)
library(here)
library(glmmTMB)
library(survival)
library(coxme)
library(ggeffects)
library(DHARMa)
library(sf)
library(ggmap)
library(ggspatial)
library(patchwork)

# Load in the WEBL dataframe
final_webl <- read_rds(here("Outputs","Main_BBNeophobia.rds")) |>
  filter(species == "WEBL")

final_webl |>
  filter(trial_status != "failed") |>
  summarize(n_nests = n_distinct(nest_id))

test <- final_webl |>
  filter(trial_status != "failed") |>
  select(c(trial_type, nest_id)) |>
  filter(trial_type == "Control")
################################### Panel A ####################################
# Predicted interaction between noise and trial type on WEBL latency to provision

# Removing censored data didn't impact magnitude of hazard ratios or effects for noise*trial_type (See Step5_Analysis)
# So, fit a glmmTMB on uncensored data just for visualizing linear predictions for this interaction

# Fit model
glmm_webl_LTP <- glmmTMB(first_feed_latency_min ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + scale(chick_number) + (1 | year/nest_id), REML = FALSE, data = final_webl)
summary(glmm_webl_LTP)
plot(simulateResiduals(glmm_webl_LTP))

# Predict response
noisetrial_predict <- plot(ggeffects::predict_response(glmm_webl_LTP, terms = c("LAeq_slm_dB","trial_type")), 
                           show_data = TRUE, 
                           jitter = c(0.2, 0.2), 
                           dot_alpha = 0.65,
                           dot_size = 2.75,
                           line_size = 1.25,
                           alpha = 0.25)

noisetrial_provplot <- noisetrial_predict +
  labs(title = NULL,
       x = "A-weighted equivalent continuous sound level (dB)",
       y = "Latecy to first provisioning event (minutes)") +
  theme_classic() +
  coord_cartesian(xlim = c(25.8,49.3)) +
  scale_color_manual(values = c("Control" = "#0E2B4D",
                                "Stimulus" = "#92D4B9"),
                     labels = c("Control" = "Control trial",
                                "Stimulus" = "Novel object trial")) +
  scale_fill_manual(values = c("Control" = "#0E2B4D",
                               "Stimulus" = "#92D4B9")) +
  scale_linetype_manual(values = c("Control" = "solid", 
                                   "Stimulus" = "solid"),
                        labels = c("Control" = "Control trial",
                                   "Stimulus" = "Novel object trial")) +
  guides(color = guide_legend(override.aes = list(size = 5,
                                                  shape = 15,
                                                  fill = c("#0E2B4D","#92D4B9"))),
         fill = "none",
         linetype = "none") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.82, 0.92),
        legend.text = element_text(color = "black",
                                   size = 11),
        legend.title = element_blank(),
        panel.border = element_rect(color = "black", 
                                    fill = NA, 
                                    linewidth = 1), 
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black", 
                                   size = 13), 
        axis.text.y = element_text(color = "black", 
                                   size = 13), 
        axis.title.x = element_text(color = "black", 
                                    size = 14), 
        axis.title.y = element_text(color = "black", 
                                    size = 14),
        text = element_text(family = "Arial")) 
noisetrial_provplot

controlnoisetrial_predict <- plot(ggeffects::predict_response(glmm_webl_LTP, terms = c("LAeq_slm_dB","trial_type [Control]")), 
                                  show_data = TRUE, 
                                  colors = c("#0E2B4D","#0E2B4D"),
                                  jitter = c(0.2, 0.2), 
                                  dot_alpha = 0.65,
                                  dot_size = 2.75,
                                  line_size = 1.25,
                                  alpha = 0.25)

noisetrial_provplot_c <- controlnoisetrial_predict +
  labs(title = NULL,
       x = "A-weighted equivalent continuous sound level (dB)",
       y = "Latecy to first provisioning event (minutes)") +
  theme_classic() +
  coord_cartesian(xlim = c(25.8,49.3)) +
  scale_color_manual(values = "#0E2B4D") +
  scale_fill_manual(values = "#0E2B4D") +
  guides(color = guide_legend(override.aes = list(size = 5,
                                                  shape = 15,
                                                  fill = "#0E2B4D")),
         fill = "none",
         linetype = "none") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.82, 0.92),
        legend.text = element_text(color = "black",
                                   size = 11),
        legend.title = element_blank(),
        panel.border = element_rect(color = "black", 
                                    fill = NA, 
                                    linewidth = 1), 
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black", 
                                   size = 13), 
        axis.text.y = element_text(color = "black", 
                                   size = 13), 
        axis.title.x = element_text(color = "black", 
                                    size = 14), 
        axis.title.y = element_text(color = "black", 
                                    size = 14),
        text = element_text(family = "Arial")) 
noisetrial_provplot_c

ggsave(noisetrial_provplot_c, filename = here("Figures","Noise_Control.pdf"), width = 5.5, height = 5.5, unit = "in", device = cairo_pdf)

################################### Panel B ####################################
# Forest plot of primary WEBL latency to provison coxme model hazard ratios

# FIT MODEL #1 - with slm noise, light, trial type two-way interactions model 
webl_LTP_1 <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + scale(chick_number) + (1 | year/nest_id), data = final_webl)

# Survival plotting functions don't support coxme so extract values from coxme output
webl1_output <- data.frame(
  variable = names(fixef(webl_LTP_1)),
  estimate = fixef(webl_LTP_1),
  se = sqrt(diag(as.matrix(vcov(webl_LTP_1))))) |>
  mutate(HR = exp(estimate),
         conf.low95 = exp(estimate - 1.96 * se),
         conf.high95 = exp(estimate + 1.96 * se))

# Reformat names
webl1_cleanoutput <- webl1_output |>
  mutate(variable = as.character(variable),
         # Create a key for which 95CIs don't overlap with 1
         confidence95 = if_else(str_detect(variable, "^(scale\\(LAeq_slm_dB\\)|scale\\(chick_number\\)|scale\\(LAeq_slm_dB\\):trial_typeStimulus)$"),
                                "yes",
                                "no"),
         variable = case_when(variable == "scale(LAeq_slm_dB)" ~ "Noise",
                              variable == "scale(light_level_lux)" ~ "Light",
                              variable == "trial_typeStimulus" ~ "Novel object",
                              variable == "scale(chick_number)" ~ "Clutch size",
                              variable == "scale(LAeq_slm_dB):scale(light_level_lux)" ~ "Noise : Light",
                              variable == "scale(LAeq_slm_dB):trial_typeStimulus" ~ "Noise : Novel object",
                              variable == "scale(light_level_lux):trial_typeStimulus" ~ "Light : Novel object",
                              .default = variable))

# Make color palette
blue_p <- c("#92D4B9", "#6EBDB3", "#52A5AB", "#3A8196", "#22567A", "#153D62", "#0C274A")
green_p <- c("#ACD891", "#83C778", "#55B55F", "#3A9A59", "#178052", "#0A6242", "#004533")
red_p <- c("#F3B09F", "#E38176", "#CF5252", "#AE3243", "#881539", "#65082E", "#440022")

# Plot hazard ratios
hr_forest <- ggplot(webl1_cleanoutput, aes(x = HR,
                                           y = reorder(variable, HR),
                                           color = reorder(variable, HR))) +
  geom_vline(xintercept = 1, 
             linetype = "dashed", 
             color = "darkgray") +
  geom_errorbar(aes(xmin = conf.low95, 
                    xmax = conf.high95), 
                width = 0.3,
                linewidth = 0.75) +
  geom_point(aes(fill = after_scale(ifelse(webl1_cleanoutput$confidence95 == "yes", 
                                           color, 
                                           "white"))),
             shape = 21,
             size = 3,
             stroke = 1) +
  scale_color_manual(values = red_p) +
  scale_y_discrete(position = "right") +
  scale_x_log10(breaks = c(0.5, 1, 2, 4)) + # HR are log10 scale
  labs(x = "Hazard Ratio (Log-scale)",
       y = "Predictor") +
  guides(color = "none") +
  theme_classic() +
  theme(panel.border = element_rect(color = "black", 
                                    fill = NA, 
                                    linewidth = 1), 
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black", 
                                   size = 13), 
        axis.text.y = element_text(color = "black", 
                                   size = 13), 
        axis.title.x = element_text(color = "black", 
                                    size = 14), 
        axis.title.y = element_text(color = "black", 
                                    size = 14),
        text = element_text(family = "Arial"))

hr_forest

ggsave(hr_forest, filename = here("Figures","Fig3_HRs.pdf"), width = 5.5, height = 5.5, unit = "in", device = cairo_pdf)

################################### Figure 3 ###################################

# Combine both panels

figure_3 <- (noisetrial_provplot + hr_forest) +
  plot_layout(widths = c(2,1.5)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = 18,
                                                                    face = "bold"))

################################## Figure __ ###################################
# Clutch size regression

# Look at raw clutch size data 
ggplot(final_webl_nc, aes(x = chick_number, y = first_feed_latency_min, color = trial_type)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = TRUE) # Raw control and stimulus slopes are nearly identical

# Predict response
clutch_predict <- predict_response(glmm_webl_LTP, terms =  c("chick_number","trial_type"))
plot(clutch_predict, show_data = TRUE)
