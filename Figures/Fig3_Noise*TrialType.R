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

################################## Figure __ ###################################
# Predicted interaction between noise and trial type on WEBL latency to provision

# Fit model
# Removing censored data didn't impact magnitude of hazard ratios or effects for noise*trial_type (See Step5_Analysis)
# So, fit a glmmTMB on uncensored data just for visualizing linear predictions for this interaction

# First rename trial type levels
final_webl_pred <- final_webl |>
  mutate(trial_type = fct_recode(trial_type,
                                 "Control trial" = "Control",
                                 "Novel object trial" = "Stimulus"))

# Fit model
glmm_webl_LTP <- glmmTMB(first_feed_latency_min ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + scale(chick_number) + (1 | year/nest_id), REML = FALSE, data = final_webl)
summary(glmm_webl_LTP)
plot(simulateResiduals(glmm_webl_LTP))

# Predict response
noisetrial_predict <- plot(ggeffects::predict_response(glmm_webl_LTP, terms = c("LAeq_slm_dB","trial_type")), show_data = TRUE, jitter = c(0.2, 0.2), dot_alpha = 0.65)

noisetrial_provplot <- noisetrial_predict +
  labs(title = NULL,
       x = "A-weighted equivalent continuous sound level (dB)",
       y = "Latecy to first provisioning event (minutes)") +
  theme_classic() +
  coord_cartesian(xlim = c(25.8,49.3)) +
  scale_color_manual(values = c("Control" = "#003366",
                                "Stimulus" = "maroon"),
                     labels = c("Control" = "Control trial",
                                "Stimulus" = "Novel object trial")) +
  scale_fill_manual(values = c("Control" = "#003366",
                               "Stimulus" = "maroon")) +
  scale_linetype_manual(values = c("Control" = "solid", 
                                   "Stimulus" = "solid"),
                        labels = c("Control" = "Control trial",
                                   "Stimulus" = "Novel object trial")) +
  guides(color = guide_legend(override.aes = list(size = 5,
                                                  shape = 15,
                                                  fill = c("#003366","maroon"))),
         fill = "none",
         linetype = "none") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.82, 0.92),
        legend.text = element_text(color = "black",
                                   size = 10),
        legend.title = element_blank(),
        panel.border = element_rect(color = "black", 
                                    fill = NA, 
                                    linewidth = 1), 
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black", 
                                   size = 12), 
        axis.text.y = element_text(color = "black", 
                                   size = 12), 
        axis.title.x = element_text(color = "black", 
                                    size = 13), 
        axis.title.y = element_text(color = "black", 
                                    size = 13),
        text = element_text(family = "Arial")) 
noisetrial_provplot

################################## Figure __ ###################################
# Clutch size regression

# Look at raw clutch size data 
ggplot(final_webl_nc, aes(x = chick_number, y = first_feed_latency_min, color = trial_type)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = TRUE) # Raw control and stimulus slopes are nearly identical

# Predict response
clutch_predict <- predict_response(glmm_webl_LTP, terms =  c("chick_number","trial_type"))
plot(clutch_predict, show_data = TRUE)
