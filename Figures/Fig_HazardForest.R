################################## Figure __ ###################################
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
webl1_output <- webl1_output |>
  mutate(variable = as.character(variable),
         variable = case_when(variable == "scale(LAeq_slm_dB)" ~ "Noise Level (LAeq)",
                              variable == "scale(light_level_lux)" ~ "Light Level (lux)",
                              variable == "trial_typeStimulus" ~ "Novel Object Trial",
                              variable == "scale(chick_number)" ~ "Clutch Size",
                              variable == "scale(LAeq_slm_dB):scale(light_level_lux)" ~ "Noise Level (LAeq) : Light Level (lux)",
                              variable == "scale(LAeq_slm_dB):trial_typeStimulus" ~ "Noise Level (LAeq) : Novel Object Trial",
                              variable == "scale(light_level_lux):trial_typeStimulus" ~ "Light Level (lux) : Novel Object Trial",
                              .default = variable))

# Plot hazard ratios
ggplot(webl1_output, aes(x = HR, y = reorder(variable, HR), color = reorder(variable, HR))) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "darkgray") +
  geom_errorbar(aes(xmin = conf.low95, xmax = conf.high95), width = 0.3) +
  geom_point(size = 3) +
  scale_color_viridis_d() +
  scale_x_log10(breaks = seq(0.5,4.5, by = 0.5)) + # HR are not additive, so plot on log10 scale
  labs(x = "Hazard Ratio (Log-scale)",
       y = "Predictor") +
  guides(color = "none") +
  theme_classic()
