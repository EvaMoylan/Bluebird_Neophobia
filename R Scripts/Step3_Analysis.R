################################################################################
# Step 5: Data Analysis
# Date edited: 11/30/26
# Objective: Data exploration and modeling
# Author: Eva Moylan
################################################################################

#################################### Set-up ####################################
# Load packages
library(tidyverse)
library(here)
library(glmmTMB)
library(performance)
library(see)
library(survival)
library(coxme)
library(modelr)
library(MuMIn)
library(survminer)
library(lme4)
library(ggeffects)
library(DHARMa)
library(rptR)

# Load in cleaned and censored dataframe from previous steps
final_neo <- read_rds(here("Outputs","Main_BBNeophobia.rds"))

# Inspect structure
str(final_neo)

# Create WEBL only dataframe
final_webl <- final_neo |>
  filter(species == "WEBL")

final_webl |> count(feed_status) # 13 censored trials, 99 observed, 18 failed

# Create MOBL only dataframe
final_mobl <- final_neo |>
  filter(species == "MOBL")

final_mobl |> count(feed_status) # 8 censored trials, 30 observed, 5 failed

################################################################################
##################### Variable Exploration and Selection #######################
################################################################################

### Entire data distributions ###

# Latency to feed (LTF)
hist(final_neo$first_feed_latency_min) # Right-skew
hist(log(final_neo$first_feed_latency_min + 1)) # Normal

# Latency to approach (LTA)
hist(final_neo$first_approach_latency_min) # Right-skew
hist(log(final_neo$first_approach_latency_min + 1)) # Normal

# Approach to feed latency (AFL)
hist(final_neo$diff_approach_prov_min) # Right-skew, primarily 0s - coxme models can handle this better than glmm
hist(log(final_neo$diff_approach_prov_min + 1)) # Still right-skew but slightly less dramatic

final_neo |> 
  pivot_longer(cols = c(bird1_bands, bird2_bands),
               names_to = "bird_number",
               values_to = "bands",
               values_drop_na = TRUE) |>
  group_by(species) |>
  summarize(n_distinct(bands))
# 31 webl, 10 mobl

# Were there banded individuals that were sampled across multiple years? And, were they in the same box?
final_neo |>
  pivot_longer(cols = c(bird1_bands, bird2_bands),
               names_to = "bird_number",
               values_to = "bands",
               values_drop_na = TRUE) |>
  filter(bands != "UB") |>
  group_by(bands, species) |>
  summarize(years_sampled = paste(sort(unique(year)), collapse = ", "), 
            box_sampled = paste(sort(unique(nest_box)), collapse = ", "),
            .groups = "drop") |>
  print(n = Inf, width = Inf)
  
# Overall 5 sampled multiple times between two years, none nested in exact same box:
# WEBL GS-BB sampled 2025, 2026 (three different boxes, 2 same site, 1 adjacent site)
# WEBL KB-OS sampled 2024, 2026 (2 different boxes, same site)
# WEBL OS-RR sampled 2025, 2026 (2 different boxes, same site)
# WEBL OS-WR sampled 2025, 2026 (3 different boxes, 2 same site, 1 adjacent site)
# WEBL WB-OS sampled 2025, 2026 (2 different boxes, sites in different clusters)
# So, of 31 banded WEBLs, only 16% were re-sampled and none nested in the same box. However, one was re-sampled in the same year at a different box. Look into this
# Of 10 banded MOBLs, none were re-sampled

### WEBL data distributions ###

# Latency to feed (LTF)
hist(final_webl$first_feed_latency_min) # Right-skew
hist(sqrt(final_webl$first_feed_latency_min)) # Normal
hist(log(final_webl$first_feed_latency_min + 1)) # Normal

unique(final_webl$first_feed_latency_min)

# Latency to approach (LTA)
hist(final_webl$first_approach_latency_min) # Right-skew
hist(log(final_webl$first_approach_latency_min + 1)) # Normal

# Approach to feed latency (AFL)
hist(final_webl$diff_approach_feed_min) # Right-skew, primarily 0
hist(log(final_webl$diff_approach_feed_min + 1)) # Right-skew but less dramatic

# Hide distance
hist(final_webl$hide_distance_m) # Normal

# Canopy cover
hist(final_webl$percent_canopy) # Normal

# Cluch size
hist(final_webl$chick_number)

# Nest age
hist(final_webl$nest_age) # Right skew

# Visualize rough samples across treatments
ggplot(final_webl, aes(x = LAeq_slm_dB, y = light_level_lux, color = treatment)) +
  geom_jitter(width = 0.12, height = 0.12, size = 2.5, alpha = 0.75) +
  labs(
    x = "Noise",
    y = "Light",
    color = "Treatment type estimate"
  ) +
  theme_classic()

### MOBL data distributions ###

# Latency to feed (LTF)
hist(final_mobl$first_feed_latency_min) # Even

# Latency to approach (LTA)
hist(final_mobl$first_approach_latency_min) # Right-skew
hist(log(final_mobl$first_approach_latency_min + 1)) # Normal-ish, 0 still skewing

# Approach to feed latency (AFL)
hist(final_mobl$diff_approach_feed_min) # Right-skew, primarily 0
hist(log(final_mobl$diff_approach_feed_min + 1)) # Slight right-skew but much more even

# Hide distance
hist(final_mobl$hide_distance_m) # Normal

# Canopy cover
hist(final_mobl$percent_canopy) # Normal

# Visualize rough samples across treatments
ggplot(final_mobl, aes(x = LAeq_slm_dB, y = light_level_lux, color = treatment)) +
  geom_jitter(width = 0.12, height = 0.12, size = 2.5, alpha = 0.75) +
  labs(
    x = "Noise",
    y = "Light",
    color = "Treatment type estimate"
  ) +
  theme_classic()

################################################################################
########################## Western Bluebird Modeling ###########################
################################################################################

# How many total WEBL trials of each are there in the whole dataset (2024-2026)?
final_webl |> 
  filter(!is.na(trial_start_time_hms)) |> # Remove trials that never started
  count(stimulus_object, # Sample good overall: 33 Control (2 cens.), 18 Green Ball (2 cens.), 23 Pink Beads (1 cens.)
        appr_censored = approach_status == 0, 
        feed_censored = feed_status == 0)

# Filter a non-censored data set (only 5 censored trials)
final_webl_nc <- final_webl |>
  mutate(trial_type = as.factor(trial_type)) |>
  filter(feed_status != 0)

####################### Trial categorization exploration #######################

# Primary hypotheses are structured around comparison between trial types (control v. stimulus)
# Confirm that this is still sound with all three years of data
# Nested random effects structure simplified for all models due to consistently low variance across sites and section groups. Year retained to include annual fluctuation in resources and habitat conditions.

# Fit a simple model with purely hypothesis variables using trial type (control vs. stimulus)
type_mod_w <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + (1 | year/nest_id), data = final_webl)
summary(type_mod_w)

# Fit a simple model with purely hypothesis variables using object type (control vs. pink beads vs green ball)
obj_mod_w <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + stimulus_object*scale(LAeq_slm_dB) + stimulus_object*scale(light_level_lux) + (1 | year/nest_id), data = final_webl)
summary(obj_mod_w) 
  
# Rank trial models
model.sel(type_mod_w, obj_mod_w, rank = "AICc") # Trial type strongly out performs object, support for decision to combine them 

################ Exploration of ecologically relevant covariates ###############
# With sample size of 69 events, three two-way interactions and nested random effects, can't safely include top ideal variables that likely influence provisioning rate. 
# Can likely including 1 without over-fitting, so which variable accounts for most variance in this dataset

# Sex of adult that provisioned (unknown for censored trials so fit using uncensored dataset)
sex_mod_w <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + first_feed_sex + (1 | year/nest_id), data = final_webl_nc)
summary(sex_mod_w) # Sex has extremely weak effect on provisioning latency

# Clutch size
chx_mod_w <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + scale(chick_number) + (1 | year/nest_id), data = final_webl)
summary(chx_mod_w) # Strong

# Nest age
age_mod_w <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + scale(nest_age) + (1 | year/nest_id), data = final_webl)
summary(age_mod_w) # Very weak

# Our hide distance from the nest
hide_mod_w <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + scale(hide_distance_m) + scale(chick_number) + (1 | year/nest_id), data = final_webl)
summary(hide_mod_w) # Moderately weak

####################### Primary Cox mixed effects models #######################

# Fit primary models: 
# 1 - Two-way interactions between slm noise, light, trial type (entire data)
# 2 - Three-way interaction between slm noise, light, trial type (entire data)

# FIT MODEL #1 - with slm noise, light, trial type two-way interactions model 
webl_LTP_1 <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + scale(chick_number) + (1 | year/nest_id), data = final_webl)
summary(webl_LTP_1)

# Okay so for every 1 db increase in noise, birds feed ~twice as fast in stimulus trials re... 
# In noisier environments, there's a shorter latency to provision in the presence of a novel object relative to control trials

# Support for random effects structure from a previous model including all four nested re:
# Site and section explain near zero variance - remove
#Random effects
#Group                     Variable    Std Dev      Variance    
#year/section/site/nest_id (Intercept) 3.445044e-01 1.186833e-01
#year/section/site         (Intercept) 1.217354e-02 1.481951e-04
#year/section              (Intercept) 9.996748e-03 9.993497e-05
#year                      (Intercept) 3.208670e-01 1.029557e-01

# CHECK MODEL #1 - fit semi-equivalent coxph models to simulate residuals

# Run cox proportional hazard model with just nest_id re to visualize residuals/ proportional hazard assumptions
# datanovia.com/learn/biostatistics/survival-analysis/testing-ph-assumptions
webl_LTP_1ph <- coxph(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + scale(chick_number), data = final_webl)
summary(webl_LTP_1ph) # Results don't appear to change much

# Is variance different between coxme model and coxph model? (coxme package, Therneau, 2026)
anova(webl_LTP_1, webl_LTP_1ph) # Good, the two models aren't very different

# Simulate scaled Schoenfeld residuals to check hazard assumptions - variable effect should not change over time
ggcoxzph(cox.zph(webl_LTP_1ph)) # Proportional hazard assumptions are not violated
# This should work with coxme model?? Aborts session

# Check for influential trials
ggcoxdiagnostics(webl_LTP_1ph, 
                 type = "dfbeta", # Coefficient change with each observation removed
                 ox.scale = "observation.id", # Shows residuals by rows (i.e. trials)
                 hline = TRUE,
                 ggtheme = theme_bw()) # Looks good overall

# FIT MODEL #2 - Fit slm noise, light, trial type three-way interaction model 
webl_LTP_2 <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux)*trial_type + scale(chick_number) + (1 | year/nest_id), data = final_webl)
webl_LTP_2

# CHECK MODEL #2 - fit semi-equivalent coxph models to simulate residuals

# Run cox proportional hazard model with just nest_id re to visualize residuals/ proportional hazard assumptions
# datanovia.com/learn/biostatistics/survival-analysis/testing-ph-assumptions
webl_LTP_2ph <- coxph(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux)*trial_type + scale(chick_number), data = final_webl)
summary(webl_LTP_2ph) # Results don't appear to change much

# Is variance different between coxme model and coxph model? (coxme package, Therneau, 2026)
anova(webl_LTP_2, webl_LTP_2ph) # Good, the two models aren't very different

# Simulate scaled Schoenfeld residuals to check hazard assumptions - variable effect should not change over time
ggcoxzph(cox.zph(webl_LTP_2ph)) # Proportional hazard assumptions are not violated

# Check for influential trials
ggcoxdiagnostics(webl_LTP_2ph, 
                 type = "dfbeta", # Coefficient change with each observation removed
                 ox.scale = "observation.id", # Shows residuals by rows (i.e. trials)
                 hline = TRUE,
                 ggtheme = theme_bw()) # Looks good overall

# RANK MODEL 1 & MODEL 2
model.sel(webl_LTP_1, webl_LTP_2, rank = "AICc") # Model 1 with two way interactions fits the data better, but moderate support for the three way interaction
#              logLik  AICc  delta weight
# webl_LTP_1 -223.081 488.0  0.00  0.788
# webl_LTP_2 -223.135 490.6  2.63  0.212

# For main model, does removing censored data seem to impact model output
webl_nc_1 <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + scale(chick_number) + (1 | year/nest_id), data = final_webl_nc)
summary(webl_nc_1) # Yes actually it slightly does, however, this is removing a lot of light trials

# Look more closely at the censored trials
final_webl |>
  filter(trial_status != "failed") |>
  group_by(trial_type) |>
  summarise(light_count = sum(light_level_lux != 0, na.rm = TRUE)) 

final_webl_nc |>
  group_by(trial_type) |>
  summarise(light_count = sum(light_level_lux != 0, na.rm = TRUE)) # removes some light trials but doesn't change sample sizes much. Some high light levels are censored though, so coule be skewing relationship

############################ Repeatability Analysis ############################

# Look at repeatability within low, medium, and high noise categories. Noise very normally distributed which is good.
# Do nests maintain consistent latencies to provision differences between trials across noise intensities?
# Data requirements:
# Each nest_ID must have at least two observations
# Check N between groups
# Make sure no nests have trials that fall into two different noise categories

# Make dataframe with only completed trials and nests that have >1 trial
final_webl_paired <- final_webl |>
  filter(trial_status != "failed",
         feed_status == 1) |>
  filter(n() > 1, .by = nest_id) # 72 observations - good, only two nests were removed

hist(final_webl_paired$LAeq_slm_dB)

# Check if using standard deviation make ecological sense

# Average LAeq
mean(final_webl_rpt$LAeq_slm_dB) # 37.13 dB

# SD of mean
sd(final_webl_rpt$LAeq_slm_dB) # 5.68 dB

# Tertiles instead
final_webl_rpt <- final_webl_paired |>
  mutate(noise_bin = case_match(ntile(LAeq_slm_dB, 3),
                                1 ~ "low_noise",
                                2 ~ "med_noise",
                                3 ~ "high_noise"),
         noise_bin = as.factor(noise_bin))

final_webl_rpt |>
  mutate(n_nests = n_distinct(noise_bin), 
            .by = nest_id) |>
  filter(n_nests > 1) |>
  select(c(nest_id, n_nests, noise_bin, LAeq_slm_dB)) |>
  print() # 4 nests fall across 

# majority of CP12B6_2025 fall into medium - medium
# One trial for PC6B8 barely missing medium cutoff, other squarely in medium - medium
# TP05B5 high and low... compressor usually on and loud here just was temporarily off for lower trial and pump was still going - high_noise
# PC6B10 a little more confusing - but other readings from later nest activy range at 30 - low

# Re-code these nests: 
final_webl_rpt <- final_webl_rpt |>
  mutate(noise_bin = case_when(nest_id == "CP12B6_2025" ~ "med_noise",
                               nest_id == "PC6B8_2025" ~ "med_noise",
                               nest_id == "TP05B5_2025" ~ "high_noise",
                               nest_id == "PC6B10_2026" ~ "low_noise",
                                 .default = noise_bin))

final_webl_rpt |>
  group_by(noise_bin) |>
  summarize(n_distinct(nest_id))

# Repeatability within low noise group
lownoise_rpt <- rpt(first_feed_latency_min ~ (1 | nest_id),
                    grname = "nest_id",
                    data = subset(final_webl_rpt, noise_bin == "low_noise"),
                    datatype = "Gaussian",
                    nboot = 10,
                    npermut = 0)
lownoise_rpt

# Repeatability within medium noise group
mednoise_rpt <- rpt(first_feed_latency_min ~ (1 | nest_id),
                    grname = "nest_id",
                    data = subset(final_webl_rpt, noise_bin == "med_noise"),
                    datatype = "Gaussian",
                    nboot = 10,
                    npermut = 0)
mednoise_rpt

# Repeatability within high noise group
highnoise_rpt <- rpt(first_feed_latency_min ~ (1 | nest_id),
                    grname = "nest_id",
                    data = subset(final_webl_rpt, noise_bin == "high_noise"),
                    datatype = "Gaussian",
                    nboot = 10,
                    npermut = 10)

summary(highnoise_rpt)

# All noise groups don't have an R different from 0
# But, all nests are singular. No variance within nests, model not estimating variance correctly so none of these are reliable

# Just look at variance in the whole dataset
ID_rpt <- rpt(first_feed_latency_min ~ LAeq_slm_dB*trial_type + (1 | nest_id),
                     grname = "nest_id",
                     data = final_webl_rpt,
                     datatype = "Gaussian",
                     nboot = 1000,
                     npermut = 1000)

summary(ID_rpt) # Okay good, trials are not repeatable! 

################################################################################
########################## Mountain Bluebird Modeling ##########################
####################### (don't include - insufficient n) #######################
################################################################################

# How many total MOBL trials of each are there in the whole dataset (2024-2026)?
final_mobl |> 
  filter(!is.na(trial_start_time_hms)) |> # Remove trials that never started
  count(stimulus_object,
        feed_censored = feed_status == 0) # Sample: 17 Control (2 cens.), 12 Green Ball (2 cens.), 9 Pink Beads (4 cens.)

# Filter a non-censored data set (8 censored trials, which is a lot)
final_mobl_nc <- final_mobl |>
  mutate(trial_type = as.factor(trial_type)) |>
  filter(feed_status != 0)

####################### Trial categorization exploration #######################

# Follow same process as WEBL to confirm using trial type

# Fit a simple model with purely hypothesis variables using trial type (control vs. stimulus)
type_mod_m <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + trial_type*scale(LAeq_slm_dB) + trial_type*scale(light_level_lux) + (1 | year/nest_id), data = final_mobl)
summary(type_mod_m)

# Fit a simple model with purely hypothesis variables using object type (control vs. pink beads vs green ball)
obj_mod_m <- coxme(Surv(first_feed_latency_min, feed_status) ~ scale(LAeq_slm_dB)*scale(light_level_lux) + stimulus_object*scale(LAeq_slm_dB) + stimulus_object*scale(light_level_lux) + (1 | year/nest_id), data = final_mobl)
summary(obj_mod_m) 

# Rank trial models
model.sel(type_mod_m, obj_mod_m, rank = "AICc") # Trial type strongly out performs object, support for decision to combine them 

##################### Cox mixed effects hypothesis models ######################

# Because of low sample size (30 events), fit three separate hypotheses
# 1 - Investment model - trial type, chick number, chick age
# 2 - Presence model - trial type, hide distance
# 3 - Noise pollution model - trial type*noise
# 4 - Light pollution model - trial type*light

# MODEL 1 - Nest investment
mobl_LTP_1 <- coxme(Surv(first_feed_latency_min, feed_status) ~ trial_type + scale(nest_age) + scale(chick_number) + (1 | year/nest_id), data = final_mobl)
summary(mobl_LTP_1) 

# MODEL 2 - Human presence
mobl_LTP_2 <- coxme(Surv(first_feed_latency_min, feed_status) ~ trial_type + scale(hide_distance_m) + (1 | year/nest_id), data = final_mobl)
summary(mobl_LTP_2)

# MODEL 3 - Noise
mobl_LTP_3 <- coxme(Surv(first_feed_latency_min, feed_status) ~ trial_type*scale(LAeq_slm_dB) + (1 | year/nest_id), data = final_mobl)
summary(mobl_LTP_3)

# MODEL 4 - Light
mobl_LTP_4 <- coxme(Surv(first_feed_latency_min, feed_status) ~ trial_type*scale(light_level_lux) + (1 | year/nest_id), data = final_mobl)
summary(mobl_LTP_4)

# RANK MODELS
model.sel(mobl_LTP_1, mobl_LTP_3, mobl_LTP_4, rank = "AICc") # hide distance drops trials...

#             df  logLik  AICc delta weight
# mobl_LTP_1   4 -82.541 176.9  0.00  0.422
# mobl_LTP_3   4 -83.008 177.4  0.53  0.324
# mobl_LTP_4   4 -83.047 177.9  1.02  0.254

# All competitive, but no strong effects are present in any MOBL models

####################### General species difference model #######################

spp_mod <- coxme(Surv(first_feed_latency_min, feed_status) ~ trial_type*species + (1 | year/section/site/nest_id), data = final_neo)
summary(spp_mod) # No strong variation in latency to provision between species
