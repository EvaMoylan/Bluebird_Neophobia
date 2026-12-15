################################################################################
# Figure 2 - Trial sensory pollution gradient
# Date edited: 12/3/26
# Author: Eva Moylan
################################################################################

#################################### Set-up ####################################

# Load packages
library(tidyverse)
library(here)
library(ggeffects)
library(patchwork)

# Load main dataframe
final_neo <- read_rds(here("Outputs","Main_BBNeophobia.rds"))

final_webl_nf <- final_neo |>
  filter(species == "WEBL",
         trial_status != "failed") # Keep only trials used in the analysis

# Make a color palette
green_p <- c("#ACD891", "#55B55F", "#178052", "#004533")
blue_p <- c("#92D4B9","#52A5AB","#22567A","#0C274A")
blue_p_1 <- c("#B4C6D4","#68869E","#284969","#0E2B4D")

############################## N + L Gradient Plot #############################

# Set seed to keep jitter placement
set.seed(132)

# Plot individual trial noise and light conditions by trial type
noiselight_plot <- ggplot(final_webl_nf, aes(x = LAeq_slm_dB,
                                          y = light_level_lux,
                                          shape = trial_type,
                                          color = as.numeric(scale(LAeq_slm_dB) + scale(light_level_lux)),
                                          fill = as.numeric(scale(LAeq_slm_dB) + scale(light_level_lux)))) +
  geom_jitter(width = 0.4, # Jitter the points a bit for visibility
              height = 0.01,
              size = 4,
              stroke = 1) +
  scale_shape_manual(name = NULL,
                     values = c(21, 24),
                     labels = c("Control" = "Control trial",
                                "Stimulus" = "Novel object trial")) +
  scale_color_gradientn(colors = blue_p,
                        guide = NULL) +
  scale_fill_gradientn(colors = alpha(blue_p, 0.6),
                       guide = NULL) +
  guides(shape = guide_legend(override.aes = list(color = "gray45",
                                                  fill = "gray"))) +
  labs(title = NULL,
       x = "A-weighted equivalent continuous sound level (dB)",
       y = "Artificial light level (lux)") +
  theme_classic() +
  theme(legend.position = "inside",
        legend.position.inside = c(0.17, 0.92),
        legend.text = element_text(color = "black",
                                   size = 14),
        legend.title = element_blank(),
        panel.border = element_rect(color = "black", 
                                    fill = NA, 
                                    linewidth = 1),
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black", 
                                   size = 14), 
        axis.text.y = element_text(color = "black", 
                                   size = 14), 
        axis.title.x = element_text(color = "black", 
                                    size = 18), 
        axis.title.y = element_text(color = "black", 
                                    size = 18),
        text = element_text(family = "Arial"))
noiselight_plot

############################## N + L Density Plots #############################

# Plot noise density using same color palette
noise_density <- ggplot(final_webl_nf, aes(x = LAeq_slm_dB,
                                        fill = after_stat(x))) +
  geom_density(color = NA) +
  scale_fill_gradientn(colors = blue_p,
                        guide = "none") +
  theme_void()

# Plot light density using same color palette
light_density <- ggplot(final_webl_nf, aes(x = light_level_lux,
                                        fill = after_stat(x))) +
  geom_density(color = NA, fill = grid::linearGradient(colours = blue_p, # To keep correct gradient when axis is flipped, manually assign this
                                                       x1 = 0, x2 = 0,
                                                       y1 = 1, y2 = 0)) +
  theme_void() +
  coord_flip() # Flip axes

################################### Figure 2 ###################################

# Now put all three together with density plots on opposite axes
figure_2 <- noise_density + plot_spacer() + noiselight_plot + light_density +
  plot_layout(ncol = 2, 
              nrow = 2, 
              widths = c(4, 1), 
              heights = c(1, 4))
figure_2

# Save plot
#ggsave(figure_2, filename = here("Figures","Fig2_NLGradient.pdf"), width = 8.5, height = 7.5, unit = "in", device = cairo_pdf)
