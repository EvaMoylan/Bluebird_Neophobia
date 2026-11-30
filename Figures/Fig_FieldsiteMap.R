################################################################################
# Bluebird Neophobia Project Figures
# Date edited: 11/27/26
# Objective: Primary and supplementary figures for Moylan et al. 
# Author: Eva Moylan
################################################################################
# Biology Letters = 3 figures + 3 tables

# Figure 1 - Map of sites and experimental setup
# Figure 2 - Regression of WEBL noise*trial on latency to provision
# Figure 3 - a) Forest plot of WEBL model 1 hazard ratios, b) and mobl grayed out?

# Table 1 - Coxme model results

# Supplementary Fig. 1 - a MOBL results plot

#################################### Set-up ####################################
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

# Load main dataframe
final_neo <- read_rds(here("Outputs","Main_BBNeophobia.rds"))

# WEBL dataframe
final_webl <- final_neo |>
  filter(species == "WEBL")

# Filter the non-censored data set
final_webl_nc <- final_webl |>
  filter(feed_status != 0)

# Load site coordinates
site_coords <- read_csv(here("Data","NMFieldSiteCoordinates.csv"))
TP09_coords <- read_csv(here("Data","TP09_Locations.csv"))

################################## Figure __ ###################################
# Map of field site

# Convert to site coords to sf object with longitude/latitude
sites_sf <- st_as_sf(site_coords, coords = c("Long", "Lat"), crs = 4326)

# Create bbox
bbox <- c(left = -107.733679, bottom = 36.855431, right = -107.604836, top = 37.003582)

# If you have a Google Maps API key:
register_google(key = "AIzaSyAbGcR3noKr_HAXYPdiy9Yn833jJIYc6-E", write = TRUE)

# Load basemap
basemap <- get_map(location = bbox, source = "google", maptype = "satellite", zoom = 12)

p1 <- ggmap(basemap) +
  geom_sf(data = st_transform(sites_sf, crs = 4326), 
          aes(color = Treatment), 
          size = 4, inherit.aes = FALSE) +
  scale_color_manual(values = c("Noise" = "salmon3",
                                "Light" = "#DDCC77",
                                "Control" = "#6699CC",
                                "Light+Noise" = "#882255")) +
  annotation_scale(location = "br", width_hint = 0.4) +
  annotation_north_arrow(location = "tr", which_north = "true",
                         style = north_arrow_fancy_orienteering) +
  theme_minimal() + labs(x="Longitude", y= "Latitude") +
  theme(axis.text.x = element_text(color = "black", size = 15),
        axis.text.y = element_text(color = "black", size = 15), 
        axis.title.x = element_text(color = "black", size = 15),
        axis.title.y = element_text(color = "black", size = 15)) +
  annotate("text", 
           x = -107.77, y = 37.012,  # adjust based on your data extent
           label = "A", 
           color = "white", 
           fontface = "bold", 
           size = 8, 
           hjust = 0, vjust = 1) + theme(legend.position = "none")

p1


#####
# option with polygons

# Group points by 'Color' and compute convex hulls
polygons <- sites_sf %>%
  group_by(Color) %>%
  summarise(geometry = st_union(geometry)) %>%          # Union all points in group
  mutate(geometry = st_convex_hull(geometry)) %>%       # Build convex hull polygon
  st_as_sf()

p1 <- ggmap(basemap) +
  # Polygons with white borders
  geom_sf(data = st_transform(polygons, crs = 4326), 
          aes(fill = Color), 
          color = "white",   # Border color
          size = 0.6, 
          alpha = 0.4,       # Transparent fill
          inherit.aes = FALSE) +
  
  # Points on top
  geom_sf(data = st_transform(sites_sf, crs = 4326), 
          aes(color = Treatment), 
          size = 3, inherit.aes = FALSE) +
  
  scale_color_manual(values = c(
    "Noise" = "salmon3",
    "Light" = "#DDCC77",
    "Control" = "#6699CC",
    "Light+Noise" = "#882255"
  )) +
  
  scale_fill_manual(values = c(
    "Noise" = "salmon3",
    "Light" = "#DDCC77",
    "Control" = "#6699CC",
    "Light+Noise" = "#882255",
    "Other1" = "gray40",
    "Other2" = "gray20"
  )) +
  
  annotation_scale(location = "br", width_hint = 0.4,
                   text_col = "white",     # << Make text white
                   text_cex = 1.2) +          # << Increase font size
  annotation_north_arrow(location = "tr", which_north = "true",
                         style = north_arrow_fancy_orienteering) +
  #annotate("text", 
  #        x = -107.77, y = 37.012,
  #       label = "A", 
  #      color = "white", 
  #     fontface = "bold", 
  #    size = 8, 
  #   hjust = 0, vjust = 1) +
  theme_minimal() +
  labs(x = "Longitude", y = "Latitude") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(color = "black", size = 12),
    axis.text.y = element_text(color = "black", size = 12), 
    axis.title.x = element_text(color = "black", size = 12),
    axis.title.y = element_text(color = "black", size = 12)
  )

p1

ggsave("Fig1A.pdf",p1)


############################ now the TP09 site

# Convert to sf object with longitude/latitude
TP09_sf <- st_as_sf(TP09_coords, coords = c("lon", "lat"), crs = 4326)

TP09_bbox <- c(left = -107.6855, bottom = 36.997,  right = -107.6853, top = 36.999)

# If you have a Google Maps API key:
register_google(key = "AIzaSyAbGcR3noKr_HAXYPdiy9Yn833jJIYc6-E", write = TRUE)

TP09_basemap <- get_map(location = TP09_bbox, source = "google", maptype = "satellite", zoom = 17)

p2 <- ggmap(TP09_basemap) +
  geom_sf(data = st_transform(TP09_sf, crs = 4326), 
          aes(color = type, size = type, fill=type), 
          inherit.aes = FALSE) +
  scale_size_manual(values = c("Box" = 3,
                               "Light" = 18))+
  scale_color_manual(values = c("Box" = "#DDCC77",
                                "Light" = scales::alpha("#DDCC77", 0.28))) +
  annotation_scale(location = "tl", width_hint = 0.4,
                   text_col = "white",     # << Make text white
                   text_cex = 1.2) +          # << Increase font size +
  #annotation_north_arrow(location = "tr", which_north = "true",
  #  style = north_arrow_fancy_orienteering) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(), 
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks = element_blank()) + 
  theme(legend.position = "none")
#+
#annotate("text", 
#         x = -107.6883, y = 36.999999,  # adjust based on your data extent
#         label = "B", 
#         color = "white", 
#         fontface = "bold", 
#         size = 8, 
#         hjust = 0, vjust = 1) 

p2
ggsave("Fig1B.pdf",p2)


