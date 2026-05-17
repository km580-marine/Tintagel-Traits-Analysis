##Mobile Species Analysis 

##Load libraries

library(tidyverse)
library(glmmTMB)
library(DHARMa)
library(FSA) 
library(broom)

#set w.d 
setwd("C:/Users/sandr/OneDrive/Documents/Kiera_Coding/Paper/Analysis/New_Analysis") 

# Read in Cover data 
cover <- read.csv("Cover_data_for_mob.csv", stringsAsFactors = FALSE)

# Read in Mobile species count data 
mobile <- read.csv("Mobile_species_1m2.csv", stringsAsFactors = FALSE)

##extract environmental data 
environmental <- cover %>%
  select(station_code, Station, Substrate, Average_Depth_m) 

#extract only species cover
only_species <-cover %>%
  select(5:45)

#Read in species cluster group
species_clusters <- read.csv("clusters_final_no_cris.csv")   


species_data <- only_species %>%
  mutate(station_code = cover$station_code)

##long format and add cluster info
species_long <- species_data %>%
  pivot_longer(
    cols = -station_code,
    names_to = "Species",
    values_to = "Abundance"
  ) %>%
  left_join(species_clusters, by = "Species")

##sum clusters 
cluster_cover <- species_long %>%
  group_by(station_code, Cluster) %>%
  summarise(Cluster_Cover = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(Cluster = paste0("Cluster", Cluster)) %>%
  pivot_wider(names_from = Cluster, values_from = Cluster_Cover, values_fill = 0) %>%
  left_join(environmental, by = "station_code")

##drop gravel
cluster_long_sub <- cluster_cover %>%
  filter(Substrate != "Gravel") 

##drop gravel
mobile_sub <- mobile %>%
  filter(Substrate != "Gravel") 

##join cluster data with mobile
data_model <- mobile_sub %>%
  left_join(cluster_long_sub, by = "station_code")

##clean up
data_model <- data_model %>%
  mutate(
    Station = Station.x,
    Substrate = Substrate.x,
    Average_Depth_m = Average_Depth_m.x
  ) %>%
  select(
    -Station.x, -Station.y,
    -Substrate.x, -Substrate.y,
    -Average_Depth_m.x, -Average_Depth_m.y
  )

##calculate mobile species abundance per station
mobile_species <- data_model %>%
  select(2:19)

data_model$total_mobile <- rowSums(mobile_species,na.rm = TRUE)

#scale depth
data_model$Depth_scaled <- scale(data_model$Average_Depth_m)

#convert substarte to factor
data_model$Substrate <- as.factor(data_model$Substrate)

##Exploratory linear regression - cluster cover and total mobile species
##linear regressions
lm1 <- lm(total_mobile ~ Cluster1, data = data_model)
lm2 <- lm(total_mobile ~ Cluster2, data = data_model)
lm3 <- lm(total_mobile ~ Cluster3, data = data_model)
lm4 <- lm(total_mobile ~ Cluster4, data = data_model)

summary(lm1)
summary(lm2)
summary(lm3)
summary(lm4)

##take through cluster 3 as it is signficant and now account for depth and substrate 
lm3_adj <- lm(total_mobile ~ Cluster3 + Average_Depth_m + Substrate, 
              data = data_model)

summary(lm3_adj)

 
##GLM
## Fits a GLM to test how total mobile species abundance 
## is influenced by depth, substrate type, and the cover of each species cluster.
full_glm <- glm(
  total_mobile ~ Depth_scaled + Substrate + Cluster1 + Cluster2 + Cluster3 + Cluster4,
  family = Gamma(link = "log"),
  data = data_model
)

summary(full_glm)

##insufficient data 
