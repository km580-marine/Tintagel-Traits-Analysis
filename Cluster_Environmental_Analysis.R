##Load libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(broom)
library(FSA) 

#set wd
setwd("C:/Users/sandr/OneDrive/Documents/Kiera_Coding/Paper/Analysis/New_Analysis")

##Load in data

species_abundance <- read.csv("Cover_data_no_crisia.csv")
species_clusters  <- read.csv("clusters_final_no_cris.csv")

env <- species_abundance %>%
  select(station_code, Station, Substrate, Average_Depth_m)

species_matrix <- species_abundance %>%
  select(station_code, 5:45)

species_data <- species_matrix %>%
  mutate(station_code = species_abundance$station_code)

## Long format + join clusters
species_long <- species_data %>%
  pivot_longer(
    cols = -station_code,
    names_to = "Species",
    values_to = "Abundance"
  ) %>%
  left_join(species_clusters, by = "Species")

##Cluster coverage summaries per site 
cluster_cover <- species_long %>%
  group_by(station_code, Cluster) %>%
  summarise(Cluster_Cover = sum(Abundance, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(Cluster = paste0("Cluster", Cluster)) %>%
  pivot_wider(names_from = Cluster,
              values_from = Cluster_Cover,
              values_fill = 0) %>%
  left_join(env, by = "station_code")

## Remove coarse sand
cluster_long_sub <- cluster_cover %>%
  filter(Substrate != "Coarse_Sand")

##Descriptive summaries
cluster_summary <- cluster_long_sub %>%
  summarise(
    across(starts_with("Cluster"),
           list(mean = mean, sd = sd),
           .names = "{.col}_{.fn}")
  )

##Long format for stats
cluster_long_sub <- cluster_long_sub %>%
  pivot_longer(cols = starts_with("Cluster"),
               names_to = "Cluster",
               values_to = "Cover")

cluster_long_sub <- cluster_long_sub %>%
  mutate(
    Depth_bin = case_when(
      Average_Depth_m < 36 ~ "Shallow",
      Average_Depth_m < 46 ~ "Mid",
      TRUE ~ "Deep"
    ),
    Depth_bin = factor(Depth_bin, levels = c("Shallow", "Mid", "Deep"))
  )

##Test for differences in cluster coverage across substrate
##using Kruskal wallis
kruskal_results <- cluster_long_sub %>%
  group_by(Cluster) %>%
  summarise(
    test = list(kruskal.test(Cover ~ Substrate)),
    p_value = map_dbl(test, ~ .$p.value),
    .groups = "drop"
  )

## Dunn posthoc
dunn_results <- cluster_long_sub %>%
  group_by(Cluster) %>%
  summarise(
    test = list(dunnTest(Cover ~ Substrate,
                         data = cur_data(),
                         method = "bonferroni")),
    .groups = "drop"
  )

dunn_tidy <- dunn_results %>%
  mutate(results = map(test, ~ as.data.frame(.x$res))) %>%
  unnest(results)


##Analysis in difference in cluster coverage across depth
##using spearmans rank on continuous depth data
spearman_results <- cluster_long_sub %>%
  group_by(Cluster) %>%
  summarise(
    test = list(cor.test(Cover, Average_Depth_m,
                         method = "spearman")),
    rho = map_dbl(test, ~ .$estimate),
    p_value = map_dbl(test, ~ .$p.value),
    .groups = "drop"
  )

##Depth bin summary
cluster_depth_summary <- cluster_long_sub %>%
  group_by(Depth_bin, Cluster) %>%
  summarise(
    mean_cover = mean(Cover, na.rm = TRUE),
    sd_cover = sd(Cover, na.rm = TRUE),
    .groups = "drop"
  )

##Linear Analysis

# Fit linear models for each cluster with depth, substrate, and interaction
lm_results <- cluster_long_sub %>%
  group_by(Cluster) %>%
  group_map(~ {
    # Fit linear model with interaction
    mod <- lm(Cover ~ Average_Depth_m * Substrate, data = .x)
    # Tidy model output
    tidy_mod <- broom::tidy(mod)
    # Add R²
    r2 <- summary(mod)$r.squared
    tidy_mod %>% mutate(R2 = r2)
  }) %>%
  bind_rows(.id = "Cluster")

# View results
lm_results


#Plotting
#Define colour palette from NMDS
cluster_palette <- c(
  "Cluster1" = "#f1a999",
  "Cluster2" = "#92bf47",
  "Cluster3" = "#60CBC3",
  "Cluster4" = "#b78ddb"
)


## Substrate plot

cluster_sub_summary <- cluster_long_sub %>%
  group_by(Substrate, Cluster) %>%
  summarise(
    mean_cover = mean(Cover),
    sd_cover = sd(Cover),
    .groups = "drop"
  )

p_substrate <- ggplot(cluster_sub_summary,
                      aes(x = Cluster, y = mean_cover, fill = Cluster)) +
  geom_col() +
  geom_errorbar(aes(
    ymin = pmax(mean_cover - sd_cover, 0),
    ymax = mean_cover + sd_cover
  ), width = 0.2) +
  facet_wrap(~Substrate, nrow = 1) +
  scale_fill_manual(values = cluster_palette) +
  theme_minimal() +
  theme(legend.position = "none") +
  labs(x = "Cluster", y = "Mean cover")

print(p_substrate)


##depth Plot
p_depth <- ggplot(cluster_depth_summary,
                  aes(x = Depth_bin, y = mean_cover, fill = Cluster)) +
  geom_col(position = position_dodge(0.8)) +
  geom_errorbar(aes(
    ymin = pmax(0, mean_cover - sd_cover),
    ymax = mean_cover + sd_cover
  ), width = 0.2,
  position = position_dodge(0.8)) +
  scale_fill_manual(values = cluster_palette) +
  theme_minimal() +
  labs(x = "Depth", y = "Mean cluster cover")

print(p_depth)
