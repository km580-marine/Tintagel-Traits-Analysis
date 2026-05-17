#This script is for CWM and statistical tests across env and spatial variables.


# packages
library(tidyverse)
library(FD)       
library(vegan)    
library(ade4)  
library(patchwork)
library(FSA)
library(dunn.test)
library(ggplot2)
library(purrr)
library(mgcv)

##Load in cover data

setwd("C:/Users/sandr/OneDrive/Documents/Kiera_Coding/Paper/Analysis/New_Analysis")
cover_m <- read.csv("Cover_data_no_crisia.csv") #species x presence absence

#Separate metadata and species data

meta_m2 <- cover_m %>%
  select(station_code, Station, Substrate, Average_Depth_m)

comm_m2 <- cover_m %>%
  select(-station_code, -Station, -Substrate, -Average_Depth_m)


##Load in Trait Data

traits_m <- read.csv("species_x_traits_no_cris.csv") # Species × Traits

traits_m <- traits_m %>%
  filter(Species %in% colnames(comm_m2)) %>%
  column_to_rownames("Species")

traits_m[is.na(traits_m)] <- 0

#Make sure species names match

common_species <- intersect(colnames(comm_m2), rownames(traits_m))
comm_pa_m <- as.matrix(comm_m2[, common_species])
traits_numeric_m <- traits_m[common_species, ]

#Add rownames as station codes
rownames(comm_pa_m) <- meta_m2$station_code

#Compute CWMs
cwm_m2 <- functcomp(traits_numeric_m, comm_pa_m, CWM.type = "all")
cwm_m2 <- as.data.frame(cwm_m2)

#Add Station metadata back
cwm_m2$Station_code <- rownames(cwm_m2)
cwm_m2 <- cbind(meta_m2, cwm_m2)

#Remove columns with _0 it is the proportion of not that trait = not needed
cwm_m2 <- cwm_m2 %>% select(-ends_with("_0"))

# Remove Coarse Sand stations 
cwm_m2 <- cwm_m2 %>%
  filter(Substrate != "Coarse_Sand")

# View
head(cwm_m2)

# Remove _1
colnames(cwm_m2) <- gsub("_1$", "", colnames(cwm_m2))

#Remove duplicated station_code
cwm_m2 <- cwm_m2 %>% select(-Station_code)

# Rename projection columns
colnames(cwm_m2) <- gsub("^X0\\.p\\.2\\.5cm", "0<p=<2.5cm", colnames(cwm_m2))
colnames(cwm_m2) <- gsub("^X2\\.5\\.\\.p\\.5cm", "2.5<p=<5cm", colnames(cwm_m2))
colnames(cwm_m2) <- gsub("^X5\\.\\.p\\.7\\.5cm", "5<p=<7.5cm", colnames(cwm_m2))
colnames(cwm_m2) <- gsub("^X10\\.\\.p\\.20cm", "10<p=<20cm", colnames(cwm_m2))
colnames(cwm_m2) <- gsub("^p\\.\\.20cm", "p>20cm", colnames(cwm_m2))

#Need in long format
cwm_long_m2 <- cwm_m2 %>%
  pivot_longer(cols = -c(station_code, Station, Substrate, Average_Depth_m),
               names_to = "Trait",
               values_to = "Expression")

##Make Trait Categories for plotting
cwm_long_m2 <- cwm_long_m2 %>%
  mutate(Trait_category = case_when(
    grepl("Soft|Firm|Hard", Trait) ~ "Structural Integrity",
    grepl("Smooth|Textured|Complex", Trait) ~ "Surface Complexity",
    grepl("Erect|Encrusting|Simple|Turf|Tube_Dweller", Trait) ~ "Growth Form",
    grepl("<p<|p>=", Trait) ~ "Projection",
    TRUE ~ "Other"
  ))

# Define modality order
structural_order <- c("Soft", "Firm", "Hard")
surface_order    <- c("Smooth", "Textured", "Complex")
projection_order <- c("0<p=<2.5cm", "2.5<p=<5cm", "5<p=<7.5cm", "7.5<p=<10cm", "10<p=<20cm", "p>20cm")

# Reorder Trait factor 
cwm_long_m2 <- cwm_long_m2 %>%
  mutate(Trait = case_when(
    Trait_category == "Structural Integrity" ~ factor(Trait, levels = structural_order),
    Trait_category == "Surface Complexity"   ~ factor(Trait, levels = surface_order),
    Trait_category == "Projection"           ~ factor(Trait, levels = projection_order),
    TRUE ~ factor(Trait)  
  ))

##Plot Vertical heatmap of CWM expression  across substrate
# Fix substrate names
cwm_long_m2$Substrate <- gsub("_", " ", cwm_long_m2$Substrate)
cwm_long_m2$Substrate <- stringr::str_to_title(cwm_long_m2$Substrate)

# Arrange so categories and traits stay grouped
cwm_long_m2 <- cwm_long_m2 %>%
  arrange(Trait_category, Trait)

ggplot(cwm_long_m2, aes(x = Substrate, y = Trait, fill = Expression)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colors = c("palegoldenrod", "darkorange", "darkred"),
    values = scales::rescale(c(0, 0.5, 1)),
    limits = c(0, 1),
    name = "CWM Expression"
  ) +
  # trait categories as grouped vertical blocks
  facet_grid(
    Trait_category ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(angle = 0, face = "bold"),
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  ) +
  labs(
    x = "Substrate",
    y = "Trait Modality"
  )

ggsave("Heatmap_CWM_across_substrate_vertical.png",
       plot=last_plot(),
       width =8,
       height =11,
       dpi=600)


##Stats##

##subset mobile inverts and env parameters - substrate and depth
# CWM trait matrix
cwm_only <- cwm_m2 %>% select(5:20)

# Environmental variables
env_cwm <- cwm_m2 %>% select(Substrate, Average_Depth_m)

# Bray-Curtis distance matrix (compute ONCE)
dist_cwm <- vegdist(cwm_only, method = "bray")


###PERMANOVA test for substrate and depth###

perm_res <- adonis2(
  cwm_only ~ Substrate + Average_Depth_m,
  data = env_cwm,
  method = "bray"
)

print(perm_res)


# Test for multivariate dispersion
disp_cwm <- betadisper(dist_cwm, env_cwm$Substrate)
anova(disp_cwm)

dbrda_res <- capscale(
  cwm_only ~ Substrate + Average_Depth_m,
  data = env_cwm,
  distance = "bray"
)

plot(dbrda_res)

##SIMPER - drivers of difference for substrate
simper_res <- simper(cwm_only, env_cwm$Substrate)


# Traits identified from SIMPER (your real top traits)
top_traits <- c("Textured", "0<p=<2.5cm", "Encrusting", "Erect", "Complex", "Hard", "Smooth")

# Subset data
cwm_top <- cwm_m2 %>%
  select(Substrate, all_of(top_traits))

# Run Kruskal tests
kruskal_results <- lapply(top_traits, function(trait) {
  
  kw <- kruskal.test(cwm_top[[trait]] ~ cwm_top$Substrate)
  
  dunn <- dunn.test(
    cwm_top[[trait]],
    cwm_top$Substrate,
    method = "bonferroni"
  )
  
  list(
    Trait = trait,
    KW_p = kw$p.value,
    Dunn = dunn
  )
})

names(kruskal_results) <- top_traits




##Investigating depth and trait relationships 
# Pivot CWM traits into long format
cwm_depth_df <- cwm_m2 %>%
  dplyr::select(Average_Depth_m, 5:20) %>%
  pivot_longer(cols = -Average_Depth_m, names_to = "Trait", values_to = "Expression")

# Calculate Spearman correlations for each trait
cor_results <- cwm_depth_df %>%
  group_by(Trait) %>%
  summarise(
    cor_test = list(cor.test(Expression, Average_Depth_m, method = "spearman")),
    .groups = "drop"
  ) %>%
  mutate(
    rho = map_dbl(cor_test, ~ .$estimate),
    p_value = map_dbl(cor_test, ~ .$p.value)
  ) %>%
  dplyr::select(Trait, rho, p_value)

# View results
cor_results

# Filter significant traits 
sig_traits <- cor_results %>% filter(p_value < 0.05) %>% pull(Trait)

# Prepare data for plotting
cwm_depth_plot <- cwm_m2 %>%
  dplyr::select(Average_Depth_m, all_of(sig_traits)) %>%
  pivot_longer(cols = -Average_Depth_m, names_to = "Trait", values_to = "Expression")

#plot the signficant traits with smooth GAM line
ggplot(cwm_depth_plot, aes(x = Average_Depth_m, y = Expression)) +
  geom_point(alpha = 0.6, color = "black") +
  # Add GAM smooth line
  geom_smooth(method = "gam", formula = y ~ s(x), se = TRUE, color = "blue", size = 0.8) +
  facet_wrap(~ Trait, scales = "free_x") +
  labs(
    x = "Depth (m)",
    y = "Trait expression (CWM)"
  ) +
  scale_y_continuous(limits = c(0, 0.9)) +  # constrain y-axis
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),         
    strip.background = element_rect(fill = "white", color = "black"),
    panel.border = element_rect(color = "black", fill = NA, size = 0.8)
  )


# Save the plot
ggsave(
  filename = "CWM_trait_distribution_across_depth_line.png",
  plot = last_plot(),
  width = 8,
  height = 6,
  dpi = 600
)


# Select significant traits
sig_traits <- cor_results %>%
  filter(p_value < 0.05) %>%
  pull(Trait)

# Pivot data to long format
cwm_depth_plot <- cwm_m2 %>%
  dplyr::select(Average_Depth_m, all_of(sig_traits)) %>%
  pivot_longer(cols = -Average_Depth_m, names_to = "Trait", values_to = "Expression")


# Filter for significant / interesting traits
cwm_gam_df <- cwm_depth_plot %>% filter(Trait %in% sig_traits)

# Function to run GAM and extract key statistics
run_gam <- function(trait_name, data) {
  df <- data %>% filter(Trait == trait_name)
  gam_mod <- gam(Expression ~ s(Average_Depth_m), data = df, method = "REML")
  
  # Extract statistics
  summary_gam <- summary(gam_mod)
  tibble(
    Trait = trait_name,
    edf = summary_gam$s.table[,"edf"],
    F_value = summary_gam$s.table[,"F"],
    p_value = summary_gam$s.table[,"p-value"],
    R2_adj = summary_gam$r.sq
  )
}

# Loop through traits
gam_results <- map_dfr(sig_traits, ~ run_gam(.x, cwm_gam_df))

# View results
print(gam_results)
write.csv(gam_results, "GAM_results_depth_sig_traits.csv", row.names = FALSE)

