## Species Trait Ordination##


# This script loads a fuzzy-coded species trait matrix (scaled 0–1) describing four
# functional trait categories for 42 benthic species:
# - Growth form
# - Projection
# - Structural integrity
# - Surface complexity

# A multivariate ordination is then performed to explore similarities and differences
# in trait composition among species. The aim is to visualise how species separate
# within trait space and to assess whether distinct functional groupings emerge
# based on shared trait characteristics.

#Load libraries
library(vegan)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(patchwork)

#Set working directory and read data
setwd("C:/Users/sandr/OneDrive/Documents/Kiera_Coding/Paper/Analysis/New_Analysis")
fname <- "species_x_traits_v2.csv"
trait_data <- read.csv(fname, header = TRUE, stringsAsFactors = FALSE, check.names=FALSE)

#Keep only trait columns (exclude Species)
trait_cols <- colnames(trait_data)[!colnames(trait_data) %in% "Species"]
trait_matrix <- trait_data[, trait_cols]

#Convert all trait columns to numeric and replace NA with 0
trait_matrix[] <- lapply(trait_matrix, function(x) as.numeric(as.character(x)))
trait_matrix[is.na(trait_matrix)] <- 0

#Set row names as species
row.names(trait_matrix) <- trait_data$Species

#Compute Bray-Curtis distance and run NMDS
dist_matrix <- vegdist(trait_matrix, method = "bray")

set.seed(123)  
nmds <- metaMDS(dist_matrix, k = 2, trymax = 100)

#Extract NMDS scores
scores_df <- as.data.frame(scores(nmds))
scores_df$Species <- rownames(scores_df)

#Cluster species using k-means
set.seed(123)
k <- 4  # choose number of clusters
clusters <- kmeans(scores_df[, c("NMDS1", "NMDS2")], centers = k)$cluster
scores_df$Group <- as.factor(clusters)


#Plot NMDS with clusters and species names
p <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = Group)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = Species), max.overlaps = 50) +
  stat_ellipse(aes(fill = Group), geom = "polygon", alpha = 0.2, color = NA) +
  theme_minimal() +
  labs(title = "NMDS of Species Based on Fuzzy-Coded Traits",
       color = "Trait-based Group", fill = "Trait-based Group")
print(p)

ggsave("NMDS_With_Species_names_jan.jpeg", plot = p, width = 12, height = 8, dpi = 600)



# Fit traits to the NMDS ordination
fit_traits <- envfit(nmds, trait_matrix, permutations = 999)

# Extract trait vectors
trait_scores <- as.data.frame(scores(fit_traits, display = "vectors"))
trait_scores$Trait <- rownames(trait_scores)

# Plot NMDS with clusters and trait arrows instead of species names
a <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = Group)) +
  geom_point(size = 3) +  # species points
  stat_ellipse(aes(fill = Group), geom = "polygon", alpha = 0.2, color = NA) +
  # add trait arrows
  geom_segment(data = trait_scores,
               aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.3, "cm")), 
               color = "black") +
  geom_text_repel(data = trait_scores,
                  aes(x = NMDS1, y = NMDS2, label = Trait),
                  inherit.aes = FALSE) +
  theme_minimal() +
  labs(title = "NMDS of Species with Trait Vectors",
       color = "Trait-based Group", fill = "Trait-based Group")
print(a)
ggsave("NMDS_Species_With_all_trait_vectors.jpeg", plot = a, width = 12, height = 8, dpi = 300)


#This plot shows the most important traits for defining the clusters
# Fit traits to NMDS
fit_traits <- envfit(nmds, trait_matrix, permutations = 999)

# Keep only significant traits (p < 0.05)
sig_traits <- scores(fit_traits, display = "vectors")
sig_traits <- as.data.frame(sig_traits)
sig_traits$Trait <- rownames(sig_traits)
sig_traits$pval <- fit_traits$vectors$pvals
sig_traits <- sig_traits[sig_traits$pval < 0.05, ]  # filter

# Plot NMDS with clusters + significant trait arrows
b <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = Group)) +
  geom_point(size = 3) +
  stat_ellipse(aes(fill = Group), geom = "polygon", alpha = 0.2, color = NA) +
  geom_segment(data = sig_traits,
               aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.3, "cm")), color = "black") +
  geom_text_repel(data = sig_traits,
                  aes(x = NMDS1, y = NMDS2, label = Trait),
                  inherit.aes = FALSE,
                  size = 5, box.padding = 0.5, max.overlaps = 20) +
  theme_minimal() +
  labs(title = "NMDS of Species with Significant Trait Vectors",
       color = "Trait-based Group", fill = "Trait-based Group")

print(b)

ggsave("NMDS_Species_With_sf_trait_vectors.jpeg", plot = b, width = 12, height = 8, dpi = 300)


##Combined plot for publication

legend_df <- scores_df %>%
  mutate(Species_clean = gsub("_", " ", Species)) %>%
  arrange(Group, Species) %>%
  mutate(ID = row_number())

scores_df <- scores_df %>%
  mutate(
    Species_clean = gsub("_", " ", Species)
  ) %>%
  arrange(Group, Species) %>%
  mutate(ID = row_number())

legend_df <- scores_df %>%
  select(NMDS1, NMDS2, Species, Species_clean, Group, ID)


##legend plot
legend_plot <- ggplot(legend_df, aes(x = 1, y = -ID)) +
  
  # coloured cluster point
  geom_point(color = cluster_cols[legend_df$Group], size = 3) +
  geom_text(aes(label = ID),
            colour = "black",
            size = 2.5,
            nudge_x = 0.06,   
            fontface = "bold") +
  
  # species name further right
  geom_text(aes(label = Species_clean),
            hjust = 0,
            nudge_x = 0.18,
            size = 3,
            fontface = "italic") +
  
  theme_void() +
  coord_cartesian(clip = "off") +
  xlim(1, 2.2)   


##combine plot

d <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2)) +
  
  geom_point(aes(color = Group), size = 3) +
  
  geom_text_repel(
    aes(label = ID),
    size = 3,
    colour = "black",
    max.overlaps = Inf,
    box.padding = 0.5,
    point.padding = 0.4,
    force = 3,
    force_pull = 1,
    segment.color = "grey50",
    segment.alpha = 0.5,
    seed = 123
  ) +
  
  stat_ellipse(aes(fill = Group),
               geom = "polygon",
               alpha = 0.2,
               color = NA) +
  
  geom_segment(data = sig_traits,
               aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.3, "cm")),
               color = "black") +
  
  geom_label_repel(
    data = sig_traits,
    aes(x = NMDS1, y = NMDS2, label = Trait),
    inherit.aes = FALSE,
    size = 4,
    box.padding = 0.6,
    point.padding = 0.6,
    label.padding = 0.1,
    label.size = 0.1,
    fill = "white",
    colour = "black",
    segment.color = "black",
    segment.alpha = 0.4,
    force = 7,
    max.overlaps = Inf,
    seed = 123,
    na.rm = TRUE
  ) +
  
  theme_minimal() +
  theme(
    legend.position = "none"
  ) 

print(d)

##combine and save

combined_fig <- d + legend_plot +
  plot_layout(widths = c(3.5, 1))  

combined_fig

ggsave("NMDS_final_figure_4.pdf",
       plot = combined_fig,
       width =29,
       height = 18,
       units = "cm",
       device = cairo_pdf)

ggsave("NMDS_final_figure_4.jpeg", plot = combined_fig, width = 12, height = 8, dpi = 300)