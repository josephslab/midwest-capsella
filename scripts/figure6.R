# Generate Figure 6: Phenotypic Traits Across Genomic PCA Clusters (Cluster Mean +/- SE with Raw Data Points)

library(dplyr)
library(ggplot2)
library(gridExtra)

# Resolve paths whether run from project root or scripts/ directory
data_dir <- if (dir.exists("data")) "data" else "../data"
fig_dir  <- if (dir.exists("figures")) "figures" else "../figures"

# 1. Load and prepare GC phenotypes + PCA cluster assignments -------------
Harv1Individuals <- read.csv(file.path(data_dir, "1stHarvRformatedSeeds_Nov27.csv"))

Harv1Individuals <- Harv1Individuals %>%
  mutate(
    Fecundity = (Seed_count / 5) * N_Fruits,
    across(c(HavHeight_Scaled, Rosbranches_Scaled, Caulibranches_Scaled), ~ as.vector(scale(.))),
    BushyScore = (Rosbranches_Scaled - Caulibranches_Scaled - HavHeight_Scaled) / 2
  )

Harv1GCMidWestInd <- Harv1Individuals %>%
  filter(GrowingConditions == "GC", City != "New York") %>%
  droplevels()

measured_traits <- c(
  "Rosette_D", "Height_Flower", "Height_Harvest", "N_Fruits",
  "Rosette_branches", "Cauline_branches", "DaysFridgetoGerm",
  "DaysPlantToBolt", "DaysBoltToFlower", "Seed_count", "Fecundity", "BushyScore"
)

remove_outliers_3sd <- function(x) {
  x <- as.numeric(x)
  z <- abs(x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
  ifelse(!is.na(z) & z > 3.0, NA_real_, x)
}

Harv1GCMidWestInd <- Harv1GCMidWestInd %>%
  group_by(City) %>%
  mutate(across(all_of(measured_traits), remove_outliers_3sd)) %>%
  ungroup() %>%
  mutate(FlowerTime = DaysPlantToBolt + DaysBoltToFlower)

focal_traits <- c(
  "DaysPlantToBolt", "Rosette_D", "FlowerTime",
  "Height_Flower", "Height_Harvest", "BushyScore", "Fecundity"
)

genotype_means <- Harv1GCMidWestInd %>%
  group_by(Genotype, City) %>%
  summarise(
    across(all_of(focal_traits), ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

pca_eigenvec <- read.table(file.path(data_dir, "midwestCapsella-pca.eigenvec"), header = FALSE)
colnames(pca_eigenvec) <- c("FID", "IID", paste0("PC", seq_len(ncol(pca_eigenvec) - 2)))

pca_eigenvec <- pca_eigenvec %>%
  mutate(
    Genotype = sub("^([A-Za-z]+)(\\d+)_(\\d+)_.*$", "\\1 \\2:\\3", IID),
    Cluster  = factor(
      ifelse(PC1 < 0, "Cluster 1", "Cluster 2"),
      levels = c("Cluster 1", "Cluster 2")
    )
  )

pca_raw_points <- inner_join(Harv1GCMidWestInd, pca_eigenvec, by = "Genotype")
pca_phenotypes <- inner_join(genotype_means, pca_eigenvec, by = "Genotype")

# 2. Plot helper: raw individual points + genotype-level cluster mean (+/- SE)
cluster_colours <- c("Cluster 1" = "purple", "Cluster 2" = "darkblue")

plot_cluster_trait <- function(raw_data, summary_data, y_var, y_label, plot_title) {
  ggplot() +
    geom_jitter(
      data   = raw_data,
      aes(x = Cluster, y = .data[[y_var]]),
      width  = 0.2,
      size   = 2,
      alpha  = 0.45,
      colour = "grey30"
    ) +
    stat_summary(
      data      = summary_data,
      aes(x = Cluster, y = .data[[y_var]]),
      fun.data  = mean_se,
      geom      = "errorbar",
      width     = 0.2,
      linewidth = 1.2,
      colour    = "black"
    ) +
    stat_summary(
      data = summary_data,
      aes(x = Cluster, y = .data[[y_var]], colour = Cluster),
      fun  = mean,
      geom = "point",
      size = 7
    ) +
    scale_colour_manual(values = cluster_colours) +
    theme(
      panel.background = element_rect(fill = "white", colour = "white", linewidth = 0.5),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position  = "none",
      axis.line        = element_line(linewidth = 0.9, colour = "black"),
      axis.text        = element_text(colour = "black", size = 20),
      axis.title       = element_text(size = 25),
      plot.title       = element_text(size = 30),
      plot.margin      = margin(0.8, 0.8, 0.8, 0.8, "cm")
    ) +
    labs(x = "Cluster", y = y_label, title = plot_title)
}

p_bolt     <- plot_cluster_trait(pca_raw_points, pca_phenotypes, "DaysPlantToBolt", "Bolting time (days)",        "A")
p_rosette  <- plot_cluster_trait(pca_raw_points, pca_phenotypes, "Rosette_D",       "Rosette diameter (cm)",      "B")
p_flower   <- plot_cluster_trait(pca_raw_points, pca_phenotypes, "FlowerTime",      "Flowering time (days)",      "C")
p_fh       <- plot_cluster_trait(pca_raw_points, pca_phenotypes, "Height_Flower",   "Height at flowering (cm)",   "D")
p_hh       <- plot_cluster_trait(pca_raw_points, pca_phenotypes, "Height_Harvest",  "Height at harvest (cm)",     "E")
p_bushy    <- plot_cluster_trait(pca_raw_points, pca_phenotypes, "BushyScore",      "Bushiness score",            "F")
p_fecund   <- plot_cluster_trait(pca_raw_points, pca_phenotypes, "Fecundity",       "Fecundity",                  "G")

combined_cluster_plots <- arrangeGrob(
  p_bolt, p_rosette, p_flower, p_fh, p_hh, p_bushy, p_fecund,
  ncol    = 2,
  padding = unit(1.5, "cm")
)

ggsave(
  filename = file.path(fig_dir, "figure6_pca_clusters.png"),
  plot     = combined_cluster_plots,
  width    = 18,
  height   = 26,
  dpi      = 600,
  bg       = "white"
)
