# Generate Figure 4: GxE Interaction Boxplot for Fecundity (Growth Chamber vs. Greenhouse, Genotype Means)

library(dplyr)
library(ggplot2)

# Resolve paths whether run from project root or scripts/ directory
data_path <- if (file.exists("data/1stHarvRformatedSeeds_Nov27.csv")) {
  "data/1stHarvRformatedSeeds_Nov27.csv"
} else {
  "../data/1stHarvRformatedSeeds_Nov27.csv"
}

fig_dir <- if (dir.exists("figures")) "figures" else "../figures"

# 1. Load and prepare shared-genotype GC vs. GH data ----------------------
Harv1Individuals <- read.csv(data_path)

Harv1Individuals <- Harv1Individuals %>%
  mutate(
    Fecundity = (Seed_count / 5) * N_Fruits,
    across(c(HavHeight_Scaled, Rosbranches_Scaled, Caulibranches_Scaled), ~ as.vector(scale(.))),
    BushyScore = (Rosbranches_Scaled - Caulibranches_Scaled - HavHeight_Scaled) / 2
  )

GCGHInd <- Harv1Individuals %>%
  filter(City != "New York", GrowingConditions %in% c("GC", "GH")) %>%
  mutate(FlowerTime = DaysPlantToBolt + DaysBoltToFlower)

shared_genotypes <- GCGHInd %>%
  group_by(Genotype) %>%
  filter(n_distinct(GrowingConditions) == 2) %>%
  pull(Genotype) %>%
  unique()

GCvsGHData <- GCGHInd %>%
  filter(Genotype %in% shared_genotypes) %>%
  droplevels()

# Screen univariate outliers (> 3 SD within both City and GrowingConditions)
measured_traits <- c(
  "Rosette_D", "Height_Flower", "Height_Harvest", "N_Fruits",
  "Rosette_branches", "Cauline_branches", "DaysFridgetoGerm",
  "DaysPlantToBolt", "DaysBoltToFlower", "Seed_count",
  "Fecundity", "BushyScore", "FlowerTime"
)

z_abs <- function(x) {
  x <- as.numeric(x)
  abs(x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

GCvsGHData <- GCvsGHData %>%
  mutate(across(all_of(measured_traits), as.numeric))

for (tr in measured_traits) {
  z_city <- ave(GCvsGHData[[tr]], GCvsGHData$City, FUN = z_abs)
  z_env  <- ave(GCvsGHData[[tr]], GCvsGHData$GrowingConditions, FUN = z_abs)
  is_outlier <- !is.na(z_city) & !is.na(z_env) & z_city > 3.0 & z_env > 3.0
  GCvsGHData[[tr]][is_outlier] <- NA_real_
}

GCvsGHData <- GCvsGHData %>%
  mutate(
    City              = as.factor(City),
    GrowingConditions = factor(GrowingConditions, levels = c("GC", "GH"))
  )

# Summarize genotype means within each City and GrowingConditions
genotype_means <- GCvsGHData %>%
  group_by(City, GrowingConditions, Genotype) %>%
  summarise(
    Fecundity = if (all(is.na(Fecundity))) NA_real_ else mean(Fecundity, na.rm = TRUE),
    .groups   = "drop"
  )

# 2. Generate Figure 4: Fecundity across cities and environments ----------
FecundityPlot <- ggplot(
  data = genotype_means,
  aes(x = City, y = Fecundity, colour = GrowingConditions)
) +
  geom_boxplot(
    outlier.shape = NA,
    linewidth     = 1,
    position      = position_dodge(width = 0.75)
  ) +
  geom_point(
    position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),
    size     = 2.5,
    alpha    = 0.6
  ) +
  scale_colour_manual(
    name   = "Growing Conditions",
    values = c("GC" = "forestgreen", "GH" = "#D55E00"),
    labels = c("GC" = "Growth chamber", "GH" = "Greenhouse")
  ) +
  theme(
    axis.line        = element_line(linewidth = 0.9, colour = "black"),
    axis.text        = element_text(colour = "black", size = 20),
    axis.title       = element_text(size = 25),
    axis.title.x     = element_text(vjust = -1.5),
    axis.title.y     = element_text(vjust = 2),
    panel.background = element_rect(fill = "white", colour = "white", linewidth = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.key       = element_rect(colour = NA, fill = NA),
    legend.position  = "top",
    legend.title     = element_text(size = 22),
    legend.text      = element_text(size = 20),
    plot.margin      = margin(1, 1, 1.2, 1.2, "cm")
  ) +
  labs(x = "City", y = "Fecundity")

ggsave(
  filename = file.path(fig_dir, "figure4_gxe_fecundity.png"),
  plot     = FecundityPlot,
  width    = 12,
  height   = 9,
  dpi      = 600,
  bg       = "white"
)
