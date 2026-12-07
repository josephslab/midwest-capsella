# Generate Figure 4: Two-Panel GxE Interaction Boxplots for Fecundity and Rosette Diameter
# (Growth Chamber vs. Greenhouse, Genotype Means, with Tukey-adjusted GxE Post-Hoc Letters)

library(dplyr)
library(ggplot2)
library(glmmTMB)
library(emmeans)
library(multcomp)
library(grid)
library(gridExtra)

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
    across(
      c(Individual, Population, City_L, City, ParentBlock,
        ParentGrowingConditions, Genotype, F2_Rep),
      as.factor
    ),
    GrowingConditions = factor(GrowingConditions, levels = c("GC", "GH"))
  )

# 2. Fit GxE models and compute Tukey-adjusted post-hoc groupings ---------
# Groupings compare the GC - GH environmental response across cities (alpha = 0.05)
get_gxe_cld <- function(response, data) {
  form <- as.formula(paste(
    response,
    "~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + City:GrowingConditions + (1 | Genotype)"
  ))
  mod <- glmmTMB(
    form,
    dispformula = ~ GrowingConditions,
    family      = gaussian(),
    data        = data,
    REML        = FALSE
  )
  emm      <- emmeans(mod, ~ GrowingConditions | City)
  response_diff <- contrast(emm, method = "pairwise", adjust = "none")
  cld_df   <- as.data.frame(
    cld(response_diff, by = NULL, adjust = "tukey", Letters = letters, alpha = 0.05)
  )
  cld_df %>%
    transmute(
      City  = factor(City, levels = levels(data$City)),
      label = trimws(.group)
    )
}

cld_fecundity <- get_gxe_cld("Fecundity", GCvsGHData)
cld_rosette   <- get_gxe_cld("Rosette_D", GCvsGHData)

# Summarize genotype means within each City and GrowingConditions
figure4_traits <- c("Fecundity", "Rosette_D")

genotype_means <- GCvsGHData %>%
  group_by(City, GrowingConditions, Genotype) %>%
  summarise(
    across(all_of(figure4_traits), ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

# 3. Plot helper: grouped boxplot with jittered genotype means & CLDs -----
plot_gxe_panel <- function(data, y_var, cld_df, y_label, panel_title, show_legend = FALSE) {
  y_range <- diff(range(data[[y_var]], na.rm = TRUE))

  # Place a bracket over each city's GC/GH pair just above its highest genotype mean
  ann_df <- data %>%
    group_by(City) %>%
    summarise(y_max = max(.data[[y_var]], na.rm = TRUE), .groups = "drop") %>%
    left_join(cld_df, by = "City") %>%
    mutate(
      x_num   = as.numeric(City),
      y_bar   = y_max + 0.045 * y_range,
      y_tick  = y_bar - 0.015 * y_range,
      y_label = y_bar + 0.035 * y_range
    )

  ggplot(
    data = data,
    aes(x = City, y = .data[[y_var]], colour = GrowingConditions)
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
    geom_segment(
      data        = ann_df,
      aes(x = x_num - 0.22, xend = x_num + 0.22, y = y_bar, yend = y_bar),
      inherit.aes = FALSE,
      colour      = "grey30",
      linewidth   = 0.6
    ) +
    geom_segment(
      data        = ann_df,
      aes(x = x_num - 0.22, xend = x_num - 0.22, y = y_tick, yend = y_bar),
      inherit.aes = FALSE,
      colour      = "grey30",
      linewidth   = 0.6
    ) +
    geom_segment(
      data        = ann_df,
      aes(x = x_num + 0.22, xend = x_num + 0.22, y = y_tick, yend = y_bar),
      inherit.aes = FALSE,
      colour      = "grey30",
      linewidth   = 0.6
    ) +
    geom_text(
      data        = ann_df,
      aes(x = City, y = y_label, label = label),
      inherit.aes = FALSE,
      colour      = "black",
      size        = 6.5,
      fontface    = "bold"
    ) +
    scale_colour_manual(
      name   = "Growing Conditions",
      values = c("GC" = "forestgreen", "GH" = "#D55E00"),
      labels = c("GC" = "Growth chamber", "GH" = "Greenhouse")
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
    theme(
      axis.line         = element_line(linewidth = 0.9, colour = "black"),
      axis.text.x       = element_text(colour = "black", size = 18, angle = 25, hjust = 1),
      axis.text.y       = element_text(colour = "black", size = 20),
      axis.title        = element_text(size = 25),
      axis.title.x      = element_text(vjust = -0.5),
      axis.title.y      = element_text(vjust = 2),
      plot.title        = element_text(size = 30),
      panel.background  = element_rect(fill = "white", colour = "white", linewidth = 0.5),
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      legend.background = element_rect(colour = NA, fill = "white"),
      legend.key        = element_rect(colour = NA, fill = NA),
      legend.key.width  = unit(1.2, "cm"),
      legend.spacing.x  = unit(0.5, "cm"),
      legend.position   = if (show_legend) "top" else "none",
      legend.direction  = "horizontal",
      legend.title      = element_text(size = 22, margin = margin(r = 20, unit = "pt")),
      legend.text       = element_text(size = 20, margin = margin(r = 25, unit = "pt")),
      plot.margin       = margin(15, 20, 15, 20, "pt")
    ) +
    labs(x = "City", y = y_label, title = panel_title)
}

set.seed(123)
p_fecundity_with_legend <- plot_gxe_panel(
  genotype_means, "Fecundity", cld_fecundity, "Fecundity", "A", show_legend = TRUE
)
p_rosette <- plot_gxe_panel(
  genotype_means, "Rosette_D", cld_rosette, "Rosette diameter (cm)", "B", show_legend = FALSE
)

# 4. Extract shared top legend and align both panels ----------------------
extract_legend <- function(a_gplot) {
  tmp <- ggplot_gtable(ggplot_build(a_gplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  tmp$grobs[[leg]]
}

shared_legend <- extract_legend(p_fecundity_with_legend)
p_fecundity   <- p_fecundity_with_legend + theme(legend.position = "none")

g_left  <- ggplotGrob(p_fecundity)
g_right <- ggplotGrob(p_rosette)

max_heights     <- grid::unit.pmax(g_left$heights, g_right$heights)
g_left$heights  <- max_heights
g_right$heights <- max_heights

panels <- arrangeGrob(g_left, g_right, ncol = 2)

combined_gxe <- arrangeGrob(
  shared_legend,
  panels,
  nrow    = 2,
  heights = c(1.0, 10)
)

ggsave(
  filename = file.path(fig_dir, "figure4_gxe_fecundity.png"),
  plot     = combined_gxe,
  width    = 20,
  height   = 10,
  dpi      = 600,
  bg       = "white"
)
