---
title: "Phenotypic Variation Across Genomic PCA Clusters"
date: "2026-12-02"
output:
  html_document:
    keep_md: yes
---



## 1. Load Packages


``` r
library(dplyr)
```

## 2. Data Preparation & Merging with Genomic PCA Clusters

Load the raw first-harvest phenotype dataset, compute composite traits (`Fecundity`, `BushyScore`, and `FlowerTime`), subset to Midwestern growth chamber (`GC`) individuals, and remove within-city univariate outliers ($> 3\text{ SD}$ from the city mean), matching `process-phenotype-data.Rmd`. Then summarize genotype-level means and merge them with genomic PCA eigenvectors (`data/midwestCapsella-pca.eigenvec`), assigning each sequenced genotype to **Cluster 1** (`PC1 < 0`) or **Cluster 2** (`PC1 > 0`), corresponding to the two distinct clusters along PC1 in Figure 5B.


``` r
# 1. Load and prepare GC phenotypic data
Harv1Individuals <- read.csv("../data/1stHarvRformatedSeeds_Nov27.csv")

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

# 2. Summarize genotype-level phenotypic means
summary_traits <- c(
  "Rosette_D", "Lobed_level", "Height_Flower", "Days_Fower_Cull",
  "Height_Harvest", "N_Fruits", "DaysGermToBolt", "Rosette_branches",
  "Cauline_branches", "DaysBoltToFlower", "DaysPlantToBolt",
  "Seed_count", "Fecundity", "BushyScore", "FlowerTime"
)

genotype_means <- Harv1GCMidWestInd %>%
  group_by(Genotype, City, ParentGrowingConditions, Population, Individual, GrowingConditions) %>%
  summarise(
    N = n(),
    across(all_of(summary_traits), ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

# 3. Load PCA eigenvectors and assign Cluster 1 (PC1 < 0) vs. Cluster 2 (PC1 > 0)
pca_eigenvec <- read.table("../data/midwestCapsella-pca.eigenvec", header = FALSE)
colnames(pca_eigenvec) <- c("FID", "IID", paste0("PC", seq_len(ncol(pca_eigenvec) - 2)))

pca_eigenvec <- pca_eigenvec %>%
  mutate(
    # Convert sequencing sample IDs (e.g., "GR10_1_S8_L002") to phenotype Genotype IDs ("GR 10:1")
    Genotype = sub("^([A-Za-z]+)(\\d+)_(\\d+)_.*$", "\\1 \\2:\\3", IID),
    Cluster  = factor(
      ifelse(PC1 < 0, "Cluster 1", "Cluster 2"),
      levels = c("Cluster 1", "Cluster 2")
    )
  )

# 4. Merge genotype-level phenotype means with PCA clusters
pca_phenotypes <- inner_join(genotype_means, pca_eigenvec, by = "Genotype") %>%
  mutate(
    Genotype = as.factor(Genotype),
    City     = as.factor(City)
  )

# Verify sample sizes by cluster and city
table(pca_phenotypes$Cluster)
```

```
## 
## Cluster 1 Cluster 2 
##        25         7
```

``` r
table(pca_phenotypes$City, pca_phenotypes$Cluster)
```

```
##               
##                Cluster 1 Cluster 2
##   Detroit              4         1
##   Grand Rapids         9         1
##   Kalamazoo            5         2
##   Madison              2         2
##   Milwaukee            5         1
```

## 3. Cluster Summary Statistics (Means $\pm$ SE)

Summarize genotype-level trait means, standard errors, and medians within each genomic PCA cluster.


``` r
focal_traits <- c(
  "DaysPlantToBolt", "Rosette_D", "FlowerTime",
  "Height_Flower", "Height_Harvest", "BushyScore", "Fecundity"
)

cluster_summary <- do.call(rbind, lapply(focal_traits, function(tr) {
  pca_phenotypes %>%
    group_by(Cluster) %>%
    summarise(
      Trait  = tr,
      N      = sum(!is.na(.data[[tr]])),
      Mean   = mean(.data[[tr]], na.rm = TRUE),
      SD     = sd(.data[[tr]], na.rm = TRUE),
      SE     = sd(.data[[tr]], na.rm = TRUE) / sqrt(sum(!is.na(.data[[tr]]))),
      Median = median(.data[[tr]], na.rm = TRUE),
      .groups = "drop"
    )
}))

print(cluster_summary)
```

```
## # A tibble: 14 × 7
##    Cluster   Trait               N     Mean       SD      SE   Median
##    <fct>     <chr>           <int>    <dbl>    <dbl>   <dbl>    <dbl>
##  1 Cluster 1 DaysPlantToBolt    24   33.3     13.9     2.84    29.3  
##  2 Cluster 2 DaysPlantToBolt     7   30.4      9.32    3.52    29.7  
##  3 Cluster 1 Rosette_D          25   27.8      5.02    1.00    28.8  
##  4 Cluster 2 Rosette_D           7   26.7      6.71    2.54    25.7  
##  5 Cluster 1 FlowerTime         24   37.8     14.0     2.85    33.8  
##  6 Cluster 2 FlowerTime          7   34.6      8.93    3.38    33.7  
##  7 Cluster 1 Height_Flower      25    8.04     5.51    1.10     6.23 
##  8 Cluster 2 Height_Flower       7    7.33     5.73    2.17     5.17 
##  9 Cluster 1 Height_Harvest     23   55.8     16.6     3.46    62.4  
## 10 Cluster 2 Height_Harvest      7   52.4     14.2     5.36    58.8  
## 11 Cluster 1 BushyScore         23   -0.564    0.863   0.180   -0.526
## 12 Cluster 2 BushyScore          6   -0.414    1.27    0.518   -0.690
## 13 Cluster 1 Fecundity          20 5651.    3161.    707.    6228.   
## 14 Cluster 2 Fecundity           7 4947.    1268.    479.    5016.
```

## 4. Normality Diagnostics (Q-Q Plots)

Inspect normal Q-Q plots for genotype-level trait means to confirm whether non-parametric comparisons (Kruskal-Wallis tests) are appropriate.


``` r
par(mfrow = c(2, 4))
for (tr in focal_traits) {
  qqnorm(pca_phenotypes[[tr]], main = tr)
  qqline(pca_phenotypes[[tr]])
}
par(mfrow = c(1, 1))
```

![](phenotypes-and-pca_files/figure-html/normality-qq-1.png)<!-- -->

## 5. Kruskal-Wallis Tests & Multiple Testing (FDR) Correction (Supplementary Table)

Test whether any focal phenotypic trait differs significantly between genomic PCA Cluster 1 and Cluster 2 using Kruskal-Wallis rank-sum tests (`kruskal.test`), apply Benjamini-Hochberg FDR adjustment across all seven traits, display the resulting supplementary table, and write it to `tables/supp_table_pca_clusters_kruskal_wallis.csv`.


``` r
kw_results <- do.call(rbind, lapply(focal_traits, function(tr) {
  test <- kruskal.test(reformulate("Cluster", response = tr), data = pca_phenotypes)
  data.frame(
    Trait     = tr,
    Chisq     = unname(test$statistic),
    Df        = unname(test$parameter),
    P_value   = test$p.value,
    row.names = NULL
  )
}))

kw_results$P_BH <- p.adjust(kw_results$P_value, method = "BH")

# Display Supplementary Table
kw_display <- kw_results %>%
  mutate(
    Chisq   = round(Chisq, 3),
    P_value = formatC(P_value, digits = 3, format = "g"),
    P_BH    = formatC(P_BH, digits = 3, format = "g")
  )
knitr::kable(
  kw_display,
  caption = "Supplementary Table: Kruskal-Wallis test results comparing genotype-level phenotypic traits between genomic PCA Cluster 1 and Cluster 2, with Benjamini-Hochberg FDR-adjusted p-values."
)
```



Table: Supplementary Table: Kruskal-Wallis test results comparing genotype-level phenotypic traits between genomic PCA Cluster 1 and Cluster 2, with Benjamini-Hochberg FDR-adjusted p-values.

|Trait           | Chisq| Df|P_value |P_BH  |
|:---------------|-----:|--:|:-------|:-----|
|DaysPlantToBolt | 0.001|  1|0.981   |0.981 |
|Rosette_D       | 0.019|  1|0.891   |0.981 |
|FlowerTime      | 0.045|  1|0.832   |0.981 |
|Height_Flower   | 0.325|  1|0.569   |0.981 |
|Height_Harvest  | 0.736|  1|0.391   |0.981 |
|BushyScore      | 0.046|  1|0.829   |0.981 |
|Fecundity       | 0.306|  1|0.58    |0.981 |

``` r
# Write Supplementary Table to CSV
dir.create("../tables", showWarnings = FALSE, recursive = TRUE)
write.csv(kw_results, "../tables/supp_table_pca_clusters_kruskal_wallis.csv", row.names = FALSE)
```
