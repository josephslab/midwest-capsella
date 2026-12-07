---
title: "Greenhouse vs. Growth Chamber (GxE) Phenotype Analysis"
date: "2026-12-02"
output:
  html_document:
    keep_md: yes
---



## 1. Load Packages


``` r
library(dplyr)
library(car)
library(glmmTMB)
library(DHARMa)
library(emmeans)
library(multcomp)
```

## 2. Data Preparation, Shared-Genotype Subsetting, and Outlier Removal

Load the raw first-harvest dataset, compute composite phenotypes (`Fecundity` and `BushyScore`), filter to Midwestern populations grown in the growth chamber (`GC`) or greenhouse (`GH`), retain only genotypes represented in **both** environments, screen univariate outliers (> 3 SD within both `City` and `GrowingConditions`), and compute derived/transformed traits (`FlowerTime` and `Tsqrt_HH`).


``` r
Harv1Individuals <- read.csv("../data/1stHarvRformatedSeeds_Nov27.csv")

# Calculate Fecundity and Bushiness Score (consistent with process-phenotype-data.Rmd)
Harv1Individuals <- Harv1Individuals %>%
  mutate(
    Fecundity = (Seed_count / 5) * N_Fruits,
    across(c(HavHeight_Scaled, Rosbranches_Scaled, Caulibranches_Scaled), ~ as.vector(scale(.))),
    BushyScore = (Rosbranches_Scaled - Caulibranches_Scaled - HavHeight_Scaled) / 2
  )

# Filter to Midwestern GC and GH individuals
# Note: uses `%in%` (fixing `== c("GC", "GH")` vector recycling in the original script)
GCGHInd <- Harv1Individuals %>%
  filter(City != "New York", GrowingConditions %in% c("GC", "GH")) %>%
  mutate(FlowerTime = DaysPlantToBolt + DaysBoltToFlower)

# Retain only genotypes present in both GC and GH treatments
shared_genotypes <- GCGHInd %>%
  group_by(Genotype) %>%
  filter(n_distinct(GrowingConditions) == 2) %>%
  pull(Genotype) %>%
  unique()

GCvsGHData <- GCGHInd %>%
  filter(Genotype %in% shared_genotypes) %>%
  droplevels()

# Screen for univariate outliers (> 3 SD from BOTH City mean and GrowingConditions mean)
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

# Derived transformations and factor conversions
GCvsGHData <- GCvsGHData %>%
  mutate(
    HHreversed = max(Height_Harvest, na.rm = TRUE) + 1 - Height_Harvest,
    Tsqrt_HH   = sqrt(HHreversed),
    across(
      c(Individual, Population, City_L, City, ParentBlock,
        ParentGrowingConditions, GrowingConditions, Genotype, F2_Rep),
      as.factor
    )
  )

# Verify sample sizes across environments and cities
table(GCvsGHData$City, GCvsGHData$GrowingConditions)
```

```
##               
##                GC GH
##   Detroit      21 21
##   Grand Rapids 61 61
##   Kalamazoo    48 48
##   Madison      24 24
##   Milwaukee    36 37
```

## 3. Summary Statistics & Homogeneity of Variance (Levene's Tests)

Compute trait means and standard errors by growing environment (`GC` vs. `GH`), and run Levene's tests for homogeneity of variance across `City`, `ParentGrowingConditions`, and `GrowingConditions` with Benjamini-Hochberg FDR adjustment.


``` r
modeled_traits <- c(
  "Rosette_D", "DaysPlantToBolt", "FlowerTime",
  "Height_Flower", "Height_Harvest", "Tsqrt_HH",
  "BushyScore", "Fecundity"
)

# Means and SEs by GrowingConditions
env_summary <- do.call(rbind, lapply(modeled_traits, function(tr) {
  GCvsGHData %>%
    group_by(GrowingConditions) %>%
    summarise(
      Trait = tr,
      N     = sum(!is.na(.data[[tr]])),
      Mean  = mean(.data[[tr]], na.rm = TRUE),
      SE    = sd(.data[[tr]], na.rm = TRUE) / sqrt(sum(!is.na(.data[[tr]]))),
      .groups = "drop"
    )
}))
print(env_summary)
```

```
## # A tibble: 16 × 5
##    GrowingConditions Trait               N     Mean       SE
##    <fct>             <chr>           <int>    <dbl>    <dbl>
##  1 GC                Rosette_D         186   27.7     0.420 
##  2 GH                Rosette_D          68    7.52    0.336 
##  3 GC                DaysPlantToBolt   182   31.7     0.982 
##  4 GH                DaysPlantToBolt    68   19.9     0.706 
##  5 GC                FlowerTime        182   36.0     0.969 
##  6 GH                FlowerTime         67   23.4     0.776 
##  7 GC                Height_Flower     185    7.31    0.388 
##  8 GH                Height_Flower      68    5.9     0.405 
##  9 GC                Height_Harvest    170   56.0     1.35  
## 10 GH                Height_Harvest     72   26.1     0.898 
## 11 GC                Tsqrt_HH          170    6.54    0.0998
## 12 GH                Tsqrt_HH           72    8.61    0.0530
## 13 GC                BushyScore        157   -0.542   0.0737
## 14 GH                BushyScore         72    0.634   0.0760
## 15 GC                Fecundity         136 6355.    351.    
## 16 GH                Fecundity          73 2160.    124.
```

``` r
# Levene's tests across City, ParentGrowingConditions, and GrowingConditions
levene_city_p <- sapply(modeled_traits, function(tr) {
  leveneTest(reformulate("City", response = tr), data = GCvsGHData)$`Pr(>F)`[1]
})
levene_pgc_p <- sapply(modeled_traits, function(tr) {
  leveneTest(reformulate("ParentGrowingConditions", response = tr), data = GCvsGHData)$`Pr(>F)`[1]
})
levene_env_p <- sapply(modeled_traits, function(tr) {
  leveneTest(reformulate("GrowingConditions", response = tr), data = GCvsGHData)$`Pr(>F)`[1]
})

levene_results <- data.frame(
  Trait     = modeled_traits,
  City_P    = levene_city_p,
  City_P_BH = p.adjust(levene_city_p, method = "BH"),
  PGC_P     = levene_pgc_p,
  PGC_P_BH  = p.adjust(levene_pgc_p, method = "BH"),
  Env_P     = levene_env_p,
  Env_P_BH  = p.adjust(levene_env_p, method = "BH"),
  row.names = NULL
)
print(levene_results)
```

```
##             Trait       City_P  City_P_BH        PGC_P     PGC_P_BH
## 1       Rosette_D 0.9936095663 0.99360957 5.912513e-02 7.883351e-02
## 2 DaysPlantToBolt 0.0001650157 0.00127845 4.338408e-06 1.735363e-05
## 3      FlowerTime 0.0003196124 0.00127845 1.882722e-05 5.020592e-05
## 4   Height_Flower 0.0432665762 0.08653315 2.012778e-06 1.610223e-05
## 5  Height_Harvest 0.6542165143 0.74767602 1.973852e-03 3.947704e-03
## 6        Tsqrt_HH 0.5173025858 0.68973678 1.236451e-02 1.978322e-02
## 7      BushyScore 0.3431517071 0.54904273 5.394726e-01 5.394726e-01
## 8       Fecundity 0.0080568296 0.02148488 2.121722e-01 2.424825e-01
##          Env_P     Env_P_BH
## 1 3.809649e-08 1.523860e-07
## 2 5.951777e-06 1.190355e-05
## 3 3.966590e-05 5.288787e-05
## 4 1.376563e-03 1.376563e-03
## 5 2.738469e-05 4.381550e-05
## 6 7.273260e-08 1.939536e-07
## 7 4.826908e-04 5.516466e-04
## 8 1.757361e-14 1.405889e-13
```

## 4. Genotype-by-Environment (`City * GrowingConditions`) Models (`glmmTMB`)

Test for differences in plasticity across cities (G×E) by comparing full models containing `City * GrowingConditions` against additive reduced models (`City + GrowingConditions`) via likelihood-ratio tests (`anova`), and inspect `DHARMa` simulated residuals.


``` r
fit_gxe_glmm <- function(response, data, family = gaussian(), dispformula = ~ 1, reml = FALSE) {
  full_formula <- as.formula(paste(
    response, "~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + City:GrowingConditions + (1 | Genotype)"
  ))
  null_formula <- as.formula(paste(
    response, "~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + (1 | Genotype)"
  ))

  mod_full <- glmmTMB(full_formula, dispformula = dispformula, family = family, data = data, REML = reml)
  mod_null <- glmmTMB(null_formula, dispformula = dispformula, family = family, data = data, REML = reml)

  list(
    full_model = mod_full,
    null_model = mod_null,
    lrt        = anova(mod_null, mod_full)
  )
}
```

### 4.1 Gaussian Models (Rosette Diameter, Height at Flowering, Bushiness Score, and Fecundity)


``` r
# Rosette Diameter
gxe_Rosette_D <- fit_gxe_glmm(
  "Rosette_D", GCvsGHData,
  family = gaussian(), dispformula = ~ GrowingConditions
)
summary(gxe_Rosette_D$full_model)
```

```
##  Family: gaussian  ( identity )
## Formula:          
## Rosette_D ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions +  
##     City:GrowingConditions + (1 | Genotype)
## Dispersion:                 ~GrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##    1394.3    1454.4    -680.1    1360.3       237 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 12.7     3.564   
##  Residual               NA        NA   
## Number of obs: 254, groups:  Genotype, 63
## 
## Conditional model:
##                                      Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                           24.2988     2.1784  11.155  < 2e-16 ***
## ParentGrowingConditionsGC              0.6781     1.7766   0.382 0.702709    
## ParentGrowingConditionsGH             -0.6044     1.8592  -0.325 0.745134    
## CityGrand Rapids                       5.7980     1.8806   3.083 0.002049 ** 
## CityKalamazoo                          3.4275     1.8822   1.821 0.068615 .  
## CityMadison                            0.6105     2.1004   0.291 0.771332    
## CityMilwaukee                          2.2580     1.9894   1.135 0.256362    
## F2_Rep2                               -0.2901     0.4483  -0.647 0.517631    
## F2_Rep3                                0.4696     0.4237   1.108 0.267803    
## GrowingConditionsGH                  -16.5362     0.9079 -18.214  < 2e-16 ***
## CityGrand Rapids:GrowingConditionsGH  -3.9348     1.2335  -3.190 0.001423 ** 
## CityKalamazoo:GrowingConditionsGH     -3.8588     1.2403  -3.111 0.001864 ** 
## CityMadison:GrowingConditionsGH       -2.0914     1.3151  -1.590 0.111759    
## CityMilwaukee:GrowingConditionsGH     -5.0525     1.4659  -3.447 0.000568 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                     Estimate Std. Error z value Pr(>|z|)    
## (Intercept)           1.1735     0.0718  16.344  < 2e-16 ***
## GrowingConditionsGH  -0.6087     0.1732  -3.514 0.000441 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
gxe_Rosette_D$lrt
```

```
## Data: data
## Models:
## mod_null: Rosette_D ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~GrowingConditions
## mod_null:     (1 | Genotype), zi=~0, disp=~GrowingConditions
## mod_full: Rosette_D ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~GrowingConditions
## mod_full:     City:GrowingConditions + (1 | Genotype), zi=~0, disp=~GrowingConditions
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)   
## mod_null 13 1402.8 1448.8 -688.40   1376.8                            
## mod_full 17 1394.3 1454.4 -680.14   1360.3 16.518      4   0.002397 **
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
simulateResiduals(gxe_Rosette_D$full_model, plot = TRUE)
```

![](greenhouse-vs-chamber_files/figure-html/gxe-gaussian-models-1.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.148 0.296 0.088 0.628 0.332 0.14 0.828 0.62 0.348 0.936 0.736 0.972 0.36 0.456 0.796 0.696 0.612 0.46 0.796 0.46 ...
```

``` r
# Height at Flowering
gxe_Height_Flower <- fit_gxe_glmm(
  "Height_Flower", GCvsGHData,
  family = gaussian(), dispformula = ~ ParentGrowingConditions
)
summary(gxe_Height_Flower$full_model)
```

```
##  Family: gaussian  ( identity )
## Formula:          
## Height_Flower ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions +  
##     City:GrowingConditions + (1 | Genotype)
## Dispersion:                     ~ParentGrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##    1403.6    1467.2    -683.8    1367.6       235 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 7.702    2.775   
##  Residual                NA       NA   
## Number of obs: 253, groups:  Genotype, 63
## 
## Conditional model:
##                                      Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                          10.71628    1.90853   5.615 1.97e-08 ***
## ParentGrowingConditionsGC            -4.51007    1.57042  -2.872  0.00408 ** 
## ParentGrowingConditionsGH             0.34760    1.64830   0.211  0.83298    
## CityGrand Rapids                     -1.33473    1.58247  -0.843  0.39898    
## CityKalamazoo                        -1.61105    1.57323  -1.024  0.30581    
## CityMadison                          -2.52811    1.75483  -1.441  0.14968    
## CityMilwaukee                        -1.73824    1.66234  -1.046  0.29572    
## F2_Rep2                               0.08983    0.46473   0.193  0.84673    
## F2_Rep3                               0.37119    0.46199   0.803  0.42170    
## GrowingConditionsGH                  -4.08901    1.21184  -3.374  0.00074 ***
## CityGrand Rapids:GrowingConditionsGH  3.09892    1.58113   1.960  0.05000 .  
## CityKalamazoo:GrowingConditionsGH     2.02031    1.55815   1.297  0.19477    
## CityMadison:GrowingConditionsGH       1.89233    1.73744   1.089  0.27609    
## CityMilwaukee:GrowingConditionsGH     0.36217    1.78729   0.203  0.83942    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                           Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                 1.4018     0.1880   7.455 9.01e-14 ***
## ParentGrowingConditionsGC  -0.4525     0.2064  -2.193   0.0283 *  
## ParentGrowingConditionsGH  -0.2075     0.2011  -1.032   0.3022    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
gxe_Height_Flower$lrt
```

```
## Data: data
## Models:
## mod_null: Height_Flower ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~ParentGrowingConditions
## mod_null:     (1 | Genotype), zi=~0, disp=~ParentGrowingConditions
## mod_full: Height_Flower ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~ParentGrowingConditions
## mod_full:     City:GrowingConditions + (1 | Genotype), zi=~0, disp=~ParentGrowingConditions
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)
## mod_null 14 1400.8 1450.3 -686.41   1372.8                         
## mod_full 18 1403.6 1467.2 -683.80   1367.6 5.2143      4      0.266
```

``` r
simulateResiduals(gxe_Height_Flower$full_model, plot = TRUE)
```

![](greenhouse-vs-chamber_files/figure-html/gxe-gaussian-models-2.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.136 0.168 0.108 0.896 0.372 0.616 0.692 0.54 0.96 0.648 0.884 0.664 0.228 0.032 0.46 0.56 0.636 0.816 0.968 0.68 ...
```

``` r
# Bushiness Score
gxe_BushyScore <- fit_gxe_glmm(
  "BushyScore", GCvsGHData,
  family = gaussian(), dispformula = ~ GrowingConditions
)
summary(gxe_BushyScore$full_model)
```

```
##  Family: gaussian  ( identity )
## Formula:          
## BushyScore ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions +  
##     City:GrowingConditions + (1 | Genotype)
## Dispersion:                  ~GrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##     529.8     588.1    -247.9     495.8       212 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 0.2108   0.4591  
##  Residual                 NA       NA  
## Number of obs: 229, groups:  Genotype, 61
## 
## Conditional model:
##                                       Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                          -0.626011   0.336411  -1.861   0.0628 .  
## ParentGrowingConditionsGC             0.485330   0.269846   1.799   0.0721 .  
## ParentGrowingConditionsGH             0.130882   0.281792   0.464   0.6423    
## CityGrand Rapids                     -0.291321   0.293892  -0.991   0.3216    
## CityKalamazoo                        -0.284162   0.295899  -0.960   0.3369    
## CityMadison                          -0.053569   0.324272  -0.165   0.8688    
## CityMilwaukee                        -0.109253   0.319885  -0.342   0.7327    
## F2_Rep2                              -0.009078   0.098177  -0.092   0.9263    
## F2_Rep3                              -0.009067   0.096346  -0.094   0.9250    
## GrowingConditionsGH                   1.348819   0.209302   6.444 1.16e-10 ***
## CityGrand Rapids:GrowingConditionsGH -0.208696   0.275821  -0.757   0.4493    
## CityKalamazoo:GrowingConditionsGH    -0.258404   0.279679  -0.924   0.3555    
## CityMadison:GrowingConditionsGH      -0.194314   0.297928  -0.652   0.5143    
## CityMilwaukee:GrowingConditionsGH    -0.076857   0.322485  -0.238   0.8116    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                     Estimate Std. Error z value Pr(>|z|)    
## (Intercept)         -0.32137    0.06991  -4.597 4.29e-06 ***
## GrowingConditionsGH -0.51241    0.12902  -3.971 7.15e-05 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
gxe_BushyScore$lrt
```

```
## Data: data
## Models:
## mod_null: BushyScore ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~GrowingConditions
## mod_null:     (1 | Genotype), zi=~0, disp=~GrowingConditions
## mod_full: BushyScore ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~GrowingConditions
## mod_full:     City:GrowingConditions + (1 | Genotype), zi=~0, disp=~GrowingConditions
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)
## mod_null 13 522.85 567.48 -248.42   496.85                         
## mod_full 17 529.76 588.14 -247.88   495.76 1.0839      4     0.8968
```

``` r
simulateResiduals(gxe_BushyScore$full_model, plot = TRUE)
```

![](greenhouse-vs-chamber_files/figure-html/gxe-gaussian-models-3.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.952 0.888 0.428 0.208 0.296 0.404 0.432 0.808 0.448 0.276 0.116 0.168 0.288 0.94 0.172 0.344 0.288 0.216 0.16 0.192 ...
```

``` r
# Fecundity
gxe_Fecundity <- fit_gxe_glmm(
  "Fecundity", GCvsGHData,
  family = gaussian(), dispformula = ~ GrowingConditions
)
summary(gxe_Fecundity$full_model)
```

```
##  Family: gaussian  ( identity )
## Formula:          
## Fecundity ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions +  
##     City:GrowingConditions + (1 | Genotype)
## Dispersion:                 ~GrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##    3834.2    3891.0   -1900.1    3800.2       192 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 206468   454.4   
##  Residual                 NA      NA   
## Number of obs: 209, groups:  Genotype, 58
## 
## Conditional model:
##                                      Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                            7370.2      932.9   7.900 2.78e-15 ***
## ParentGrowingConditionsGC              -409.5      560.8  -0.730 0.465225    
## ParentGrowingConditionsGH               466.3      548.0   0.851 0.394741    
## CityGrand Rapids                      -3578.5     1005.1  -3.560 0.000370 ***
## CityKalamazoo                         -2189.0     1014.4  -2.158 0.030932 *  
## CityMadison                            1510.3     1082.8   1.395 0.163101    
## CityMilwaukee                         -1744.4     1087.3  -1.604 0.108645    
## F2_Rep2                                 436.2      225.1   1.938 0.052666 .  
## F2_Rep3                                 674.8      219.2   3.078 0.002081 ** 
## GrowingConditionsGH                   -5649.1      811.8  -6.959 3.43e-12 ***
## CityGrand Rapids:GrowingConditionsGH   3938.4     1026.1   3.838 0.000124 ***
## CityKalamazoo:GrowingConditionsGH      2162.0     1038.1   2.083 0.037287 *  
## CityMadison:GrowingConditionsGH       -1798.7     1106.8  -1.625 0.104130    
## CityMilwaukee:GrowingConditionsGH       888.1     1120.9   0.792 0.428179    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                     Estimate Std. Error z value Pr(>|z|)    
## (Intercept)          8.15457    0.06457  126.30   <2e-16 ***
## GrowingConditionsGH -1.51587    0.11404  -13.29   <2e-16 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
gxe_Fecundity$lrt
```

```
## Data: data
## Models:
## mod_null: Fecundity ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~GrowingConditions
## mod_null:     (1 | Genotype), zi=~0, disp=~GrowingConditions
## mod_full: Fecundity ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~GrowingConditions
## mod_full:     City:GrowingConditions + (1 | Genotype), zi=~0, disp=~GrowingConditions
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)    
## mod_null 13 3861.7 3905.2 -1917.8   3835.7                             
## mod_full 17 3834.2 3891.0 -1900.1   3800.2 35.541      4  3.597e-07 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
simulateResiduals(gxe_Fecundity$full_model, plot = TRUE)
```

![](greenhouse-vs-chamber_files/figure-html/gxe-gaussian-models-4.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.836 0.34 0.456 0.864 0.848 0.444 0.84 0.028 0.144 0.468 0.376 0.196 0.556 0.32 0.24 0.952 0.872 0.536 0.212 0.984 ...
```

### 4.2 Gamma Models with Dispersion (Bolting Time, Flowering Time, and Height at Harvest)


``` r
gamma_disp_full <- ~ City + ParentGrowingConditions + GrowingConditions

# Bolting Time
gxe_Bolt <- fit_gxe_glmm(
  "DaysPlantToBolt", GCvsGHData,
  family = Gamma(link = "log"), dispformula = gamma_disp_full
)
summary(gxe_Bolt$full_model)
```

```
##  Family: Gamma  ( log )
## Formula:          
## DaysPlantToBolt ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions +  
##     City:GrowingConditions + (1 | Genotype)
## Dispersion:                       
## ~City + ParentGrowingConditions + GrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##    1597.6    1678.6    -775.8    1551.6       227 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 0.0775   0.2784  
## Number of obs: 250, groups:  Genotype, 62
## 
## Conditional model:
##                                       Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                           3.080547   0.157964  19.502  < 2e-16 ***
## ParentGrowingConditionsGC             0.224277   0.129504   1.732   0.0833 .  
## ParentGrowingConditionsGH            -0.009297   0.135455  -0.069   0.9453    
## CityGrand Rapids                      0.337060   0.137427   2.453   0.0142 *  
## CityKalamazoo                         0.321283   0.137398   2.338   0.0194 *  
## CityMadison                          -0.049003   0.153380  -0.319   0.7494    
## CityMilwaukee                         0.172841   0.144611   1.195   0.2320    
## F2_Rep2                              -0.011166   0.022299  -0.501   0.6166    
## F2_Rep3                               0.034815   0.023142   1.504   0.1325    
## GrowingConditionsGH                  -0.307972   0.051059  -6.032 1.62e-09 ***
## CityGrand Rapids:GrowingConditionsGH -0.069308   0.070261  -0.986   0.3239    
## CityKalamazoo:GrowingConditionsGH    -0.023677   0.068375  -0.346   0.7291    
## CityMadison:GrowingConditionsGH       0.033267   0.080507   0.413   0.6794    
## CityMilwaukee:GrowingConditionsGH    -0.035703   0.077152  -0.463   0.6435    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                           Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                 4.0623     0.4832   8.407  < 2e-16 ***
## CityGrand Rapids            0.4968     0.4135   1.201  0.22957    
## CityKalamazoo               0.4824     0.3890   1.240  0.21492    
## CityMadison                -0.3294     0.3793  -0.869  0.38512    
## CityMilwaukee               0.7547     0.4242   1.779  0.07523 .  
## ParentGrowingConditionsGC  -1.2419     0.4335  -2.865  0.00418 ** 
## ParentGrowingConditionsGH   0.0202     0.4352   0.046  0.96298    
## GrowingConditionsGH        -0.1825     0.3619  -0.504  0.61399    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
gxe_Bolt$lrt
```

```
## Data: data
## Models:
## mod_null: DaysPlantToBolt ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~City + ParentGrowingConditions + GrowingConditions
## mod_null:     (1 | Genotype), zi=~0, disp=~City + ParentGrowingConditions + GrowingConditions
## mod_full: DaysPlantToBolt ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~City + ParentGrowingConditions + GrowingConditions
## mod_full:     City:GrowingConditions + (1 | Genotype), zi=~0, disp=~City + ParentGrowingConditions + GrowingConditions
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)
## mod_null 19 1591.7 1658.6 -776.83   1553.7                         
## mod_full 23 1597.6 1678.6 -775.82   1551.6 2.0086      4     0.7342
```

``` r
simulateResiduals(gxe_Bolt$full_model, plot = TRUE)
```

![](greenhouse-vs-chamber_files/figure-html/gxe-gamma-models-1.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.468 0.516 0.872 0.208 0.24 0.24 0.084 0.48 0.924 0.624 0.4 0.632 0.824 0.716 0.784 0.952 0.028 0.252 0.248 0.408 ...
```

``` r
# Flowering Time
gxe_FlowerTime <- fit_gxe_glmm(
  "FlowerTime", GCvsGHData,
  family = Gamma(link = "log"), dispformula = gamma_disp_full
)
summary(gxe_FlowerTime$full_model)
```

```
##  Family: Gamma  ( log )
## Formula:          
## FlowerTime ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions +  
##     City:GrowingConditions + (1 | Genotype)
## Dispersion:                  ~City + ParentGrowingConditions + GrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##    1596.4    1677.3    -775.2    1550.4       226 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 0.0628   0.2506  
## Number of obs: 249, groups:  Genotype, 62
## 
## Conditional model:
##                                       Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                           3.254920   0.140706  23.133  < 2e-16 ***
## ParentGrowingConditionsGC             0.182674   0.116340   1.570   0.1164    
## ParentGrowingConditionsGH             0.007624   0.121695   0.063   0.9500    
## CityGrand Rapids                      0.297835   0.121888   2.444   0.0145 *  
## CityKalamazoo                         0.285066   0.122019   2.336   0.0195 *  
## CityMadison                          -0.072506   0.135812  -0.534   0.5934    
## CityMilwaukee                         0.153382   0.128329   1.195   0.2320    
## F2_Rep2                               0.002888   0.019544   0.148   0.8825    
## F2_Rep3                               0.035498   0.019859   1.787   0.0739 .  
## GrowingConditionsGH                  -0.295828   0.038914  -7.602 2.91e-14 ***
## CityGrand Rapids:GrowingConditionsGH -0.072679   0.060723  -1.197   0.2313    
## CityKalamazoo:GrowingConditionsGH     0.020106   0.057657   0.349   0.7273    
## CityMadison:GrowingConditionsGH       0.041465   0.065046   0.637   0.5238    
## CityMilwaukee:GrowingConditionsGH    -0.076886   0.063930  -1.203   0.2291    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                            Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                4.674355   0.451021  10.364   <2e-16 ***
## CityGrand Rapids          -0.006066   0.411056  -0.015   0.9882    
## CityKalamazoo              0.026224   0.372108   0.070   0.9438    
## CityMadison               -0.532117   0.388694  -1.369   0.1710    
## CityMilwaukee              0.417840   0.409780   1.020   0.3079    
## ParentGrowingConditionsGC -1.109036   0.440287  -2.519   0.0118 *  
## ParentGrowingConditionsGH  0.119872   0.432468   0.277   0.7816    
## GrowingConditionsGH       -0.423603   0.339601  -1.247   0.2123    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
gxe_FlowerTime$lrt
```

```
## Data: data
## Models:
## mod_null: FlowerTime ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~City + ParentGrowingConditions + GrowingConditions
## mod_null:     (1 | Genotype), zi=~0, disp=~City + ParentGrowingConditions + GrowingConditions
## mod_full: FlowerTime ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~City + ParentGrowingConditions + GrowingConditions
## mod_full:     City:GrowingConditions + (1 | Genotype), zi=~0, disp=~City + ParentGrowingConditions + GrowingConditions
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)
## mod_null 19 1593.3 1660.2 -777.66   1555.3                         
## mod_full 23 1596.4 1677.3 -775.20   1550.4 4.9207      4     0.2955
```

``` r
simulateResiduals(gxe_FlowerTime$full_model, plot = TRUE)
```

![](greenhouse-vs-chamber_files/figure-html/gxe-gamma-models-2.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.248 0.672 0.796 0.312 0.312 0.34 0.088 0.348 0.964 0.756 0.416 0.564 0.792 0.664 0.604 0.988 0.024 0.264 0.308 0.332 ...
```

``` r
# Height at Harvest (square-root reversed)
gxe_HH <- fit_gxe_glmm(
  "Tsqrt_HH", GCvsGHData,
  family = Gamma(link = "log"), dispformula = ~ GrowingConditions
)
summary(gxe_HH$full_model)
```

```
##  Family: Gamma  ( log )
## Formula:          
## Tsqrt_HH ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions +  
##     City:GrowingConditions + (1 | Genotype)
## Dispersion:                ~GrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##     659.9     719.3    -313.0     625.9       225 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 0.001203 0.03469 
## Number of obs: 242, groups:  Genotype, 62
## 
## Conditional model:
##                                       Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                           1.849787   0.052854   35.00  < 2e-16 ***
## ParentGrowingConditionsGC             0.051777   0.031209    1.66  0.09711 .  
## ParentGrowingConditionsGH             0.015233   0.030569    0.50  0.61825    
## CityGrand Rapids                      0.045522   0.054978    0.83  0.40767    
## CityKalamazoo                         0.002148   0.056900    0.04  0.96989    
## CityMadison                          -0.049515   0.062873   -0.79  0.43097    
## CityMilwaukee                         0.027205   0.059764    0.46  0.64896    
## F2_Rep2                              -0.019840   0.009185   -2.16  0.03077 *  
## F2_Rep3                              -0.029656   0.009107   -3.26  0.00113 ** 
## GrowingConditionsGH                   0.334559   0.045105    7.42 1.19e-13 ***
## CityGrand Rapids:GrowingConditionsGH -0.119614   0.054434   -2.20  0.02799 *  
## CityKalamazoo:GrowingConditionsGH    -0.046621   0.056635   -0.82  0.41040    
## CityMadison:GrowingConditionsGH       0.029879   0.062235    0.48  0.63116    
## CityMilwaukee:GrowingConditionsGH    -0.072399   0.060575   -1.20  0.23201    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                     Estimate Std. Error z value Pr(>|z|)    
## (Intercept)           3.2087     0.1117   28.72   <2e-16 ***
## GrowingConditionsGH   3.7637     0.2307   16.31   <2e-16 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
gxe_HH$lrt
```

```
## Data: data
## Models:
## mod_null: Tsqrt_HH ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~GrowingConditions
## mod_null:     (1 | Genotype), zi=~0, disp=~GrowingConditions
## mod_full: Tsqrt_HH ~ ParentGrowingConditions + City + F2_Rep + GrowingConditions + , zi=~0, disp=~GrowingConditions
## mod_full:     City:GrowingConditions + (1 | Genotype), zi=~0, disp=~GrowingConditions
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)  
## mod_null 13 661.78 707.14 -317.89   635.78                           
## mod_full 17 659.94 719.25 -312.97   625.94 9.8454      4    0.04311 *
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
simulateResiduals(gxe_HH$full_model, plot = TRUE)
```

![](greenhouse-vs-chamber_files/figure-html/gxe-gamma-models-3.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.76 0.744 0.8 0.48 0.468 0.648 0.512 0.52 0.7 0.256 0.468 0.544 0.388 0.372 0.436 0.232 0.252 0.188 0.08 0.036 ...
```

### 4.3 Post-Hoc G×E Contrasts for Fecundity and Rosette Diameter (`emmeans`)

For the two traits with significant `City × GrowingConditions` interactions (`Fecundity` and `Rosette_D`), estimate marginal means in each environment within each city, compute the environmental shift (`GC - GH`) per city, compare those environmental responses pairwise across cities with Tukey adjustment, and compute compact letter displays (`multcomp::cld`, matching Figure 4).


``` r
# --- Fecundity ---
# 1. Estimated marginal means per environment within each city
FecundityGCvGH_emm <- emmeans(gxe_Fecundity$full_model, ~ GrowingConditions | City)
summary(FecundityGCvGH_emm)
```

```
## City = Detroit:
##  GrowingConditions emmean  SE  df asymp.LCL asymp.UCL
##  GC                  7760 807 Inf      6177      9342
##  GH                  2110 338 Inf      1449      2772
## 
## City = Grand Rapids:
##  GrowingConditions emmean  SE  df asymp.LCL asymp.UCL
##  GC                  4181 610 Inf      2985      5377
##  GH                  2470 283 Inf      1916      3024
## 
## City = Kalamazoo:
##  GrowingConditions emmean  SE  df asymp.LCL asymp.UCL
##  GC                  5571 640 Inf      4315      6826
##  GH                  2083 313 Inf      1470      2697
## 
## City = Madison:
##  GrowingConditions emmean  SE  df asymp.LCL asymp.UCL
##  GC                  9270 758 Inf      7785     10755
##  GH                  1822 378 Inf      1081      2563
## 
## City = Milwaukee:
##  GrowingConditions emmean  SE  df asymp.LCL asymp.UCL
##  GC                  6015 731 Inf      4582      7449
##  GH                  1254 375 Inf       520      1988
## 
## Results are averaged over the levels of: ParentGrowingConditions, F2_Rep 
## Confidence level used: 0.95
```

``` r
# 2. Environmental difference (GC vs. GH) within each city
Fecundity_response <- contrast(FecundityGCvGH_emm, method = "pairwise", adjust = "none")
summary(Fecundity_response)
```

```
## City = Detroit:
##  contrast estimate  SE  df z.ratio p.value
##  GC - GH      5649 812 Inf   6.959 <0.0001
## 
## City = Grand Rapids:
##  contrast estimate  SE  df z.ratio p.value
##  GC - GH      1711 628 Inf   2.724  0.0065
## 
## City = Kalamazoo:
##  contrast estimate  SE  df z.ratio p.value
##  GC - GH      3487 648 Inf   5.384 <0.0001
## 
## City = Madison:
##  contrast estimate  SE  df z.ratio p.value
##  GC - GH      7448 755 Inf   9.862 <0.0001
## 
## City = Milwaukee:
##  contrast estimate  SE  df z.ratio p.value
##  GC - GH      4761 777 Inf   6.129 <0.0001
## 
## Results are averaged over the levels of: ParentGrowingConditions, F2_Rep
```

``` r
# 3. Pairwise comparisons of environmental responses across cities (Tukey)
Fecundity_GxE_pairs <- pairs(Fecundity_response, by = NULL, adjust = "tukey")
summary(Fecundity_GxE_pairs)
```

```
##  contrast                                     estimate   SE  df z.ratio p.value
##  (GC - GH Detroit) - (GC - GH Grand Rapids)       3938 1030 Inf   3.838  0.0012
##  (GC - GH Detroit) - (GC - GH Kalamazoo)          2162 1040 Inf   2.083  0.2275
##  (GC - GH Detroit) - (GC - GH Madison)           -1799 1110 Inf  -1.625  0.4811
##  (GC - GH Detroit) - (GC - GH Milwaukee)           888 1120 Inf   0.792  0.9329
##  (GC - GH Grand Rapids) - (GC - GH Kalamazoo)    -1776  902 Inf  -1.969  0.2813
##  (GC - GH Grand Rapids) - (GC - GH Madison)      -5737  983 Inf  -5.839 <0.0001
##  (GC - GH Grand Rapids) - (GC - GH Milwaukee)    -3050 1000 Inf  -3.049  0.0195
##  (GC - GH Kalamazoo) - (GC - GH Madison)         -3961  995 Inf  -3.981  0.0007
##  (GC - GH Kalamazoo) - (GC - GH Milwaukee)       -1274 1010 Inf  -1.263  0.7141
##  (GC - GH Madison) - (GC - GH Milwaukee)          2687 1080 Inf   2.481  0.0950
## 
## Results are averaged over the levels of: ParentGrowingConditions, F2_Rep 
## P value adjustment: tukey method for comparing a family of 5 estimates
```

``` r
# 4. Compact letter display for GxE responses (alpha = 0.05)
cld(Fecundity_response, by = NULL, adjust = "tukey", Letters = letters, alpha = 0.05)
```

```
##  contrast City         estimate  SE  df z.ratio p.value .group
##  GC - GH  Grand Rapids     1711 628 Inf   2.724  0.0065  a    
##  GC - GH  Kalamazoo        3487 648 Inf   5.384 <0.0001  ab   
##  GC - GH  Milwaukee        4761 777 Inf   6.129 <0.0001   bc  
##  GC - GH  Detroit          5649 812 Inf   6.959 <0.0001   bc  
##  GC - GH  Madison          7448 755 Inf   9.862 <0.0001    c  
## 
## Results are averaged over the levels of: ParentGrowingConditions, F2_Rep 
## P value adjustment: tukey method for comparing a family of 5 estimates 
## significance level used: alpha = 0.05 
## NOTE: If two or more means share the same grouping symbol,
##       then we cannot show them to be different.
##       But we also did not show them to be the same.
```

``` r
# --- Rosette Diameter ---
# 1. Estimated marginal means per environment within each city
RosetteGCvGH_emm <- emmeans(gxe_Rosette_D$full_model, ~ GrowingConditions | City)
summary(RosetteGCvGH_emm)
```

```
## City = Detroit:
##  GrowingConditions emmean   SE  df asymp.LCL asymp.UCL
##  GC                 24.38 1.60 Inf     21.25     27.51
##  GH                  7.85 1.55 Inf      4.80     10.89
## 
## City = Grand Rapids:
##  GrowingConditions emmean   SE  df asymp.LCL asymp.UCL
##  GC                 30.18 1.03 Inf     28.17     32.19
##  GH                  9.71 1.17 Inf      7.42     12.00
## 
## City = Kalamazoo:
##  GrowingConditions emmean   SE  df asymp.LCL asymp.UCL
##  GC                 27.81 1.11 Inf     25.63     29.99
##  GH                  7.42 1.24 Inf      4.99      9.85
## 
## City = Madison:
##  GrowingConditions emmean   SE  df asymp.LCL asymp.UCL
##  GC                 24.99 1.61 Inf     21.84     28.15
##  GH                  6.37 1.63 Inf      3.17      9.56
## 
## City = Milwaukee:
##  GrowingConditions emmean   SE  df asymp.LCL asymp.UCL
##  GC                 26.64 1.21 Inf     24.27     29.01
##  GH                  5.05 1.49 Inf      2.12      7.98
## 
## Results are averaged over the levels of: ParentGrowingConditions, F2_Rep 
## Confidence level used: 0.95
```

``` r
# 2. Environmental difference (GC vs. GH) within each city
Rosette_response <- contrast(RosetteGCvGH_emm, method = "pairwise", adjust = "none")
summary(Rosette_response)
```

```
## City = Detroit:
##  contrast estimate    SE  df z.ratio p.value
##  GC - GH      16.5 0.908 Inf  18.214 <0.0001
## 
## City = Grand Rapids:
##  contrast estimate    SE  df z.ratio p.value
##  GC - GH      20.5 0.843 Inf  24.296 <0.0001
## 
## City = Kalamazoo:
##  contrast estimate    SE  df z.ratio p.value
##  GC - GH      20.4 0.848 Inf  24.045 <0.0001
## 
## City = Madison:
##  contrast estimate    SE  df z.ratio p.value
##  GC - GH      18.6 0.952 Inf  19.558 <0.0001
## 
## City = Milwaukee:
##  contrast estimate    SE  df z.ratio p.value
##  GC - GH      21.6 1.150 Inf  18.814 <0.0001
## 
## Results are averaged over the levels of: ParentGrowingConditions, F2_Rep
```

``` r
# 3. Pairwise comparisons of environmental responses across cities (Tukey)
Rosette_GxE_pairs <- pairs(Rosette_response, by = NULL, adjust = "tukey")
summary(Rosette_GxE_pairs)
```

```
##  contrast                                     estimate   SE  df z.ratio p.value
##  (GC - GH Detroit) - (GC - GH Grand Rapids)     -3.935 1.23 Inf  -3.190  0.0124
##  (GC - GH Detroit) - (GC - GH Kalamazoo)        -3.859 1.24 Inf  -3.111  0.0160
##  (GC - GH Detroit) - (GC - GH Madison)          -2.091 1.32 Inf  -1.590  0.5036
##  (GC - GH Detroit) - (GC - GH Milwaukee)        -5.052 1.47 Inf  -3.447  0.0051
##  (GC - GH Grand Rapids) - (GC - GH Kalamazoo)    0.076 1.19 Inf   0.064  1.0000
##  (GC - GH Grand Rapids) - (GC - GH Madison)      1.843 1.27 Inf   1.450  0.5951
##  (GC - GH Grand Rapids) - (GC - GH Milwaukee)   -1.118 1.43 Inf  -0.779  0.9367
##  (GC - GH Kalamazoo) - (GC - GH Madison)         1.767 1.27 Inf   1.388  0.6357
##  (GC - GH Kalamazoo) - (GC - GH Milwaukee)      -1.194 1.42 Inf  -0.838  0.9187
##  (GC - GH Madison) - (GC - GH Milwaukee)        -2.961 1.49 Inf  -1.988  0.2718
## 
## Results are averaged over the levels of: ParentGrowingConditions, F2_Rep 
## P value adjustment: tukey method for comparing a family of 5 estimates
```

``` r
# 4. Compact letter display for GxE responses (alpha = 0.05)
cld(Rosette_response, by = NULL, adjust = "tukey", Letters = letters, alpha = 0.05)
```

```
##  contrast City         estimate    SE  df z.ratio p.value .group
##  GC - GH  Detroit          16.5 0.908 Inf  18.214 <0.0001  a    
##  GC - GH  Madison          18.6 0.952 Inf  19.558 <0.0001  ab   
##  GC - GH  Kalamazoo        20.4 0.848 Inf  24.045 <0.0001   b   
##  GC - GH  Grand Rapids     20.5 0.843 Inf  24.296 <0.0001   b   
##  GC - GH  Milwaukee        21.6 1.150 Inf  18.814 <0.0001   b   
## 
## Results are averaged over the levels of: ParentGrowingConditions, F2_Rep 
## P value adjustment: tukey method for comparing a family of 5 estimates 
## significance level used: alpha = 0.05 
## NOTE: If two or more means share the same grouping symbol,
##       then we cannot show them to be different.
##       But we also did not show them to be the same.
```

### 4.4 Multiple Testing (FDR) Correction for G×E LRTs (Table 3)

Programmatically extract LRT statistics and p-values from the seven Section 4 G×E models, apply Benjamini-Hochberg FDR adjustment, display the resulting **Table 3**, and write it to `tables/table3_gxe_lrt.csv`.


``` r
gxe_lrt_list <- list(
  DaysPlantToBolt = gxe_Bolt$lrt,
  Rosette_D       = gxe_Rosette_D$lrt,
  FlowerTime      = gxe_FlowerTime$lrt,
  Height_Flower   = gxe_Height_Flower$lrt,
  Tsqrt_HH        = gxe_HH$lrt,
  BushyScore      = gxe_BushyScore$lrt,
  Fecundity       = gxe_Fecundity$lrt
)

gxe_fdr_results <- data.frame(
  Trait     = names(gxe_lrt_list),
  Chisq     = sapply(gxe_lrt_list, function(x) x$Chisq[2]),
  Df        = sapply(gxe_lrt_list, function(x) x$`Chi Df`[2]),
  P_value   = sapply(gxe_lrt_list, function(x) x$`Pr(>Chisq)`[2]),
  row.names = NULL
)
gxe_fdr_results$P_BH <- p.adjust(gxe_fdr_results$P_value, method = "BH")

# Display Table 3
gxe_display <- gxe_fdr_results %>%
  mutate(
    Chisq   = round(Chisq, 3),
    P_value = formatC(P_value, digits = 3, format = "g"),
    P_BH    = formatC(P_BH, digits = 3, format = "g")
  )
knitr::kable(
  gxe_display,
  caption = "Table 3: Likelihood-ratio test (LRT) results for City × GrowingConditions (G×E) interactions across traits, with Benjamini-Hochberg FDR-adjusted p-values."
)
```



Table: Table 3: Likelihood-ratio test (LRT) results for City × GrowingConditions (G×E) interactions across traits, with Benjamini-Hochberg FDR-adjusted p-values.

|Trait           |  Chisq| Df|P_value |P_BH     |
|:---------------|------:|--:|:-------|:--------|
|DaysPlantToBolt |  2.009|  4|0.734   |0.857    |
|Rosette_D       | 16.518|  4|0.0024  |0.00839  |
|FlowerTime      |  4.921|  4|0.296   |0.414    |
|Height_Flower   |  5.214|  4|0.266   |0.414    |
|Tsqrt_HH        |  9.845|  4|0.0431  |0.101    |
|BushyScore      |  1.084|  4|0.897   |0.897    |
|Fecundity       | 35.540|  4|3.6e-07 |2.52e-06 |

``` r
# Write Table 3 to CSV
dir.create("../tables", showWarnings = FALSE, recursive = TRUE)
write.csv(gxe_fdr_results, "../tables/table3_gxe_lrt.csv", row.names = FALSE)
```

## 5. Main Effect of Growing Environment (`GrowingConditions`) Models (`glmmTMB`) — Supplementary Table

Test the main effect of `GrowingConditions` (growth chamber vs. greenhouse) by comparing additive models (`ParentGrowingConditions + City + F2_Rep + GrowingConditions + (1 | Genotype)`) against reduced models omitting `GrowingConditions`, display the resulting supplementary table, and write it to `tables/supp_table_growing_conditions_lrt.csv`. *(Note: for traits with a significant `City × GrowingConditions` interaction in Section 4—`Fecundity` and `Rosette_D`—interpret the main effect cautiously.)*


``` r
fit_env_glmm <- function(response, data, family = gaussian(), dispformula = ~ 1, reml = FALSE) {
  full_formula <- as.formula(paste(
    response, "~ ParentGrowingConditions + F2_Rep + City + GrowingConditions + (1 | Genotype)"
  ))
  null_formula <- as.formula(paste(
    response, "~ ParentGrowingConditions + F2_Rep + City + (1 | Genotype)"
  ))

  mod_full <- glmmTMB(full_formula, dispformula = dispformula, family = family, data = data, REML = reml)
  mod_null <- glmmTMB(null_formula, dispformula = dispformula, family = family, data = data, REML = reml)

  list(
    full_model = mod_full,
    null_model = mod_null,
    lrt        = anova(mod_null, mod_full)
  )
}
```


``` r
env_Rosette_D     <- fit_env_glmm("Rosette_D",       GCvsGHData, family = gaussian(),          dispformula = ~ GrowingConditions)
env_Height_Flower <- fit_env_glmm("Height_Flower",   GCvsGHData, family = gaussian(),          dispformula = ~ ParentGrowingConditions)
env_BushyScore    <- fit_env_glmm("BushyScore",      GCvsGHData, family = gaussian(),          dispformula = ~ GrowingConditions)
env_Fecundity     <- fit_env_glmm("Fecundity",       GCvsGHData, family = gaussian(),          dispformula = ~ GrowingConditions)
env_Bolt          <- fit_env_glmm("DaysPlantToBolt", GCvsGHData, family = Gamma(link = "log"), dispformula = gamma_disp_full)
env_FlowerTime    <- fit_env_glmm("FlowerTime",      GCvsGHData, family = Gamma(link = "log"), dispformula = gamma_disp_full)
env_HH            <- fit_env_glmm("Tsqrt_HH",        GCvsGHData, family = Gamma(link = "log"), dispformula = ~ GrowingConditions)

env_lrt_list <- list(
  DaysPlantToBolt = env_Bolt$lrt,
  Rosette_D       = env_Rosette_D$lrt,
  FlowerTime      = env_FlowerTime$lrt,
  Height_Flower   = env_Height_Flower$lrt,
  Tsqrt_HH        = env_HH$lrt,
  BushyScore      = env_BushyScore$lrt,
  Fecundity       = env_Fecundity$lrt
)

env_fdr_results <- data.frame(
  Trait     = names(env_lrt_list),
  Chisq     = sapply(env_lrt_list, function(x) x$Chisq[2]),
  Df        = sapply(env_lrt_list, function(x) x$`Chi Df`[2]),
  P_value   = sapply(env_lrt_list, function(x) x$`Pr(>Chisq)`[2]),
  row.names = NULL
)
env_fdr_results$P_BH <- p.adjust(env_fdr_results$P_value, method = "BH")

# Display Supplementary Table
env_display <- env_fdr_results %>%
  mutate(
    Chisq   = round(Chisq, 3),
    P_value = formatC(P_value, digits = 3, format = "g"),
    P_BH    = formatC(P_BH, digits = 3, format = "g")
  )
knitr::kable(
  env_display,
  caption = "Supplementary Table: Likelihood-ratio test (LRT) results for the main effect of GrowingConditions (growth chamber vs. greenhouse) across traits, with Benjamini-Hochberg FDR-adjusted p-values."
)
```



Table: Supplementary Table: Likelihood-ratio test (LRT) results for the main effect of GrowingConditions (growth chamber vs. greenhouse) across traits, with Benjamini-Hochberg FDR-adjusted p-values.

|Trait           |   Chisq| Df|P_value  |P_BH     |
|:---------------|-------:|--:|:--------|:--------|
|DaysPlantToBolt |  88.010|  1|6.51e-21 |7.6e-21  |
|Rosette_D       | 253.086|  1|5.52e-57 |3.86e-56 |
|FlowerTime      |  94.189|  1|2.87e-22 |4.02e-22 |
|Height_Flower   |  19.794|  1|8.63e-06 |8.63e-06 |
|Tsqrt_HH        | 156.912|  1|5.35e-36 |1.87e-35 |
|BushyScore      | 120.079|  1|6.08e-28 |1.42e-27 |
|Fecundity       | 100.351|  1|1.28e-23 |2.23e-23 |

``` r
# Write Supplementary Table to CSV
dir.create("../tables", showWarnings = FALSE, recursive = TRUE)
write.csv(env_fdr_results, "../tables/supp_table_growing_conditions_lrt.csv", row.names = FALSE)
```
