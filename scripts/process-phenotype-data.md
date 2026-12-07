---
title: "Process Phenotype Data"
date: "2026-11-12"
output:
  html_document:
    keep_md: yes
---



## 1. Load Packages


``` r
library(dplyr)
library(ggplot2)
library(car)
library(glmmTMB)
library(DHARMa)
library(emmeans)
library(gridExtra)
```

## 2. Data Preparation and Outlier Removal

Load the raw first-harvest dataset, compute composite phenotypes (`Fecundity` and `BushyScore`), subset to Midwest growth chamber (`GC`) individuals, and remove univariate outliers (> 3 SD from each city's mean).


``` r
Harv1Individuals <- read.csv("../data/1stHarvRformatedSeeds_Nov27.csv")
Harv1Individuals$City <- as.factor(Harv1Individuals$City)

# Calculate Fecundity and Bushiness Score
Harv1Individuals <- Harv1Individuals %>%
  mutate(
    Fecundity = (Seed_count / 5) * N_Fruits,
    across(c(HavHeight_Scaled, Rosbranches_Scaled, Caulibranches_Scaled), ~ as.vector(scale(.))),
    BushyScore = (Rosbranches_Scaled - Caulibranches_Scaled - HavHeight_Scaled) / 2
  )

write.csv(Harv1Individuals, "../data/FinalDataAll_Nov27.csv", row.names = FALSE)

# Subset to Midwest growth chamber individuals
Harv1GCMidWestInd <- Harv1Individuals %>%
  filter(GrowingConditions == "GC", City != "New York") %>%
  droplevels()

# Measured traits to screen for within-city univariate outliers (> 3 SD)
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
  mutate(
    # Derived phenotypes and transformations
    FlowerTime = DaysPlantToBolt + DaysBoltToFlower,
    TlogFH     = log(Height_Flower),
    HHreversed = max(Height_Harvest, na.rm = TRUE) + 1 - Height_Harvest,
    Tsqrt_HH   = sqrt(HHreversed),
    Tlog_FT    = log(FlowerTime),
    # Factor conversions
     across(c(City, Genotype, GrowingConditions, ParentGrowingConditions,
             ParentBlock, City_L, Population, Individual, F2_Rep), as.factor)
  )
```

## 3. Homogeneity of Variance (Levene's Tests — Table 2)

Test for differences in phenotypic variance across cities and parent growing conditions using Levene's test, apply Benjamini-Hochberg FDR correction, display **Table 2**, and write it to `tables/table2_levenes_test.csv`.


``` r
levene_traits <- c(
  "DaysPlantToBolt", "Rosette_D", "FlowerTime", "Tlog_FT",
  "TlogFH", "Tsqrt_HH", "BushyScore", "Fecundity"
)

levene_city <- lapply(levene_traits, function(tr) {
  leveneTest(reformulate("City", response = tr), data = Harv1GCMidWestInd)
})

levene_pgc <- lapply(levene_traits, function(tr) {
  leveneTest(reformulate("ParentGrowingConditions", response = tr), data = Harv1GCMidWestInd)
})

levene_results <- data.frame(
  Trait     = levene_traits,
  City_F    = sapply(levene_city, function(x) x$`F value`[1]),
  City_Df1  = sapply(levene_city, function(x) x$Df[1]),
  City_Df2  = sapply(levene_city, function(x) x$Df[2]),
  City_P    = sapply(levene_city, function(x) x$`Pr(>F)`[1]),
  PGC_F     = sapply(levene_pgc,  function(x) x$`F value`[1]),
  PGC_Df1   = sapply(levene_pgc,  function(x) x$Df[1]),
  PGC_Df2   = sapply(levene_pgc,  function(x) x$Df[2]),
  PGC_P     = sapply(levene_pgc,  function(x) x$`Pr(>F)`[1]),
  row.names = NULL
)
levene_results$City_P_BH <- p.adjust(levene_results$City_P, method = "BH")
levene_results$PGC_P_BH  <- p.adjust(levene_results$PGC_P,  method = "BH")
levene_results <- levene_results[, c(
  "Trait",
  "City_F", "City_Df1", "City_Df2", "City_P", "City_P_BH",
  "PGC_F",  "PGC_Df1",  "PGC_Df2",  "PGC_P",  "PGC_P_BH"
)]

# Display Table 2
levene_display <- levene_results %>%
  mutate(
    City_F    = round(City_F, 3),
    City_P    = formatC(City_P, digits = 3, format = "g"),
    City_P_BH = formatC(City_P_BH, digits = 3, format = "g"),
    PGC_F     = round(PGC_F, 3),
    PGC_P     = formatC(PGC_P, digits = 3, format = "g"),
    PGC_P_BH  = formatC(PGC_P_BH, digits = 3, format = "g")
  )
knitr::kable(
  levene_display,
  caption = "Table 2: Levene's test results for homogeneity of variance across City and Parent Growing Conditions (PGC), with Benjamini-Hochberg FDR-adjusted p-values."
)
```



Table: Table 2: Levene's test results for homogeneity of variance across City and Parent Growing Conditions (PGC), with Benjamini-Hochberg FDR-adjusted p-values.

|Trait           | City_F| City_Df1| City_Df2|City_P   |City_P_BH |  PGC_F| PGC_Df1| PGC_Df2|PGC_P    |PGC_P_BH |
|:---------------|------:|--------:|--------:|:--------|:---------|------:|-------:|-------:|:--------|:--------|
|DaysPlantToBolt |  6.048|        4|      177|0.000139 |0.000677  | 11.398|       2|     179|2.19e-05 |0.000175 |
|Rosette_D       |  0.967|        4|      181|0.427    |0.427     |  0.662|       2|     183|0.517    |0.689    |
|FlowerTime      |  5.829|        4|      176|0.000199 |0.000677  | 10.176|       2|     178|6.54e-05 |0.000262 |
|Tlog_FT         |  5.678|        4|      176|0.000254 |0.000677  |  5.187|       2|     178|0.00647  |0.0172   |
|TlogFH          |  5.137|        4|      180|0.000608 |0.00122   |  0.301|       2|     182|0.741    |0.847    |
|Tsqrt_HH        |  3.979|        4|      165|0.00415  |0.00663   |  3.196|       2|     167|0.0434   |0.0869   |
|BushyScore      |  1.549|        4|      152|0.191    |0.218     |  0.735|       2|     154|0.481    |0.689    |
|Fecundity       |  1.790|        4|      131|0.135    |0.18      |  0.142|       2|     133|0.868    |0.868    |

``` r
# Write Table 2 to CSV
dir.create("../tables", showWarnings = FALSE, recursive = TRUE)
write.csv(levene_results, "../tables/table2_levenes_test.csv", row.names = FALSE)
```

## 4. Generalized Linear Mixed Models (`glmmTMB`)

Fit full models (`ParentGrowingConditions + City + F2_Rep + (1 | Genotype)`) and reduced null models without `City` (`ParentGrowingConditions + F2_Rep + (1 | Genotype)`) using `glmmTMB`, compare via likelihood ratio tests (`anova`), and inspect `DHARMa` simulated residuals.


``` r
fit_city_glmm <- function(response, data, family = gaussian(), dispformula = ~ 1, reml = FALSE) {
  full_formula <- as.formula(paste(response, "~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype)"))
  null_formula <- as.formula(paste(response, "~ ParentGrowingConditions + F2_Rep + (1 | Genotype)"))

  mod_city <- glmmTMB(full_formula, dispformula = dispformula, family = family, data = data, REML = reml)
  mod_null <- glmmTMB(null_formula, dispformula = dispformula, family = family, data = data, REML = reml)

  list(
    city_model = mod_city,
    null_model = mod_null,
    lrt        = anova(mod_null, mod_city)
  )
}
```

### 4.1 Rosette Diameter, Flowering Height, Bushiness Score, and Fecundity (Gaussian Models)


``` r
# Rosette Diameter
res_Rosette_D <- fit_city_glmm("Rosette_D", Harv1GCMidWestInd, family = gaussian())
summary(res_Rosette_D$city_model)
```

```
##  Family: gaussian  ( identity )
## Formula:          
## Rosette_D ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype)
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##    1054.3    1089.7    -516.1    1032.3       175 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 19.390   4.403   
##  Residual              7.178   2.679   
## Number of obs: 186, groups:  Genotype, 63
## 
## Dispersion estimate for gaussian family (sigma^2): 7.18 
## 
## Conditional model:
##                           Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                24.8549     2.5572   9.720  < 2e-16 ***
## ParentGrowingConditionsGC   0.5029     2.1057   0.239  0.81125    
## ParentGrowingConditionsGH  -0.3850     2.2190  -0.174  0.86225    
## CityGrand Rapids            6.0061     2.1876   2.745  0.00604 ** 
## CityKalamazoo               3.5518     2.1863   1.625  0.10425    
## CityMadison                 0.5721     2.4377   0.235  0.81446    
## CityMilwaukee               2.4370     2.3130   1.054  0.29205    
## F2_Rep2                    -1.4630     0.4820  -3.035  0.00240 ** 
## F2_Rep3                    -0.4209     0.4825  -0.872  0.38308    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
res_Rosette_D$lrt
```

```
## Data: data
## Models:
## mod_null: Rosette_D ~ ParentGrowingConditions + F2_Rep + (1 | Genotype), zi=~0, disp=~1
## mod_city: Rosette_D ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype), zi=~0, disp=~1
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)  
## mod_null  7 1056.4 1079.0 -521.21   1042.4                           
## mod_city 11 1054.3 1089.8 -516.13   1032.3 10.156      4    0.03788 *
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
simulateResiduals(res_Rosette_D$city_model, plot = TRUE)
```

![](process-phenotype-data_files/figure-html/gaussian-models-1.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.296 0.748 0.244 0.692 0.476 0.176 0.736 0.568 0.24 0.508 0.412 0.856 0.224 0.44 0.804 0.62 0.624 0.4 0.716 0.432 ...
```

``` r
# Flowering Height (log-transformed, city dispersion)
res_TlogFH <- fit_city_glmm("TlogFH", Harv1GCMidWestInd, family = gaussian(), dispformula = ~ City)
summary(res_TlogFH$city_model)
```

```
##  Family: gaussian  ( identity )
## Formula:          
## TlogFH ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype)
## Dispersion:              ~City
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##     319.2     367.5    -144.6     289.2       170 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 0.2702   0.5198  
##  Residual                 NA       NA  
## Number of obs: 185, groups:  Genotype, 63
## 
## Conditional model:
##                           Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                2.22103    0.30790   7.214 5.45e-13 ***
## ParentGrowingConditionsGC -0.73782    0.26083  -2.829  0.00467 ** 
## ParentGrowingConditionsGH -0.06147    0.27339  -0.225  0.82210    
## CityGrand Rapids          -0.14455    0.26327  -0.549  0.58296    
## CityKalamazoo             -0.20163    0.26078  -0.773  0.43942    
## CityMadison               -0.08165    0.28220  -0.289  0.77234    
## CityMilwaukee             -0.20371    0.27734  -0.735  0.46263    
## F2_Rep2                    0.03071    0.06234   0.493  0.62231    
## F2_Rep3                    0.09055    0.06311   1.435  0.15130    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                  Estimate Std. Error z value Pr(>|z|)    
## (Intercept)       -1.2332     0.1975  -6.244 4.28e-10 ***
## CityGrand Rapids   0.5102     0.2261   2.256   0.0241 *  
## CityKalamazoo      0.3767     0.2336   1.612   0.1069    
## CityMadison       -0.3989     0.2663  -1.498   0.1341    
## CityMilwaukee      0.4060     0.2473   1.642   0.1007    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
res_TlogFH$lrt
```

```
## Data: data
## Models:
## mod_null: TlogFH ~ ParentGrowingConditions + F2_Rep + (1 | Genotype), zi=~0, disp=~City
## mod_city: TlogFH ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype), zi=~0, disp=~City
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)
## mod_null 11 311.98 347.41 -144.99   289.99                         
## mod_city 15 319.23 367.53 -144.61   289.23 0.7596      4     0.9438
```

``` r
simulateResiduals(res_TlogFH$city_model, plot = TRUE)
```

![](process-phenotype-data_files/figure-html/gaussian-models-2.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.336 0.584 0.216 0.84 0.268 0.556 0.62 0.396 0.748 0.528 0.712 0.512 0.64 0.036 0.816 0.544 0.552 0.652 0.796 0.556 ...
```

``` r
# Bushiness Score
res_BushyScore <- fit_city_glmm("BushyScore", Harv1GCMidWestInd, family = gaussian())
summary(res_BushyScore$city_model)
```

```
##  Family: gaussian  ( identity )
## Formula:          
## BushyScore ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype)
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##     406.9     440.5    -192.4     384.9       146 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 0.3795   0.6161  
##  Residual             0.4354   0.6598  
## Number of obs: 157, groups:  Genotype, 59
## 
## Dispersion estimate for gaussian family (sigma^2): 0.435 
## 
## Conditional model:
##                           Estimate Std. Error z value Pr(>|z|)  
## (Intercept)               -0.68031    0.40380  -1.685    0.092 .
## ParentGrowingConditionsGC  0.54400    0.33201   1.639    0.101  
## ParentGrowingConditionsGH  0.17036    0.34821   0.489    0.625  
## CityGrand Rapids          -0.30303    0.34506  -0.878    0.380  
## CityKalamazoo             -0.28964    0.34580  -0.838    0.402  
## CityMadison               -0.05885    0.37841  -0.156    0.876  
## CityMilwaukee             -0.09250    0.37076  -0.250    0.803  
## F2_Rep2                    0.07791    0.13098   0.595    0.552  
## F2_Rep3                   -0.04291    0.13171  -0.326    0.745  
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
res_BushyScore$lrt
```

```
## Data: data
## Models:
## mod_null: BushyScore ~ ParentGrowingConditions + F2_Rep + (1 | Genotype), zi=~0, disp=~1
## mod_city: BushyScore ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype), zi=~0, disp=~1
##          Df    AIC   BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)
## mod_null  7 400.30 421.7 -193.15   386.30                         
## mod_city 11 406.88 440.5 -192.44   384.88 1.4237      4     0.8401
```

``` r
simulateResiduals(res_BushyScore$city_model, plot = TRUE)
```

![](process-phenotype-data_files/figure-html/gaussian-models-3.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.928 0.84 0.324 0.256 0.408 0.52 0.252 0.696 0.328 0.476 0.148 0.384 0.348 0.936 0.252 0.38 0.232 0.264 0.164 0.248 ...
```

``` r
# Fecundity
res_Fecundity <- fit_city_glmm("Fecundity", Harv1GCMidWestInd, family = gaussian())
summary(res_Fecundity$city_model)
```

```
##  Family: gaussian  ( identity )
## Formula:          
## Fecundity ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype)
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##    2580.8    2612.9   -1279.4    2558.8       125 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 7267036  2696    
##  Residual             4653092  2157    
## Number of obs: 136, groups:  Genotype, 55
## 
## Dispersion estimate for gaussian family (sigma^2): 4.65e+06 
## 
## Conditional model:
##                           Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                 6602.2     1687.0   3.914  9.1e-05 ***
## ParentGrowingConditionsGC    394.8     1429.0   0.276   0.7824    
## ParentGrowingConditionsGH   2157.2     1482.1   1.456   0.1455    
## CityGrand Rapids           -3523.8     1432.6  -2.460   0.0139 *  
## CityKalamazoo              -2251.4     1438.6  -1.565   0.1176    
## CityMadison                 1277.8     1557.7   0.820   0.4120    
## CityMilwaukee              -1152.5     1581.1  -0.729   0.4661    
## F2_Rep2                     -159.9      477.5  -0.335   0.7377    
## F2_Rep3                     -559.0      459.4  -1.217   0.2237    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
res_Fecundity$lrt
```

```
## Data: data
## Models:
## mod_null: Fecundity ~ ParentGrowingConditions + F2_Rep + (1 | Genotype), zi=~0, disp=~1
## mod_city: Fecundity ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype), zi=~0, disp=~1
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)  
## mod_null  7 2585.4 2605.8 -1285.7   2571.4                           
## mod_city 11 2580.8 2612.9 -1279.4   2558.8 12.534      4    0.01379 *
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
simulateResiduals(res_Fecundity$city_model, plot = TRUE)
```

![](process-phenotype-data_files/figure-html/gaussian-models-4.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.856 0.172 0.436 0.688 0.84 0.188 0.988 0.02 0.092 0.788 0.588 0.112 0.764 0.456 0.008 0.956 0.892 0.624 0.26 0.916 ...
```

### 4.2 Bolting Time, Height at Harvest, and Flowering Time (Gamma Models with Dispersion)


``` r
gamma_disp <- ~ City + ParentGrowingConditions

# Bolting Time
res_Bolt <- fit_city_glmm("DaysPlantToBolt", Harv1GCMidWestInd, family = Gamma(link = "log"), dispformula = gamma_disp)
summary(res_Bolt$city_model)
```

```
##  Family: Gamma  ( log )
## Formula:          
## DaysPlantToBolt ~ ParentGrowingConditions + City + F2_Rep + (1 |      Genotype)
## Dispersion:                       ~City + ParentGrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##    1205.5    1260.0    -585.8    1171.5       165 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 0.07769  0.2787  
## Number of obs: 182, groups:  Genotype, 62
## 
## Conditional model:
##                            Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                3.034794   0.155265  19.546  < 2e-16 ***
## ParentGrowingConditionsGC  0.231145   0.130370   1.773  0.07623 .  
## ParentGrowingConditionsGH  0.004935   0.135699   0.036  0.97099    
## CityGrand Rapids           0.363242   0.134506   2.701  0.00692 ** 
## CityKalamazoo              0.335630   0.134576   2.494  0.01263 *  
## CityMadison               -0.038689   0.147264  -0.263  0.79277    
## CityMilwaukee              0.217272   0.142486   1.525  0.12729    
## F2_Rep2                    0.006856   0.018336   0.374  0.70845    
## F2_Rep3                    0.057367   0.018563   3.090  0.00200 ** 
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                           Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                 5.2466     0.4987  10.520   <2e-16 ***
## CityGrand Rapids           -0.9251     0.5184  -1.784   0.0743 .  
## CityKalamazoo              -0.7457     0.5222  -1.428   0.1533    
## CityMadison                 0.6815     0.5722   1.191   0.2337    
## CityMilwaukee              -0.8538     0.5253  -1.626   0.1040    
## ParentGrowingConditionsGC  -1.2568     0.4987  -2.520   0.0117 *  
## ParentGrowingConditionsGH   0.1014     0.4932   0.206   0.8371    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
res_Bolt$lrt
```

```
## Data: data
## Models:
## mod_null: DaysPlantToBolt ~ ParentGrowingConditions + F2_Rep + (1 | Genotype), zi=~0, disp=~City + ParentGrowingConditions
## mod_city: DaysPlantToBolt ~ ParentGrowingConditions + City + F2_Rep + (1 | , zi=~0, disp=~City + ParentGrowingConditions
## mod_city:     Genotype), zi=~0, disp=~City + ParentGrowingConditions
##          Df    AIC  BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)  
## mod_null 13 1210.3 1252 -592.17   1184.3                           
## mod_city 17 1205.5 1260 -585.76   1171.5 12.815      4    0.01221 *
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
simulateResiduals(res_Bolt$city_model, plot = TRUE)
```

![](process-phenotype-data_files/figure-html/gamma-models-1.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.244 0.216 0.916 0.524 0.504 0.468 0.172 0.88 0.716 0.188 0.604 0.632 0.352 0.552 0.972 0.072 0.24 0.296 0.444 0.852 ...
```

``` r
# Height at Harvest (square-root reversed)
res_HH <- fit_city_glmm("Tsqrt_HH", Harv1GCMidWestInd, family = Gamma(link = "log"), dispformula = gamma_disp)
summary(res_HH$city_model)
```

```
##  Family: Gamma  ( log )
## Formula:          
## Tsqrt_HH ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype)
## Dispersion:                ~City + ParentGrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##     504.7     558.0    -235.3     470.7       153 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 0.01856  0.1362  
## Number of obs: 170, groups:  Genotype, 60
## 
## Conditional model:
##                             Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                1.8275251  0.0791733  23.083   <2e-16 ***
## ParentGrowingConditionsGC  0.0895542  0.0706038   1.268    0.205    
## ParentGrowingConditionsGH  0.0150664  0.0707694   0.213    0.831    
## CityGrand Rapids           0.0044468  0.0685903   0.065    0.948    
## CityKalamazoo              0.0008622  0.0715522   0.012    0.990    
## CityMadison               -0.0430283  0.0757095  -0.568    0.570    
## CityMilwaukee              0.0315414  0.0720734   0.438    0.662    
## F2_Rep2                   -0.0110003  0.0134814  -0.816    0.415    
## F2_Rep3                    0.0067092  0.0137748   0.487    0.626    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                           Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                 5.9174     0.5817  10.172  < 2e-16 ***
## CityGrand Rapids           -1.3690     0.5092  -2.688  0.00718 ** 
## CityKalamazoo              -2.4741     0.5338  -4.635 3.57e-06 ***
## CityMadison                -2.2724     0.5239  -4.338 1.44e-05 ***
## CityMilwaukee              -1.0072     0.5213  -1.932  0.05333 .  
## ParentGrowingConditionsGC  -1.1074     0.4682  -2.365  0.01801 *  
## ParentGrowingConditionsGH   1.2017     0.5005   2.401  0.01634 *  
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
res_HH$lrt
```

```
## Data: data
## Models:
## mod_null: Tsqrt_HH ~ ParentGrowingConditions + F2_Rep + (1 | Genotype), zi=~0, disp=~City + ParentGrowingConditions
## mod_city: Tsqrt_HH ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype), zi=~0, disp=~City + ParentGrowingConditions
##          Df    AIC    BIC  logLik deviance  Chisq Chi Df Pr(>Chisq)
## mod_null 13 497.62 538.39 -235.81   471.62                         
## mod_city 17 504.66 557.97 -235.33   470.66 0.9603      4     0.9158
```

``` r
simulateResiduals(res_HH$city_model, plot = TRUE)
```

![](process-phenotype-data_files/figure-html/gamma-models-2.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.848 0.424 0.336 0.54 0.364 0.6 0.432 0.208 0.844 0.012 0.9 0.704 0.616 0.528 0.28 0.352 0.724 0.288 0.712 0.192 ...
```

``` r
# Flowering Time
res_FlowerTime <- fit_city_glmm("FlowerTime", Harv1GCMidWestInd, family = Gamma(link = "log"), dispformula = gamma_disp)
summary(res_FlowerTime$city_model)
```

```
##  Family: Gamma  ( log )
## Formula:          
## FlowerTime ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype)
## Dispersion:                  ~City + ParentGrowingConditions
## Data: data
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##    1203.4    1257.8    -584.7    1169.4       164 
## 
## Random effects:
## 
## Conditional model:
##  Groups   Name        Variance Std.Dev.
##  Genotype (Intercept) 0.06279  0.2506  
## Number of obs: 181, groups:  Genotype, 62
## 
## Conditional model:
##                           Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                3.21782    0.13938  23.086  < 2e-16 ***
## ParentGrowingConditionsGC  0.18902    0.11727   1.612 0.106999    
## ParentGrowingConditionsGH  0.01630    0.12195   0.134 0.893681    
## CityGrand Rapids           0.31434    0.12073   2.604 0.009223 ** 
## CityKalamazoo              0.30013    0.12047   2.491 0.012726 *  
## CityMadison               -0.06155    0.13221  -0.466 0.641527    
## CityMilwaukee              0.18818    0.12768   1.474 0.140518    
## F2_Rep2                    0.02386    0.01556   1.534 0.125006    
## F2_Rep3                    0.05370    0.01562   3.438 0.000586 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Dispersion model:
##                           Estimate Std. Error z value Pr(>|z|)    
## (Intercept)                 5.5432     0.4764  11.636   <2e-16 ***
## CityGrand Rapids           -1.1667     0.5135  -2.272   0.0231 *  
## CityKalamazoo              -0.7008     0.5329  -1.315   0.1885    
## CityMadison                 0.3784     0.5783   0.654   0.5128    
## CityMilwaukee              -0.9377     0.5365  -1.748   0.0805 .  
## ParentGrowingConditionsGC  -1.2030     0.5085  -2.366   0.0180 *  
## ParentGrowingConditionsGH   0.3285     0.5078   0.647   0.5176    
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
res_FlowerTime$lrt
```

```
## Data: data
## Models:
## mod_null: FlowerTime ~ ParentGrowingConditions + F2_Rep + (1 | Genotype), zi=~0, disp=~City + ParentGrowingConditions
## mod_city: FlowerTime ~ ParentGrowingConditions + City + F2_Rep + (1 | Genotype), zi=~0, disp=~City + ParentGrowingConditions
##          Df    AIC    BIC logLik deviance Chisq Chi Df Pr(>Chisq)   
## mod_null 13 1208.8 1250.4 -591.4   1182.8                           
## mod_city 17 1203.4 1257.8 -584.7   1169.4  13.4      4   0.009479 **
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
simulateResiduals(res_FlowerTime$city_model, plot = TRUE)
```

![](process-phenotype-data_files/figure-html/gamma-models-3.png)<!-- -->

```
## Object of Class DHARMa with simulated residuals based on 250 simulations with refit = FALSE . See ?DHARMa::simulateResiduals for help. 
##  
## Scaled residual values: 0.124 0.488 0.848 0.668 0.368 0.5 0.256 0.78 0.836 0.208 0.476 0.744 0.336 0.444 0.988 0.036 0.24 0.4 0.292 0.804 ...
```


## 5. Multiple Testing (FDR) Corrections (Table 1)

Extract the likelihood-ratio test (LRT) statistics and p-values from the Section 4 city models (`anova(mod_null, mod_city)`), apply Benjamini-Hochberg FDR adjustments across the seven traits, display **Table 1**, and write it to `tables/table1_city_lrt.csv`.


``` r
lrt_models <- list(
  DaysPlantToBolt = res_Bolt$lrt,
  Rosette_D       = res_Rosette_D$lrt,
  FlowerTime      = res_FlowerTime$lrt,
  TlogFH          = res_TlogFH$lrt,
  Tsqrt_HH        = res_HH$lrt,
  BushyScore      = res_BushyScore$lrt,
  Fecundity       = res_Fecundity$lrt
)

lrt_fdr_results <- data.frame(
  Trait     = names(lrt_models),
  Chisq     = sapply(lrt_models, function(x) x$Chisq[2]),
  Df        = sapply(lrt_models, function(x) x$`Chi Df`[2]),
  P_value   = sapply(lrt_models, function(x) x$`Pr(>Chisq)`[2]),
  row.names = NULL
)
lrt_fdr_results$P_BH <- p.adjust(lrt_fdr_results$P_value, method = "BH")

# Display Table 1
lrt_display <- lrt_fdr_results %>%
  mutate(
    Chisq   = round(Chisq, 3),
    P_value = formatC(P_value, digits = 3, format = "g"),
    P_BH    = formatC(P_BH, digits = 3, format = "g")
  )
knitr::kable(
  lrt_display,
  caption = "Table 1: Likelihood-ratio test (LRT) results testing the effect of City on each phenotypic trait, with Benjamini-Hochberg FDR-adjusted p-values."
)
```



Table: Table 1: Likelihood-ratio test (LRT) results testing the effect of City on each phenotypic trait, with Benjamini-Hochberg FDR-adjusted p-values.

|Trait           |  Chisq| Df|P_value |P_BH   |
|:---------------|------:|--:|:-------|:------|
|DaysPlantToBolt | 12.815|  4|0.0122  |0.0322 |
|Rosette_D       | 10.156|  4|0.0379  |0.0663 |
|FlowerTime      | 13.400|  4|0.00948 |0.0322 |
|TlogFH          |  0.760|  4|0.944   |0.944  |
|Tsqrt_HH        |  0.960|  4|0.916   |0.944  |
|BushyScore      |  1.424|  4|0.84    |0.944  |
|Fecundity       | 12.534|  4|0.0138  |0.0322 |

``` r
# Write Table 1 to CSV
dir.create("../tables", showWarnings = FALSE, recursive = TRUE)
write.csv(lrt_fdr_results, "../tables/table1_city_lrt.csv", row.names = FALSE)
```

## 6. Post-Hoc Tukey Pairwise City Comparisons (Supplementary Table)

Compute Tukey-adjusted pairwise comparisons among cities (`emmeans::pairs(..., adjust = "tukey")`) for all seven traits in Table 1, display the resulting supplementary table, and write it to `tables/supp_table_city_tukey_pairwise.csv`. *(Note: contrasts are reported on the model link scale — identity differences for Gaussian models and log-scale differences for log-link Gamma models.)*


``` r
city_models <- list(
  DaysPlantToBolt = list(model = res_Bolt$city_model,       scale = "log link"),
  Rosette_D       = list(model = res_Rosette_D$city_model,  scale = "identity"),
  FlowerTime      = list(model = res_FlowerTime$city_model, scale = "log link"),
  TlogFH          = list(model = res_TlogFH$city_model,     scale = "identity (log-transformed trait)"),
  Tsqrt_HH        = list(model = res_HH$city_model,         scale = "log link (sqrt-reversed trait)"),
  BushyScore      = list(model = res_BushyScore$city_model, scale = "identity"),
  Fecundity       = list(model = res_Fecundity$city_model,  scale = "identity")
)

tukey_city_results <- do.call(rbind, lapply(names(city_models), function(tr) {
  emm   <- emmeans(city_models[[tr]]$model, ~ City)
  pw_df <- as.data.frame(pairs(emm, adjust = "tukey"))
  data.frame(
    Trait     = tr,
    Scale     = city_models[[tr]]$scale,
    Contrast  = pw_df$contrast,
    Estimate  = pw_df$estimate,
    SE        = pw_df$SE,
    Df        = pw_df$df,
    z_ratio   = pw_df$z.ratio,
    P_tukey   = pw_df$p.value,
    row.names = NULL
  )
}))

# Display Supplementary Table
tukey_display <- tukey_city_results %>%
  mutate(
    Estimate = round(Estimate, 3),
    SE       = round(SE, 3),
    z_ratio  = round(z_ratio, 3),
    P_tukey  = formatC(P_tukey, digits = 3, format = "g")
  )
knitr::kable(
  tukey_display,
  caption = "Supplementary Table: Tukey-adjusted pairwise city comparisons (emmeans) corresponding to the Table 1 mixed-effects models."
)
```



Table: Supplementary Table: Tukey-adjusted pairwise city comparisons (emmeans) corresponding to the Table 1 mixed-effects models.

|Trait           |Scale                            |Contrast                 |  Estimate|       SE|  Df| z_ratio|P_tukey |
|:---------------|:--------------------------------|:------------------------|---------:|--------:|---:|-------:|:-------|
|DaysPlantToBolt |log link                         |Detroit - Grand Rapids   |    -0.363|    0.135| Inf|  -2.701|0.0539  |
|DaysPlantToBolt |log link                         |Detroit - Kalamazoo      |    -0.336|    0.135| Inf|  -2.494|0.0919  |
|DaysPlantToBolt |log link                         |Detroit - Madison        |     0.039|    0.147| Inf|   0.263|0.999   |
|DaysPlantToBolt |log link                         |Detroit - Milwaukee      |    -0.217|    0.142| Inf|  -1.525|0.546   |
|DaysPlantToBolt |log link                         |Grand Rapids - Kalamazoo |     0.028|    0.103| Inf|   0.268|0.999   |
|DaysPlantToBolt |log link                         |Grand Rapids - Madison   |     0.402|    0.133| Inf|   3.033|0.0205  |
|DaysPlantToBolt |log link                         |Grand Rapids - Milwaukee |     0.146|    0.109| Inf|   1.334|0.67    |
|DaysPlantToBolt |log link                         |Kalamazoo - Madison      |     0.374|    0.131| Inf|   2.862|0.0342  |
|DaysPlantToBolt |log link                         |Kalamazoo - Milwaukee    |     0.118|    0.116| Inf|   1.024|0.844   |
|DaysPlantToBolt |log link                         |Madison - Milwaukee      |    -0.256|    0.141| Inf|  -1.812|0.367   |
|Rosette_D       |identity                         |Detroit - Grand Rapids   |    -6.006|    2.188| Inf|  -2.745|0.0476  |
|Rosette_D       |identity                         |Detroit - Kalamazoo      |    -3.552|    2.186| Inf|  -1.625|0.482   |
|Rosette_D       |identity                         |Detroit - Madison        |    -0.572|    2.438| Inf|  -0.235|0.999   |
|Rosette_D       |identity                         |Detroit - Milwaukee      |    -2.437|    2.313| Inf|  -1.054|0.83    |
|Rosette_D       |identity                         |Grand Rapids - Kalamazoo |     2.454|    1.589| Inf|   1.545|0.533   |
|Rosette_D       |identity                         |Grand Rapids - Madison   |     5.434|    2.164| Inf|   2.511|0.0881  |
|Rosette_D       |identity                         |Grand Rapids - Milwaukee |     3.569|    1.716| Inf|   2.080|0.229   |
|Rosette_D       |identity                         |Kalamazoo - Madison      |     2.980|    2.136| Inf|   1.395|0.631   |
|Rosette_D       |identity                         |Kalamazoo - Milwaukee    |     1.115|    1.800| Inf|   0.619|0.972   |
|Rosette_D       |identity                         |Madison - Milwaukee      |    -1.865|    2.301| Inf|  -0.811|0.927   |
|FlowerTime      |log link                         |Detroit - Grand Rapids   |    -0.314|    0.121| Inf|  -2.604|0.0697  |
|FlowerTime      |log link                         |Detroit - Kalamazoo      |    -0.300|    0.120| Inf|  -2.491|0.0925  |
|FlowerTime      |log link                         |Detroit - Madison        |     0.062|    0.132| Inf|   0.466|0.99    |
|FlowerTime      |log link                         |Detroit - Milwaukee      |    -0.188|    0.128| Inf|  -1.474|0.58    |
|FlowerTime      |log link                         |Grand Rapids - Kalamazoo |     0.014|    0.092| Inf|   0.154|1       |
|FlowerTime      |log link                         |Grand Rapids - Madison   |     0.376|    0.119| Inf|   3.154|0.0139  |
|FlowerTime      |log link                         |Grand Rapids - Milwaukee |     0.126|    0.098| Inf|   1.282|0.702   |
|FlowerTime      |log link                         |Kalamazoo - Madison      |     0.362|    0.117| Inf|   3.083|0.0175  |
|FlowerTime      |log link                         |Kalamazoo - Milwaukee    |     0.112|    0.103| Inf|   1.084|0.815   |
|FlowerTime      |log link                         |Madison - Milwaukee      |    -0.250|    0.127| Inf|  -1.969|0.281   |
|TlogFH          |identity (log-transformed trait) |Detroit - Grand Rapids   |     0.145|    0.263| Inf|   0.549|0.982   |
|TlogFH          |identity (log-transformed trait) |Detroit - Kalamazoo      |     0.202|    0.261| Inf|   0.773|0.938   |
|TlogFH          |identity (log-transformed trait) |Detroit - Madison        |     0.082|    0.282| Inf|   0.289|0.998   |
|TlogFH          |identity (log-transformed trait) |Detroit - Milwaukee      |     0.204|    0.277| Inf|   0.735|0.948   |
|TlogFH          |identity (log-transformed trait) |Grand Rapids - Kalamazoo |     0.057|    0.199| Inf|   0.287|0.999   |
|TlogFH          |identity (log-transformed trait) |Grand Rapids - Madison   |    -0.063|    0.258| Inf|  -0.244|0.999   |
|TlogFH          |identity (log-transformed trait) |Grand Rapids - Milwaukee |     0.059|    0.215| Inf|   0.276|0.999   |
|TlogFH          |identity (log-transformed trait) |Kalamazoo - Madison      |    -0.120|    0.252| Inf|  -0.477|0.989   |
|TlogFH          |identity (log-transformed trait) |Kalamazoo - Milwaukee    |     0.002|    0.222| Inf|   0.009|1       |
|TlogFH          |identity (log-transformed trait) |Madison - Milwaukee      |     0.122|    0.273| Inf|   0.447|0.992   |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Detroit - Grand Rapids   |    -0.004|    0.069| Inf|  -0.065|1       |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Detroit - Kalamazoo      |    -0.001|    0.072| Inf|  -0.012|1       |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Detroit - Madison        |     0.043|    0.076| Inf|   0.568|0.98    |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Detroit - Milwaukee      |    -0.032|    0.072| Inf|  -0.438|0.992   |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Grand Rapids - Kalamazoo |     0.004|    0.063| Inf|   0.057|1       |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Grand Rapids - Madison   |     0.047|    0.072| Inf|   0.656|0.966   |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Grand Rapids - Milwaukee |    -0.027|    0.059| Inf|  -0.460|0.991   |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Kalamazoo - Madison      |     0.044|    0.073| Inf|   0.600|0.975   |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Kalamazoo - Milwaukee    |    -0.031|    0.068| Inf|  -0.453|0.991   |
|Tsqrt_HH        |log link (sqrt-reversed trait)   |Madison - Milwaukee      |    -0.075|    0.076| Inf|  -0.982|0.864   |
|BushyScore      |identity                         |Detroit - Grand Rapids   |     0.303|    0.345| Inf|   0.878|0.905   |
|BushyScore      |identity                         |Detroit - Kalamazoo      |     0.290|    0.346| Inf|   0.838|0.919   |
|BushyScore      |identity                         |Detroit - Madison        |     0.059|    0.378| Inf|   0.156|1       |
|BushyScore      |identity                         |Detroit - Milwaukee      |     0.093|    0.371| Inf|   0.249|0.999   |
|BushyScore      |identity                         |Grand Rapids - Kalamazoo |    -0.013|    0.268| Inf|  -0.050|1       |
|BushyScore      |identity                         |Grand Rapids - Madison   |    -0.244|    0.342| Inf|  -0.713|0.954   |
|BushyScore      |identity                         |Grand Rapids - Milwaukee |    -0.211|    0.286| Inf|  -0.737|0.948   |
|BushyScore      |identity                         |Kalamazoo - Madison      |    -0.231|    0.338| Inf|  -0.683|0.96    |
|BushyScore      |identity                         |Kalamazoo - Milwaukee    |    -0.197|    0.304| Inf|  -0.649|0.967   |
|BushyScore      |identity                         |Madison - Milwaukee      |     0.034|    0.371| Inf|   0.091|1       |
|Fecundity       |identity                         |Detroit - Grand Rapids   |  3523.809| 1432.583| Inf|   2.460|0.0999  |
|Fecundity       |identity                         |Detroit - Kalamazoo      |  2251.357| 1438.644| Inf|   1.565|0.52    |
|Fecundity       |identity                         |Detroit - Madison        | -1277.808| 1557.683| Inf|  -0.820|0.924   |
|Fecundity       |identity                         |Detroit - Milwaukee      |  1152.458| 1581.089| Inf|   0.729|0.95    |
|Fecundity       |identity                         |Grand Rapids - Kalamazoo | -1272.452| 1151.783| Inf|  -1.105|0.804   |
|Fecundity       |identity                         |Grand Rapids - Madison   | -4801.617| 1418.475| Inf|  -3.385|0.0064  |
|Fecundity       |identity                         |Grand Rapids - Milwaukee | -2371.351| 1263.401| Inf|  -1.877|0.33    |
|Fecundity       |identity                         |Kalamazoo - Madison      | -3529.165| 1397.910| Inf|  -2.525|0.0852  |
|Fecundity       |identity                         |Kalamazoo - Milwaukee    | -1098.899| 1348.426| Inf|  -0.815|0.926   |
|Fecundity       |identity                         |Madison - Milwaukee      |  2430.266| 1583.941| Inf|   1.534|0.54    |

``` r
# Write Supplementary Table to CSV
dir.create("../tables", showWarnings = FALSE, recursive = TRUE)
write.csv(tukey_city_results, "../tables/supp_table_city_tukey_pairwise.csv", row.names = FALSE)
```
