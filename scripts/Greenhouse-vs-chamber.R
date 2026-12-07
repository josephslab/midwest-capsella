Harv1Individuals<-read.csv ("C:/Users/mill3866/Michigan State University/Chrissy/UrbanPlantProject/Phenotypic data to analyse/FinalDataAll_Nov27.csv")


# Generating GC vs GH data with only genotypes that exist in both ---------

#Filter data to only GH and GC that only contain the same genotypes
#i.e. get out genotypes that are not included in the greenhouse treatment.
#First- taking out NY.
str(Harv1Individuals)
Harv1Individuals$N_Fruits<-as.numeric(Harv1Individuals$N_Fruits)
Harv1Individuals$Rosette_branches<-as.numeric(Harv1Individuals$Rosette_branches)
Harv1Individuals$Cauline_branches<-as.numeric(Harv1Individuals$Cauline_branches)
Harv1Individuals$DaysPlantToBolt<-as.numeric(Harv1Individuals$DaysPlantToBolt)
Harv1Individuals$DaysBoltToFlower<-as.numeric(Harv1Individuals$DaysBoltToFlower)

Harv1Individuals$Seed_count<-as.numeric(Harv1Individuals$Seed_count)
Harv1Individuals$DaysFridgetoGerm<-as.numeric(Harv1Individuals$DaysFridgetoGerm)
Harv1Individuals$Days_Fower_Cull<-as.numeric(Harv1Individuals$Days_Fower_Cull)

Harv1Individuals$Individual<-as.factor(Harv1Individuals$Individual)
Harv1Individuals$Population<-as.factor(Harv1Individuals$Population)
Harv1Individuals$City_L <-as.factor(Harv1Individuals$City_L)
Harv1Individuals$City<-as.factor(Harv1Individuals$City)
Harv1Individuals$ParentBlock<-as.factor(Harv1Individuals$ParentBlock)
Harv1Individuals$ParentGrowingConditions<-as.factor(Harv1Individuals$ParentGrowingConditions)
Harv1Individuals$GrowingConditions<-as.factor(Harv1Individuals$GrowingConditions)
Harv1Individuals$Genotype<-as.factor(Harv1Individuals$Genotype)
Harv1Individuals$ParentBlock<-as.factor(Harv1Individuals$ParentBlock)
Harv1Individuals$F2_Rep<-as.factor(Harv1Individuals$F2_Rep)

Harv1Individuals$F2_Plant_ID<-as.numeric(Harv1Individuals$F2_Plant_ID)
Harv1Individuals$Unique.ID <-as.numeric(Harv1Individuals$Unique.ID )

NotNYIndividuals<- subset(Harv1Individuals, City != "New York")
head(NotNYIndividuals)
GCGHInd<- NotNYIndividuals[NotNYIndividuals$GrowingConditions == c('GC','GH'), ]
head(GCGHInd)

GCGHInd$FlowerTime<-GCGHInd$DaysPlantToBolt + GCGHInd$DaysBoltToFlower
head(GCGHInd)

library(dplyr)

# Identify genotypes present in both treatments
shared_genotypes <- GCGHInd %>%
  group_by(Genotype) %>%
  filter(n_distinct(GrowingConditions) == 2) %>% #To find genotypes that appear in both treatments.
  pull(Genotype) %>%
  unique()

# Subset the original dataset for these shared genotypes
GCvsGHData <- GCGHInd[GCGHInd$Genotype %in% shared_genotypes, ]

#View(GCvsGHData)

#write.csv(GCvsGHData, "C:/Users/mill3866/Michigan State University/Chrissy/UrbanPlantProject/Phenotypic data to analyse/GHvsGC_Dec16.csv", row.names=FALSE)


# Outliers ----------------------------------------------------------------

names(GCvsGHData)

GCvsGHData<-GCvsGHData[c(4,1,21,2,3,7, 8, 10, 11, 12,13,14,15,24, 27, 29, 30, 31, 32, 33, 36, 38, 39, 40, 44,45, 46)]
head(GCvsGHData)

#install.packages("reshape")
library(reshape)

LongGCvsGHData<- melt (GCvsGHData, id = c ("Unique.ID","F2_Plant_ID", "F2_Rep", "Genotype", "GrowingConditions", "ParentGrowingConditions", "ParentBlock", 
                                           "City","City_L", "Population", "Individual", "Lat", "Long", "Days_Fower_Cull"),
                       measured = c("Rosette_D", "Height_Flower", "Height_Harvest", "N_Fruits",
                                    "Rosette_branches", "Cauline_branches","DaysFridgetoGerm","DaysPlantToBolt", "DaysBoltToFlower", "Seed_count", "Fecundity", "BushyScore", "FlowerTime"))

#View(LongHarv1GCMidWestInd)

head(LongGCvsGHData)
str(LongGCvsGHData)


outfun <- function(x) {
  abs(x-mean(x,na.rm=TRUE)) > 3.0*sd(x,na.rm=TRUE)
}
dist <-function(x) {
  abs(x-mean(x,na.rm=TRUE))/sd(x,na.rm=TRUE)
}
library(plyr)

str(LongGCvsGHData)

LongGCvsGHData$value<-as.numeric(LongGCvsGHData$value)

LongGCvsGHData_City <- ddply(LongGCvsGHData,.(variable,City),transform,outlier_City=outfun(value),SD_City=dist(value))
LongGCvsGHData_GHGC <- ddply(LongGCvsGHData,.(variable,GrowingConditions),transform,outlier_GC=outfun(value),SD_GC=dist(value))
LongGCvsGHData$AllD<-"1"
LongGCvsGHData_All <- ddply(LongGCvsGHData,.(variable,AllD),transform,outlierALL=outfun(value),SD_ALL=dist(value))


#can look at hist to get a sense of how the data is
hist(LongGCvsGHData_City$SD_City)
hist(LongGCvsGHData_GHGC$SD_GC)
hist(LongGCvsGHData_All$SD_ALL)


#This will give you the outliers for each level (if you use "&" then it will be fitting BOTH criteria)
outliersCity<-subset(LongGCvsGHData_City, LongGCvsGHData_City$SD_City>3)
outliersCity

#UniqueID     #PlantID     #Rep      #Genotype        #Growing conditions      #Variable               #SD City
#37              19          1         GR 3:3              GC                    Height_Flower            3.623353
#131             47          2         Mil 1:1             GC                    Height_Flower            3.169175
#74              128         2         GR 10:1             GC                    Rosette_branche          3.151722
#342             399         3         GR 10:1             GH                    Rosette_branche          3.151722
#142             49          1         Mil 4:2             GC                    Rosette_branche          3.413494
#332             389         2         GR 9:1              GH                    DaysFridgetoGerm         3.117888
#118             79          1         Kal 6:1             GC                    DaysPlantToBolt          3.079629
#9               9           3         D 4:3               GC                    FlowerTime               3.061602


outliersCityGHGC<-subset(LongGCvsGHData_GHGC, LongGCvsGHData_GHGC$SD_GC>3)
outliersCityGHGC

#UniqueID     #PlantID     #Rep      #Genotype        #Growing conditions      #Variable               #SD City
#37             19                                                             Height_Flower
#360            300                                                           Height_Flower
#120            81                                                             Height_Harvest
#70             124                                                            Height_Harvest
#142            49                                                             Rosette_branches
#61             115                                                            DaysFridgetoGerm
#63             117                                                            DaysFridgetoGerm
#70             124                                                            DaysFridgetoGerm
#72             126                                                           DaysFridgetoGerm
#55             142                                                            DaysFridgetoGerm
#57             144                                                            DaysFridgetoGerm
#152            158                                                            DaysPlantToBolt
#154            160                                                            DaysPlantToBolt
#9              9                                                              DaysBoltToFlower
#152            158                                                             FlowerTime
#154            154                                                             FlowerTime


#oUTLIERS TO EXCLUDE FROM DATASET

#UniqueID     #PlantID    #Variable 
#37               19     Height_Flower
#9                9     DaysBoltToFlower
#142              49     Rosette_branches

#sO REALLY ONLY UNIQUE id 37 IN HEIGHT at flower.




outliersAll<-subset(LongHarv1GCInd_All, LongHarv1GCInd_All$SD_ALL>3)
#names(LongHarv1GCMidWestInd_All)

outliersAll
#22 outliers across all the data, most in grand rapids and Kalamazoo. Just wanted to look at this
#But makes sense to only exclude outliers within each city.

#write.csv(LongHarv1GCMidWestInd_City, "C:/Users/mill3866/Michigan State University/Chrissy/UrbanPlantProject/Phenotypic data to analyse/LongDataPhenotypes_Nov27.csv", row.names=FALSE)


GCvsGHData



# Reading in data that excludes data point ----------------------------------------------------------------

GCvsGHData<-read.csv ("C:/Users/mill3866/Michigan State University/Chrissy/UrbanPlantProject/Phenotypic data to analyse/GHvsGC_Dec16_ExclOutlier.csv")

GCvsGHData<-read.csv ("C:/Wondering Researcher/Academics/Michigan State University/Chrissy/UrbanPlantProject/Phenotypic data to analyse/GHvsGC_Dec16_ExclOutlier.csv")


str(GCvsGHData)
GCvsGHData$N_Fruits<-as.numeric(GCvsGHData$N_Fruits)
GCvsGHData$Rosette_branches<-as.numeric(GCvsGHData$Rosette_branches)
GCvsGHData$Cauline_branches<-as.numeric(GCvsGHData$Cauline_branches)
GCvsGHData$DaysPlantToBolt<-as.numeric(GCvsGHData$DaysPlantToBolt)
GCvsGHData$DaysBoltToFlower<-as.numeric(GCvsGHData$DaysBoltToFlower)

GCvsGHData$Seed_count<-as.numeric(GCvsGHData$Seed_count)
GCvsGHData$DaysFridgetoGerm<-as.numeric(GCvsGHData$DaysFridgetoGerm)
GCvsGHData$Days_Fower_Cull<-as.numeric(GCvsGHData$Days_Fower_Cull)

GCvsGHData$Individual<-as.factor(GCvsGHData$Individual)
GCvsGHData$Population<-as.factor(GCvsGHData$Population)
GCvsGHData$City_L <-as.factor(GCvsGHData$City_L)
GCvsGHData$City<-as.factor(GCvsGHData$City)
GCvsGHData$ParentBlock<-as.factor(GCvsGHData$ParentBlock)
GCvsGHData$ParentGrowingConditions<-as.factor(GCvsGHData$ParentGrowingConditions)
GCvsGHData$GrowingConditions<-as.factor(GCvsGHData$GrowingConditions)
GCvsGHData$Genotype<-as.factor(GCvsGHData$Genotype)
GCvsGHData$ParentBlock<-as.factor(GCvsGHData$ParentBlock)
GCvsGHData$F2_Rep<-as.factor(GCvsGHData$F2_Rep)

GCvsGHData$F2_Plant_ID<-as.numeric(GCvsGHData$F2_Plant_ID)
GCvsGHData$Unique.ID <-as.numeric(GCvsGHData$Unique.ID)
GCvsGHData$FlowerTime <-as.numeric(GCvsGHData$FlowerTime)
str(GCvsGHData)
head(GCvsGHData)

library(glmmTMB)

# GlmmTMB models ----------------------------------------------------------

#Will check for normality of residuals for each model and if not normal consider transforming the variable


# Rosette diameter --------------------------------------------------------

names(Harv1GCMidWestInd)
Rosette_D_CityNGC<-glmmTMB(Rosette_D~ParentGrowingConditions + City +F2_Rep+GrowingConditions + City*GrowingConditions + (1|Genotype), 
                             dispformula= ~ GrowingConditions, family=gaussian(),
                        data=GCvsGHData, REML = FALSE)
summary(Rosette_D_CityNGC)


Rosette_D<-glmmTMB(Rosette_D~ParentGrowingConditions +City +F2_Rep+GrowingConditions +(1|Genotype),
                     dispformula= ~ GrowingConditions, family=gaussian(),
                   data=GCvsGHData, REML = FALSE)
summary(Rosette_D)

anova(Rosette_D, Rosette_D_CityNGC, REML = FALSE)

ranef(Rosette_D_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(Rosette_D_CityNGC, plot=TRUE) #Checks residuals and fit diagnostics
#Fit is great 

#Double checking levenes test
library(car)
leveneTest(Rosette_D ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(Rosette_D ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(Rosette_D ~ GrowingConditions, data = GCvsGHData)

#Means and SE
aggregate(GCvsGHData$Rosette_D, list(GCvsGHData$GrowingConditions), FUN= mean, na.rm=TRUE)
aggregate(GCvsGHData$Rosette_D, list(GCvsGHData$GrowingConditions), FUN= function (x) sd(x, na.rm=TRUE)/ sqrt(sum(!is.na(x))))


# Bolting time ------------------------------------------------------------
DaysPlantToBolt_City<-glmmTMB(DaysPlantToBolt~ParentGrowingConditions + City +F2_Rep+GrowingConditions + City*GrowingConditions+ (1|Genotype), dispformula = ~ City + ParentGrowingConditions+GrowingConditions ,family=Gamma(link="log"),
                              data=GCvsGHData, REML = FALSE)
summary(DaysPlantToBolt_City)


DaysPlantToBolt<-glmmTMB(DaysPlantToBolt~ParentGrowingConditions+GrowingConditions + City +F2_Rep+ (1|Genotype),dispformula = ~ City+ ParentGrowingConditions+GrowingConditions, family=Gamma(link="log"),
                         data=GCvsGHData, REML = FALSE)
summary(DaysPlantToBolt)

anova(DaysPlantToBolt, DaysPlantToBolt_City, REML = FALSE)

ranef(DaysPlantToBolt_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(DaysPlantToBolt_City, plot=TRUE) #Checks residuals and fit diagnostics
#Fit is much better now but KS test is significant! 

#Double checking levenes test
library(car)
leveneTest(DaysPlantToBolt ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(DaysPlantToBolt ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(DaysPlantToBolt ~ GrowingConditions, data = GCvsGHData)

#Means and SE's
aggregate(GCvsGHData$DaysPlantToBolt, list(GCvsGHData$GrowingConditions), FUN= mean, na.rm=TRUE)
aggregate(GCvsGHData$DaysPlantToBolt, list(GCvsGHData$GrowingConditions), FUN= function (x) sd(x, na.rm=TRUE)/ sqrt(sum(!is.na(x))))



# Flowering time ----------------------------------------------------------
FlowerTime_City<-glmmTMB(FlowerTime~ParentGrowingConditions + City +F2_Rep+GrowingConditions + City*GrowingConditions+ (1|Genotype), dispformula = ~ City + ParentGrowingConditions+GrowingConditions ,family=Gamma(link="log"),
                         data=GCvsGHData, REML = FALSE)
summary(FlowerTime_City)


FlowerTime<-glmmTMB(FlowerTime~ParentGrowingConditions + City +F2_Rep+GrowingConditions +(1|Genotype),dispformula = ~ City+ ParentGrowingConditions+GrowingConditions, family=Gamma(link="log"),
                    data=GCvsGHData, REML = FALSE)
summary(FlowerTime)

anova(FlowerTime, FlowerTime_City, REML = FALSE)

ranef(FlowerTime_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(FlowerTime, plot=TRUE) 

#Double checking levenes test
library(car)
leveneTest(FlowerTime ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(FlowerTime ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(FlowerTime ~ GrowingConditions, data = GCvsGHData)

#Means and SE's
aggregate(GCvsGHData$FlowerTime, list(GCvsGHData$GrowingConditions), FUN= mean, na.rm=TRUE)
aggregate(GCvsGHData$FlowerTime, list(GCvsGHData$GrowingConditions), FUN= function (x) sd(x, na.rm=TRUE)/ sqrt(sum(!is.na(x))))




# Height at flowering -----------------------------------------------------
#Flowering height log transformed
names(GCvsGHData)
#Might need to be transformed

Height_Flower_City<-glmmTMB(Height_Flower~ParentGrowingConditions +City +F2_Rep+GrowingConditions + City*GrowingConditions+ (1|Genotype), dispformula = ~ ParentGrowingConditions, family=gaussian(),
                     data=GCvsGHData, REML = FALSE)
summary(Height_Flower_City)
#AIC = 693.8with raw data

Height_Flower<-glmmTMB(Height_Flower~ParentGrowingConditions +City +F2_Rep+GrowingConditions + (1|Genotype),dispformula = ~ ParentGrowingConditions, family=gaussian(),
                data=GCvsGHData, REML = FALSE)
summary(Height_Flower)
#AIC

anova(Height_Flower, Height_Flower_City, REML = FALSE)
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(Height_Flower_City, plot=TRUE)

#Double checking levenes test
library(car)
leveneTest(Height_Flower~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(Height_Flower ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(Height_Flower ~ GrowingConditions, data = GCvsGHData)

#Means and SE's
aggregate(GCvsGHData$Height_Flower, list(GCvsGHData$GrowingConditions), FUN= mean, na.rm=TRUE)
aggregate(GCvsGHData$Height_Flower, list(GCvsGHData$GrowingConditions), FUN= function (x) sd(x, na.rm=TRUE)/ sqrt(sum(!is.na(x))))


# Height at harvest -------------------------------------------------------
#Height at harvest squareroot transformed
Height_Harvest_City<-glmmTMB(Tsqrt_HH~ParentGrowingConditions +City +F2_Rep+GrowingConditions + City*GrowingConditions+ (1|Genotype), dispformula = ~ GrowingConditions, family=Gamma(link="log"),
                              data=GCvsGHData, REML = FALSE)
summary(Height_Harvest_City)
#AIC= 1025.3

Height_Harvest<-glmmTMB(Tsqrt_HH~ParentGrowingConditions +City +F2_Rep+GrowingConditions+ (1|Genotype),dispformula = ~ GrowingConditions, family=Gamma(link="log"),
                         data=GCvsGHData, REML = FALSE)
summary(Height_Harvest)

anova(Height_Harvest, Height_Harvest_City, REML = FALSE)
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(Height_Harvest_City, plot=TRUE) 

#Drviates from normality- need to transform!

#Double checking levenes test
library(car)
leveneTest(Tsqrt_HH ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(Tsqrt_HH ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(Tsqrt_HH ~ GrowingConditions, data = GCvsGHData)


# Height at harvest transformed -------------------------------------------

#Height at harvest squareroot transformed
Height_Harvest_City<-glmmTMB(Height_Harvest~ParentGrowingConditions +City +F2_Rep+GrowingConditions + City*GrowingConditions+ (1|Genotype), dispformula = ~ GrowingConditions, family=Gamma(link="log"),
                             data=GCvsGHData, REML = FALSE)
summary(Height_Harvest_City)
#AIC= 1025.3

Height_Harvest<-glmmTMB(Height_Harvest~ParentGrowingConditions +City +F2_Rep+GrowingConditions+ (1|Genotype),dispformula = ~ GrowingConditions, family=Gamma(link="log"),
                        data=GCvsGHData, REML = FALSE)
summary(Height_Harvest)

anova(Height_Harvest, Height_Harvest_City, REML = FALSE)
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(Height_Harvest_City, plot=TRUE) 

#Drviates from normality- need to transform!

#Double checking levenes test
library(car)
leveneTest(Height_Harvest ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(Height_Harvest ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(Height_Harvest ~ GrowingConditions, data = GCvsGHData)

#Means and SE's
aggregate(GCvsGHData$Height_Harvest, list(GCvsGHData$GrowingConditions), FUN= mean, na.rm=TRUE)
aggregate(GCvsGHData$Height_Harvest, list(GCvsGHData$GrowingConditions), FUN= function (x) sd(x, na.rm=TRUE)/ sqrt(sum(!is.na(x))))



# square-root transformation on height at harvest -------------------------

#Hieght at harvest- tail on the left

install.packages("moments")
library(moments)

names(GCvsGHData)

#Zero means no skew- i.e. normal
#Negative values mean negatively skewed
#Positive values mean positively Skewed- tail on the right
skewness(GCvsGHData$Height_Harvest, na.rm = TRUE)
#-0.176

if(!require(psych)){install.packages("car")}
if(!require(MASS)){install.packages("MASS")}
if(!require(rcompanion)){install.packages("rcompanion")}

GCvsGHData$HHreversed<- max(GCvsGHData$Height_Harvest, na.rm = TRUE) + 1 - GCvsGHData$Height_Harvest

head(GCvsGHData$HHreversed )
GCvsGHData$Tsqrt_HH<- sqrt(GCvsGHData$HHreversed)

head(GCvsGHData$Tsqrt_HH)


Tsqrt_HH<-ggplot(GCvsGHData, aes(Tsqrt_HH)) +
  geom_histogram(aes(y = ..density..), fill='lightgray', col='black') +
  stat_function(fun = dnorm, args = list(mean=mean(Harv1GCMidWestInd$Tsqrt_HH), sd=sd(Harv1GCMidWestInd$Tsqrt_HH)),
                col='red', lwd=2, lty='dashed')
Tsqrt_HH

#Better, but zero may be doing something odd. Could delete zeros but zero means no height at that date. 
qqnorm(GCvsGHData$Tsqrt_HH, main='Normal')
qqline(GCvsGHData$Tsqrt_HH)

#Means and SE's
aggregate(GCvsGHData$Tsqrt_HH, list(GCvsGHData$GrowingConditions), FUN= mean, na.rm=TRUE)
aggregate(GCvsGHData$Tsqrt_HH, list(GCvsGHData$GrowingConditions), FUN= function (x) sd(x, na.rm=TRUE)/ sqrt(sum(!is.na(x))))



# Plot of GxE difference in height at harvest -----------------------------

# Plot demonstrating GxE variation acorss the city in Height at Harvest  ----------
library(ggplot2)

#Raw Hight at harvest
windowsFonts(A = windowsFont("Times New Roman"))
#png ("City and GC interaction plot Height_Harvest_boxplot.png", width = 12, height = 9, units = 'in', res = 300)
Height_Harvest<-ggplot(data =GCvsGHData, aes(y=Height_Harvest, x=City, colour=GrowingConditions)) + 
  geom_boxplot(aes(colour = GrowingConditions), lwd = 1)+
  scale_colour_manual(values = c("forestgreen", "#D55E00"))+
  theme(axis.line = element_line(size = 0.9, colour = "black", linetype=1),
        axis.text = element_text(angle = 0, color="black", size=20, family = "A"),axis.title=element_text(size=30,face="plain"), axis.title.x = element_text(vjust=-3), axis.title.y = element_text(vjust=3),
        panel.background = element_rect(fill = "white", colour = "white", size = 0.5, linetype = "solid"),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.key = element_rect(colour = NA, fill = NA), 
        text = element_text(colour = "black", size=20, family = "A"), plot.margin = margin(1,1,1.5,1.2, "cm"))+
  labs (y = "Height at Harvest", x= "City")+theme(legend.position = "top",legend.justification='right', legend.title=element_text(size=30))
Height_Harvest
#dev.off()


#Square-rooted height at harvest

windowsFonts(A = windowsFont("Times New Roman"))
#png ("City and GC interaction plot Tsqrt_HH_boxplot.png", width = 12, height = 9, units = 'in', res = 300)
Tsqrt_HH<-ggplot(data =GCvsGHData, aes(y=Tsqrt_HH, x=City, colour=GrowingConditions)) + 
  geom_boxplot(aes(colour = GrowingConditions), lwd = 1)+
  scale_colour_manual(values = c("forestgreen", "#D55E00"))+
  theme(axis.line = element_line(size = 0.9, colour = "black", linetype=1),
        axis.text = element_text(angle = 0, color="black", size=20, family = "A"),axis.title=element_text(size=30,face="plain"), axis.title.x = element_text(vjust=-3), axis.title.y = element_text(vjust=3),
        panel.background = element_rect(fill = "white", colour = "white", size = 0.5, linetype = "solid"),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.key = element_rect(colour = NA, fill = NA), 
        text = element_text(colour = "black", size=20, family = "A"), plot.margin = margin(1,1,1.5,1.2, "cm"))+
  labs (y = "Height at Harvest", x= "City")+theme(legend.position = "top",legend.justification='right', legend.title=element_text(size=30))
Tsqrt_HH
#dev.off()




# Bushiness score ---------------------------------------------------------
MidwestBushyScore_City <- glmmTMB(BushyScore ~ ParentGrowingConditions+City +F2_Rep+GrowingConditions + City*GrowingConditions+ (1 | Genotype), dispformula = ~ GrowingConditions, family=gaussian(), data = GCvsGHData, REML = FALSE)
summary(MidwestBushyScore_City)
AIC(MidwestBushyScore_City)
#AIC 263.3

MidwestBushyScore <- glmmTMB(BushyScore ~ ParentGrowingConditions+City +F2_Rep+GrowingConditions + (1 | Genotype), dispformula = ~ GrowingConditions,family=gaussian(), data = GCvsGHData, REML = FALSE)
summary(MidwestBushyScore)


anova(MidwestBushyScore, MidwestBushyScore_City, REML = FALSE)

ranef(MidwestBushyScore_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(MidwestBushyScore_City, plot=TRUE) 


#Double checking levenes test
library(car)
leveneTest(BushyScore ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(BushyScore ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(BushyScore ~ GrowingConditions, data = GCvsGHData)

#Means and SE's
aggregate(GCvsGHData$BushyScore, list(GCvsGHData$GrowingConditions), FUN= mean, na.rm=TRUE)
aggregate(GCvsGHData$BushyScore, list(GCvsGHData$GrowingConditions), FUN= function (x) sd(x, na.rm=TRUE)/ sqrt(sum(!is.na(x))))



# Fecundity ---------------------------------------------------------------

Fecundity_City<-glmmTMB(Fecundity~ParentGrowingConditions +F2_Rep+ City +GrowingConditions + City*GrowingConditions+ (1|Genotype),dispformula = ~ GrowingConditions, family=gaussian(),
                        data=GCvsGHData, REML = FALSE)
summary(Fecundity_City)


Fecundity<-glmmTMB(Fecundity~ParentGrowingConditions + F2_Rep+City +GrowingConditions + (1|Genotype),dispformula = ~ GrowingConditions, family=gaussian(),
                   data=GCvsGHData, REML = FALSE)
summary(Fecundity)

anova(Fecundity, Fecundity_City, REML = FALSE)


#p_value <- pchisq(6.3, df = 1, lower.tail = FALSE)
#p_value

#p.adjust(0.0121,method="BH")

ranef(Fecundity_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(Fecundity_City, plot=TRUE) #Checks residuals and fit diagnostics
#Fit is much better now but KS test is significant! 

#Double checking levenes test
library(car)
leveneTest(Fecundity ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(Fecundity ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(Fecundity ~ GrowingConditions, data = GCvsGHData)


#Models will be similar to previous GC data, but have the city*growing condition interaction. 
#We will not model these seperately, but only as an interaction, but still have parent growing conditions as a fixed effect. 

library(emmeans)

# 1. Estimate fecundity in each environment within each city
FecundityGCvGH_emm <- emmeans(
  Fecundity_City,
  ~ GrowingConditions | City
)
summary(FecundityGCvGH_emm)

# 2. Calculate the environmental difference within each city
Fecundity_response <- contrast(
  FecundityGCvGH_emm,
  method = "pairwise",
  adjust = "none"
)

summary(Fecundity_response)

# 3. Compare those environmental differences between cities
Fecundity_GxE_pairs <- pairs(
  Fecundity_response,
  by = NULL,
  adjust = "tukey"
)

summary(Fecundity_GxE_pairs)

# Plot demonstrating GxE variation acorss the city in fecundity? ----------
library(ggplot2)

#Fecundity
windowsFonts(A = windowsFont("Times New Roman"))
#png ("City and GC interaction plot Fecundity_boxplot.png", width = 12, height = 9, units = 'in', res = 300)
#tiff ("City and GC interaction plot Fecundity_boxplot.tiff", width = 12, height = 9, units = 'in', res = 80)
FecundityPlot<-ggplot(data =GCvsGHData, aes(y=Fecundity, x=City, colour=GrowingConditions)) + 
  geom_boxplot(aes(colour = GrowingConditions), lwd = 1)+
  scale_colour_manual("Growing Conditions", values = c("forestgreen", "#D55E00"), 
                      labels = c("Growth chamber", "Greenhouse"))+
   theme(axis.line = element_line(size = 0.9, colour = "black", linetype=1),
        axis.text = element_text(angle = 0, color="black", size=20, family = "A"),axis.title=element_text(size=30,face="plain"), axis.title.x = element_text(vjust=-3), axis.title.y = element_text(vjust=3),
        panel.background = element_rect(fill = "white", colour = "white", size = 0.5, linetype = "solid"),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.key = element_rect(colour = NA, fill = NA), 
        text = element_text(colour = "black", size=20, family = "A"), plot.margin = margin(1,1,1.5,1.2, "cm"))+
  labs (y = "Fecundity", x= "City")+theme(legend.position = c(0.5, 0.9),legend.justification='right', legend.title=element_text(size=30))
FecundityPlot
#dev.off()
#while (!is.null(dev.list()))  dev.off()


#Fecundity
windowsFonts(A = windowsFont("Times New Roman"))
#png ("City and GC interaction plot Fecundity.png", width = 12, height = 9, units = 'in', res = 300)
FecundityPlot2<-ggplot(data =GCvsGHData, aes(y=Fecundity, x=City, colour=GrowingConditions)) + 
  stat_summary(fun.data= mean_se, geom="errorbar", width = 0.2)+
  stat_summary(fun= mean, geom="point", size = 4)+
  scale_colour_manual(values = c("forestgreen", "#D55E00"))+
  theme(axis.line = element_line(size = 0.9, colour = "black", linetype=1),
        axis.text = element_text(angle = 0, color="black", size=20, family = "A"),axis.title=element_text(size=30,face="plain"), axis.title.x = element_text(vjust=-3), axis.title.y = element_text(vjust=3),
        panel.background = element_rect(fill = "white", colour = "white", size = 0.5, linetype = "solid"),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.key = element_rect(colour = NA, fill = NA), 
        text = element_text(colour = "black", size=20, family = "A"), plot.margin = margin(1,1,1.5,1.2, "cm"))+
  labs (y = "Fecundity", x= "City")+theme(legend.position = "top",legend.justification='right', legend.title=element_text(size=30))
FecundityPlot2
#dev.off()




# Models with and without growing conditions- expect all to be sig --------


# Rosette diameter --------------------------------------------------------

names(Harv1GCMidWestInd)
Rosette_D_CityNGC<-glmmTMB(Rosette_D~ParentGrowingConditions + City +F2_Rep+GrowingConditions +(1|Genotype), 
                           dispformula= ~ GrowingConditions, family=gaussian(),
                           data=GCvsGHData, REML = FALSE)
summary(Rosette_D_CityNGC)


Rosette_D<-glmmTMB(Rosette_D~ParentGrowingConditions +F2_Rep+City +(1|Genotype),
                   dispformula= ~ GrowingConditions, family=gaussian(),
                   data=GCvsGHData, REML = FALSE)
summary(Rosette_D)

anova(Rosette_D, Rosette_D_CityNGC, REML = FALSE)

ranef(Rosette_D_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(Rosette_D_CityNGC, plot=TRUE) #Checks residuals and fit diagnostics
#Fit is great 

#Double checking levenes test
library(car)
leveneTest(Rosette_D ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(Rosette_D ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(Rosette_D ~ GrowingConditions, data = GCvsGHData)


# Bolting time ------------------------------------------------------------
DaysPlantToBolt_City<-glmmTMB(DaysPlantToBolt~ParentGrowingConditions + F2_Rep+City +GrowingConditions + (1|Genotype), dispformula = ~ City + ParentGrowingConditions+GrowingConditions ,family=Gamma(link="log"),
                              data=GCvsGHData, REML = FALSE)
summary(DaysPlantToBolt_City)


DaysPlantToBolt<-glmmTMB(DaysPlantToBolt~ParentGrowingConditions+ F2_Rep+City + (1|Genotype),dispformula = ~ City+ ParentGrowingConditions+GrowingConditions, family=Gamma(link="log"),
                         data=GCvsGHData, REML = FALSE)
summary(DaysPlantToBolt)

anova(DaysPlantToBolt, DaysPlantToBolt_City, REML = FALSE)

ranef(DaysPlantToBolt_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(DaysPlantToBolt_City, plot=TRUE) #Checks residuals and fit diagnostics
#Fit is much better now but KS test is significant! 

#Double checking levenes test
library(car)
leveneTest(DaysPlantToBolt ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(DaysPlantToBolt ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(DaysPlantToBolt ~ GrowingConditions, data = GCvsGHData)




# Flowering time ----------------------------------------------------------
FlowerTime_City<-glmmTMB(FlowerTime~ParentGrowingConditions +F2_Rep+ City +GrowingConditions + (1|Genotype), dispformula = ~ City + ParentGrowingConditions+GrowingConditions ,family=Gamma(link="log"),
                         data=GCvsGHData, REML = FALSE)
summary(FlowerTime_City)


FlowerTime<-glmmTMB(FlowerTime~ParentGrowingConditions +F2_Rep+ City +(1|Genotype),dispformula = ~ City+ ParentGrowingConditions+GrowingConditions, family=Gamma(link="log"),
                    data=GCvsGHData, REML = FALSE)
summary(FlowerTime)

anova(FlowerTime, FlowerTime_City)

ranef(FlowerTime_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(FlowerTime, plot=TRUE) 

#Double checking levenes test
library(car)
leveneTest(FlowerTime ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(FlowerTime ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(FlowerTime ~ GrowingConditions, data = GCvsGHData)


# Height at flowering -----------------------------------------------------
#Flowering height log transformed
names(GCvsGHData)
#Might need to be transformed

Height_Flower_City<-glmmTMB(Height_Flower~ParentGrowingConditions +F2_Rep+City +GrowingConditions +  (1|Genotype), dispformula = ~ ParentGrowingConditions, family=gaussian(),
                            data=GCvsGHData, REML = FALSE)
summary(Height_Flower_City)
#AIC =

Height_Flower<-glmmTMB(Height_Flower~ParentGrowingConditions +F2_Rep+City + (1|Genotype),dispformula = ~ ParentGrowingConditions, family=gaussian(),
                       data=GCvsGHData, REML = FALSE)
summary(Height_Flower)
#AIC

anova(Height_Flower, Height_Flower_City, REML = FALSE)
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(Height_Flower_City, plot=TRUE)

#Double checking levenes test
library(car)
leveneTest(Height_Flower~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(Height_Flower ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(Height_Flower ~ GrowingConditions, data = GCvsGHData)

# Height at harvest -------------------------------------------------------
#Height at harvest squareroot transformed
install.packages("glmmTMB")
library(glmmTMB)

Height_Harvest_City<-glmmTMB(Tsqrt_HH~ParentGrowingConditions +F2_Rep+City +GrowingConditions +  (1|Genotype), dispformula = ~ GrowingConditions, family=Gamma(link="log"),
                             data=GCvsGHData, REML = FALSE)
summary(Height_Harvest_City)


Height_Harvest<-glmmTMB(Tsqrt_HH~ParentGrowingConditions +F2_Rep+City + (1|Genotype),dispformula = ~ GrowingConditions, family=Gamma(link="log"),
                        data=GCvsGHData, REML = FALSE)
summary(Height_Harvest)

anova(Height_Harvest, Height_Harvest_City, REML = FALSE)
install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(Height_Harvest_City, plot=TRUE) 

#Drviates from normality- need to transform!

#Double checking levenes test
library(car)
leveneTest(Tsqrt_HH ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(Tsqrt_HH ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(Tsqrt_HH ~ GrowingConditions, data = GCvsGHData)

# Bushiness score ---------------------------------------------------------
MidwestBushyScore_City <- glmmTMB(BushyScore ~ ParentGrowingConditions+F2_Rep+City +GrowingConditions +  (1 | Genotype), dispformula = ~ GrowingConditions, family=gaussian(), data = GCvsGHData, REML = FALSE)
summary(MidwestBushyScore_City)
AIC(MidwestBushyScore_City)


MidwestBushyScore <- glmmTMB(BushyScore ~ ParentGrowingConditions+F2_Rep+City + (1 | Genotype), dispformula = ~ GrowingConditions,family=gaussian(), data = GCvsGHData, REML = FALSE)
summary(MidwestBushyScore)


anova(MidwestBushyScore, MidwestBushyScore_City, REML = FALSE)

ranef(MidwestBushyScore_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(MidwestBushyScore_City, plot=TRUE) 


#Double checking levenes test
library(car)
leveneTest(BushyScore ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(BushyScore ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(BushyScore ~ GrowingConditions, data = GCvsGHData)

# Fecundity ---------------------------------------------------------------

#Can't do this or interpret it as had significaninteraction but curious about AIC

Fecundity_City<-glmmTMB(Fecundity~ParentGrowingConditions +F2_Rep+ City +GrowingConditions +(1|Genotype),dispformula = ~ GrowingConditions, family=gaussian(),
                        data=GCvsGHData, REML = FALSE)
summary(Fecundity_City)


Fecundity<-glmmTMB(Fecundity~ParentGrowingConditions +F2_Rep+ City + (1|Genotype),dispformula = ~ GrowingConditions, family=gaussian(),
                   data=GCvsGHData, REML = FALSE)
summary(Fecundity)



anova(Fecundity, Fecundity_City, REML = FALSE)

#p_value <- pchisq(6.3, df = 1, lower.tail = FALSE)
#p_value

#p.adjust(0.0121,method="BH")

ranef(Fecundity_City) #Checks random effects to ensure model is appropriate
#install.packages("DHARMa")
library(DHARMa)
#library(palmerpenguins)

simulateResiduals(Fecundity_City, plot=TRUE) #Checks residuals and fit diagnostics
#Fit is much better now but KS test is significant! 

#Double checking levenes test
library(car)
leveneTest(Fecundity ~ City, data = GCvsGHData)
#Not sig so no variation between cities in rosette diameter
#Is significant when we include NY data!Here NY data not included
leveneTest(Fecundity ~ ParentGrowingConditions, data = GCvsGHData)
leveneTest(Fecundity ~ GrowingConditions, data = GCvsGHData)



# Plots of the GxE effect for supp materials ------------------------------



