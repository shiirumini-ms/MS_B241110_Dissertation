# Date: 23/12/26 
# Author: Mako Shibata (s2471259@ed.ac.uk)
# Aim: Select the best fit models 

# Set wd ----
setwd("/Users/Owner/Library/CloudStorage/OneDrive-UniversityofEdinburgh/#01_Dissertation/data/MS_B241110_Dissertation")

# Load library ----
# tidying 
library(dplyr)

# model fitting 
library(lme4)               # lmer(), glmer()
library(lmerTest)           # p-values for lmer()
library(glmmTMB)            # Gamma, Tweedie, hurdle models
library(splines)            # non-linear terms
# library(StatisticalModels)  # GLMER helpers, e.g. R2GLMER()

# diagnostics and performance
library(DHARMa)             # simulated residual checks
library(performance)        # check_model(), check_collinearity()
library(MuMIn)              # AICc(), r.squaredGLMM()

# model results and predictions 
library(broom)              # tidy model output
library(broom.mixed)        # tidy() for mixed models
library(ggeffects)          # predicted values
library(emmeans)            # group means and comparisons
library(stargazer)          # formatted regression tables

# plot styling and layout 
library(ggpubr)             # publication-style plots
library(ggthemes)           # extra themes
library(gridExtra)          # arrange multiple plots
 
# Define visualisation function ----
theme.LPI <- function(){
  theme_bw()+
    theme(axis.text.x=element_text(size=12, angle=0, vjust=0.5, hjust=0.5, 
                                   color = "black"), 
          axis.text.y=element_text(size=12, color = "black"), 
          axis.title.x=element_text(size=14, face="plain"), 
          axis.title.y=element_text(size=14, face="plain"), 
          panel.grid.major.x=element_blank(), 
          panel.grid.minor.x=element_blank(), 
          panel.grid.minor.y=element_blank(), 
          panel.grid.major.y=element_blank(), 
          plot.margin=unit(c(0.5, 0.5, 0.5, 0.5), units= , "cm"), 
          plot.title = element_text(size=20, vjust=1, hjust=1), 
          legend.text = element_text(size=12, face="italic"), 
          legend.title = element_text(size=12), 
          legend.position= "right")
}

# Load data 
data_path <- "10_CLEAN/summary_init.csv"
data <- read.csv(data_path)

# factorise categorical data 
cols <- c("distance_trunk", "species", "soil_type",
          "groundcover_type", "erica_presence", "leaf")

data <- data %>%
  mutate(across(all_of(cols), as.factor))

# total MAOM Model ----
m1 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + O_depth_cm + soil_type + sm_perc + pH + erica_presence + (1 | tree_ID),
                 data = data) 
m2 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + (1 | tree_ID), 
           data = data)
m3 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + pH + erica_presence + soil_type + (1 | tree_ID),
           data = data) 
m4 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + pH + sm_perc + O_depth_cm + (1 | tree_ID),
           data = data) 
m3 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + pH * soil_type + erica_presence + (1 | tree_ID),
           data = data) 
m6 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + pH + soil_type + (1 | tree_ID),
                 data = data) ##### best fit 
m7 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + pH +  (1 | tree_ID),
           data = data) 
m8 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + soil_type +  (1 | tree_ID),
           data = data) 

# Posterior Checks ----
# ---- Akaieke Information Criteria (comparison) ----
AIC(m1, m2, m3, m4, m6, m7, m8) 
# m6 is the best fit. 
# AIC 59.1 
# pH is the best fit 
# ---- Collinearity ----
x <- check_collinearity(m6) # VIF 
plot(x)

## low correlation 
## variance inflation factor (VIF) <5, low collinearity. 

# ---- Assumption checks ----
plot(simulateResiduals(m6)) 
# QQplot 
# KS test, deviation n.s. : No significant deviation of residuals from the uniform distribution 
# Dispersion test (p = 0.632): There is no over/under fitting 
# Outlier test (p = 1): NO excess outliers 
# Residual vs. predicted: No significant pattern detected. 
## Residual vs. predicted: SIGNIFICANT quantile DEVIATION 

sim <- simulateResiduals(m6, n = 1000)

d6 <- model.frame(m6)
plotResiduals(sim, d6$species) # within 
plotResiduals(sim, d6$soil_type)
plotResiduals(sim, d6$pH) 


check_model(m6)
## posterior predictive check = model might be over-fitting
##  there is a group that slightly has a different mean from the original one 

## homogeneity of variance is ensured. 
## collineraity (VIF) < 5 
## normality of random effects fit along the line 
## linearity is NOT met (residuals vs. fitted)
## no influential observations 
## normality of residuals met 

# check singularity 
check_singularity(m6)
# false 

# Accuracy Assessment ---- 
# r-squared 
R2GLMER(m3)
# marginal : r2 = 17.30%
# conditional : r2 = 71.79% 

# RMSE 
pred <- predict(m3)
obs <- data$MAOC_kgC_m2
rmse <- sqrt(mean((obs - pred)^2))

# get data with confidence intervals 
# there is no significant difference bewteen total MAOM and distance from tree trunk nor species. 

# Revisiting total MAOM model WITHOUT soil_type ----
## without soil_type <- same conclusion.
data2 <- data %>% 
  filter(soil_type == "podzol") %>%
  droplevels()

## model 
m9 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + (1 | tree_ID),
           data = data2)
m10 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species + pH +  (1 | tree_ID),
           data = data2) # best fit #### final accepted model 
m11 <- lmer(MAOC_kgC_m2 ~ distance_trunk + species * pH +  (1 | tree_ID),
           data = data2) 

## Akaieke Information Criteria (model comparison)
AIC(m9, m10, m11)
#m10 is best fit. 

summary(m10) 
# no difference in total MAOM between distances and species 
# significantly related to pH 

data2$pH_c <- data2$pH - mean(data2$pH, na.rm = TRUE)
m10 <- lmer(MAOC_kgC_m2 ~ distance_trunk * species + pH_c + (1 | tree_ID),
            data = data2)
summary(m10)
hist(data2$pH)

# ---- Collinearity ----
x <- check_collinearity(m10) # VIF 
plot(x) # <5 

## low correlation 
## variance inflation factor (VIF) <5, low collinearity. 

# ---- Assumption checks ----
plot(simulateResiduals(m10)) 
# QQplot 
# KS test, deviation n.s. : No significant deviation of residuals from the uniform distribution 
# Dispersion test (p = 0.632): There is no over/under fitting 
# Outlier test (p = 1): NO excess outliers 
# Residual vs. predicted: No significant pattern detected. 
## Residual vs. predicted: no quantile deviation 


check_model(m10)
## posterior predictive check = model might be over-fitting
##  there is a group that slightly has a different mean from the original one 

## homogeneity of variance is ensured. 
## collineraity (VIF) < 5 
## normality of random effects fit along the line 
## linearity is not met (residuals vs. fitted)
## no influential observations 
## normality of residuals met 

# check singularity 
check_singularity(m10)
# false 

################## Conclusion - total MAOM begin #############
## NO significant difference between 
## total MAOM and species nor distance. 
## the relation comes more from pH. 
## investigate where the difference in pH might be coming from. 
################## Conclusion - total MAOM end #############
## MAOC/POC 
m_g <- glmer(MAOCtoPOC ~ distance_trunk * species + (1 | tree_ID),
             family = Gamma(link = "log"), data = data2) # best fit 

m_ig <- glmer(MAOCtoPOC ~ distance_trunk * species + (1 | tree_ID),
              family = inverse.gaussian(link = "log"), data = data2)

m_g1 <- glmer(MAOCtoPOC ~ distance_trunk * species + pH + (1 | tree_ID),
             family = Gamma(link = "log"), data = data2)

AIC(m_g, m_ig, m_g1)   
summary(m_g)

exp(0.34991)
# 42% increase in MAOC:POC ratio nearer to the tree. 
# More persistent? 
exp(-0.54353)
# 0.58*Birch case for Sorbus, smaller MAOC:POC fraction. 

################## Conclusion - MAOC:POC begin #############
## 42% increase in MAOC:POC ratio nearer to Birch (p = 0.031. 
## −18% in MAOM:POC ratio nearer to Rowan (p = 0.22) 
## The effect of distance on MAOC:POC depends on tree species (p = 0.015). 
################## Conclusion - MAOC:POC end #############

## Total POC 
pm1 <- lmer(POC_kgC_m2 ~ distance_trunk * species + O_depth_cm + sm_perc + pH + erica_presence + (1 | tree_ID),
           data = data2) 
pm2 <- lmer(POC_kgC_m2 ~ distance_trunk * species + (1 | tree_ID),
            data = data2) 
pm3 <- lmer(POC_kgC_m2 ~ distance_trunk * species + O_depth_cm + sm_perc + pH + (1 | tree_ID),
            data = data2) 
pm4 <- lmer(POC_kgC_m2 ~ distance_trunk * species + pH + (1 | tree_ID),
            data = data2)

AIC(pm1, pm2, pm3, pm4)


summary(pm1)
summary(pm2)
summary(pm3)
summary(pm4)

################## Conclusion - POC begin #############
## POC -0.77128 kgC m2 decrease nearer the tree. 
## pH decrease, increase in POC. (makes sense). 
## no-species specific difference. 
## the relation does not rely on other parameters, purely species-based (best-fit)
## potentially linked to lower POC under birch? more priming effects? 
################## Conclusion - POC end #############

## Consider that all of these are observed in the mineral layer. 
## potentially pH relates more to MAOM and POM ratio, 
## which might be still largely under the influence of original pH before tree is 
## established. 
## there is a significant difference in MAOC to POC ratio between species. 
## tree species do drive the direction. 
## definitely no MAOC increase in Rowan. 


