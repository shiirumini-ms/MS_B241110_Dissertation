# Date: 23/12/26 
# Author: Mako Shibata (s2471259@ed.ac.uk)
# Aim: Select the best fit models and run model statistics
# Aim2: Export results & figures


# Set wd ----
setwd("/Users/Owner/Library/CloudStorage/OneDrive-UniversityofEdinburgh/#01_Dissertation/data/MS_B241110_Dissertation")

# Load library ----
# tidying 
library(dplyr)
library(tibble)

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
library(effectsize)         # effect sizes 

# plot styling and layout 
library(ggpubr)             # publication-style plots
library(ggthemes)           # extra themes
library(gridExtra)          # arrange multiple plots
library(fishualize)         # colour palette
 
# Define function ----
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

# Load data ----
data_path <- "10_CLEAN/summary_init.csv"
data <- read.csv(data_path)

# factorise categorical data 
cols <- c("distance_trunk", "species", "soil_type",
          "groundcover_type", "erica_presence", "leaf")

data <- data %>%
  mutate(across(all_of(cols), as.factor))

# centerise pH 
vars <- c("pH")

for (v in vars) {
  data[[paste0(v, "_c")]] <- data[[v]] - mean(data[[v]], na.rm = TRUE)
}

# Total MAOM Model ----
## Hypothesis 1: Total MAOM will increase upon tree planting, regardless of species.
## Basic structure: MAOC ~ distance + species + (1 | tree_ID)
## Linear mixed effects model 
## Gaussian distribution 

m1 <- lmer(MAOC_MgC_ha ~ distance_trunk + species + O_depth_cm + soil_type + sm_perc + pH_c + erica_presence + bd_gcm3 + (1 | tree_ID),
                 data = data) 
m2 <- lmer(MAOC_MgC_ha ~ distance_trunk + species + (1 | tree_ID), 
           data = data)
m3 <- lmer(MAOC_MgC_ha ~ distance_trunk + species + pH_c + erica_presence + soil_type + (1 | tree_ID),
           data = data) # best fitted 
m4 <- lmer(MAOC_MgC_ha ~ distance_trunk + species + pH_c + sm_perc + O_depth_cm + (1 | tree_ID),
           data = data) 
m5 <- lmer(MAOC_MgC_ha ~ distance_trunk + species + pH_c * soil_type + erica_presence + (1 | tree_ID),
           data = data) 
m6 <- lmer(MAOC_MgC_ha ~ distance_trunk + species + pH_c + soil_type + (1 | tree_ID),
                 data = data) # second best fit  
m7 <- lmer(MAOC_MgC_ha ~ distance_trunk + species + pH_c +  (1 | tree_ID),
           data = data) 
m8 <- lmer(MAOC_MgC_ha ~ distance_trunk + species + soil_type +  (1 | tree_ID),
           data = data) 
m9 <- lmer(MAOC_MgC_ha ~ distance_trunk + (1 | tree_ID), data=data)

## Posterior Checks ----
### Akaieke Information Criteria (comparison) ----
AIC(m1, m2, m3, m4, m6, m7, m8, m9) 
# m3  df = 9, AIC = 243.9819 best fit

### Likelihood Ratio Test to Avoid Overfitting ----
anova(m3, test="LRT")
# pH and soil_type as most significant, non-significant erica-presence. 
# remove erica_presence, keep pH, soil type, and distance_trunk. 
mod.full <- m3 
mod.reduced <- lmer(MAOC_MgC_ha ~ distance_trunk + species + pH_c + soil_type + (1 | tree_ID),
                    data = data) 
anova(mod.reduced, mod.full, test="LRT")
# p = 0.08182, no significant difference. 
# no evidence that the full model is better. 
# alpha = 0.05 as a threshold. 

# the final model: 
MAOCtotal.final <- lmer(MAOC_MgC_ha ~ distance_trunk + species + pH_c + soil_type + (1 | tree_ID),
                  data = data)

### Collinearity ----
x <- check_collinearity(MAOCtotal.final) # VIF 
plot(x)
## VIF < 2 
## low correlation 

## Assumption checks ----
### DHARMa test ----
plot(simulateResiduals(MAOCtotal.final)) 
# QQplot 
# KS test, deviation n.s. (p =0.25) : No significant deviation of residuals from the uniform distribution 
# Dispersion test (p = 0.552): There is no over/under fitting 
# Outlier test (p = 1): NO excess outliers 
# Residual vs. predicted: No significant pattern detected. 
## Residual vs. predicted: SIGNIFICANT quantile DEVIATION 
## U-shaped curve, the right end slightly > 0.75 quantile 
sim <- simulateResiduals(MAOCtotal.final, n = 1000)

d6 <- model.frame(MAOCtotal.final)
plotResiduals(sim, d6$species) # n.s. 
plotResiduals(sim, d6$soil_type) # n.s. 
plotResiduals(sim, d6$pH) # n.s. 

# Total log-MAOM Model ----
MAOCtotal.log <- lmer(logMAOC ~ distance_trunk + species + pH_c + soil_type + (1 | tree_ID),
                        data = data)

## Assumption checks ----
### DHARMa test ----
png(filename = "02_FIGURE/totalMAOM_dharma.png", width=2400, height=1500, res = 220)
plot(simulateResiduals(MAOCtotal.log)) 
dev.off()
# residual vs. predicted - no significant problems detected
# Deviation n.s. (p = 0.35)
# Outlier n.s. (p = 0.31)
# Dispersion n.s. (p = 0.54)

### Visual check ---- 
png(filename = "02_FIGURE/totalMAOM_assumptioncheck.png", width=3000, height=2000, res=220)
check_model(MAOCtotal.log)
dev.off()
## homogeneity of variance is ensured. 
## collineraity (VIF) < 2 
## normality of random effects fit along the line 
## linearity met (residual vs. fitted)
## influential observations (treeID4, near-tree)
## normality of residuals met 
 
### Check singularity ----
check_singularity(MAOCtotal.log)
# false 

## Accuracy Assessment ---- 
### R2, AIC, BIC, RMSE, ICC, Sigma (logged) ----
perf <- as.data.frame(model_performance(MAOCtotal.log))

### RMSE (back transformed) 
pred <- exp(predict(MAOCtotal.log))  # includes random effects
obs  <- exp(model.response(model.frame(MAOCtotal.log)))

perf$RMSE_MgCha <- sqrt(mean((obs - pred)^2))

# label the log-scale values so they aren't confused with MgC/ha
names(perf)[names(perf) == "RMSE"]  <- "RMSE_log"
names(perf)[names(perf) == "Sigma"] <- "Sigma_log"

# save overall model performance 
write.csv(perf, "03_RESULT/totalMAOMlog_performance.csv", row.names = FALSE)

### Estimates & CIs ---- 
# get data with confidence intervals 
# get data with random and fixed effects 
CIs <- tidy(MAOCtotal.log, effects = "fixed", conf.int = TRUE, exponentiate =TRUE) # Wald, 95%
write.csv(CIs, "03_RESULT/totalMAOM_estimate_cis.csv", row.names = FALSE)

### Effects of Fixed Terms ----
## effect Significance F test 
p_F <- anova(MAOCtotal.log, test="Kenward Roger")

## effect size partial eta-squared test 
eta <- eta_squared(MAOCtotal.log , partial = TRUE)

## summarise into a single table 
aov_tab <- p_F %>% 
  rownames_to_column("Parameter")

final_tab <- aov_tab %>% 
  left_join(eta, by = "Parameter") %>% 
  transmute(
    Response = "Total MAOM (log)", 
    `Predictor (fixed)` = Parameter, 
    `F-value` = round(`F value`, 2), 
    `df num` = NumDF, 
    `df den` = round(DenDF, 1), 
    `p-value` = ifelse(`Pr(>F)` < 0.001, "<0.001", 
                       sprintf("%.3f", `Pr(>F)`)), 
    `partial eta2`       = round(Eta2_partial, 3),
    significance         = as.character(cut(`Pr(>F)`,
                                            breaks = c(-Inf, 0.001, 0.01, 0.05, 0.1, Inf),
                                            labels = c("***", "**", "*", ".", "n.s."),
                                            right = FALSE))
  )

write.csv(final_tab, "03_RESULT/totalMAOMlog_effectsizes.csv")

## Visualisation ----
## use the data the model was fitted to
## get confidence interval + mean in each group 
emm_log <- emmeans(MAOCtotal.log, ~ distance_trunk,
                   lmer.df = "kenward-roger")
emm_log <- update(emm_log, tran = "log")    # natural log, i.e. log()
emm <- as.data.frame(summary(emm_log, type = "response"))

ggplot() +
  geom_jitter(data = data, aes(distance_trunk, MAOC_MgC_ha),
              width = 0.1, height = 0, alpha = 0.4) +
  geom_pointrange(data = emm,
                  aes(distance_trunk, response, 
                      ymin = lower.CL, ymax = upper.CL),
                  colour = "firebrick", size = 0.8) +
  labs(x = "Distance from trunk", y = "Total MAOM") + 
  theme.LPI()
# create barplot for average estimate; confidence intervals with T shaped bars
# change N and B order (N first)
# change N to 0.5 m from trunk, change B to 7.0 m from trunk
# y-axis as (Distance from trunk (m))
# use the colour palette 
# R2, RMSE, n=x per each sample 

 

# MAOC/POC Model ----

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


