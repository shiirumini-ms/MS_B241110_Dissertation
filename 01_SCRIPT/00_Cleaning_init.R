'atop("Marginal" ~ R^2 == "%.2f", "Conditional" ~ R^2 == "%.2f", "RMSE" == "%.2f" ~ "Mg C" ~ ha^{-1})',
# 16/12/26 
# Mako Shibata (s2471259@ed.ac.uk)
# Aim: clean and pre-check data formats for model construction 
#.     model selection 

# Set WD ====
setwd("/Users/Owner/Library/CloudStorage/OneDrive-UniversityofEdinburgh/#01_Dissertation/data/MS_B241110_Dissertation")

# Load Library ====
library(dplyr)
library(tidyr)
library(readxl)
# install.packages('tidyverse')

# Load Data ===== 
# define paths ... change accordingly
raw_path        <- "11_FIELD/raw_long.xlsx"
understory_path <- "11_FIELD/understory_category.xlsx"
fractions_path  <- "12_LAB/fractionation/fractions.xlsx"
ohorizon_path   <- "12_LAB/CN/OhorizonCN.xlsx"
plantcn_path    <- "12_LAB/CN/plantCN.xlsx"
moisture_path   <- "12_LAB/moisture_pH_bulkdensity/soilmoisutre_bulkdensity_msdis.xlsx"
ph_path         <- "12_LAB/moisture_pH_bulkdensity/soilpH.xlsx"

# read
raw           <- read_excel(raw_path)
understory    <- read_excel(understory_path, sheet = 2)
fractions     <- read_excel(fractions_path, sheet = 1)
ohorizon      <- read_excel(ohorizon_path)
plantcn       <- read_excel(plantcn_path)
moisture      <- read_excel(moisture_path, sheet = 2)
pH            <- read_excel(ph_path, sheet = 2)
moisture_base <- read_excel(moisture_path, sheet = 1)

# Calculate Variables ====
# Get MAOC g/g and POC g/g 
# fractions <- fractions %>% 
#   mutate(MAOM_g/g = MAOM_C_perc*0.01*MAOM_g/weight_bulk_g, 
#          POM_g/g = POM_C_perc*0.01*POM_g/weight_bulk_g)
# already calculated in excel, kept for a record. 

# Get bulk density and soil moisture 
### gravimetric soil moisture 
# moisture <- moisture %>% 
#   mutate(sm_perc = ((wet_notray_g - dry_notray_g)/dry_notray_g)*100) 
# already calculated in excel, kept for a record. 

### bulk density 
moisture <- moisture %>% 
  mutate(bd_gcm3 = dry_notray_g/volume_cm3) %>% 
  select(-bd_cm3)

# Get total MAOM 
fractions <- fractions %>% 
  left_join(
    moisture %>% select(tree_ID, distance_trunk, bd_gcm3), 
    by = c("tree_ID", "distance_trunk")
  )

fractions <- fractions %>% 
  mutate(MAOC_MgC_ha = `MAOC_g/g`*bd_gcm3*10*100) 

# Get total POM 
fractions <- fractions %>% 
  mutate(POC_MgC_ha = `POC_g/g`*bd_gcm3*10*100)

# Get MAOM:POM
fractions <- fractions %>% 
  mutate(MAOCtoPOC = MAOC_MgC_ha/POC_MgC_ha)

# Get O-horizon depth _cm 
cols <- c("O_horizon_depth_cm_1", "O_horizon_depth_cm_2", "O_horizon_depth_cm_3")
raw$O_depth_cm <- round(rowMeans(raw[cols], na.rm = TRUE), 1)

# Clean for consistency 0.5/7 m to N/B 
raw <- raw %>% 
  mutate(distance_trunk = case_when(
    distance_from_trunk_m == 0.5 ~ "N", 
    distance_from_trunk_m == 7.0 ~ "B"
  ), 
  distance_trunk = factor(distance_trunk, levels = c("B", "N")))

understory <- understory %>% 
  mutate(distance_trunk = case_when(
    distance_from_trunk_m == 0.5 ~ "N", 
    distance_from_trunk_m == 7.0 ~ "B"
  ), 
  distance_trunk = factor(distance_trunk, levels = c("B", "N")))

# Get pH 
cols2 <- c("pH_1", "pH_2", "pH_3")
pH$pH <- round(rowMeans(pH[cols2], na.rm = TRUE), 2)
pH <- pH %>% 
  rename(tree_ID = tree_id)

# Changing column names for consistency 
plantcn <- plantcn %>% 
  rename(tree_ID = treeID) 
plantcn <- plantcn %>% 
  rename(plantCN = `C/N`)
ohorizon <- ohorizon %>% 
  rename(tree_ID = treeID)
ohorizon <- ohorizon %>% 
  rename(O_CN = CN)

# Factorise distance from trunk 
pH$distance_trunk <- factor(pH$distance_trunk)
moisture$distance_trunk <- factor(moisture$distance_trunk)
fractions$distance_trunk <- factor(fractions$distance_trunk)
plantcn$distance_trunk <- factor(plantcn$distance_trunk)
ohorizon$distance_trunk <- factor(ohorizon$distance_trunk)

# Sum up all data 
keys <- c("tree_ID", "distance_trunk")

summary_df <- raw %>%
  select(tree_ID, distance_trunk, species, O_depth_cm, soil_type) %>%
  left_join(moisture %>% select(tree_ID, distance_trunk, sm_perc, bd_gcm3), by = keys) %>%
  left_join(pH %>% select(tree_ID, distance_trunk, pH), by = keys) %>%
  left_join(understory %>% select(tree_ID, distance_trunk, groundcover_type, erica_presence), by = keys) %>%
  left_join(fractions %>% select(tree_ID, distance_trunk, MAOC_MgC_ha, POC_MgC_ha, MAOCtoPOC), by = keys) %>%
  left_join(plantcn %>% select(tree_ID, distance_trunk, leaf, plantCN), by = keys) %>%
  left_join(ohorizon %>% select(tree_ID, distance_trunk, O_CN), by = keys)  

# Model selection ----
hist(summary_df$MAOC_MgC_ha, breaks=20) # total MAOM
# close to normal distribution 
shapiro.test(summary_df$MAOC_MgC_ha)
# p-value = 0.16, W = 0.96
# normal distribution 

min(summary_df$MAOC_MgC_ha) 
# minimum is 0.27 MgC ha-1 
max(summary_df$MAOC_MgC_ha) 
# max is 2.34 MgC ha-1 

# minimum can be 0, continuous 
# Gaussian mixed effects model

hist(summary_df$MAOCtoPOC, breaks=15) # MAOC:POC
# positive skew, continuous, >0 data. 
# Gamma mixed effects model: variance grows with m2 
shapiro.test(summary_df$MAOCtoPOC)
# W = 0.94843, p-value = 0.03464
max(summary_df$MAOCtoPOC)
# max 1.72
min(summary_df$MAOCtoPOC)
# min 0.10 

# Checking co-variates' distribution and formation ----
# POC_MgC_ha 
hist(summary_df$POC_MgC_ha, breaks=15) # POC 
shapiro.test(summary_df$POC_MgC_ha)
# W = 0.78843, p-value = 7.186e-07 
# zero-skewed 
max(summary_df$POC_MgC_ha)

# Whether the relationship between the response variable is linear for co-variates
# Pairwise linear test 
vars <- c("MAOC_MgC_ha", "POC_MgC_ha", "MAOCtoPOC", "pH", "sm_perc",
          "bd_gcm3", "O_depth_cm", "plantCN", "O_CN")

panel_lm <- function(x, y, ...) {
  points(x, y, ...)
  abline(lm(y ~ x), col = "red")
}

panel_cor <- function(x, y, ...) {
  op <- par(usr = c(0, 1, 0, 1)); on.exit(par(op))
  ct <- cor.test(x, y)   # uses complete pairs only
  text(0.5, 0.5, sprintf("r = %.2f\np = %.3f", ct$estimate, ct$p.value), cex = 1.1)
}

jpeg("02_FIGURE/pairwise-comparison_priori.jpg",
     width = 2400, height = 2400, res = 200)
pairs(summary_df[, vars], lower.panel = panel_lm, upper.panel = panel_cor)
dev.off()

### Findings #####
# higher pH, lower MAOC and MAOC:POC.
# POC and MAOC seems to have a positive relation. 
### Findings end #####

# Leaf CN vs. MAOC_MgC_ha; MAOCtoPOC; POC_MgC_ha 
library(ggplot2)
library(ggpubr)
make_plot <- function(yvar, ylab) {
  ggplot(summary_df, aes(x = plantCN, y = .data[[yvar]], colour = leaf)) +
    geom_point(size = 2.5, alpha = 0.8, na.rm = TRUE) +
    labs(x = "Leaf C/N", y = ylab, colour = "Leaf type") +
    theme_classic()
}
p1 <- make_plot("MAOC_MgC_ha", expression("MAOC stock (Mg C ha"^-1*")"))
p2 <- make_plot("MAOCtoPOC", "MAOC:POC")
p3 <- make_plot("POC_MgC_ha", expression("POC stock (Mg C ha"^-1*")"))
fig <- ggarrange(p1, p2, p3, ncol = 3,
                 common.legend = TRUE, legend = "bottom",
                 labels = c("A", "B", "C"))
fig
### Findings #####
# Calluna has higher C/N. 
### Findings end ######

# O-horizon CN vs total MAOC, MAOCtoPOC, and POC 
make_plot <- function(yvar, ylab) {
  ggplot(summary_df, aes(x = O_CN, y = .data[[yvar]], colour = species)) +
    geom_point(size = 2.5, alpha = 0.8, na.rm = TRUE) +
    labs(x = "O-CN", y = ylab, colour = "species") +
    theme_classic()
}
p1 <- make_plot("MAOC_MgC_ha", expression("MAOC stock (Mg C ha"^-1*")"))
p2 <- make_plot("MAOCtoPOC", "MAOC:POC")
p3 <- make_plot("POC_MgC_ha", expression("POC stock (Mg C ha"^-1*")"))
fig2 <- ggarrange(p1, p2, p3, ncol = 3,
                 common.legend = TRUE, legend = "bottom",
                 labels = c("A", "B", "C"))
fig2
### Findings #####
# Higher O-CN, higher total MAOC in both species.
# For birch, higher O-CN means lower POC. 
# For rowan, higher O-CN means higher POC. 
# MAOC:POC persistence might be to do with the POC priming power. 
### Findings end ######

### Testing relations with log-MAOC, log-MAOC/POC, and log-POC. 
summary_df$logMAOC <- log(summary_df$MAOC_MgC_ha)
summary_df$logMAOCtoPOC <- log(summary_df$MAOCtoPOC)
summary_df$logPOC <- log(summary_df$POC_MgC_ha)
vars <- c("logMAOC", "logPOC", "logMAOCtoPOC", "pH", "sm_perc",
          "bd_gcm3", "O_depth_cm", "plantCN", "O_CN")
pairs(summary_df[, vars])
# so much less deviation. 
# use log-transform. 
dev.off()
# save the summary 
write.csv(summary_df, "10_CLEAN/summary_init.csv")
