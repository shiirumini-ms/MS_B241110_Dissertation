# Date: 23/12/26 
# Author: Mako Shibata (s2471259@ed.ac.uk)
# Aim: Visualise results into figures 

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
    theme(axis.text.x=element_text(size=15, angle=0, vjust=1, hjust=1, color="black"), 
          axis.text.y=element_text(size=15, color="black"), 
          axis.title.x=element_text(size=17, face="plain", color="black"), 
          axis.title.y=element_text(size=17, face="plain", color="black"), 
          panel.grid.major.x=element_blank(), 
          panel.grid.minor.x=element_blank(), 
          panel.grid.minor.y=element_blank(), 
          panel.grid.major.y=element_blank(), 
          plot.margin=unit(c(0.5, 0.5, 0.5, 0.5), units= , "cm"), 
          plot.title = element_text(size=20, vjust=1, hjust=0.5), 
          legend.text = element_text(size=12, face="italic", color="black"), 
          legend.title = element_blank(), 
          legend.position=c(0.9,0.9))
}

# Load data ---- 
data_path <- "10_CLEAN/summary_init.csv"
data <- read.csv(data_path)

# Total MAOM ---- 
## get the model ---- 
# centerise pH 
vars <- c("pH")

for (v in vars) {
  data[[paste0(v, "_c")]] <- data[[v]] - mean(data[[v]], na.rm = TRUE)
}
# model 
MAOCtotal.log <- lmer(logMAOC ~ distance_trunk + species + pH_c + soil_type + (1 | tree_ID),
                      data = data)

model      <- MAOCtotal.log
model_data <- data   # must be the data frame used to FIT the model (e.g. dat2)

# keep only the rows the model used
plot_data <- model_data[rownames(model.frame(model)), ]
#============================================================#
# Repeatable Unit Starts - Distance only ----
#============================================================#
## get estimates (mean + confins) ----
emm_log <- emmeans(MAOCtotal.log, ~ distance_trunk,
                   lmer.df = "kenward-roger")
emm_log <- update(emm_log, tran = "log")    # natural log, i.e. log()
emm <- as.data.frame(summary(emm_log, type = "response"))

# N first, then B, with new labels
relabel <- function(x) factor(x, levels = c("N", "B"), labels = c("0.5", "7.0"))
plot_data$distance_trunk <- relabel(plot_data$distance_trunk)
emm_plot <- emm
emm_plot$distance_trunk <- relabel(emm_plot$distance_trunk)

## get model fit stats ----
r2_vals  <- r2(model)
rmse_val <- sqrt(mean((plot_data$MAOC_MgC_ha - exp(fitted(model)))^2))  # assumes log() of the model

## label ----
r2m  <- sprintf("%.2f", r2_vals$R2_marginal)
r2c  <- sprintf("%.2f", r2_vals$R2_conditional)
rmse <- sprintf("%.2f", rmse_val)

stats_label <- bquote(
  "Marginal" ~ R^2 == .(r2m) * "," ~~
    "Conditional" ~ R^2 == .(r2c) * "," ~~
    "RMSE" == .(rmse) ~ "Mg C" ~ ha^{-1}
)

## plot ---- 
p <- ggplot() + 
  geom_col(data=emm_plot, 
           aes(distance_trunk, response, fill=distance_trunk), 
           width=0.6, alpha=0.6, colour="black") +
  geom_jitter(data=plot_data, aes(distance_trunk, MAOC_MgC_ha), 
              width=0.1, height=0.1, alpha=0.5) + 
  geom_errorbar(data=emm_plot, 
                aes(distance_trunk, ymin=lower.CL, ymax=upper.CL), 
                width=0.15, linewidth=0.7) + 
  scale_fill_fish_d(option = "Antennarius_multiocellatus") +
  labs(x = "Distance from trunk (m)", 
       y = bquote("Total MAOC (Mg C" ~ ha^-1*")")) + 
  theme.LPI() + 
  theme(legend.position = "none", 
        panel.border = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.6))
p
dev.off()
#============================================================#
# Repeatable Unit Ends - Distance only ----
#============================================================#

#============================================================#
# Repeatable Unit Starts - Distance + species ----
#============================================================#
## get estimates (mean + confins) ----
emm_log <- emmeans(MAOCtotal.log, ~ distance_trunk + species,
                   lmer.df = "kenward-roger")
emm_log <- update(emm_log, tran = "log")    # natural log, i.e. log()
emm <- as.data.frame(summary(emm_log, type = "response"))

# N first, then B, with new labels
relabel <- function(x) factor(x, levels = c("N", "B"), labels = c("0.5", "7.0"))
plot_data$distance_trunk <- relabel(plot_data$distance_trunk)
emm_plot <- emm
emm_plot$distance_trunk <- relabel(emm_plot$distance_trunk)

## get model fit stats ----
r2_vals  <- r2(model)
rmse_val <- sqrt(mean((plot_data$MAOC_MgC_ha - exp(fitted(model)))^2))  # assumes log() of the model

## label ----
r2m  <- sprintf("%.2f", r2_vals$R2_marginal)
r2c  <- sprintf("%.2f", r2_vals$R2_conditional)
rmse <- sprintf("%.2f", rmse_val)

stats_label <- bquote(
  "Marginal" ~ R^2 == .(r2m) * "," ~~
    "Conditional" ~ R^2 == .(r2c) * "," ~~
    "RMSE" == .(rmse) ~ "Mg C" ~ ha^{-1}
)

## plot ---- 
dodge <- 0.7

p1 <- ggplot() +
  geom_col(data = emm_plot, # add bar of estimates 
           aes(distance_trunk, response, fill = species),
           position = position_dodge(width = dodge),
           width = 0.6, alpha = 0.6, colour = "black") +
  geom_point(data = plot_data, # add point of observational speies
             aes(distance_trunk, MAOC_MgC_ha, group = species),
             position = position_jitterdodge(jitter.width = 0.15,
                                             jitter.height = 0,
                                             dodge.width = dodge),
             alpha = 0.5) +
  geom_errorbar(data = emm_plot, # add error bar with confins 
                aes(distance_trunk, ymin = lower.CL, ymax = upper.CL,
                    group = species),
                position = position_dodge(width = dodge),
                width = 0.15, linewidth = 0.7) +
  scale_fill_fish_d(option = "Antennarius_multiocellatus", # colour scheme 
                    begin = 0.2, end = 0.8) +
  labs(x = "Distance from trunk (m)",
       y = bquote("Total MAOC (Mg C" ~ ha^-1 * ")"),
       fill = "Species") +
  theme.LPI() +
  theme(legend.position = "top",
        panel.border = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.6))

p1
png(filename="02_FIGURE/totalMAOM_distance_species.png", res=220, width=1500, height=1000)
p1
dev.off()
#============================================================#
# Repeatable Unit Ends 
#============================================================#
# create barplot for average estimate; confidence intervals with T shaped bars
# change N and B order (N first)
# change N to 0.5 m from trunk, change B to 7.0 m from trunk
# y-axis as (Distance from trunk (m))
# use the colour palette 
# R2, RMSE, n=x per each sample 







