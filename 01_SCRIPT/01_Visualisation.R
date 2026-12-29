# Date: 23/12/26 
# Author: Mako Shibata (s2471259@ed.ac.uk)
# Aim: Visualise results into figures 

# Set wd ----
setwd("/Users/Owner/Library/CloudStorage/OneDrive-UniversityofEdinburgh/#01_Dissertation/data/MS_B241110_Dissertation")

# Load library ----
# tidying 
library(dplyr)
library(tibble)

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

# Total MAOM ---- 
# Bar graph, observation + standard errors 

# Bar graph, estimates + standard errors 

# Bar graph, estimates + confidence intervals 

# Bar graph, estimates + confidence intervals + obs points at the back 

