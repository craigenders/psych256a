# LOAD PACKAGES ----

# packages
library(rblimp)
library(lme4)

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"
diary <- read.csv(filepath)

# FIML AND REML WITH ARITHMETIC GROUP MEANS ----

# person means of sleep, within-person deviations, grand mean centered person means
diary$sleep.meanc <- ave(diary$sleep, diary$person, FUN = function(x) mean(x, na.rm = TRUE))
diary$sleep.w <- diary$sleep - diary$sleep.meanc
diary$sleep.meanc.cgm <- diary$sleep.meanc - mean(diary$sleep, na.rm = TRUE)

# fiml and reml estimation with arithmetic group means
fiml <- lmer(posaff ~ sleep.w + sleep.meanc.cgm + (1 | person), data = diary, REML = FALSE)
summary(fiml)
reml <- lmer(posaff ~ sleep.w + sleep.meanc.cgm + (1 | person), data = diary, REML = TRUE)
summary(reml)

# MCMC ESTIMATION WITH LATENT GROUP MEANS ----

# disaggregated model with within-person and between-person sleep
model1 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0c',
  center = '
    groupmean = sleep;                                    # center at latent group means
    grandmean = sleep.mean;                               # center at grand means',
  model = '
    level2:                                               # model block label
    b0c ~ intercept sleep.mean;                           # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0c sleep;                         # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model1)

# PLOTS FOR MODEL 1 ----

# residual distributions, standardized residual index plots, within-cluster spread
subset(distribution_plots(model1), "residual")
subset(diagnostic_plots(model1), "index|cluster_variance")

# trace plots of the first 1000 iterations
trace_plot(model1) + ggplot2::xlim(0, 1000)

# HETEROGENEOUS VARIATION MODEL ----

# hev option gives each person a separate level-1 residual variance
model2 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0c',
  center = '
    groupmean = sleep;                                    # center at latent group means
    grandmean = sleep.mean;                               # center at grand means',
  model = '
    level2:                                               # model block label
    b0c ~ intercept sleep.mean;                           # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0c sleep;                         # level-1 model',
  options = 'hev',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model2)

# PLOTS FOR MODEL 2 ----

# residual distributions, standardized residual index plots, within-cluster spread
subset(distribution_plots(model2), "residual")
subset(diagnostic_plots(model2), "index|cluster_variance")
