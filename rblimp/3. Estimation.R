# PRELIMINARIES: LOADING PACKAGES ----

# rblimp sends each model to Blimp and returns the results to R
library(rblimp)

# lme4 provides lmer() for fiml and reml estimation
library(lme4)

# IMPORTING DATA ----

# store the web address of the raw data file
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"

# read the file at that address into a data frame named diary
diary <- read.csv(filepath)

# FIML AND REML WITH ARITHMETIC GROUP MEANS ----

# person means of sleep quality, ignoring days with missing sleep scores
diary$sleep.meanc <- ave(diary$sleep, diary$person, FUN = function(x) mean(x, na.rm = TRUE))

# within-person deviations from the person means
diary$sleep.w <- diary$sleep - diary$sleep.meanc

# center the person means at the grand mean
diary$sleep.meanc.cgm <- diary$sleep.meanc - mean(diary$sleep, na.rm = TRUE)

# fiml estimation with arithmetic (manifest) group means
fiml <- lmer(posaff ~ sleep.w + sleep.meanc.cgm + (1 | person), data = diary, REML = FALSE)
summary(fiml)

# reml estimation with arithmetic (manifest) group means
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

# trace plots of the first 1000 iterations
trace_plot(model1) + ggplot2::xlim(0, 1000)

# plot distributions of the random effects and level-1 residuals
distribution_plots(model1)

# plot residual diagnostics
diagnostic_plots(model1)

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
