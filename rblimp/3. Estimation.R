# LOAD PACKAGES ----

# packages
library(rblimp)

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"
diary <- read.csv(filepath)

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
  iter = 10000)

# print output
output(model1)

# TRACE AND POSTERIOR PLOTS ----

# trace plots of the first 250 burn-in iterations, posterior distributions
trace_plot(model1, c(1, 2, 3, 8, 10)) + ggplot2::xlim(0, 250)
posterior_plot(model1, c(1, 2, 3, 8, 10))
