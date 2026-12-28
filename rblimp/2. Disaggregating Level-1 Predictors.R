# LOAD PACKAGES ----

# packages
library(rblimp)

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"
diary <- read.csv(filepath)

# INTRACLASS CORRELATIONS ----

# empty model for the outcome and the predictor (shortcut specification)
model1 <- rblimp(
  data = diary,
  clusterid = 'person',
  model = '{ posaff sleep } ~ intercept',
  seed = 90291,
  burn = 10000,
  iter = 10000)

# print output
output(model1)

# WITHIN-CLUSTER PREDICTOR ----

# within-person sleep as a predictor
model2 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0j',
  center = 'groupmean = sleep',
  model = '
    level2:                                               # model block label
    b0j ~ intercept;                                      # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0j sleep;                         # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000)

# print output
output(model2)

# WITHIN-CLUSTER AND BETWEEN-CLUSTER PREDICTORS ----

# disaggregated model with within-person and between-person sleep
model3 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0j',
  center = '
    groupmean = sleep;                                    # center at latent group means
    grandmean = sleep.mean;                               # center at grand means',
  model = '
    level2:                                               # model block label
    b0j ~ intercept sleep.mean;                           # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0j sleep;                         # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000)

# print output
output(model3)

# RAW LEVEL-1 PREDICTOR (SMUSHED MODEL) ----

# raw sleep scores as a predictor, centered at the grand mean
model4 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0j',
  center = 'grandmean = sleep',
  model = '
    level2:                                               # model block label
    b0j ~ intercept;                                      # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0j sleep;                         # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000)

# print output
output(model4)
