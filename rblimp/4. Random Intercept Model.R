# LOAD PACKAGES ----

# packages and r-square function
library(rblimp)
source('https://raw.githubusercontent.com/craigenders/psych256a/main/rights-sterba/rsquare_mlm.R')

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"
diary <- read.csv(filepath)

# INTRACLASS CORRELATIONS ----

# empty model for each level-1 variable (shortcut specification)
model1 <- rblimp(
  data = diary,
  clusterid = 'person',
  model = '{ posaff sleep pain } ~ intercept',
  seed = 90291,
  burn = 10000,
  iter = 10000)

# print output
output(model1)

# WITHIN-CLUSTER PREDICTORS ----

# random intercept model with level-1 predictors centered at latent group means
model2 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0j',
  center = 'groupmean = sleep pain',
  model = '
    level2:                                               # model block label
    b0j ~ intercept;                                      # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0j sleep pain;                    # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000)

# print output
output(model2)

# WITHIN-CLUSTER AND BETWEEN-CLUSTER PREDICTORS ----

# add the latent group means and the level-2 predictors to the random intercept equation
model3 <- rblimp(
  data = diary,
  clusterid = 'person',
  ordinal = 'female',
  latent = 'person = b0j',
  center = '
    groupmean = sleep pain;                               # center at latent group means
    grandmean = sleep.mean pain.mean stress;              # center at grand means',
  model = '
    level2:                                               # model block label
    b0j ~ intercept sleep.mean pain.mean female stress;   # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0j sleep pain;                    # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output, r-square decomposition
output(model3)
rsquare_mlm(model3, 'posaff')

# CHECKING ASSUMPTIONS FOR MODEL 3 ----

# distribution and diagnostic plots
distribution_plots(model3)
diagnostic_plots(model3)

# HETEROGENEOUS VARIATION MODEL ----

# hev option gives each person a separate level-1 residual variance
model4 <- rblimp(
  data = diary,
  clusterid = 'person',
  ordinal = 'female',
  latent = 'person = b0j',
  center = '
    groupmean = sleep pain;                               # center at latent group means
    grandmean = sleep.mean pain.mean stress;              # center at grand means',
  model = '
    level2:                                               # model block label
    b0j ~ intercept sleep.mean pain.mean female stress;   # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0j sleep pain;                    # level-1 model',
  options = 'hev',
  seed = 90291,
  burn = 10000,
  iter = 10000)

# print output
output(model4)
