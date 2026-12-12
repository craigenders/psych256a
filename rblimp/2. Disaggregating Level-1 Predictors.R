# LOAD PACKAGES ----

# packages
library(rblimp)

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"
diary <- read.csv(filepath)

# INTRACLASS CORRELATIONS ----

# empty model for the outcome and the predictor, with one random intercept per variable
model1 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0c_posaff b0c_sleep',
  model = '
    level2:                                               # model block label
    intercept -> b0c_posaff b0c_sleep;                    # grand means
    b0c_posaff ~~ b0c_sleep;                              # random intercept correlations
    level1:                                               # model block label
    posaff ~ intercept@b0c_posaff;                        # level-1 model
    sleep ~ intercept@b0c_sleep;                          # level-1 model
    posaff ~~ sleep;                                      # within-cluster correlations',
  parameters = '
    icc_posaff = b0c_posaff.totalvar / (b0c_posaff.totalvar + posaff.totalvar);
    icc_sleep = b0c_sleep.totalvar / (b0c_sleep.totalvar + sleep.totalvar);',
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

# WITHIN-CLUSTER PREDICTOR ----

# within-person sleep as a predictor
model2 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0c',
  center = 'groupmean = sleep',
  model = '
    level2:                                               # model block label
    b0c ~ intercept;                                      # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0c sleep;                         # level-1 model',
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

# BETWEEN-CLUSTER PREDICTOR ----

# between-person sleep (latent group mean) as a predictor
model3 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0c',
  center = 'grandmean = sleep.mean',
  model = '
    level2:                                               # model block label
    b0c ~ intercept sleep.mean;                           # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0c;                               # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model3)

# PLOTS FOR MODEL 3 ----

# residual distributions, standardized residual index plots, within-cluster spread
subset(distribution_plots(model3), "residual")
subset(diagnostic_plots(model3), "index|cluster_variance")

# WITHIN-CLUSTER AND BETWEEN-CLUSTER PREDICTORS ----

# disaggregated model with within-person and between-person sleep
model4 <- rblimp(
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
output(model4)

# PLOTS FOR MODEL 4 ----

# residual distributions, standardized residual index plots, within-cluster spread
subset(distribution_plots(model4), "residual")
subset(diagnostic_plots(model4), "index|cluster_variance")
