# LOAD PACKAGES ----

# packages
library(rblimp)

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"
diary <- read.csv(filepath)

# AR(1) MODEL ----

# ar(1) model with a random autoregressive (carryover) slope
model1 <- rblimp(
  data = diary,
  clusterid = 'person',
  timeid = 'day',
  latent = 'person = b0c b1c',
  model = '
    level2:                                               # model block label
    b0c ~ intercept;                                      # level-2 model: person mean
    b1c ~ intercept;                                      # level-2 model: carryover slope
    b0c ~~ b1c;                                           # random effect correlation
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0c;                        # center lagged affect at the person mean
    posaff ~ intercept@b0c lag_posaff@b1c;                # level-1 model',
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

# VAR(1) MODEL ----

# var(1) model with random autoregressive and cross-lagged slopes
model2 <- rblimp(
  data = diary,
  clusterid = 'person',
  timeid = 'day',
  latent = 'person = b0c b1c b2c a0c a1c a2c',
  model = '
    level2:                                               # model block label
    intercept -> b0c b1c b2c a0c a1c a2c;                 # latent means
    b0c b1c b2c a0c a1c a2c ~~
      b0c b1c b2c a0c a1c a2c;                            # random effect correlations
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0c;                        # center lagged affect at the person mean
    lag_pain = pain.lag - a0c;                            # center lagged pain at the person mean
    posaff ~ intercept@b0c lag_posaff@b1c lag_pain@b2c;   # level-1 model: affect
    pain ~ intercept@a0c lag_pain@a1c lag_posaff@a2c;     # level-1 model: pain
    posaff ~~ pain;                                       # level-1 residual correlation',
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

# VAR(1) MODEL WITH HETEROGENEOUS WITHIN-PERSON VARIATION ----

# var(1) model with person-specific residual variances
model3 <- rblimp(
  data = diary,
  clusterid = 'person',
  timeid = 'day',
  latent = 'person = b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain',
  model = '
    level2:                                               # model block label
    intercept -> b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain;  # latent means
    b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain ~~
      b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain;    # random effect correlations
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0c;                        # center lagged affect at the person mean
    lag_pain = pain.lag - a0c;                            # center lagged pain at the person mean
    posaff ~ intercept@b0c lag_posaff@b1c lag_pain@b2c;   # level-1 model: affect
    var(posaff) ~ intercept@lnvar_posaff;                 # person-specific residual variance
    pain ~ intercept@a0c lag_pain@a1c lag_posaff@a2c;     # level-1 model: pain
    var(pain) ~ intercept@lnvar_pain;                     # person-specific residual variance
    posaff ~~ pain;                                       # level-1 residual correlation',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# print output
output(model3)

# PLOTS FOR MODEL 3 ----

# residual distributions, standardized residual index plots, within-cluster spread
subset(distribution_plots(model3), "residual")
subset(diagnostic_plots(model3), "index|cluster_variance")

# MODERATED VAR(1) MODEL WITH HETEROGENEOUS WITHIN-PERSON VARIATION ----

# stress moderates the autoregressive slopes
model4 <- rblimp(
  data = diary,
  clusterid = 'person',
  timeid = 'day',
  latent = 'person = b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain',
  center = 'grandmean = stress',
  model = '
    level2:                                               # model block label
    intercept -> b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain;  # latent means
    b1c ~ stress;                                         # stress predicts affect carryover
    a1c ~ stress;                                         # stress predicts pain carryover
    b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain ~~
      b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain;    # random effect correlations
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0c;                        # center lagged affect at the person mean
    lag_pain = pain.lag - a0c;                            # center lagged pain at the person mean
    posaff ~ intercept@b0c lag_posaff@b1c lag_pain@b2c;   # level-1 model: affect
    var(posaff) ~ intercept@lnvar_posaff;                 # person-specific residual variance
    pain ~ intercept@a0c lag_pain@a1c lag_posaff@a2c;     # level-1 model: pain
    var(pain) ~ intercept@lnvar_pain;                     # person-specific residual variance
    posaff ~~ pain;                                       # level-1 residual correlation',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# print output
output(model4)

# PLOTS FOR MODEL 4 ----

# residual distributions, standardized residual index plots, within-cluster spread
subset(distribution_plots(model4), "residual")
subset(diagnostic_plots(model4), "index|cluster_variance")

# VAR(1) MODEL WITH A PREDICTOR OF WITHIN-PERSON VARIATION ----

# stress predicts the person-specific residual variances
model5 <- rblimp(
  data = diary,
  clusterid = 'person',
  timeid = 'day',
  latent = 'person = b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain',
  center = 'grandmean = stress',
  model = '
    level2:                                               # model block label
    intercept -> b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain;  # latent means
    lnvar_posaff ~ stress;                                # stress predicts affect variability
    lnvar_pain ~ stress;                                  # stress predicts pain variability
    b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain ~~
      b0c b1c b2c lnvar_posaff a0c a1c a2c lnvar_pain;    # random effect correlations
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0c;                        # center lagged affect at the person mean
    lag_pain = pain.lag - a0c;                            # center lagged pain at the person mean
    posaff ~ intercept@b0c lag_posaff@b1c lag_pain@b2c;   # level-1 model: affect
    var(posaff) ~ intercept@lnvar_posaff;                 # person-specific residual variance
    pain ~ intercept@a0c lag_pain@a1c lag_posaff@a2c;     # level-1 model: pain
    var(pain) ~ intercept@lnvar_pain;                     # person-specific residual variance
    posaff ~~ pain;                                       # level-1 residual correlation',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# print output
output(model5)

# PLOTS FOR MODEL 5 ----

# residual distributions, standardized residual index plots, within-cluster spread
subset(distribution_plots(model5), "residual")
subset(diagnostic_plots(model5), "index|cluster_variance")
