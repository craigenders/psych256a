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
  latent = 'person = b0j b1j',
  model = '
    level2:                                               # model block label
    b0j ~ intercept;                                      # level-2 model: person mean
    b1j ~ intercept;                                      # level-2 model: carryover slope
    b0j ~~ b1j;                                           # random effect correlation
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0j;                        # center lagged affect at the person mean
    posaff ~ intercept@b0j lag_posaff@b1j;                # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model1)

# PLOTS FOR MODEL 1 ----

# distribution and diagnostic plots
distribution_plots(model1)
diagnostic_plots(model1)

# VAR(1) MODEL ----

# var(1) model with random autoregressive and cross-lagged slopes
model2 <- rblimp(
  data = diary,
  clusterid = 'person',
  timeid = 'day',
  latent = 'person = b0j b1j b2j a0j a1j a2j',
  model = '
    level2:                                               # model block label
    intercept -> b0j b1j b2j a0j a1j a2j;                 # latent means
    b0j b1j b2j a0j a1j a2j ~~
      b0j b1j b2j a0j a1j a2j;                            # random effect correlations
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0j;                        # center lagged affect at the person mean
    lag_pain = pain.lag - a0j;                            # center lagged pain at the person mean
    posaff ~ intercept@b0j lag_posaff@b1j lag_pain@b2j;   # level-1 model: affect
    pain ~ intercept@a0j lag_pain@a1j lag_posaff@a2j;     # level-1 model: pain
    posaff ~~ pain;                                       # level-1 residual correlation',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model2)

# PLOTS FOR MODEL 2 ----

# distribution and diagnostic plots
distribution_plots(model2)
diagnostic_plots(model2)

# VAR(1) MODEL WITH HETEROGENEOUS WITHIN-PERSON VARIATION ----

# var(1) model with person-specific residual variances
model3 <- rblimp(
  data = diary,
  clusterid = 'person',
  timeid = 'day',
  latent = 'person = b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain',
  model = '
    level2:                                               # model block label
    intercept -> b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain;  # latent means
    b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain ~~
      b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain;    # random effect correlations
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0j;                        # center lagged affect at the person mean
    lag_pain = pain.lag - a0j;                            # center lagged pain at the person mean
    posaff ~ intercept@b0j lag_posaff@b1j lag_pain@b2j;   # level-1 model: affect
    var(posaff) ~ intercept@lnvar_posaff;                 # person-specific residual variance
    pain ~ intercept@a0j lag_pain@a1j lag_posaff@a2j;     # level-1 model: pain
    var(pain) ~ intercept@lnvar_pain;                     # person-specific residual variance
    posaff ~~ pain;                                       # level-1 residual correlation',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# print output
output(model3)

# PLOTS FOR MODEL 3 ----

# distribution and diagnostic plots
distribution_plots(model3)
diagnostic_plots(model3)

# MODERATED VAR(1) MODEL WITH HETEROGENEOUS WITHIN-PERSON VARIATION ----

# stress moderates the autoregressive slopes
model4 <- rblimp(
  data = diary,
  clusterid = 'person',
  timeid = 'day',
  latent = 'person = b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain',
  center = 'grandmean = stress',
  model = '
    level2:                                               # model block label
    intercept -> b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain;  # latent means
    b1j ~ stress;                                         # stress predicts affect carryover
    a1j ~ stress;                                         # stress predicts pain carryover
    b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain ~~
      b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain;    # random effect correlations
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0j;                        # center lagged affect at the person mean
    lag_pain = pain.lag - a0j;                            # center lagged pain at the person mean
    posaff ~ intercept@b0j lag_posaff@b1j lag_pain@b2j;   # level-1 model: affect
    var(posaff) ~ intercept@lnvar_posaff;                 # person-specific residual variance
    pain ~ intercept@a0j lag_pain@a1j lag_posaff@a2j;     # level-1 model: pain
    var(pain) ~ intercept@lnvar_pain;                     # person-specific residual variance
    posaff ~~ pain;                                       # level-1 residual correlation',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# print output
output(model4)

# PLOTS FOR MODEL 4 ----

# distribution and diagnostic plots
distribution_plots(model4)
diagnostic_plots(model4)

# VAR(1) MODEL WITH A PREDICTOR OF WITHIN-PERSON VARIATION ----

# stress predicts the person-specific residual variances
model5 <- rblimp(
  data = diary,
  clusterid = 'person',
  timeid = 'day',
  latent = 'person = b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain',
  center = 'grandmean = stress',
  model = '
    level2:                                               # model block label
    intercept -> b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain;  # latent means
    lnvar_posaff ~ stress;                                # stress predicts affect variability
    lnvar_pain ~ stress;                                  # stress predicts pain variability
    b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain ~~
      b0j b1j b2j lnvar_posaff a0j a1j a2j lnvar_pain;    # random effect correlations
    level1:                                               # model block label
    lag_posaff = posaff.lag - b0j;                        # center lagged affect at the person mean
    lag_pain = pain.lag - a0j;                            # center lagged pain at the person mean
    posaff ~ intercept@b0j lag_posaff@b1j lag_pain@b2j;   # level-1 model: affect
    var(posaff) ~ intercept@lnvar_posaff;                 # person-specific residual variance
    pain ~ intercept@a0j lag_pain@a1j lag_posaff@a2j;     # level-1 model: pain
    var(pain) ~ intercept@lnvar_pain;                     # person-specific residual variance
    posaff ~~ pain;                                       # level-1 residual correlation',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# print output
output(model5)

# PLOTS FOR MODEL 5 ----

# distribution and diagnostic plots
distribution_plots(model5)
diagnostic_plots(model5)
