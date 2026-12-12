# PRELIMINARIES: LOADING PACKAGES ----

# rblimp sends each model to Blimp and returns the results to R
library(rblimp)

# IMPORTING DATA ----

# store the web address of the raw data file
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/worksat.csv"

# read the file at that address into a data frame named worksat
worksat <- read.csv(filepath)

# INTRACLASS CORRELATIONS ----

# empty model for the outcome and the level-1 predictor, with one random intercept per variable
model1 <- rblimp(
  data = worksat,
  clusterid = 'team',
  latent = 'team = b0c_empower b0c_lmx',
  model = '
    level2:                                               # model block label
    intercept -> b0c_empower b0c_lmx;                     # grand means
    b0c_empower ~~ b0c_lmx;                               # random intercept correlations
    level1:                                               # model block label
    empower ~ intercept@b0c_empower;                      # level-1 model
    lmx ~ intercept@b0c_lmx;                              # level-1 model
    empower ~~ lmx;                                       # within-cluster correlations',
  parameters = '
    icc_empower = b0c_empower.totalvar / (b0c_empower.totalvar + empower.totalvar);
    icc_lmx = b0c_lmx.totalvar / (b0c_lmx.totalvar + lmx.totalvar);',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model1)

# RANDOM INTERCEPT MODEL ----

# random intercept model
model2 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  latent = 'team = b0c',
  center = '
    groupmean = lmx;                                      # center at latent group means
    grandmean = lmx.mean climate;                         # center at grand means',
  model = '
    level2:                                               # model block label
    b0c ~ intercept lmx.mean climate;                     # level-2 model: random intercept
    level1:                                               # model block label
    empower ~ intercept@b0c lmx male;                     # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model2)

# RANDOM SLOPE MODELS ----

# random slope for lmx
model3 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  latent = 'team = b0c b1c',
  center = '
    groupmean = lmx;                                      # center at latent group means
    grandmean = lmx.mean climate;                         # center at grand means',
  model = '
    level2:                                               # model block label
    b0c ~ intercept lmx.mean climate;                     # level-2 model: random intercept
    b1c ~ intercept;                                      # level-2 model: random slope
    b0c ~~ b1c;                                           # random effect correlation
    level1:                                               # model block label
    empower ~ intercept@b0c lmx@b1c male;                 # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model3)

# plot distributions of the random effects and level-1 residuals
distribution_plots(model3)

# plot residual diagnostics
diagnostic_plots(model3)

# random slope for sex
model4 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  latent = 'team = b0c b2c',
  center = '
    groupmean = lmx;                                      # center at latent group means
    grandmean = lmx.mean climate;                         # center at grand means',
  model = '
    level2:                                               # model block label
    b0c ~ intercept lmx.mean climate;                     # level-2 model: random intercept
    b2c ~ intercept;                                      # level-2 model: random slope
    b0c ~~ b2c;                                           # random effect correlation
    level1:                                               # model block label
    empower ~ intercept@b0c lmx male@b2c;                 # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model4)
