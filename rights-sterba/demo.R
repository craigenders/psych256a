# LOAD PACKAGES AND FUNCTION ----

# packages and blimp location (regular build)
library(rblimp)

# rights and sterba r-square function
source('https://raw.githubusercontent.com/craigenders/psych256a/main/rights-sterba/rsquare_mlm.R')

# READ DATA ----

# read data from github
filepath <- 'https://raw.githubusercontent.com/craigenders/psych256a/main/data/worksat.csv'
worksat <- read.csv(filepath)

# RANDOM SLOPE MODEL ----

# random slope for lmx
model <- rblimp(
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
output(model)

# ANALYZE IMPUTATIONS ----

# rights and sterba variance decomposition for the level-1 outcome
rsquare_mlm(model, 'empower')

# distributions of the imputed variables and random effects
distribution_plots(model)
diagnostic_plots(model)
