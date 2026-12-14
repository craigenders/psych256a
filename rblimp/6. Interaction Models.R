# LOAD PACKAGES ----

# packages and r-square function
library(rblimp)
source('https://raw.githubusercontent.com/craigenders/psych256a/main/rights-sterba/rsquare_mlm.R')

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/worksat.csv"
worksat <- read.csv(filepath)

# RANDOM SLOPE MODEL ----

# random slope for lmx
model1 <- rblimp(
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

# print output, r-square decomposition
output(model1)
rsquare_mlm(model1, 'empower')

# PLOTS FOR MODEL 1 ----

# distribution and diagnostic plots
distribution_plots(model1)
diagnostic_plots(model1)

# CROSS-LEVEL AND BETWEEN-LEVEL INTERACTIONS ----

# climate moderates the within-team and between-team effects of lmx
model2 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  latent = 'team = b0c b1c',
  center = '
    groupmean = lmx;                                      # center at latent group means
    grandmean = lmx.mean climate;                         # center at grand means',
  model = '
    level2:                                               # model block label
    b0c ~ intercept lmx.mean climate lmx.mean*climate;    # level-2 model: random intercept
    b1c ~ intercept climate;                              # level-2 model: random slope
    b0c ~~ b1c;                                           # random effect correlation
    level1:                                               # model block label
    empower ~ intercept@b0c lmx@b1c male;                 # level-1 model',
  simple = 'lmx | climate',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output, r-square decomposition
output(model2)
rsquare_mlm(model2, 'empower')

# PLOTS FOR MODEL 2 ----

# distribution and diagnostic plots
distribution_plots(model2)
diagnostic_plots(model2)

# plot simple slopes
simple_plot(empower ~ lmx | climate, model2)
