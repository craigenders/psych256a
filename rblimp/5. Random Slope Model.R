# LOAD PACKAGES ----

# packages and r-square function
library(rblimp)
source('https://raw.githubusercontent.com/craigenders/psych256a/main/rights-sterba/rsquare_mlm.R')

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/worksat.csv"
worksat <- read.csv(filepath)

# INTRACLASS CORRELATIONS ----

# empty model for the outcome and the level-1 predictors (shortcut specification)
model1 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  model = '{ empower lmx male } ~ intercept',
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

# RANDOM INTERCEPT MODEL ----

# random intercept model (starting point for the random slope models)
model2 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  latent = 'team = b0j',
  center = '
    groupmean = lmx;                                      # center at latent group means
    grandmean = lmx.mean climate;                         # center at grand means',
  model = '
    level2:                                               # model block label
    b0j ~ intercept lmx.mean climate;                     # level-2 model: random intercept
    level1:                                               # model block label
    empower ~ intercept@b0j lmx male;                     # level-1 model',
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

# RANDOM SLOPE FOR LMX ----

# random slope for lmx, with team slopes at the 16th, 50th, and 84th percentiles of the slope distribution
model3 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  latent = 'team = b0j b1j',
  center = '
    groupmean = lmx;                                      # center at latent group means
    grandmean = lmx.mean climate;                         # center at grand means',
  model = '
    level2:                                               # model block label
    b0j ~ intercept lmx.mean climate;                     # level-2 model: random intercept
    b1j ~ intercept;                                      # level-2 model: random slope
    b0j ~~ b1j;                                           # random effect correlation
    level1:                                               # model block label
    empower ~ intercept@b0j lmx@b1j male;                 # level-1 model',
  simple = 'lmx | b1j@quantile',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output, r-square decomposition
output(model3)
rsquare_mlm(model3, 'empower')

# PLOTS FOR MODEL 3 ----

# team regression lines at the quartiles of the slope distribution
simple_plot(empower ~ lmx | b1j, model3)

# distribution and diagnostic plots
distribution_plots(model3)
diagnostic_plots(model3)

# RANDOM SLOPES FOR LMX AND MALE ----

# second random slope, for male
model4 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  latent = 'team = b0j b1j b2j',
  center = '
    groupmean = lmx;                                      # center at latent group means
    grandmean = lmx.mean climate;                         # center at grand means',
  model = '
    level2:                                               # model block label
    b0j ~ intercept lmx.mean climate;                     # level-2 model: random intercept
    b1j ~ intercept;                                      # level-2 model: random slope for lmx
    b2j ~ intercept;                                      # level-2 model: random slope for male
    b0j b1j b2j ~~ b0j b1j b2j;                           # random effect correlations
    level1:                                               # model block label
    empower ~ intercept@b0j lmx@b1j male@b2j;             # level-1 model',
  simple = c(
    'lmx | b1j@quantile',
    'male | b2j@quantile'),
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output, r-square decomposition
output(model4)
rsquare_mlm(model4, 'empower')

# PLOTS FOR MODEL 4 ----

# team regression lines at the 16th, 50th, and 84th percentiles of each slope distribution
simple_plot(empower ~ lmx | b1j, model4)
simple_plot(empower ~ male | b2j, model4)

# distribution and diagnostic plots
distribution_plots(model4)
diagnostic_plots(model4)
