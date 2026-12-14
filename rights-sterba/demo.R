# LOAD PACKAGES AND FUNCTION ----

# packages, blimp location (regular build), working directory (the rights-sterba folder)
library(rblimp)
set_blimp('/applications/blimp/blimp')
fdir::set()

# load rsquare_mlm() inside rblimp's namespace so it can use the package's internal helpers
rsq_env <- new.env(parent = asNamespace('rblimp'))
sys.source('rsquare_mlm.R', envir = rsq_env)
rsquare_mlm <- rsq_env$rsquare_mlm
registerS3method('print', 'blimp_rsquare', rsq_env$print.blimp_rsquare)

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

# R-SQUARE DECOMPOSITION ----

# rights and sterba variance decomposition for the level-1 outcome
rsquare_mlm(model, 'empower')

# DISTRIBUTION AND DIAGNOSTIC PLOTS ----

# distributions of the imputed variables and random effects
dplots <- distribution_plots(model)
dplots
names(dplots)

# residual diagnostic plots
rplots <- diagnostic_plots(model)
rplots
names(rplots)
