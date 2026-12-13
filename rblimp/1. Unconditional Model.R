# LOAD PACKAGES ----

# packages
library(rblimp)

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"
diary <- read.csv(filepath)

# UNCONDITIONAL MODEL ----

# empty model with a random intercept to estimate the icc
model1 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0c',
  model = '
    level2:                                               # model block label
    b0c ~ intercept;                                      # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0c;                               # level-1 model',
  parameters = '
    icc = b0c.totalvar / (b0c.totalvar + posaff.totalvar);  # intraclass correlation',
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
