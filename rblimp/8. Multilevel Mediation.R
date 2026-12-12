# LOAD PACKAGES ----

# packages
library(rblimp)

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/worksat.csv"
worksat <- read.csv(filepath)

# 1-1-1 MODEL: WITHIN-CLUSTER MEDIATION ----

# random slope model with mediation at level 1
model1 <- rblimp(
  data = worksat,
  clusterid = 'team',
  latent = 'team = a0c a1c b0c b1c b2c',
  center = 'groupmean = lmx',
  model = '
    level2:                                               # model block label
    intercept -> a0c a1c@a1_mean b0c b1c@b1_mean b2c;     # latent means
    a0c b0c b2c a1c b1c ~~ a0c b0c b2c;                   # random effect correlations
    a1c ~~ b1c@a1b1_cor;                                  # random slope correlation
    level1:                                               # model block label
    empower ~ intercept@a0c lmx@a1c;                      # level-1 model: mediator
    jobsat ~ intercept@b0c (empower - a0c)@b1c lmx@b2c;   # level-1 model: outcome',
  parameters = '
    a1b1_cov = a1b1_cor * sqrt(a1c.totalvar * b1c.totalvar);  # random slope covariance
    indirect_w = a1_mean * b1_mean + a1b1_cov;            # within-cluster indirect effect',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# print output
output(model1)

# PLOTS FOR MODEL 1 ----

# residual distributions, standardized residual index plots, within-cluster spread
subset(distribution_plots(model1), "residual")
subset(diagnostic_plots(model1), "index|cluster_variance")

# plot the posterior distribution of the indirect effect
posterior_plot(model1, 'indirect_w')

# 1-1-1 MODEL: WITHIN-CLUSTER AND BETWEEN-CLUSTER MEDIATION ----

# random slope model with mediation at both levels
model2 <- rblimp(
  data = worksat,
  clusterid = 'team',
  latent = 'team = a0c a1c b0c b1c b2c',
  center = '
    groupmean = lmx;                                      # center at latent group means
    grandmean = lmx.mean;                                 # center at grand means',
  model = '
    level2:                                               # model block label
    intercept -> a0c a1c@a1_mean b0c b1c@b1_mean b2c;     # latent means
    a0c ~ lmx.mean@a2;                                    # level-2 model: mediator
    b0c ~ a0c@b3 lmx.mean;                                # level-2 model: outcome
    a1c ~~ b1c@a1b1_cor;                                  # random slope correlation
    level1:                                               # model block label
    empower ~ intercept@a0c lmx@a1c;                      # level-1 model: mediator
    jobsat ~ intercept@b0c (empower - a0c)@b1c lmx@b2c;   # level-1 model: outcome',
  parameters = '
    a1b1_cov = a1b1_cor * sqrt(a1c.totalvar * b1c.totalvar);  # random slope covariance
    indirect_w = a1_mean * b1_mean + a1b1_cov;            # within-cluster indirect effect
    indirect_b = a2 * b3;                                 # between-cluster indirect effect',
  seed = 90291,
  burn = 25000,
  iter = 25000,
  nimps = 20)

# print output
output(model2)

# PLOTS FOR MODEL 2 ----

# residual distributions, standardized residual index plots, within-cluster spread
subset(distribution_plots(model2), "residual")
subset(diagnostic_plots(model2), "index|cluster_variance")

# plot the posterior distribution of the indirect effect
posterior_plot(model2, 'indirect_w')
posterior_plot(model2, 'indirect_b')
