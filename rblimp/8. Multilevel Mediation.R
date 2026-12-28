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
  latent = 'team = a0j a1j b0j b1j b2j',
  center = 'groupmean = lmx',
  model = '
    level2:                                               # model block label
    intercept -> a0j a1j@a1_mean b0j b1j@b1_mean b2j;     # latent means
    a0j b0j b2j a1j b1j ~~ a0j b0j b2j;                   # random effect correlations
    a1j ~~ b1j@a1b1_cor;                                  # random slope correlation
    level1:                                               # model block label
    empower ~ intercept@a0j lmx@a1j;                      # level-1 model: mediator
    jobsat ~ intercept@b0j (empower - a0j)@b1j lmx@b2j;   # level-1 model: outcome',
  parameters = '
    a1b1_cov = a1b1_cor * sqrt(a1j.totalvar * b1j.totalvar);  # random slope covariance
    indirect_w = a1_mean * b1_mean + a1b1_cov;            # within-cluster indirect effect',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# print output
output(model1)

# PLOTS FOR MODEL 1 ----

# distribution and diagnostic plots
distribution_plots(model1)
diagnostic_plots(model1)

# plot the posterior distribution of the indirect effect
posterior_plot(model1, 'indirect_w')

# 1-1-1 MODEL: WITHIN-CLUSTER AND BETWEEN-CLUSTER MEDIATION ----

# random slope model with mediation at both levels
model2 <- rblimp(
  data = worksat,
  clusterid = 'team',
  latent = 'team = a0j a1j b0j b1j b2j',
  center = '
    groupmean = lmx;                                      # center at latent group means
    grandmean = lmx.mean;                                 # center at grand means',
  model = '
    level2:                                               # model block label
    intercept -> a0j a1j@a1_mean b0j b1j@b1_mean b2j;     # latent means
    a0j ~ lmx.mean@a2;                                    # level-2 model: mediator
    b0j ~ a0j@b3 lmx.mean;                                # level-2 model: outcome
    a1j ~~ b1j@a1b1_cor;                                  # random slope correlation
    level1:                                               # model block label
    empower ~ intercept@a0j lmx@a1j;                      # level-1 model: mediator
    jobsat ~ intercept@b0j (empower - a0j)@b1j lmx@b2j;   # level-1 model: outcome',
  parameters = '
    a1b1_cov = a1b1_cor * sqrt(a1j.totalvar * b1j.totalvar);  # random slope covariance
    indirect_w = a1_mean * b1_mean + a1b1_cov;            # within-cluster indirect effect
    indirect_b = a2 * b3;                                 # between-cluster indirect effect',
  seed = 90291,
  burn = 25000,
  iter = 25000,
  nimps = 20)

# print output
output(model2)

# PLOTS FOR MODEL 2 ----

# distribution and diagnostic plots
distribution_plots(model2)
diagnostic_plots(model2)

# plot the posterior distribution of the indirect effect
posterior_plot(model2, 'indirect_w')
posterior_plot(model2, 'indirect_b')
