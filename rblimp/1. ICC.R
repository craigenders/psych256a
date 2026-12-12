# PRELIMINARIES: LOADING PACKAGES ----

# rblimp sends each model to Blimp and returns the results to R
library(rblimp)

# IMPORTING DATA ----

# store the web address of the raw data file
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"

# read the file at that address into a data frame named diary
diary <- read.csv(filepath)

# EMPTY MODEL ----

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

# plot distributions of the random effects and level-1 residuals
distribution_plots(model1)
