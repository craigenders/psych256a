# PRELIMINARIES: LOADING PACKAGES ----

# rblimp sends each model to Blimp and returns the results to R
library(rblimp)

# IMPORTING DATA ----

# store the web address of the raw data file
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/clinicaltrial.csv"

# read the file at that address into a data frame named clinicaltrial
clinicaltrial <- read.csv(filepath)

# REPEATED MEASURES ANALYSIS ----

# estimate the mean at each week
model1 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',
  nominal = 'week',
  latent = 'person = b0c',
  model = '
    level2:                                               # model block label
    b0c ~ intercept;                                      # level-2 model: random intercept
    level1:                                               # model block label
    severity ~ intercept@b0c week;                        # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model1)

# LINEAR GROWTH MODEL ----

# linear growth model with random intercepts and slopes
model2 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',
  latent = 'person = b0c b1c',
  transform = 'time = week - 2',
  model = '
    level2:                                               # model block label
    b0c ~ intercept;                                      # level-2 model: random intercept
    b1c ~ intercept;                                      # level-2 model: random slope
    b0c ~~ b1c;                                           # random effect correlation
    level1:                                               # model block label
    severity ~ intercept@b0c time@b1c;                    # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model2)

# GROUP-BY-TIME REPEATED MEASURES ANALYSIS ----

# estimate the mean at each week for each drug condition
model3 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',
  ordinal = 'drug',
  nominal = 'week',
  latent = 'person = b0c',
  model = '
    level2:                                               # model block label
    b0c ~ intercept drug;                                 # level-2 model: random intercept
    level1:                                               # model block label
    severity ~ intercept@b0c week week*drug;              # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model3)

# LINEAR GROWTH MODEL WITH A TIME-INVARIANT PREDICTOR ----

# drug condition predicts the random intercepts and slopes
model4 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',
  ordinal = 'drug',
  latent = 'person = b0c b1c',
  transform = 'time = week - 2',
  model = '
    level2:                                               # model block label
    b0c ~ intercept drug;                                 # level-2 model: random intercept
    b1c ~ intercept drug;                                 # level-2 model: random slope
    b0c ~~ b1c;                                           # random effect correlation
    level1:                                               # model block label
    severity ~ intercept@b0c time@b1c;                    # level-1 model',
  simple = 'time | drug',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model4)

# plot group-specific trajectories
simple_plot(severity ~ time | drug, model4)

# QUADRATIC GROWTH MODELS ----

# quadratic growth model with a fixed curvature term
model5 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',
  latent = 'person = b0c b1c',
  transform = 'time = week - 2',
  model = '
    level2:                                               # model block label
    b0c ~ intercept;                                      # level-2 model: random intercept
    b1c ~ intercept;                                      # level-2 model: random slope
    b0c ~~ b1c;                                           # random effect correlation
    level1:                                               # model block label
    severity ~ intercept@b0c time@b1c time^2;             # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model5)

# quadratic growth model with drug condition as a predictor
model6 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',
  ordinal = 'drug',
  latent = 'person = b0c b1c',
  transform = 'time = week - 2',
  model = '
    level2:                                               # model block label
    b0c ~ intercept drug;                                 # level-2 model: random intercept
    b1c ~ intercept drug;                                 # level-2 model: random slope
    b0c ~~ b1c;                                           # random effect correlation
    level1:                                               # model block label
    severity ~ intercept@b0c time@b1c time^2 time^2*drug;  # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model6)

# PIECEWISE GROWTH MODELS ----

# piecewise growth model with a random slope for the second phase
model7 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',
  latent = 'person = b0c b2c',
  transform = '
    time = week - 2;                                      # center time at week 2
    phase1 = ifelse(time < 0, time, 0);                   # time before week 2
    phase2 = ifelse(time < 0, 0, time);                   # time after week 2',
  model = '
    level2:                                               # model block label
    b0c ~ intercept;                                      # level-2 model: random intercept
    b2c ~ intercept;                                      # level-2 model: random slope
    b0c ~~ b2c;                                           # random effect correlation
    level1:                                               # model block label
    severity ~ intercept@b0c phase1 phase2@b2c;           # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model7)

# piecewise growth model with drug condition as a predictor
model8 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',
  ordinal = 'drug',
  latent = 'person = b0c b2c',
  transform = '
    time = week - 2;                                      # center time at week 2
    phase1 = ifelse(time < 0, time, 0);                   # time before week 2
    phase2 = ifelse(time < 0, 0, time);                   # time after week 2',
  model = '
    level2:                                               # model block label
    b0c ~ intercept drug;                                 # level-2 model: random intercept
    b2c ~ intercept drug;                                 # level-2 model: random slope
    b0c ~~ b2c;                                           # random effect correlation
    level1:                                               # model block label
    severity ~ intercept@b0c phase1 phase2@b2c phase1*drug;  # level-1 model',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model8)
