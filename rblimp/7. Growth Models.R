#------------------------------------------------------------------------------#
# LOAD R PACKAGES ----
#------------------------------------------------------------------------------#

# load packages
library(ggplot2)
library(rblimp)

#------------------------------------------------------------------------------#
# READ DATA ----
#------------------------------------------------------------------------------#

# github url for raw data
filepath <- 'https://raw.githubusercontent.com/craigenders/psych256a/main/data/clinicaltrial.csv'

# create data frame from github data
clinicaltrial <- read.csv(filepath, stringsAsFactors = T)

# plotting functions
source('https://raw.githubusercontent.com/blimp-stats/blimp-book/main/misc/functions.R')

#------------------------------------------------------------------------------#
# REPEATED MEASURES ANALYSIS ----
#------------------------------------------------------------------------------#

# repeated measures model
model1 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person', 
  nominal = 'week',
  model = 'severity ~ intercept week | intercept',  
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model1)

# plot means by time
bivariate_plot(severity.predicted ~ week, 
               model = model1, 
               discrete_x = 'week',
               points = F)

#------------------------------------------------------------------------------#
# LINEAR GROWTH MODEL ----
#------------------------------------------------------------------------------#

# linear growth model
model2 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',  
  transform = 'time = week - 2',
  model = 'severity ~ intercept time | intercept time',  
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model2)

# plot growth curve and individual trajectories
bivariate_plot(severity.predicted ~ week, 
               model = model2, 
               lines = T, 
               points = F)

# plot standardized residuals by time
bivariate_plot(severity.residual ~ week, 
               model = model2, 
               discrete_x = 'week')

#------------------------------------------------------------------------------#
# GROUP-BY-TIME REPEATED MEASURES ANALYSIS ----
#------------------------------------------------------------------------------#

# repeated measures model
model3 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',  
  nominal = 'week',
  ordinal = 'drug',
  model = 'severity ~ intercept week drug week*drug | intercept',   
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model3)

# plot means by time
bivariate_plot(severity.predicted ~ week | drug, 
               model = model3, 
               discrete_x = 'week',
               points = F)

#------------------------------------------------------------------------------#
# LINEAR GROWTH MODEL W TIME-INVARIANT PREDICTOR ----
#------------------------------------------------------------------------------#

# linear growth model
model4 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',
  ordinal = 'drug',
  transform = 'time = week - 2',
  model = 'severity ~ intercept time drug time*drug | intercept time',  
  simple = 'time | drug',
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model4)

# plot group-specific trajectories
simple_plot(severity ~ time | drug, model = model4)

# plot growth curve and individual trajectories
bivariate_plot(severity.predicted ~ week | drug, 
               model = model4, 
               lines = T, 
               points = F)

# plot standardized residuals by time
bivariate_plot(severity.residual ~ week, 
               model = model2, 
               discrete_x = 'week')

#------------------------------------------------------------------------------#
# QUADRATIC GROWTH MODELS ----
#------------------------------------------------------------------------------#

# quadratic growth model
model5 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',  
  transform = 'time = week - 2',
  model = 'severity ~ intercept time time^2 | intercept time',  
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model5)

# plot growth curve and individual trajectories
bivariate_plot(severity.predicted ~ week, 
               model = model5, 
               lines = T, 
               points = F)

# quadratic growth model with predictor
model6 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',  
  ordinal = 'drug',
  transform = 'time = week - 2',
  model = 'severity ~ intercept time time^2 drug drug*time drug*time^2 | intercept time',  
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model6)

# plot growth curve and individual trajectories
bivariate_plot(severity.predicted ~ week | drug, 
               model = model6, 
               lines = T, 
               points = F)

#------------------------------------------------------------------------------#
# PIECEWISE GROWTH MODELS ----
#------------------------------------------------------------------------------#

# piecewise growth model
model7 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person',  
  transform = '
    time = week - 2;
    phase1 = ifelse(time < 0, time, 0);
    phase2 = ifelse(time < 0, 0, time)',
  model = 'severity ~ intercept phase1 phase2 | intercept phase2',  
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model7)

# plot growth curve and individual trajectories
bivariate_plot(severity.predicted ~ week, 
               model = model7, 
               discrete_x = 'week',
               lines = T, 
               points = F)

# piecewise growth model with predictor
model8 <- rblimp(
  data = clinicaltrial,
  clusterid = 'person', 
  ordinal = 'drug',
  transform = '
    time = week - 2;
    phase1 = ifelse(time < 0, time, 0);
    phase2 = ifelse(time < 0, 0, time)',
  model = 'severity ~ intercept phase1 phase2 drug phase1*drug phase2*drug | intercept phase2',  
  seed = 90291,
  burn = 10000,
  iter = 10000,
  nimps = 20)

# print output
output(model8)

# plot growth curve and individual trajectories
bivariate_plot(severity.predicted ~ week | drug, 
               model = model8, 
               discrete_x = 'week',
               lines = T, 
               points = F)



