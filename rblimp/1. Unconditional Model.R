# LOAD PACKAGES ----

# packages
library(rblimp)
library(ggplot2)

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv"
diary <- read.csv(filepath)

# PLOT WITHIN-CLUSTER DATA ----

# randomly select 10 level-2 units (persons) and drop days with a missing score
set.seed(90291)
ids <- sample(unique(diary$person), 10)
plotdata <- subset(diary, person %in% ids & !is.na(posaff))

# level-1 scores by day, with one color per person
ggplot(plotdata, aes(x = day, y = posaff, color = factor(person))) +
  geom_line() +
  geom_point()

# UNCONDITIONAL MODEL ----

# empty model with a random intercept to estimate the icc
model1 <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0j',
  model = '
    level2:                                               # model block label
    b0j ~ intercept;                                      # level-2 model: random intercept
    level1:                                               # model block label
    posaff ~ intercept@b0j;                               # level-1 model',
  parameters = '
    icc = b0j.totalvar / (b0j.totalvar + posaff.totalvar);  # intraclass correlation',
  seed = 90291,
  burn = 10000,
  iter = 10000)

# print output
output(model1)

# SHORTCUT SPECIFICATION FOR ICC ----

# empty model with an automatic random intercept (shortcut specification)
model2 <- rblimp(
  data = diary,
  clusterid = 'person',
  model = 'posaff ~ intercept',
  seed = 90291,
  burn = 10000,
  iter = 10000)

# print output
output(model2)
