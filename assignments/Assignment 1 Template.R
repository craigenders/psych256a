# PSYCH 256A ASSIGNMENT 1. UNCONDITIONAL MODEL ----

# LOAD PACKAGES ----

# packages
library(rblimp)
library(ggplot2)

# READ DATA ----

# read data from github
filepath <- "https://raw.githubusercontent.com/craigenders/psych256a/main/data/worksat.csv"
worksat <- read.csv(filepath)

# PLOT WITHIN-CLUSTER DATA ----

# randomly select 10 level-2 units (teams)
set.seed(90291)
ids <- sample(unique(worksat$team), 10)
plotdata <- subset(worksat, team %in% ids)

# level-1 scores by team, with one color per team
ggplot(plotdata, aes(x = factor(team), y = empower, color = factor(team))) +
  geom_point()

# QUESTION 4: FIT THE UNCONDITIONAL MODEL ----

# TYPE YOUR CODE HERE
