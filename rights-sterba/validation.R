# ENGINE VALIDATION FOR rsquare_mlm.R ----
#
# Fits each model twice with Blimp: the older mixed-model syntax, whose output
# reports the total-variance decomposition directly, and the latent variable
# specification that rsquare_mlm() requires. The function's Total rows should
# match Blimp's rows within Monte Carlo error.
#
# Run from the rights-sterba folder (fdir::set() sets the working directory).

# LOAD PACKAGES AND FUNCTION ----

library(rblimp)
fdir::set()

# blimp builds: the nightly build for every section except 4; the regular build
# for the hev model in section 4 (the nightly build does not currently run hev)
blimp_nightly <- '/applications/blimp/blimp-nightly'
blimp_regular <- '/applications/blimp/blimp'   # set to the regular build's path
set_blimp(blimp_nightly)

# rights and sterba r-square function
source('rsquare_mlm.R')

# blimp's proportion variance explained block for an outcome in the old syntax
pve_block <- function(model) {
  txt <- unlist(strsplit(paste(output(model), collapse = '\n'), '\n'))
  a <- grep('Proportion Variance Explained', txt)[1]
  b <- a + which(!nzchar(trimws(txt[(a + 1):length(txt)])))[1] - 1
  cat(txt[a:b], sep = '\n')
}

# the function's total-variance rows grouped as blimp groups them
rsq_rows <- function(rsq) {
  v <- attr(rsq, 'variances')
  L <- attr(rsq, 'structure')$nlevels
  fixed <- Reduce(`+`, lapply(seq_len(L), \(l) v[[paste0('fixed_pred', l)]])) + v$fixed_pred_cov
  out <- c(predictors = median(fixed / v$total))
  for (l in seq_len(L)[-1]) {
    out[paste0('intercepts_l', l)] <- median(v[[paste0('icept', l)]] / v$total)
    out[paste0('slopes_l', l)] <- median(v[[paste0('slope', l)]] / v$total)
  }
  out['residual'] <- median(v$sigma2 / v$total)
  round(out, 3)
}

# READ DATA ----

worksat <- read.csv("https://raw.githubusercontent.com/craigenders/psych256a/main/data/worksat.csv")
probsolve <- read.csv('~/Documents/GitHub/blimp-book/data/problemsolving3level.csv')

# 1. TWO-LEVEL, TWO RANDOM SLOPES, ONE UNCENTERED ----

old1 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  center = 'groupmean = lmx; grandmean = lmx.mean climate;',
  model = 'empower ~ intercept lmx male lmx.mean climate | intercept lmx male',
  seed = 90291, burn = 10000, iter = 10000)

lat1 <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  latent = 'team = b0c b1c b2c',
  center = 'groupmean = lmx; grandmean = lmx.mean climate;',
  model = '
    b0c ~ intercept lmx.mean climate;
    b1c ~ intercept;
    b2c ~ intercept;
    b0c ~~ b1c; b0c ~~ b2c; b1c ~~ b2c;
    empower ~ intercept@b0c lmx@b1c male@b2c;',
  seed = 90291, burn = 10000, iter = 10000, nimps = 100)

pve_block(old1)
rsq1 <- rsquare_mlm(lat1, 'empower')
rsq1
rsq_rows(rsq1)

# 2. TWO-LEVEL, MEDIATOR-CENTERED OUTCOME EQUATION ----

old2 <- rblimp(
  data = worksat,
  clusterid = 'team',
  center = 'groupmean = lmx empower',
  model = 'jobsat ~ intercept empower lmx | intercept empower lmx',
  seed = 90291, burn = 20000, iter = 20000)

lat2 <- rblimp(
  data = worksat,
  clusterid = 'team',
  latent = 'team = b0c b1c b2c',
  center = 'groupmean = lmx empower',
  model = '
    intercept -> b0c b1c b2c;
    b0c b1c b2c ~~ b0c b1c b2c;
    jobsat ~ intercept@b0c empower@b1c lmx@b2c;',
  seed = 90291, burn = 20000, iter = 20000, nimps = 100)

pve_block(old2)
rsq2 <- rsquare_mlm(lat2, 'jobsat')
rsq2
rsq_rows(rsq2)

# 3. THREE-LEVEL GROWTH ----

old3 <- rblimp(
  data = probsolve,
  clusterid = 'student school',
  model = 'probsolve ~ intercept month0 stanmath condition month0*condition | intercept month0',
  seed = 90291, burn = 20000, iter = 20000)

lat3 <- rblimp(
  data = probsolve,
  clusterid = 'student school',
  latent = 'student = beta0_j beta1_j; school = beta0_k beta1_k;',
  model = '
    beta0_k ~ intercept condition;
    beta1_k ~ intercept condition;
    beta0_k ~~ beta1_k;
    beta0_j ~ intercept@beta0_k stanmath;
    beta1_j ~ intercept@beta1_k;
    beta0_j ~~ beta1_j;
    probsolve ~ intercept@beta0_j month0@beta1_j;
    DEBUG: allow_tune_fail;',
  seed = 90291, burn = 20000, iter = 20000, nimps = 100)

pve_block(old3)
rsq3 <- rsquare_mlm(lat3, 'probsolve')
rsq3
rsq_rows(rsq3)

# 4. HETEROGENEOUS WITHIN-CLUSTER VARIANCE ----

set_blimp(blimp_regular)

# the level-1 residual should equal blimp's Mean Residual Var. row
diary <- read.csv("https://raw.githubusercontent.com/craigenders/psych256a/main/data/diary.csv")
hev <- rblimp(
  data = diary,
  clusterid = 'person',
  latent = 'person = b0c',
  center = 'groupmean = sleep pain',
  model = '
    b0c ~ intercept sleep.mean pain.mean;
    posaff ~ intercept@b0c sleep pain;',
  seed = 90291, burn = 10000, iter = 10000, nimps = 20,
  options = 'hev')
rsq4 <- rsquare_mlm(hev, 'posaff')
rsq4
median(attr(rsq4, 'variances')$sigma2)
hev@estimates['posaff Variance Mean', 'Estimate']

# 5. MODELS THAT SHOULD STOP WITH AN ERROR ----

set_blimp(blimp_nightly)

# two level-1 outcomes (mediation)
med <- rblimp(
  data = worksat,
  clusterid = 'team',
  latent = 'team = a0c a1c b0c b1c',
  center = 'groupmean = lmx',
  model = '
    intercept -> a0c a1c b0c b1c;
    a0c ~~ a1c; b0c ~~ b1c;
    empower ~ intercept@a0c lmx@a1c;
    jobsat ~ intercept@b0c (empower - a0c)@b1c;',
  seed = 90291, burn = 5000, iter = 5000, nimps = 20)
try(rsquare_mlm(med, 'jobsat'))


# 6. BINARY AND ORDINAL OUTCOMES ----

# the function decomposes the latent response variance, with the level-1
# residual variance fixed at 1 (probit) or pi^2/3 (logit). the probit models
# match blimp's older syntax. for the logistic model, blimp's older syntax
# reports a coefficients row about one fifth of the function's (and of what
# the probit fit implies); the intercept and residual rows agree.

# logistic (turnover on the nominal line)

# old syntax: r-square printed by blimp
old_logit <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  nominal = 'turnover',
  center = 'groupmean = lmx; grandmean = lmx.mean climate;',
  model = 'turnover ~ intercept lmx male lmx.mean climate | intercept',
  seed = 90291,
  burn = 20000,
  iter = 20000)

# latent specification: r-square from the function
lat_logit <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'male',
  nominal = 'turnover',
  latent = 'team = b0c',
  center = 'groupmean = lmx; grandmean = lmx.mean climate;',
  model = '
    b0c ~ intercept lmx.mean climate;
    turnover ~ intercept@b0c lmx male;',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# binary probit (turnover on the ordinal line)

# old syntax: r-square printed by blimp
old_probit <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'turnover male',
  center = 'groupmean = lmx; grandmean = lmx.mean climate;',
  model = 'turnover ~ intercept lmx male lmx.mean climate | intercept',
  seed = 90291,
  burn = 20000,
  iter = 20000)

# latent specification: r-square from the function
lat_probit <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'turnover male',
  latent = 'team = b0c',
  center = 'groupmean = lmx; grandmean = lmx.mean climate;',
  model = '
    b0c ~ intercept lmx.mean climate;
    turnover ~ intercept@b0c lmx male;',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

# seven-category probit with a random slope (jobsat on the ordinal line)

# old syntax: r-square printed by blimp
old_ordinal <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'jobsat male',
  center = 'groupmean = lmx; grandmean = lmx.mean climate;',
  model = 'jobsat ~ intercept lmx male lmx.mean climate | intercept lmx',
  seed = 90291,
  burn = 20000,
  iter = 20000)

# latent specification: r-square from the function
lat_ordinal <- rblimp(
  data = worksat,
  clusterid = 'team',
  ordinal = 'jobsat male',
  latent = 'team = b0c b1c',
  center = 'groupmean = lmx; grandmean = lmx.mean climate;',
  model = '
    b0c ~ intercept lmx.mean climate;
    b1c ~ intercept;
    b0c ~~ b1c;
    jobsat ~ intercept@b0c lmx@b1c male;',
  seed = 90291,
  burn = 20000,
  iter = 20000,
  nimps = 20)

pve_block(old_logit)
rsq_rows(rsquare_mlm(lat_logit, 'turnover'))

pve_block(old_probit)
rsq_rows(rsquare_mlm(lat_probit, 'turnover'))

pve_block(old_ordinal)
rsq_rows(rsquare_mlm(lat_ordinal, 'jobsat'))
