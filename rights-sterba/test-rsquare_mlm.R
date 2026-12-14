# Regression tests for rsquare_mlm(): deterministic mock models built with the
# real blimp_obj S4 class. Each test has an analytic answer computed directly
# from the mock data and parameters, not from the function's own formulas.
#
# These tests check code behavior and arithmetic. They are not engine
# validation: the mock objects stand in for Blimp output.
#
# Run from R:
#   testthat::test_file("test-rsquare_mlm.R")
# The function is taken from the installed rblimp when it exports
# rsquare_mlm(); otherwise from rsquare_mlm.R next to this file (or the
# path in the RSQUARE_MLM_FILE environment variable), loaded inside rblimp's
# namespace so it can use the package's internal helpers.

library(testthat)
library(rblimp)

if ("rsquare_mlm" %in% getNamespaceExports("rblimp")) {
    rsq_env <- asNamespace("rblimp")
} else {
    src <- Sys.getenv("RSQUARE_MLM_FILE", "rsquare_mlm.R")
    rsq_env <- new.env(parent = asNamespace("rblimp"))
    sys.source(src, envir = rsq_env)
    registerS3method("print", "blimp_rsquare", rsq_env$print.blimp_rsquare)
}
rsquare_mlm <- get("rsquare_mlm", envir = rsq_env)

# Mock model builder -----------------------------------------------------------
# est:   named parameter values (labels as rblimp writes them)
# vary:  labels whose draws vary (estimated parameters); others are constant
# imps:  list of imputed data frames
mk <- function(est, imps, syntax, vary = character(0), output = character(0), nd = 8) {
    it <- as.data.frame(lapply(names(est), \(nm) {
        if (nm %in% vary) est[[nm]] + seq(-0.01, 0.01, length.out = nd) else rep(est[[nm]], nd)
    }))
    names(it) <- paste0("p", seq_along(est))
    attr(it, "block_name") <- rep("model", length(est))
    em <- cbind(
        Estimate = vapply(it, mean, 0),
        StdDev = vapply(it, stats::sd, 0)
    )
    rownames(em) <- names(est)
    sx <- structure(c(list(data = "mock"), syntax), class = "blimp_syntax")
    methods::new("blimp_obj",
        estimates = em, iterations = it, imputations = imps,
        syntax = sx, output = structure(output, class = "blimp_out")
    )
}
first <- function(r, name) attr(r, "variances")[[name]][1]

# Two clusters of four records; x varies within clusters
base_data <- function() data.frame(
    c = rep(1:2, each = 4),
    y = c(1, 3, 2, 5, 4, 6, 5, 8)
)
ri <- c("y ~ b0" = 1, "b0 ~ Intercept" = 0, "b0 residual variance" = 1, "y residual variance" = 1)
ri_syntax <- list(clusterid = "c", latent = "c = b0")

# 1. Nominal and categorical predictors ---------------------------------------

test_that("nominal dummy codes use category codes for factor, character, numeric, and logical data", {
    target <- 4 * stats::var(c(0, 1, 0, 1, 0, 1, 0, 1))
    est <- c(ri, "y ~ x.2" = 2)
    for (x in list(
        factor(rep(c("control", "treated"), 4)),
        rep(c("control", "treated"), 4),
        rep(c(1, 2), 4)
    )) {
        d <- base_data(); d$x <- x
        r <- rsquare_mlm(mk(est, list(d), c(ri_syntax, nominal = "x")), "y")
        expect_equal(first(r, "fixed_pred1"), target)
    }
    d <- base_data(); d$x <- rep(c(FALSE, TRUE), 4)
    r <- rsquare_mlm(mk(c(ri, "y ~ x.1" = 2), list(d), c(ri_syntax, nominal = "x")), "y")
    expect_equal(first(r, "fixed_pred1"), target)
})

test_that("categories keep the same codes across imputations", {
    d1 <- base_data(); d1$x <- rep(c("a", "b"), 4)
    d2 <- base_data(); d2$x <- rep(c("b", "a"), 4)
    r <- rsquare_mlm(mk(c(ri, "y ~ x.2" = 2), list(d1, d2), c(ri_syntax, nominal = "x")), "y")
    expect_equal(first(r, "fixed_pred1"), 4 * stats::var(rep(c(0, 1), 4)))
})

test_that("a dummy code interaction is the product of the indicator and the other variable", {
    d <- base_data(); d$x <- factor(rep(c("a", "b"), 4)); d$z <- c(1, 2, 3, 4, 1, 2, 3, 4)
    r <- rsquare_mlm(mk(c(ri, "y ~ x.2*z" = 1), list(d), c(ri_syntax, nominal = "x")), "y")
    expect_equal(first(r, "fixed_pred1"), stats::var(as.numeric(d$x == "b") * d$z))
})

# 2. Level-specific variance --------------------------------------------------

test_that("group mean centered predictors give Rights and Sterba's within and between variance", {
    d <- data.frame(c = rep(1:3, each = 4), x = c(1, 2, 4, 5, 3, 3, 6, 8, 0, 2, 2, 4), w = rep(c(-1, 0, 2), each = 4))
    d$`x.mean[c]` <- stats::ave(d$x, d$c)
    d$y <- 0
    est <- c("y ~ b0" = 1, "y ~ x*b1" = 1, "b0 ~ Intercept" = 0, "b0 ~ w" = 0.5,
             "b0 residual variance" = 2, "b1 ~ Intercept" = 0.7, "b1 residual variance" = 0.3,
             "Cov( b0, b1 )" = 0.2, "y residual variance" = 1)
    m <- mk(est, list(d), list(clusterid = "c", latent = "c = b0 b1", center = "groupmean = x"))
    r <- rsquare_mlm(m, "y")
    xw <- d$x - d$`x.mean[c]`
    within <- 0.7^2 * stats::var(xw) + 0.3 * stats::var(xw) + 1
    between <- 0.5^2 * stats::var(d$w) + 2 + 2 * 0.2 * mean(xw)
    v <- attr(r, "variances")[1, ]
    expect_equal(v$fixed_var1 + v$slope_var1 + v$sigma2, within)
    expect_equal(v$fixed_var2 + v$icept2, between)
    expect_equal(unclass(r)$Within["Level-1 residual", "Estimate"], 1 / within)
})

test_that("an uncentered level-1 predictor keeps its full variance at level 1, with a note", {
    d <- data.frame(c = rep(1:3, each = 4), x = rep(c(0, 10, 20), each = 4) + c(-0.1, 0.1, -0.1, 0.1))
    d$y <- 0
    r <- rsquare_mlm(mk(c(ri, "y ~ x" = 1), list(d), ri_syntax), "y")
    v <- attr(r, "variances")[1, ]
    expect_equal(v$fixed_var1, stats::var(d$x))
    expect_equal(v$fixed_var2, 0)
    expect_equal(attr(r, "uncentered"), "x")
    expect_message(print(r), "Not centered within clusters")
})

# 3. Heterogeneous residual variance ----------------------------------------

test_that("heterogeneous variance uses Blimp's average residual variance", {
    # options = 'hev': no residual variance row, only the Variance rows
    est <- c(ri[c("y ~ b0", "b0 ~ Intercept", "b0 residual variance")],
             "y Variance Heterogeneity Index" = 0.38, "y Variance Q25%" = 0.7,
             "y Variance Q50%" = 1.2, "y Variance Mean" = 1.6, "y Variance Q75%" = 2.1)
    r <- rsquare_mlm(mk(est, list(base_data()), ri_syntax), "y")
    expect_equal(first(r, "sigma2"), 1.6)
    expect_equal(unclass(r)$Total["Level-1 residual", "Estimate"], 1.6 / (1.6 + 1))
    # a variance model with a random effect: its equations are ignored, the mean is used
    est2 <- c(est, "var(y) ~ lnv" = 1, "lnv ~ Intercept" = 0.1, "lnv residual variance" = 0.3)
    r2 <- rsquare_mlm(mk(est2, list(base_data()), list(clusterid = "c", latent = "c = b0 lnv")), "y")
    expect_equal(first(r2, "sigma2"), 1.6)
})

test_that("a missing residual variance stops with an error", {
    est <- ri[c("y ~ b0", "b0 ~ Intercept", "b0 residual variance")]
    expect_error(rsquare_mlm(mk(est, list(base_data()), ri_syntax), "y"), "residual variance")
})

# 4. Multiple random intercepts -----------------------------------------------

test_that("two random intercepts at one level are rejected", {
    d <- base_data()
    est <- c("y ~ b0" = 1, "y ~ a0" = 1, "b0 residual variance" = 1, "a0 residual variance" = 2, "y residual variance" = 1)
    expect_error(rsquare_mlm(mk(est, list(d), list(clusterid = "c", latent = "c = b0 a0")), "y"), "one random intercept per level")
})

# 5. Outcome type -------------------------------------------------------------

test_that("ordinal outcomes use a probit residual variance of 1", {
    est <- c("y ~ b0" = 1, "b0 ~ Intercept" = 0, "b0 residual variance" = 2)
    r <- rsquare_mlm(mk(est, list(base_data()), c(ri_syntax, ordinal = "y")), "y")
    expect_equal(first(r, "sigma2"), 1)
    expect_equal(first(r, "total"), 3)
    expect_equal(attr(r, "structure")$link, "probit")
})

test_that("binary logistic outcomes use a residual variance of pi^2/3", {
    est <- c("b0 ~ Intercept" = 0, "b0 residual variance" = 2)
    # nominal outcome, equation labeled with the variable or its category
    for (eq in c("y", "y.1")) {
        e <- c(stats::setNames(1, paste0(eq, " ~ b0")), est)
        r <- rsquare_mlm(mk(e, list(base_data()), c(ri_syntax, nominal = "y")), "y")
        expect_equal(first(r, "sigma2"), pi^2 / 3)
        expect_equal(attr(r, "structure")$eq, eq)
    }
    # logit() outcome
    r <- rsquare_mlm(mk(c("logit(y) ~ b0" = 1, est), list(base_data()), ri_syntax), "y")
    expect_equal(first(r, "sigma2"), pi^2 / 3)
    expect_equal(first(r, "total"), 2 + pi^2 / 3)
    expect_message(print(r), "pi\\^2/3")
})

test_that("multicategorical nominal and count outcomes are rejected", {
    est <- c("y.1 ~ b0" = 1, "y.2 ~ b0" = 1, "b0 ~ Intercept" = 0, "b0 residual variance" = 2)
    expect_error(rsquare_mlm(mk(est, list(base_data()), c(ri_syntax, nominal = "y")), "y"), "binary nominal")
    expect_error(rsquare_mlm(mk(ri, list(base_data()), c(ri_syntax, count = "y")), "y"), "count")
})

test_that("transformed outcomes are rejected", {
    est <- c("ln(y) ~ b0" = 1, "b0 residual variance" = 1, "ln(y) residual variance" = 1)
    expect_error(rsquare_mlm(mk(est, list(base_data()), ri_syntax), "y"), "transformed")
})

# 6. Own-outcome lags ----------------------------------------------------------

defs <- function(...) {
    x <- c(...)
    c("  DEFINED VARIABLES", sprintf("    [%d]  %s = %s ", seq_along(x), names(x), x), "")
}

test_that("direct and chained own-outcome lags are rejected, including in random effect equations", {
    d <- base_data(); d$y.lag1 <- c(NA, 1, 3, 2, NA, 4, 6, 5)
    expect_error(rsquare_mlm(mk(c(ri, "y ~ y.lag" = 0.3), list(d), ri_syntax), "y"), "lagged outcome")
    out <- defs(lag1 = "y.lag", lag2 = "lag1")
    expect_error(rsquare_mlm(mk(c(ri, "y ~ (lag2)" = 0.3), list(d), ri_syntax, output = out), "y"), "lagged outcome")
    expect_error(rsquare_mlm(mk(c(ri, "b0 ~ lag2" = 0.3), list(d), ri_syntax, output = out), "y"), "lagged outcome")
    est <- c("y ~ b0" = 1, "y ~ (lag2)*b1" = 1, "b0 residual variance" = 1, "b1 residual variance" = 0.1, "y residual variance" = 1)
    expect_error(rsquare_mlm(mk(est, list(d), list(clusterid = "c", latent = "c = b0 b1"), output = out), "y"), "lagged outcome")
})

test_that("circular definitions stop with an error", {
    out <- defs(a = "b + 1", b = "a + 1")
    expect_error(rsquare_mlm(mk(c(ri, "y ~ (a)" = 1), list(base_data()), ri_syntax, output = out), "y"), "in terms of itself")
})

test_that("other variables' lags and similar names are not own-outcome lags", {
    d <- base_data(); d$x.lag1 <- c(NA, 1, 2, 3, NA, 1, 2, 3); d$yy <- 1:8; d$y.lagged <- 8:1
    expect_no_error(rsquare_mlm(mk(c(ri, "y ~ x.lag" = 0.3), list(d), ri_syntax), "y"))
    expect_no_error(rsquare_mlm(mk(c(ri, "y ~ yy" = 0.3, "y ~ y.lagged" = 0.1), list(d), ri_syntax), "y"))
})

# 7. Outcome counting ---------------------------------------------------------

test_that("an explicitly modeled level-2 covariate is not a second level-1 outcome", {
    d <- base_data(); d$w <- rep(c(-1, 1), each = 4)
    est <- c(ri, "b0 ~ w" = 0.5, "w ~ Intercept" = 0, "w residual variance" = 1)
    expect_no_error(rsquare_mlm(mk(est, list(d), ri_syntax), "y"))
})

test_that("a second level-1 outcome is rejected", {
    d <- base_data(); d$z <- 1:8
    est <- c(ri, "y ~ z" = 0.5, "z ~ Intercept" = 0, "z residual variance" = 1)
    expect_error(rsquare_mlm(mk(est, list(d), ri_syntax), "y"), "one level-1 outcome")
})

# 8. Latent links -------------------------------------------------------------

test_that("random effects with estimated or non-unit coefficients are rejected", {
    m <- mk(ri, list(base_data()), ri_syntax, vary = "y ~ b0")
    expect_error(rsquare_mlm(m, "y"), "estimated or non-unit")
    d <- base_data(); d$k <- rep(1:2, each = 4)
    est <- c(ri, "b0 ~ b0k" = 0.8, "b0k residual variance" = 1)
    d$c <- 1:8
    m <- mk(est, list(d), list(clusterid = "c k", latent = "c = b0; k = b0k"), vary = "b0 ~ b0k")
    expect_error(rsquare_mlm(m, "y"), "estimated or non-unit")
})

# 9. Random part and fixed part against direct matrix calculations -------------

test_that("the random part matches z'Tz with nonzero means, covariances, and two slopes", {
    d <- data.frame(c = rep(1:3, each = 4), x1 = c(1, 2, 3, 5, 2, 2, 4, 7, 3, 1, 5, 6),
                    x2 = c(0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1), w = rep(c(1, 2, 4), each = 4))
    d$y <- 0
    T <- matrix(c(2, 0.3, -0.2, 0.3, 0.5, 0.1, -0.2, 0.1, 0.4), 3)
    est <- c("y ~ b0" = 1, "y ~ x1*b1" = 1, "y ~ x2*b2" = 1, "b0 ~ Intercept" = 1, "b0 ~ w" = 0.6,
             "b1 ~ Intercept" = 0.4, "b2 ~ Intercept" = -0.5,
             "b0 residual variance" = T[1, 1], "b1 residual variance" = T[2, 2], "b2 residual variance" = T[3, 3],
             "Cov( b0, b1 )" = T[1, 2], "Cov( b0, b2 )" = T[1, 3], "Cov( b1, b2 )" = T[2, 3],
             "y residual variance" = 1)
    r <- rsquare_mlm(mk(est, list(d), list(clusterid = "c", latent = "c = b0 b1 b2")), "y")
    v <- attr(r, "variances")[1, ]
    X <- cbind(d$x1, d$x2); mu <- colMeans(X); S <- stats::cov(X)
    z <- c(1, mu)
    expect_equal(v$icept2, drop(t(z) %*% T %*% z))
    expect_equal(v$slope2, sum(diag(T[2:3, 2:3] %*% S)))
    fx <- 0.4 * d$x1 - 0.5 * d$x2 + 0.6 * d$w
    expect_equal(v$fixed_pred1 + v$fixed_pred2 + v$fixed_pred_cov, stats::var(fx))
    expect_equal(v$total, stats::var(fx) + drop(t(z) %*% T %*% z) + sum(diag(T[2:3, 2:3] %*% S)) + 1)
})

# 10. Structures --------------------------------------------------------------

test_that("a random intercept only model gives an intercept share of tau / (tau + sigma2)", {
    r <- rsquare_mlm(mk(ri, list(base_data()), ri_syntax), "y")
    expect_equal(unclass(r)$Total["Random intercept variation", "Estimate"], 0.5)
    expect_equal(unclass(r)$Total["Level-1 residual", "Estimate"], 0.5)
})

test_that("three levels: chained and direct level-3 random effects are assigned to level 3", {
    d <- data.frame(k = rep(1:2, each = 8), c = rep(1:4, each = 4), t = rep(0:3, 4), y = 0)
    est <- c("y ~ b0j" = 1, "y ~ t*b1k" = 1, "b0j ~ b0k" = 1, "b0k ~ Intercept" = 5,
             "b0j residual variance" = 2, "b0k residual variance" = 3,
             "b1k ~ Intercept" = 0.5, "b1k residual variance" = 0.2, "Cov( b0k, b1k )" = 0.1,
             "y residual variance" = 1)
    r <- rsquare_mlm(mk(est, list(d), list(clusterid = "c k", latent = "c = b0j; k = b0k b1k")), "y")
    v <- attr(r, "variances")[1, ]
    expect_equal(v$icept2, 2)
    mt <- mean(d$t)
    expect_equal(v$icept3, 3 + 2 * 0.1 * mt + 0.2 * mt^2)
    expect_equal(v$slope3, 0.2 * stats::var(d$t))
    expect_equal(v$slope_var1, 0.2 * stats::var(d$t))
    expect_named(unclass(r), c("Total", "Level1", "Level2", "Level3"))
})

test_that("bracketed latent group mean names and observed products are evaluated", {
    d <- base_data(); d$x <- c(1, 2, 3, 4, 2, 4, 6, 8); d$z <- c(1, 0, 1, 0, 1, 1, 0, 0)
    d$`x.mean[c]` <- stats::ave(d$x, d$c)
    r <- rsquare_mlm(mk(c(ri, "b0 ~ x.mean[c]" = 0.5, "y ~ x*z" = 1), list(d), ri_syntax), "y")
    v <- attr(r, "variances")[1, ]
    expect_equal(v$fixed_pred2, 0.25 * stats::var(d$`x.mean[c]`))
    expect_equal(v$fixed_pred1, stats::var(d$x * d$z))
})

test_that("a cross-level interaction enters the fixed part as a product", {
    d <- base_data(); d$x <- c(-1, 1, -2, 2, -1, 1, -2, 2); d$w <- rep(c(1, 3), each = 4)
    est <- c("y ~ b0" = 1, "y ~ x*b1" = 1, "b0 residual variance" = 1, "b1 ~ Intercept" = 0.5,
             "b1 ~ w" = 0.2, "b1 residual variance" = 0.1, "y residual variance" = 1)
    r <- rsquare_mlm(mk(est, list(d), list(clusterid = "c", latent = "c = b0 b1")), "y")
    v <- attr(r, "variances")[1, ]
    fx <- 0.5 * d$x + 0.2 * d$x * d$w
    expect_equal(v$fixed_pred1 + v$fixed_pred2 + v$fixed_pred_cov, stats::var(fx))
})

test_that("missing required columns stop with an error", {
    d <- base_data(); d$x <- 1:8
    m <- mk(c(ri, "y ~ x" = 1), list(d), c(ri_syntax, center = "groupmean = x"))
    expect_error(rsquare_mlm(m, "y"), "latent group means")
    expect_error(rsquare_mlm(mk(c(ri, "y ~ q" = 1), list(base_data()), ri_syntax), "y"), "Cannot compute")
})

test_that("predictors centered at latent group means are within-cluster by construction", {
    d <- data.frame(c = rep(1:3, each = 4), x = c(1, 2, 4, 5, 3, 3, 6, 8, 0, 2, 2, 4), y = 0)
    # latent means differ from the sample means, as they do in Blimp's imputations
    d$`x.mean[c]` <- stats::ave(d$x, d$c) + rep(c(0.3, -0.2, 0.1), each = 4)
    est <- c(ri, "y ~ x" = 0.7)
    r <- rsquare_mlm(mk(est, list(d), c(ri_syntax, center = "groupmean = x")), "y")
    v <- attr(r, "variances")[1, ]
    xw <- d$x - d$`x.mean[c]`
    expect_equal(v$fixed_var1, 0.49 * stats::var(xw))
    expect_equal(v$fixed_var2, 0)
    # centered by construction, so not listed as uncentered
    expect_length(attr(r, "uncentered"), 0)
    # the same through a definition variable and through an inline expression
    d$b0.latent <- d$`x.mean[c]`
    out <- defs(xc = "x - b0")
    est2 <- c("y ~ b0" = 1, "b0 residual variance" = 1, "y residual variance" = 1, "y ~ (xc)" = 0.7)
    r2 <- rsquare_mlm(mk(est2, list(d), ri_syntax, output = out), "y")
    expect_equal(first(r2, "fixed_var2"), 0)
    est3 <- c("y ~ b0" = 1, "b0 residual variance" = 1, "y residual variance" = 1, "y ~ (x - b0)" = 0.7)
    r3 <- rsquare_mlm(mk(est3, list(d), ri_syntax), "y")
    expect_equal(first(r3, "fixed_var1"), v$fixed_var1)
    expect_equal(first(r3, "fixed_var2"), 0)
})

test_that("three-level random parts match the variance of simulated random effects", {
    set.seed(1)
    K <- 200; J <- 10; Tt <- 5
    k <- rep(1:K, each = J * Tt); j <- rep(1:(K * J), each = Tt); t <- rep(0:(Tt - 1), K * J)
    uk <- cbind(stats::rnorm(K, 0, 1.4), stats::rnorm(K, 0, 0.45))
    uj <- cbind(stats::rnorm(K * J, 0, 1.7), stats::rnorm(K * J, 0, 0.5))
    Tk <- stats::cov(uk) * (K - 1) / K; Tj <- stats::cov(uj) * (K * J - 1) / (K * J)
    d <- data.frame(k = k, j = j, t = t, y = 0)
    est <- c("y ~ b0j" = 1, "y ~ t*b1j" = 1, "b0j ~ b0k" = 1, "b1j ~ b1k" = 1,
             "b0k ~ Intercept" = 0, "b1k ~ Intercept" = 0,
             "b0k residual variance" = Tk[1, 1], "b1k residual variance" = Tk[2, 2], "Cov( b0k, b1k )" = Tk[1, 2],
             "b0j residual variance" = Tj[1, 1], "b1j residual variance" = Tj[2, 2], "Cov( b0j, b1j )" = Tj[1, 2],
             "y residual variance" = 1)
    r <- rsquare_mlm(mk(est, list(d), list(clusterid = "j k", latent = "j = b0j b1j; k = b0k b1k"), nd = 2), "y")
    v <- attr(r, "variances")[1, ]
    R3 <- uk[k, 1] + uk[k, 2] * t
    R2 <- uj[j, 1] + uj[j, 2] * t
    vr <- function(x) sum((x - mean(x))^2) / (length(x) - 1)
    expect_equal(v$icept3 + v$slope3, vr(R3), tolerance = 0.01)
    expect_equal(v$icept2 + v$slope2, vr(R2), tolerance = 0.01)
})

# 11. Moment input validation -------------------------------------------------

test_that("invalid predictor values and cluster identifiers stop with errors", {
    d <- base_data(); d$x <- NA_real_
    expect_error(rsquare_mlm(mk(c(ri, "y ~ x" = 1), list(d), ri_syntax), "y"), "no observed values")
    d$x <- c(1, Inf, 2, 3, 4, 5, 6, 7)
    expect_error(rsquare_mlm(mk(c(ri, "y ~ x" = 1), list(d), ri_syntax), "y"), "infinite")
    d$x <- c(1, NA, NA, NA, NA, NA, NA, NA)
    expect_error(rsquare_mlm(mk(c(ri, "y ~ x" = 1), list(d), ri_syntax), "y"), "Fewer than two")
    d <- base_data(); d$c[2] <- NA
    expect_error(rsquare_mlm(mk(ri, list(d), ri_syntax), "y"), "missing values")
})

test_that("ambiguous or non-nested cluster identifiers stop with errors", {
    d <- base_data(); d$k <- d$c
    est <- c(ri, "b0 ~ b0k" = 1, "b0k residual variance" = 1)
    sx <- list(clusterid = "c k", latent = "c = b0; k = b0k")
    expect_error(rsquare_mlm(mk(est, list(d), sx), "y"), "one-to-one")
    d <- data.frame(k = rep(1:2, each = 4), c = rep(1:2, 4), y = 0)
    expect_error(rsquare_mlm(mk(est, list(d), sx), "y"), "not nested")
})

test_that("a term's level uses every imputation, not only the first", {
    d1 <- base_data(); d1$x <- rep(c(1, 2), each = 4)
    d2 <- base_data(); d2$x <- c(1, 2, 1, 2, 2, 1, 2, 1)
    r <- rsquare_mlm(mk(c(ri, "y ~ x" = 1), list(d1, d2), ri_syntax, nd = 8), "y")
    expect_gt(first(r, "fixed_pred1"), 0)
})

# 13. Round-two regressions ----------------------------------------------------

test_that("parenthesized labels are parsed: (x*z)*b1 is a random slope for x*z", {
    d <- base_data(); d$x <- c(-1, 1, -2, 2, -1, 1, -2, 2); d$z <- c(1, 2, 1, 2, 2, 1, 2, 1)
    est <- c("y ~ b0" = 1, "y ~ (x*z)*b1" = 1, "b0 residual variance" = 1,
             "b1 ~ Intercept" = 0.5, "b1 residual variance" = 0.2, "y residual variance" = 1)
    r <- rsquare_mlm(mk(est, list(d), list(clusterid = "c", latent = "c = b0 b1")), "y")
    v <- attr(r, "variances")[1, ]
    xz <- d$x * d$z
    expect_equal(v$fixed_pred1, 0.25 * stats::var(xz))
    expect_equal(v$slope2, 0.2 * stats::var(xz))
})

test_that("a random slope hidden in parentheses with a non-unit loading is rejected", {
    d <- base_data(); d$x <- 1:8; d$b1.latent <- rep(c(0.1, -0.1), each = 4)
    est <- c("y ~ b0" = 1, "y ~ (x*b1)" = 2, "b0 residual variance" = 1,
             "b1 ~ Intercept" = 0, "b1 residual variance" = 0.2, "y residual variance" = 1)
    expect_error(rsquare_mlm(mk(est, list(d), list(clusterid = "c", latent = "c = b0 b1")), "y"), "non-unit")
    est2 <- c("y ~ b0" = 1, "y ~ (b1)" = 2, "b0 residual variance" = 1, "b1 residual variance" = 0.2, "y residual variance" = 1)
    expect_error(rsquare_mlm(mk(est2, list(d), list(clusterid = "c", latent = "c = b0 b1")), "y"), "non-unit")
})

test_that("a parenthesized dummy-code interaction is evaluated", {
    d <- base_data(); d$x <- factor(rep(c("a", "b"), 4)); d$z <- c(1, 2, 3, 4, 1, 2, 3, 4)
    r <- rsquare_mlm(mk(c(ri, "y ~ (x.2*z)" = 1), list(d), c(ri_syntax, nominal = "x")), "y")
    expect_equal(first(r, "fixed_pred1"), stats::var(as.numeric(d$x == "b") * d$z))
})

test_that("centering at another variable's group mean is not recognized as centered", {
    d <- base_data(); d$x <- 1:8; d$`z.mean[c]` <- rep(c(10, 20), each = 4)
    r <- rsquare_mlm(mk(c(ri, "y ~ (x - z.mean[c])" = 1), list(d), ri_syntax), "y")
    expect_equal(attr(r, "uncentered"), "(x - z.mean[c])")
    d$`x.mean[c]` <- stats::ave(d$x, d$c) + 0.3
    r2 <- rsquare_mlm(mk(c(ri, "y ~ (x - x.mean[c])" = 1), list(d), ri_syntax), "y")
    expect_length(attr(r2, "uncentered"), 0)
})

test_that("a predictor centered before fitting is not listed as uncentered", {
    d <- base_data(); d$x <- rep(c(-1, 1), 4)
    r <- rsquare_mlm(mk(c(ri, "y ~ x" = 1), list(d), ri_syntax), "y")
    expect_length(attr(r, "uncentered"), 0)
})

test_that("a predictor with equal cluster means (balanced time) is not listed as uncentered", {
    d <- base_data(); d$t <- rep(0:3, 2)
    r <- rsquare_mlm(mk(c(ri, "y ~ t" = 1), list(d), ri_syntax), "y")
    expect_length(attr(r, "uncentered"), 0)
    d$t[8] <- 5
    r2 <- rsquare_mlm(mk(c(ri, "y ~ t" = 1), list(d), ri_syntax), "y")
    expect_equal(attr(r2, "uncentered"), "t")
})

test_that("group mean centering uses the level of the saved group means", {
    d <- data.frame(k = rep(1:2, each = 8), c = rep(1:4, each = 4), x = c(1:8, 3:10), y = 0)
    d$`x.mean[k]` <- stats::ave(d$x, d$k)   # only level-3 means are saved
    est <- c("y ~ b0" = 1, "b0 ~ b0k" = 1, "b0 residual variance" = 1, "b0k residual variance" = 1,
             "y ~ x" = 1, "y residual variance" = 1)
    m <- mk(est, list(d), list(clusterid = "c k", latent = "c = b0; k = b0k", center = "groupmean = x"))
    r <- rsquare_mlm(m, "y")
    expect_equal(first(r, "fixed_pred1"), stats::var(d$x - d$`x.mean[k]`))
})

test_that("the uncentered note uses every imputation", {
    d1 <- base_data(); d1$x <- rep(c(-1, 1), 4)          # zero cluster means
    d2 <- base_data(); d2$x <- c(-1, 1, -1, 1, 0, 1, 2, 3)  # not
    r <- rsquare_mlm(mk(c(ri, "y ~ x" = 1), list(d1, d2), ri_syntax), "y")
    expect_equal(attr(r, "uncentered"), "x")
})

test_that("nesting is checked in every imputation", {
    d1 <- data.frame(c = rep(1:4, each = 2), k = rep(1:2, each = 4), y = 0)
    d2 <- d1; d2$k <- rep(1:2, 4)
    est <- c(ri, "b0 ~ b0k" = 1, "b0k residual variance" = 1)
    expect_error(rsquare_mlm(mk(est, list(d1, d2), list(clusterid = "c k", latent = "c = b0; k = b0k")), "y"),
                 "nested differently")
})

test_that("a level with no variance gets no table", {
    d <- data.frame(c = rep(1:4, each = 2), k = rep(1:2, each = 4), y = 0)
    r <- rsquare_mlm(mk(ri, list(d), list(clusterid = "c k", latent = "c = b0")), "y")
    expect_named(unclass(r), c("Total", "Level1", "Level2"))
})

test_that("a transformed outcome label is rejected", {
    d <- base_data(); d$y <- 1
    est <- c("ln(y) ~ b0" = 1, "b0 residual variance" = 1, "ln(y) residual variance" = 1)
    expect_error(rsquare_mlm(mk(est, list(d), ri_syntax), "ln(y)"), "transformed")
})

test_that("varying Variance Mean draws are used draw by draw", {
    est <- c(ri[c("y ~ b0", "b0 ~ Intercept", "b0 residual variance")], "y Variance Mean" = 1.6)
    m <- mk(est, list(base_data()), ri_syntax, vary = "y Variance Mean")
    r <- rsquare_mlm(m, "y")
    expect_equal(attr(r, "variances")$sigma2, m@iterations[[match("y Variance Mean", rownames(m@estimates))]])
})

# 12. Class and printing ------------------------------------------------------

test_that("the result has class blimp_rsquare and prints", {
    r <- rsquare_mlm(mk(ri, list(base_data()), ri_syntax), "y")
    expect_s3_class(r, "blimp_rsquare")
    expect_named(unclass(r), c("Total", "Within", "Between"))
    # same column labels as simple_effects(), which pads them the same way
    expect_equal(trimws(colnames(unclass(r)$Total)), c("Estimate", "StdDev", "2.5%", "97.5%"))
    expect_output(print(r), "Level-1 residual")
})
