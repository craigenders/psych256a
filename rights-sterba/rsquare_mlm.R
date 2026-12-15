#' R-square decomposition for multilevel models
#'
#' @description
#' Decomposes the model-implied variance of a continuous level-1 outcome in a
#' two- or three-level random coefficient model into the proportions
#' attributable to fixed slopes, random intercept variation, random slope
#' variation, and level-1 residual variation. Proportions are reported
#' relative to the total variance and to the outcome variance at each level
#' (for two-level models, the within-cluster and between-cluster variance of
#' Rights & Sterba, 2019).
#'
#' The model must use the latent variable specification, where random
#' intercepts and random slopes are cluster-level latent variables declared in
#' `LATENT` and labeled in the level-1 equation with their coefficients fixed
#' at 1 (e.g., `latent = 'team = b0c b1c'` and `y ~ intercept@b0c x@b1c`). In
#' a three-level model, a level-2 latent variable can take a level-3 latent
#' variable as its intercept (e.g., `b0j ~ intercept@b0k`), and the function
#' follows these chains to assign each random effect to its level. Supported
#' features:
#' \itemize{
#'   \item two- and three-level models with properly nested cluster identifiers;
#'   \item one random intercept and any number of random slopes at each level,
#'     with the covariances among the random effects at a level;
#'   \item predictors of the random intercepts and observed products;
#'   \item cross-level interactions specified as predictors of a random slope
#'     (e.g., `b1c ~ w`), which enter the fixed part as products;
#'   \item ordinal and nominal predictors (dummy codes such as `x.2`);
#'   \item predictors centered in the equation or in a definition variable;
#'   \item binary and ordinal outcomes (probit link, `ORDINAL`) and binary
#'     logistic outcomes (`NOMINAL` or `logit()`), decomposing the latent
#'     response variance, whose level-1 residual variance is fixed at 1 (probit)
#'     or \eqn{\pi^2/3} (logit);
#'   \item heterogeneous level-1 residual variance (a variance model such as
#'     `var(y) ~ intercept@lnvar`, or `options = 'hev'`), using Blimp's average
#'     residual variance (`Mean Residual Var.` in the output).
#' }
#'
#' Models outside this scope stop with an error: count and multicategorical
#' nominal outcomes, other transformed outcomes, more than one level-1 outcome (e.g., mediation or vector
#' autoregressive models), the outcome's own lag as a predictor
#' (autoregressive models), random effect latent variables entered with an
#' estimated or non-unit loading, and more than one random intercept at a
#' level. These restrictions follow from the decomposition's
#' assumption that the random effects are independent of the predictors.
#'
#' @section Total variance:
#' The total variance follows Snijders and Bosker (2012, eq. 7.9), applied at
#' each level:
#' \deqn{\gamma'\Sigma\gamma + \sum_{l}\left[(\tau_{00} + 2\mu'T_{10} +
#'   \mu'T_{11}\mu) + tr(T_{11}\Sigma_s)\right]_l + \sigma^2}
#' At each higher level \eqn{l}, random intercept variation is the intercept
#' variance after subtracting the means (\eqn{\mu}) of the variables with
#' random slopes at that level, which absorbs the intercept-slope covariances
#' (eq. 7.10), and random slope variation is \eqn{tr(T_{11}\Sigma_s)}. In the
#' total table, the fixed part \eqn{\gamma'\Sigma\gamma} is allocated to the
#' predictors at each level (the level at which each term varies), with the
#' covariances among predictors at different levels in a separate row. These
#' rows describe predictors, not outcome variance at a level.
#'
#' @section Variance at each level:
#' The level tables follow Rights and Sterba (2019) and Blimp's level-specific
#' R-square statistics: each term is counted at the level at which its
#' predictor is measured. Level-1 variance is the fixed slopes of level-1
#' predictors, the random slope variation \eqn{tr(T_{11}\Sigma)} of level-1
#' slope predictors (at every higher level), and \eqn{\sigma^2}. Level-2
#' variance is the fixed slopes of level-2 predictors, the random slope
#' variation of level-2 slope predictors, and the level-2 random intercept
#' variation, and so on. Covariances between predictors at different levels
#' enter the total only, so the level variances need not add exactly to the
#' total. A predictor's level is the highest cluster level within which it is
#' constant. With level-1 predictors centered within clusters, this is Rights
#' and Sterba's within and between decomposition. A level-1 predictor that is
#' not centered within clusters keeps its full variance at level 1, including
#' any variation in its cluster means, and the printed output lists such
#' predictors in a note. A predictor counts as centered within clusters when it
#' is centered at its latent group means (`CENTER: groupmean`, an expression
#' such as `x - b0` or `x - x.mean[team]`, or a definition variable built that
#' way) or when its cluster means are all equal in every imputed data set
#' (e.g., centered before fitting, or a time variable with the same occasions
#' in every cluster).
#'
#' @section Imputations:
#' The covariance matrices and means of the predictor terms are computed from
#' the saved imputations (the model must be fit with `nimps`), because latent
#' group means and missing values change across iterations. Each imputation
#' supplies the moments for an equal, consecutive block of iterations. This is
#' an approximation: the saved imputations are not matched to specific
#' iterations. Covariance matrices use all level-1 records with finite values
#' on every term (divisor N - 1), with higher-level variables repeated for each
#' record, as in Blimp's variance functions. Group mean centered predictors
#' enter as deviations from their latent group means, grand mean centered
#' predictors as deviations from their means in each imputed data set, and
#' other predictors as they are.
#'
#' @param model a [`blimp_obj`] fit with the latent variable specification and
#'   saved imputations (`nimps`).
#' @param outcome a single character string naming the level-1 outcome.
#' @param ci a value between 0 and 1 specifying the credible-interval size.
#'   Default `0.95`.
#' @param digits integer number of decimal places used when the result is
#'   printed. Default `3`.
#' @returns an object of class `blimp_rsquare`: a named list of numeric
#'   matrices, one for the total variance (`Total`) and one for each level
#'   (`Within` and `Between` for two-level models; `Level1`, `Level2`, and
#'   `Level3` for three-level models), whose rows are the variance sources and
#'   whose columns are the posterior summaries. The per-iteration variance
#'   components are stored in the `variances` attribute.
#' @references Rights, J. D., & Sterba, S. K. (2019). Quantifying explained
#'   variance in multilevel models: An integrative framework for defining
#'   R-squared measures. *Psychological Methods, 24*(3), 309--338.
#'
#'   Snijders, T. A. B., & Bosker, R. J. (2012). *Multilevel analysis: An
#'   introduction to basic and advanced multilevel modeling* (2nd ed.). Sage.
#' @seealso [`simple_effects`], [`summary`]
#' @examplesIf has_blimp()
#' \dontrun{
#' mydata <- rblimp_sim(
#'     c(
#'         '[team] u0 ~ normal(0, 1)',
#'         '[team] u1 ~ normal(0, 0.2)',
#'         '[team] w ~ normal(0, 1)',
#'         'x ~ normal(0, 1)',
#'         'y ~ normal(u0 + 0.5*w + (0.5 + u1)*x, 1)'
#'     ),
#'     n = c(100, 10),
#'     seed = 981273
#' )
#' m1 <- rblimp(
#'     data = mydata,
#'     clusterid = 'team',
#'     latent = 'team = b0 b1',
#'     center = 'groupmean = x; grandmean = w',
#'     model = '
#'         b0 ~ intercept w;
#'         b1 ~ intercept;
#'         b0 ~~ b1;
#'         y ~ intercept@b0 x@b1;',
#'     seed = 10972,
#'     burn = 2000,
#'     iter = 2000,
#'     nimps = 20
#' )
#' rsquare_mlm(m1, 'y')
#' }
#' @importFrom methods is
#' @importFrom stats median sd quantile
#' @export
rsquare_mlm <- function(model, outcome, ci = 0.95, digits = 3) {
    if (!is(model, 'blimp_obj')) throw_error(
        "{.arg model} is not a `blimp_obj`"
    )
    if (!is.character(outcome) || length(outcome) != 1 || is.na(outcome)) throw_error(
        "{.arg outcome} must be a single character string"
    )
    if (!is.numeric(ci) || length(ci) != 1 || ci >= 1.0 || ci <= 0.0) throw_error(
        "The {.arg ci} must be between 0 and 1"
    )
    if (length(model@imputations) == 0) throw_error(c(
        "The model has no saved imputations.",
        "i" = "Refit the model with {.arg nimps} (e.g., {.code nimps = 20})."
    ))

    parts <- rsquare_mlm_structure(model, outcome)
    v <- rsquare_mlm_components(model, parts)

    ci_p  <- (1 - ci) / 2
    probs <- c(ci_p, 1 - ci_p)
    fmt_pct <- function(p) paste0(formatC(100 * p, format = "g", digits = 4), "%")
    stat_names <- c("Estimate", "StdDev", fmt_pct(ci_p), fmt_pct(1 - ci_p))
    col_stats <- function(x) {
        q <- unname(quantile(x, probs, na.rm = TRUE))
        c(median(x, na.rm = TRUE), sd(x, na.rm = TRUE), q[1], q[2])
    }
    block <- function(rows) {
        rows <- rows[!vapply(rows, is.null, TRUE)]
        mat <- do.call(rbind, lapply(rows, col_stats))
        colnames(mat) <- stat_names
        mat
    }
    has <- function(x) any(abs(x) > 0)

    L <- parts$nlevels
    total <- v$total
    sfx <- function(l) if (L == 2) "" else paste0(" (level-", l, ")")

    # Total variance (Snijders & Bosker, eq. 7.9)
    rows <- list()
    for (l in seq_len(L)) {
        f <- v[[paste0("fixed_pred", l)]]
        if (l == 1 || has(f)) rows[[paste0("Fixed slopes (level-", l, " predictors)")]] <- f / total
    }
    if (has(v$fixed_pred_cov)) rows[["Fixed slopes (cross-level covariance)"]] <- v$fixed_pred_cov / total
    for (l in seq_len(L)[-1]) {
        s <- v[[paste0("slope", l)]]
        if (has(s)) rows[[paste0("Random slope variation", sfx(l))]] <- s / total
        rows[[paste0("Random intercept variation", sfx(l))]] <- v[[paste0("icept", l)]] / total
    }
    rows[["Level-1 residual"]] <- v$sigma2 / total
    out <- list(Total = block(rows))

    # Outcome variance at each level
    for (l in seq_len(L)) {
        f <- v[[paste0("fixed_var", l)]]
        s <- v[[paste0("slope_var", l)]]
        ic <- if (l == 1) v$sigma2 else v[[paste0("icept", l)]]
        den <- f + s + ic
        if (!has(den)) next
        rows <- list()
        rows[["Fixed slopes"]] <- f / den
        if (has(s)) {
            rows[["Random slope variation"]] <- s / den
            rows[["Fixed and random slopes"]] <- (f + s) / den
        }
        rows[[if (l == 1) "Level-1 residual" else "Random intercept variation"]] <- ic / den
        nm <- if (L == 2) c("Within", "Between")[l] else paste0("Level", l)
        out[[nm]] <- block(rows)
    }

    structure(
        out,
        class = "blimp_rsquare",
        outcome = outcome,
        structure = parts,
        variances = v,
        uncentered = attr(v, "uncentered"),
        nimps = length(model@imputations),
        ci = ci,
        digits = digits
    )
}

# Structure ===================================================================

#' Coefficient terms of an equation (`<dv> ~ <term>`), without standardized or
#' odds ratio rows. Matches the label prefix literally, so `dv` can contain
#' parentheses (e.g., `var(y)`).
#' @noRd
rsquare_mlm_eq_terms <- function(est_names, dv) {
    pre <- paste0(dv, " ~ ")
    tt <- substring(est_names[startsWith(est_names, pre)], nchar(pre) + 1)
    tt[!grepl(" \\((standardized|odds ratio)\\)$", tt)]
}

#' TRUE when a coefficient is fixed at 1: estimate 1 with no posterior
#' variation, as Blimp reports parameters fixed with `@1`.
#' @noRd
rsquare_mlm_fixed_one <- function(model, label) {
    j <- match(label, rownames(model@estimates))
    if (is.na(j)) return(FALSE)
    draws <- model@iterations[[j]]
    est <- model@estimates[j, ]
    sdv <- if ("StdDev" %in% names(est)) est[["StdDev"]] else stats::sd(draws)
    isTRUE(all(abs(draws - 1) < 1e-12)) && isTRUE(abs(sdv) < 1e-12)
}

#' Split a term into its factors and the cluster-level latent among them
#' (`x*b1` and `(x*b1)` give predictor `x` and latent `b1`; `(x*z)*b1` gives
#' predictors `x` and `z`). Returns NULL when no factor is a latent; errors
#' when more than one is.
#' @noRd
rsquare_mlm_split_latent <- function(term, latents) {
    f <- rsquare_mlm_factors(term)
    is_lat <- f %in% latents
    if (!any(is_lat)) return(NULL)
    if (sum(is_lat) > 1) throw_error(
        "The term {.val {term}} is a product of random effects, which is not supported"
    )
    list(latent = f[is_lat], pred = f[!is_lat])
}

#' Cluster identifiers ordered from level 2 up, after checking they are present,
#' complete, and nested (each level-2 cluster belongs to one level-3 cluster)
#' the same way in every imputation.
#' @noRd
rsquare_mlm_clusters <- function(model, frames) {
    ids <- diag_clusterids(model)
    if (length(ids) == 0 || length(ids) > 2) throw_error(
        "{.fn rsquare_mlm} requires a two- or three-level model ({.field CLUSTERID} with one or two identifiers)"
    )
    for (d in frames) {
        miss <- setdiff(ids, names(d))
        if (length(miss)) throw_error("The cluster identifier {.val {miss}} is not in the imputations")
        for (id in ids) if (anyNA(d[[id]])) throw_error(
            "The cluster identifier {.val {id}} has missing values"
        )
    }
    if (length(ids) == 2) {
        nested <- function(d, a, b) all(tapply(d[[b]], d[[a]], \(z) length(unique(z))) == 1)
        dirs <- vapply(frames, \(d) c(nested(d, ids[1], ids[2]), nested(d, ids[2], ids[1])), logical(2))
        if (any(dirs[1, ] != dirs[1, 1]) || any(dirs[2, ] != dirs[2, 1])) throw_error(
            "The cluster identifiers {.val {ids}} are nested differently across imputations"
        )
        ab <- dirs[1, 1]
        ba <- dirs[2, 1]
        if (ab && ba) throw_error(c(
            "The cluster identifiers {.val {ids}} have a one-to-one correspondence.",
            "i" = "The levels cannot be ordered; check {.field CLUSTERID}."
        ))
        if (!ab && !ba) throw_error(c(
            "The cluster identifiers {.val {ids}} are not nested.",
            "i" = "Each level-2 identifier must belong to a single level-3 cluster (use identifiers that are unique across level-3 clusters)."
        ))
        if (ba) ids <- rev(ids)
    }
    ids
}

#' Identify the fixed terms and the random effects at each level, after
#' checking that the model is within the supported scope.
#'
#' Starting from the outcome's equation, each latent variable whose
#' coefficient is fixed at 1 passes its predictor (1 for an intercept, x for a
#' slope) to its own equation. There, `Intercept` gives a fixed term (the
#' predictor with the intercept as its coefficient), another latent variable
#' with its coefficient fixed at 1 continues the chain, and any other observed
#' term gives a fixed product term (a cross-level interaction for a slope).
#' The latent variable's residual is a random effect at its cluster level,
#' multiplying the predictor.
#' @noRd
rsquare_mlm_structure <- function(model, outcome) {
    est_names <- rownames(model@estimates)
    frames <- imputation_frames(model)
    clusters <- rsquare_mlm_clusters(model, frames)
    lat_cluster <- diag_level2_latents(model)
    lat_cluster <- lat_cluster[lat_cluster %in% clusters]
    if (length(lat_cluster) == 0) throw_error(c(
        "No cluster-level latent variables were found.",
        "i" = "Use the latent variable specification (e.g., {.code latent = 'team = b0 b1'})."
    ))
    latents <- names(lat_cluster)
    lat_level <- stats::setNames(match(lat_cluster, clusters) + 1L, latents)

    # Outcome type and link: continuous (estimated residual variance), ordinal
    # (probit, latent response residual variance fixed at 1), or binary nominal
    # or logit() (logistic, residual variance fixed at pi^2/3)
    ob <- diag_outcome_base(outcome)
    if (ob$kind != "mean" || ob$base != outcome) throw_error(c(
        "{.fn rsquare_mlm} does not support transformed outcomes such as {.val {outcome}}",
        "i" = "For a logistic model, give the variable name (e.g., {.val {ob$base}})."
    ))
    if (tolower(outcome) %in% tolower(diag_discrete_vars(model, "count"))) throw_error(
        "{.fn rsquare_mlm} does not support count outcomes"
    )
    lhs <- unique(sub(" ~ .*$", "", grep(" ~ ", est_names, value = TRUE)))
    eq <- outcome
    link <- if (tolower(outcome) %in% tolower(diag_discrete_vars(model, "ordinal"))) "probit"
        else if (tolower(outcome) %in% tolower(diag_discrete_vars(model, "nominal"))) "logit"
        else "identity"
    if (paste0("logit(", outcome, ")") %in% lhs) {
        eq <- paste0("logit(", outcome, ")")
        link <- "logit"
    } else if (link == "logit" && !(outcome %in% lhs)) {
        pre <- paste0(outcome, ".")
        cats <- lhs[startsWith(lhs, pre) & grepl("^[0-9]+$", substring(lhs, nchar(pre) + 1))]
        if (length(cats) > 1) throw_error(c(
            "{.fn rsquare_mlm} supports binary nominal outcomes only.",
            "i" = "{.val {outcome}} has {length(cats)} category equations ({.val {cats}}), which cannot have category-specific random effects in the latent specification.",
            "i" = "Fit the model with the mixed-model syntax (e.g., {.code {outcome} ~ x | intercept}); Blimp prints a decomposition for each category."
        ))
        if (length(cats) == 1) eq <- cats
    }
    terms <- rsquare_mlm_eq_terms(est_names, eq)
    if (length(terms) == 0) {
        base <- vapply(lhs, \(x) diag_outcome_base(x)$base, "")
        if (any(base == outcome & lhs != outcome)) throw_error(c(
            "{.fn rsquare_mlm} does not support transformed outcomes.",
            "i" = "{.val {outcome}} is modeled as {.val {lhs[base == outcome & lhs != outcome]}}."
        ))
        throw_error("No regression coefficients were found for {.val {outcome}}")
    }

    # One level-1 outcome: other modeled variables must be constant within level-2 clusters
    tt <- diag_term_table(model)
    others <- setdiff(unique(tt$base[tt$kind == "mean"]), c(outcome, eq, latents))
    for (o in others) {
        col <- diag_resolve_column(o, frames[[1]])
        higher <- !is.na(col) && all(vapply(frames, \(d) {
            x <- suppressWarnings(as.numeric(d[[col]]))
            any(is.finite(x)) && rsquare_mlm_constant(x, d[[clusters[1]]])
        }, TRUE))
        if (!higher) throw_error(c(
            "{.fn rsquare_mlm} requires a model with one level-1 outcome.",
            "i" = "{.val {o}} is also modeled at level 1 (e.g., a mediation or vector autoregressive model)."
        ))
    }

    fixed <- list()    # each: list(expr = character vector of factors, coef = label)
    random <- list()   # each: list(expr = character vector of factors, latent = name, level = integer)
    visited <- character(0)
    follow <- function(lat, x) {
        if (lat %in% visited) throw_error(
            "The random effect {.val {lat}} enters the model more than once, which is not supported"
        )
        visited <<- c(visited, lat)
        for (t in rsquare_mlm_eq_terms(est_names, lat)) {
            lab <- paste0(lat, " ~ ", t)
            sl <- rsquare_mlm_split_latent(t, latents)
            if (t == "Intercept") {
                fixed[[length(fixed) + 1]] <<- list(expr = x, coef = lab)
            } else if (!is.null(sl) && length(sl$pred) == 0) {
                if (!rsquare_mlm_fixed_one(model, lab)) throw_error(c(
                    "{.val {lab}} links random effects with an estimated or non-unit coefficient.",
                    "i" = "{.fn rsquare_mlm} supports chains of random effects with coefficients fixed at 1 (e.g., {.code {lat} ~ intercept@{t}})."
                ))
                if (lat_level[[t]] <= lat_level[[lat]]) throw_error(
                    "{.val {lab}}: a random effect's intercept must be a random effect at a higher level"
                )
                follow(t, x)
            } else if (!is.null(sl)) {
                throw_error("{.val {lab}}: products with random effects in a random effect's equation are not supported")
            } else {
                fixed[[length(fixed) + 1]] <<- list(expr = c(x, t), coef = lab)
            }
        }
        if (paste0(lat, " residual variance") %in% est_names) {
            random[[length(random) + 1]] <<- list(expr = x, latent = lat, level = lat_level[[lat]])
        }
    }

    for (t in terms) {
        lab <- paste0(eq, " ~ ", t)
        sl <- rsquare_mlm_split_latent(t, latents)
        if (t == "Intercept") next
        if (is.null(sl)) {
            fixed[[length(fixed) + 1]] <- list(expr = t, coef = lab)
            next
        }
        if (!rsquare_mlm_fixed_one(model, lab)) throw_error(c(
            "{.val {lab}} enters a random effect with an estimated or non-unit coefficient.",
            "i" = "Label random intercepts and slopes with their coefficients fixed at 1 (e.g., {.code {outcome} ~ intercept@b0 x@b1})."
        ))
        follow(sl$latent, sl$pred)
    }

    # One random intercept at each level, and at least one in the model
    for (l in unique(vapply(random, `[[`, 1L, "level"))) {
        n_icept <- sum(vapply(random, \(r) r$level == l && length(r$expr) == 0, TRUE))
        if (n_icept > 1) throw_error(
            "{.fn rsquare_mlm} supports one random intercept per level; level {l} has {n_icept}"
        )
    }
    if (!any(vapply(random, \(r) length(r$expr) == 0, TRUE))) throw_error(c(
        "{.val {outcome}} must have a random intercept latent variable.",
        "i" = "Label the intercept with a cluster-level latent (e.g., {.code {outcome} ~ intercept@b0})."
    ))

    parts <- list(
        outcome = outcome,
        eq = eq,
        link = link,
        clusters = clusters,
        nlevels = length(clusters) + 1L,
        latents = latents,
        lat_level = lat_level,
        fixed = fixed,
        random = random,
        groupmean = diag_groupmean_vars(model),
        gm_level = rsquare_mlm_gm_level(diag_groupmean_vars(model), clusters, frames[[1]]),
        grandmean = rsquare_mlm_grandmean_vars(model),
        dummies = diag_discrete_vars(model, c("ordinal", "nominal")),
        defined = rsquare_mlm_definitions(model)
    )

    # No reachable predictor can depend on the outcome's own lag
    exprs <- as.character(c(
        unlist(lapply(fixed, `[[`, "expr")),
        unlist(lapply(random, `[[`, "expr"))
    ))
    vars <- as.character(unique(unlist(lapply(exprs, rsquare_mlm_term_vars, defined = parts$defined))))
    pre <- paste0(outcome, ".lag")
    own_lag <- startsWith(vars, pre) & grepl("^[0-9]*$", substring(vars, nchar(pre) + 1))
    if (any(own_lag)) throw_error(c(
        "{.fn rsquare_mlm} does not support a lagged outcome as a predictor.",
        "i" = "Autoregressive random slopes are not independent of the lagged predictor."
    ))
    parts
}

#' Factors of a term: the operands of `*`, looking through parentheses
#' (`(x*z)*b1` gives `x`, `z`, and `b1`; `(y - b0)*w` gives `y - b0` and `w`;
#' `(lag_y)` gives `lag_y`). Uses R's parser, not text splitting.
#' @noRd
rsquare_mlm_factors <- function(term) {
    ex <- diag_term_expr(term)
    if (is.null(ex)) return(term)
    out <- character(0)
    walk <- function(e) {
        while (is.call(e) && identical(e[[1]], as.name("("))) e <- e[[2]]
        if (is.call(e) && identical(e[[1]], as.name("*")) && length(e) == 3) {
            walk(e[[2]])
            walk(e[[3]])
        } else {
            out <<- c(out, gsub("`", "", paste(deparse(e, width.cutoff = 500L), collapse = "")))
        }
    }
    walk(ex)
    out
}

#' Cluster level at which a factor is centered by construction (its population
#' cluster means are zero): a group mean centered variable (`CENTER:
#' groupmean`, at the level of the group means used), or an expression `v - b`
#' where `b` is a cluster-level latent variable or the latent group mean of the
#' same variable, `v.mean[cluster]`, directly or through definition variables.
#' NA otherwise.
#' @noRd
rsquare_mlm_center_level <- function(factor, parts, seen = character(0)) {
    ex <- diag_term_expr(factor)
    while (is.call(ex) && identical(ex[[1]], as.name("("))) ex <- ex[[2]]
    f <- if (is.name(ex)) as.character(ex) else gsub("`", "", factor)
    if (f %in% parts$groupmean) return(parts$gm_level[[f]])
    if (f %in% names(parts$defined) && !f %in% seen) {
        return(rsquare_mlm_center_level(parts$defined[[f]], parts, c(seen, f)))
    }
    if (!is.call(ex) || !identical(ex[[1]], as.name("-")) || length(ex) != 3) return(NA_integer_)
    b <- gsub("`", "", paste(deparse(ex[[3]]), collapse = ""))
    if (b %in% names(parts$lat_level)) return(as.integer(parts$lat_level[[b]]))
    # a latent group mean of the same variable: v - v.mean[cluster]
    m <- regmatches(b, regexec("^(.+)\\.mean\\[(.+)\\]$", b))[[1]]
    v <- if (is.name(ex[[2]])) gsub("`", "", as.character(ex[[2]])) else ""
    if (length(m) == 3L && m[2] == v && m[3] %in% parts$clusters) return(match(m[3], parts$clusters) + 1L)
    NA_integer_
}

#' Variables a term depends on, following definition variables recursively.
#' Errors on circular definitions.
#' @noRd
rsquare_mlm_term_vars <- function(term, defined, seen = character(0)) {
    ex <- diag_term_expr(term)
    vars <- if (is.null(ex)) term else all.vars(ex)
    out <- character(0)
    for (v in vars) {
        if (v %in% names(defined)) {
            if (v %in% seen) throw_error(
                "The definition variable {.val {v}} is defined in terms of itself"
            )
            out <- c(out, v, rsquare_mlm_term_vars(defined[[v]], defined, c(seen, v)))
        } else {
            out <- c(out, v)
        }
    }
    unique(out)
}

#' Level of the latent group means used to center each group mean centered
#' variable: the lowest cluster level with a saved `<x>.mean[<cluster>]` column.
#' @noRd
rsquare_mlm_gm_level <- function(vars, clusters, data) {
    out <- integer(0)
    for (x in vars) {
        hit <- which(paste0(x, ".mean[", clusters, "]") %in% names(data))
        if (length(hit)) out[x] <- hit[1] + 1L
    }
    out
}

#' Predictors centered at their grand means (`CENTER: grandmean`), parsed the
#' same way as `diag_groupmean_vars()`.
#' @noRd
rsquare_mlm_grandmean_vars <- function(model) {
    cen <- model@syntax$center
    if (is.null(cen)) return(character(0))
    lines <- sub("#.*$", "", unlist(strsplit(paste(as.character(cen), collapse = "\n"), "\n", fixed = TRUE)))
    out <- character(0)
    for (p in unlist(strsplit(paste(lines, collapse = " "), ";", fixed = TRUE))) {
        if (!grepl("=", p, fixed = TRUE)) next
        if (tolower(trimws(sub("=.*$", "", p))) != "grandmean") next
        vars <- unlist(strsplit(trimws(sub("^[^=]*=", "", p)), "\\s+"))
        out <- c(out, vars[nzchar(vars)])
    }
    unique(out)
}

#' Definition variables from the DEFINED VARIABLES section of the output
#' (e.g., `lag_y = y.lag - b0`). Returns a named character vector of expressions.
#' @noRd
rsquare_mlm_definitions <- function(model) {
    txt <- unlist(strsplit(paste(model@output, collapse = "\n"), "\n"))
    a <- grep("^\\s*DEFINED VARIABLES\\s*$", txt)
    out <- character(0)
    if (length(a) == 0) return(out)
    i <- a[1] + 1
    while (i <= length(txt) && nzchar(trimws(txt[i]))) {
        m <- regmatches(txt[i], regexec(
            "^\\s*\\[[0-9]+\\]\\s+([A-Za-z_][A-Za-z0-9_.]*)\\s*=\\s*(.+?)\\s*$", txt[i]
        ))[[1]]
        if (length(m) == 3L) out[m[2]] <- m[3]
        i <- i + 1
    }
    out
}

#' Residual variance label of the outcome: `<y> residual variance`, or, when
#' the level-1 residual variance differs across clusters (heterogeneous
#' variance or a variance model), Blimp's average residual variance
#' `<y> Variance Mean`.
#' @noRd
rsquare_mlm_resid_label <- function(est_names, outcome) {
    for (lab in paste(outcome, c("residual variance", "Variance Mean"))) {
        if (lab %in% est_names) return(lab)
    }
    throw_error("Cannot find the residual variance of {.val {outcome}}")
}

# Components ==================================================================

#' Compute the variance components for every iteration.
#'
#' Snijders and Bosker (2012, eq. 7.9) for the total, and a split of the
#' predictor covariance matrix into within- and between-cluster parts for the
#' outcome variance at each level. All quantities are linear in the random
#' effect covariance elements, so each imputation's moments give weight
#' vectors that are applied to a block of draws at once. Each imputation is
#' paired with an equal, consecutive block of iterations.
#' @noRd
rsquare_mlm_components <- function(model, parts) {
    est_names <- rownames(model@estimates)
    iter <- model@iterations
    draws <- function(label) {
        j <- match(label, est_names)
        if (is.na(j)) throw_error("Cannot find the parameter {.val {label}} in the model")
        iter[[j]]
    }
    cov_draws <- function(a, b) {
        if (a == b) return(draws(paste0(a, " residual variance")))
        j <- match(c(paste0("Cov( ", a, ", ", b, " )"), paste0("Cov( ", b, ", ", a, " )")), est_names)
        j <- j[!is.na(j)]
        if (length(j) == 0) return(rep(0, nrow(iter)))
        iter[[j[1]]]
    }

    nd <- nrow(iter)
    L <- parts$nlevels
    key <- function(expr) paste(expr, collapse = "*")

    # Predictor terms (fixed terms and random slope predictors), keyed by expression
    exprs <- list()
    for (f in parts$fixed) if (length(f$expr)) exprs[[key(f$expr)]] <- f$expr
    for (r in parts$random) if (length(r$expr)) exprs[[key(r$expr)]] <- r$expr
    keys <- names(exprs)

    # Fixed coefficients (terms with the same expression are added)
    fkeys <- unique(unlist(lapply(parts$fixed, \(f) if (length(f$expr)) key(f$expr))))
    gamma <- matrix(0, nd, length(fkeys), dimnames = list(NULL, fkeys))
    for (f in parts$fixed) {
        if (!length(f$expr)) next
        k <- key(f$expr)
        gamma[, k] <- gamma[, k] + draws(f$coef)
    }

    # Random effects at each level: intercept first, then slopes
    rand <- list()
    for (l in seq_len(L)[-1]) {
        rl <- Filter(\(r) r$level == l, parts$random)
        if (!length(rl)) next
        ic <- Filter(\(r) length(r$expr) == 0, rl)
        sl <- Filter(\(r) length(r$expr) > 0, rl)
        lats <- c(vapply(ic, `[[`, "", "latent"), vapply(sl, `[[`, "", "latent"))
        K <- length(lats)
        Tm <- matrix(0, nd, K * K)
        for (a in seq_len(K)) for (b in seq_len(K)) Tm[, (b - 1) * K + a] <- cov_draws(lats[a], lats[b])
        rand[[as.character(l)]] <- list(
            level = l, has_icept = length(ic) == 1, K = K, T = Tm,
            slopes = vapply(sl, \(r) key(r$expr), "")
        )
    }

    sigma2 <- switch(parts$link,
        identity = draws(rsquare_mlm_resid_label(est_names, parts$eq)),
        probit = rep(1, nd),
        logit = rep(pi^2 / 3, nd)
    )

    # Predictor moments from each imputation, and the level of each term
    frames <- imputation_frames(model)
    moments <- lapply(frames, rsquare_mlm_moments, parts = parts, exprs = exprs)
    term_level <- if (length(keys)) {
        apply(do.call(rbind, lapply(moments, `[[`, "level")), 2, min)
    } else integer(0)

    # Level-1 terms that are not centered within clusters (reported in a note)
    uncentered <- keys[term_level[keys] == 1 &
        apply(do.call(rbind, lapply(moments, \(mo) is.na(mo$centered[keys]))), 2, any)]

    # Equal, consecutive blocks of iterations for each imputation
    M <- length(moments)
    imp <- ((seq_len(nd) - 1) * M) %/% nd + 1

    out <- list()
    for (l in seq_len(L)) {
        out[[paste0("fixed_pred", l)]] <- numeric(nd)
        out[[paste0("fixed_var", l)]] <- numeric(nd)
        out[[paste0("slope_var", l)]] <- numeric(nd)
        if (l > 1) {
            out[[paste0("slope", l)]] <- numeric(nd)
            out[[paste0("icept", l)]] <- numeric(nd)
        }
    }
    out$fixed_pred_cov <- numeric(nd)
    quad <- function(G, S) rowSums((G %*% S) * G)

    for (mi in seq_len(M)) {
        rows <- which(imp == mi)
        if (!length(rows)) next
        mo <- moments[[mi]]

        # Fixed part, allocated by the level of each predictor term
        if (length(fkeys)) {
            G <- gamma[rows, , drop = FALSE]
            S <- mo$cov[fkeys, fkeys, drop = FALSE]
            tot <- quad(G, S)
            alloc <- 0
            for (l in seq_len(L)) {
                k <- fkeys[term_level[fkeys] == l]
                if (length(k)) {
                    fl <- quad(G[, k, drop = FALSE], S[k, k, drop = FALSE])
                    out[[paste0("fixed_pred", l)]][rows] <- fl
                    out[[paste0("fixed_var", l)]][rows] <- fl
                    alloc <- alloc + fl
                }
            }
            out$fixed_pred_cov[rows] <- tot - alloc
        }

        # Random part at each higher level: weights on the vectorized covariance matrix
        for (r in rand) {
            K <- r$K
            hi <- as.integer(r$has_icept)
            si <- if (length(r$slopes)) hi + seq_along(r$slopes) else integer(0)
            mu <- numeric(K)
            if (length(si)) mu[si] <- mo$mean[r$slopes]
            if (hi) mu[1] <- 1
            # intercept piece: z' T z at the slope predictors' means, z = (1, mu)
            w_icept <- as.vector(outer(mu, mu))
            out[[paste0("icept", r$level)]][rows] <- drop(r$T[rows, , drop = FALSE] %*% w_icept)
            if (length(si)) {
                Sig <- matrix(0, K, K)
                Sig[si, si] <- mo$cov[r$slopes, r$slopes, drop = FALSE]
                out[[paste0("slope", r$level)]][rows] <- drop(r$T[rows, , drop = FALSE] %*% as.vector(Sig))
                # level tables: slope variation allocated by the level of the slope
                # predictors (pairs of predictors at different levels enter the total only)
                slev <- term_level[r$slopes]
                for (l in unique(slev)) {
                    idx <- si[slev == l]
                    Sl <- matrix(0, K, K)
                    Sl[idx, idx] <- Sig[idx, idx]
                    out[[paste0("slope_var", l)]][rows] <- out[[paste0("slope_var", l)]][rows] +
                        drop(r$T[rows, , drop = FALSE] %*% as.vector(Sl))
                }
            }
        }
    }

    out$sigma2 <- sigma2
    fixed_total <- Reduce(`+`, lapply(seq_len(L), \(l) out[[paste0("fixed_pred", l)]])) + out$fixed_pred_cov
    rand_total <- Reduce(`+`, lapply(seq_len(L)[-1], \(l) out[[paste0("slope", l)]] + out[[paste0("icept", l)]]))
    out$total <- fixed_total + rand_total + sigma2
    structure(as.data.frame(out), uncentered = uncentered)
}

# Data ========================================================================

#' Build the evaluation environment for one imputed data set (categories as
#' numeric codes, from `imputation_frames()`).
#'
#' Cluster-level latents are available by name (from `<latent>.latent`), lagged
#' variables as `<x>.lag` (Blimp saves them as `<x>.lag1`), group mean centered
#' variables as deviations from their latent group means
#' (`<x>.mean[<cluster>]`, at the lowest cluster level that has them), grand
#' mean centered variables as deviations from their means in the imputed data,
#' and definition variables by name (the saved column when Blimp saves one,
#' otherwise evaluated in the order Blimp lists them).
#' @noRd
rsquare_mlm_frame <- function(data, parts) {
    env <- as.list(data)
    for (lat in parts$latents) {
        col <- paste0(lat, ".latent")
        if (col %in% names(data)) env[[lat]] <- data[[col]]
    }
    for (col in grep("\\.lag1$", names(data), value = TRUE)) {
        base <- sub("1$", "", col)
        if (is.null(env[[base]])) env[[base]] <- data[[col]]
    }
    for (x in parts$groupmean) {
        lev <- parts$gm_level[x]
        mcol <- if (is.na(lev)) NA_character_ else paste0(x, ".mean[", parts$clusters[lev - 1L], "]")
        if (is.na(mcol) || !mcol %in% names(data) || !x %in% names(data)) throw_error(
            "Cannot find {.val {x}} and its latent group means in the imputations"
        )
        env[[x]] <- data[[x]] - data[[mcol]]
    }
    for (x in parts$grandmean) {
        cols <- if (endsWith(x, ".mean")) paste0(x, "[", parts$clusters, "]") else x
        cols <- cols[cols %in% names(data)]
        if (!length(cols)) throw_error(
            "Cannot find the grand mean centered variable {.val {x}} in the imputations"
        )
        for (col in cols) env[[col]] <- data[[col]] - mean(data[[col]], na.rm = TRUE)
    }
    for (d in names(parts$defined)) {
        if (d %in% names(data)) next
        ex <- diag_term_expr(parts$defined[[d]])
        val <- if (is.null(ex)) NULL else tryCatch(eval(ex, env, baseenv()), error = \(e) NULL)
        if (is.numeric(val) || is.logical(val)) env[[d]] <- val
    }
    env
}

#' Values of one term in an evaluation environment. A term is a saved column,
#' a dummy code `<v>.<k>` of a declared ordinal or nominal variable (category
#' code k), or an R expression of columns.
#' @noRd
rsquare_mlm_value <- function(term, env, dummies = character(0)) {
    if (!is.null(env[[term]])) return(as.numeric(env[[term]]))
    m <- regmatches(term, regexec("^(.+)\\.([0-9]+)$", term))[[1]]
    if (length(m) == 3L && tolower(m[2]) %in% tolower(dummies)) {
        base <- names(env)[tolower(names(env)) == tolower(m[2])][1]
        if (!is.na(base)) return(as.numeric(env[[base]] == as.numeric(m[3])))
    }
    ex <- diag_term_expr(term)
    val <- if (is.null(ex)) NULL else tryCatch(eval(ex, env, baseenv()), error = \(e) NULL)
    if (!is.numeric(val) && !is.logical(val)) throw_error(
        "Cannot compute the term {.val {term}} from the saved imputations"
    )
    as.numeric(val)
}

#' Values of a product of terms (a predictor times the predictors of its slope)
#' @noRd
rsquare_mlm_product <- function(expr, env, dummies) {
    fac <- unlist(lapply(expr, \(e) if (!is.null(env[[e]])) e else rsquare_mlm_factors(e)))
    Reduce(`*`, lapply(fac, rsquare_mlm_value, env = env, dummies = dummies))
}

#' TRUE when a variable is constant within every cluster (finite values only)
#' @noRd
rsquare_mlm_constant <- function(x, cluster) {
    ok <- is.finite(x)
    if (!any(ok)) return(FALSE)
    s <- tapply(x[ok], cluster[ok], \(z) diff(range(z)))
    all(s < 1e-8, na.rm = TRUE)
}

#' Covariance matrix, means, term levels, and centering for one imputed data
#' set. Records with a missing value on any term are dropped (the same records
#' for every term); infinite values and fewer than two usable records are
#' errors.
#' @noRd
rsquare_mlm_moments <- function(data, parts, exprs) {
    env <- rsquare_mlm_frame(data, parts)
    n <- nrow(data)
    out <- list(n = n, cov = matrix(0, 0, 0), mean = numeric(0), level = integer(0))
    ids <- lapply(parts$clusters, \(id) data[[id]])

    if (length(exprs)) {
        X <- do.call(cbind, lapply(names(exprs), \(k) {
            x <- rsquare_mlm_product(exprs[[k]], env, parts$dummies)
            if (length(x) == 1) x <- rep(x, n)
            if (length(x) != n) throw_error("The term {.val {k}} does not have one value per record")
            if (any(is.infinite(x))) throw_error("The term {.val {k}} has infinite values")
            if (!any(is.finite(x))) throw_error("The term {.val {k}} has no observed values in the imputations")
            x
        }))
        colnames(X) <- names(exprs)
        ok <- stats::complete.cases(X)
        if (sum(ok) < 2) throw_error("Fewer than two records have values on every predictor term")
        X <- X[ok, , drop = FALSE]
        idk <- lapply(ids, \(z) z[ok])
        N <- nrow(X)
        mu <- colMeans(X)
        out$mean <- mu
        out$cov <- crossprod(sweep(X, 2, mu)) / (N - 1)

        # Terms centered within clusters by construction: one factor centered at a
        # latent group mean, any other factors constant within those clusters
        cl <- vapply(names(exprs), \(k) {
            fac <- unlist(lapply(exprs[[k]], rsquare_mlm_factors))
            lev <- vapply(fac, rsquare_mlm_center_level, 1L, parts = parts)
            if (sum(!is.na(lev)) != 1) return(NA_integer_)
            c_lev <- lev[!is.na(lev)]
            rest <- fac[is.na(lev)]
            for (f in rest) {
                if (!rsquare_mlm_constant(rsquare_mlm_value(f, env, parts$dummies)[ok], idk[[c_lev - 1L]])) return(NA_integer_)
            }
            c_lev
        }, 1L)
        # terms whose cluster means are all equal in the data (no between-cluster
        # variation, e.g., centered before fitting or a balanced time variable)
        for (j in which(is.na(cl))) {
            cmj <- stats::ave(X[, j], idk[[1]])
            if (diff(range(cmj)) < 1e-8 * max(1, stats::sd(X[, j]))) cl[j] <- 2L
        }
        out$centered <- cl

        # Level of each term: the highest cluster level within which it is constant
        out$level <- vapply(colnames(X), \(k) {
            lev <- 1L
            for (l in seq_along(idk)) if (rsquare_mlm_constant(X[, k], idk[[l]])) lev <- l + 1L
            lev
        }, 1L)
        out$n <- N
    }
    out
}

# Printing ====================================================================

#' Render a `blimp_rsquare` object to the console, in the same house style as
#' [summary()] and [simple_effects()].
#' @noRd
render_rsquare <- function(x, digits = 3) {
    blocks <- names(x)
    all_mat <- do.call(rbind, unclass(x)[blocks])
    stat_names <- colnames(all_mat)
    values <- format_estimates(all_mat, digits)

    rnames <- paste0("   ", rownames(all_mat))
    nw <- max(nchar(rnames))
    rname_pad <- vapply(rnames, function(nm)
        paste0(nm, strrep(" ", max(0L, nw - nchar(nm)))), character(1), USE.NAMES = FALSE)

    parts <- attr(x, "structure")
    cli::cli_h2("R-Square Decomposition: {attr(x, 'outcome')}")
    for (l in seq_len(parts$nlevels)[-1]) {
        rl <- Filter(\(r) r$level == l, parts$random)
        desc <- vapply(rl, \(r) {
            if (length(r$expr) == 0) paste(r$latent, "(intercept)")
            else paste(r$latent, "for", sub("^[(](.*)[)]$", "\\1", paste(r$expr, collapse = "*")))
        }, "")
        lab <- if (parts$nlevels == 2) "Random effects" else
            paste0("Level-", l, " random effects (", parts$clusters[l - 1], ")")
        if (length(desc)) cli::cli_text("{lab}: {.field {desc}}")
    }
    cat("\n")

    cname_fmt <- vapply(seq_along(stat_names), function(i)
        format(stat_names[i], width = max(nchar(values[, i])), justify = "right"),
        character(1))
    cat(c(strrep(" ", nw), cname_fmt), fill = TRUE)

    titles <- c(
        Total = "Proportion of Total Variance",
        Within = "Proportion of Within-Cluster Variance",
        Between = "Proportion of Between-Cluster Variance",
        Level1 = "Proportion of Level-1 Variance",
        Level2 = "Proportion of Level-2 Variance",
        Level3 = "Proportion of Level-3 Variance"
    )
    ri <- 0L
    for (nm in blocks) {
        cli::cli_h3(titles[[nm]])
        for (r in seq_len(nrow(x[[nm]]))) {
            ri <- ri + 1L
            cat(paste0(rname_pad[ri], " "))
            cat(values[ri, , drop = FALSE], fill = TRUE)
        }
    }
    cli::cli_alert_info(
        "Predictor moments are computed from {attr(x, 'nimps')} imputed data sets, each approximately paired with an equal block of iterations."
    )
    link <- attr(x, "structure")$link
    if (identical(link, "probit")) cli::cli_alert_info(
        "Probit model: the level-1 residual variance of the latent response is fixed at 1."
    )
    if (identical(link, "logit")) cli::cli_alert_info(
        "Logistic model: the level-1 residual variance of the latent response is fixed at pi^2/3 = 3.29."
    )
    unc <- attr(x, "uncentered")
    if (length(unc)) cli::cli_alert_info(
        "Not centered within clusters: {unc}. {?Its/Their} full variance counts at level 1."
    )
    invisible(x)
}

#' Print method for `blimp_rsquare`
#' @param x A `blimp_rsquare` object from [`rsquare_mlm`].
#' @param digits Integer number of decimal places. Defaults to the value stored
#'   on `x` (or 3).
#' @param ... Unused.
#' @return `x`, invisibly.
#' @exportS3Method print blimp_rsquare
print.blimp_rsquare <- function(x, digits = attr(x, "digits"), ...) {
    if (is.null(digits)) digits <- 3
    render_rsquare(x, digits)
    invisible(x)
}

# LOADER FOR USE OUTSIDE RBLIMP ----

# when the file is sourced (not part of the package), keep its functions in a
# private environment whose parent is rblimp's namespace, so they can use the
# package's internal helpers but find their own functions first (rblimp now
# has internal functions with the same names)
if (identical(environment(), globalenv())) {
    .rsq_env <- new.env(parent = asNamespace('rblimp'))
    .rsq_fns <- c('rsquare_mlm', grep('^rsquare_mlm_', ls(), value = TRUE),
                  'render_rsquare', 'print.blimp_rsquare')
    for (.f in .rsq_fns) {
        .fn <- get(.f)
        environment(.fn) <- .rsq_env
        assign(.f, .fn, envir = .rsq_env)
        assign(.f, .fn)
    }
    rm(.f, .fn, .rsq_fns, .rsq_env)
}
