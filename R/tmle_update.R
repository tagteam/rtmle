### tmle_update.R --- 
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Jul  3 2024 (13:54) 
## Version: 
## Last-Updated: maj  4 2026 (12:02) 
##           By: Thomas Alexander Gerds
##     Update #: 64
#----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
tmle_update <- function(Y,
                        offset,
                        intervention_probs, 
                        outcome_free_and_uncensored,
                        intervention_match,
                        k,
                        regime,
                        clever_covariate = FALSE) {
    N <- length(Y)
    if (length(intervention_probs) == 0) intervention_probs <- rep(1,N)
    ## NOTE: the first clause !is.na(Y) removes those censored in current interval:
    subjects_with_weights <- !is.na(Y) & outcome_free_and_uncensored & as.vector(intervention_match)
    weights <- numeric(N)
    weights[subjects_with_weights] <- 1/intervention_probs[subjects_with_weights]
    if (anyNA(weights)) stop("NA in weights")
    if (clever_covariate) {
        return(stats::plogis(offset +
            tmle_fluctuation(Y, offset, weights, subjects_with_weights)))
    }
    if (any(weights > 0)) {
        f <- stats::as.formula("Y ~ -1 + S1 + offset(offset)")
        data.temp <- data.frame(Y, S1 = rep(1,N),offset)
        has_weight <- weights > 0
        weights <- as.vector(scale(weights[has_weight], center = FALSE))
        m <- stats::glm(formula = f,
                        family = stats::quasibinomial(),
                        data = data.frame(data.temp[has_weight, ],weights),
                        na.action = stats::na.pass,
                        weights = weights,
                        control = stats::glm.control(maxit = 100))
        Qstar <- stats::predict(m, newdata = data.temp, type = "response",
                               na.action = stats::na.pass)
    } else {
        Qstar <- stats::plogis(offset)
        attr(Qstar,"diagnostics") <- data.table(Function = 'rtmle::tmle_update',
                                                             Regime = regime,
                                                             Step = k,
                                                             Event = "No positive weights")
    }
    return(Qstar)
}

tmle_fluctuation <- function(Y, offset, covariates, rows, new_covariates = covariates) {
    design <- as.matrix(covariates)[rows, , drop = FALSE]
    if (!length(design) || !any(design != 0)) return(rep(0, NROW(new_covariates)))
    fit <- stats::glm.fit(design, Y[rows], offset = offset[rows],
                         family = stats::quasibinomial(), intercept = FALSE,
                         control = stats::glm.control(epsilon = 1e-12, maxit = 100))
    coefficients <- fit$coefficients
    coefficients[is.na(coefficients)] <- 0
    drop(as.matrix(new_covariates) %*% coefficients)
}



######################################################################
### tmle_update.R ends here
