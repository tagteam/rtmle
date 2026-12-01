#' Penalized logistic regression for continuous-time IPCW
#'
#' Fits a binomial glmnet model to the unweighted pseudo-outcome, using
#' inverse censoring probabilities as observation weights.
#' @inheritParams learn_ipcw_glm
#' @param lambda Nonnegative penalty strength.
#' @param alpha Elastic-net mixing parameter. One gives lasso and zero gives ridge.
#' @return A list with predicted values, a fit summary and, if requested, a reusable fit.
#' @export
learn_ipcw_glmnet <- function(character_formula, data, intervened_data, weights,
                             lambda = 0.01, alpha = 1, save_fitted_objects = FALSE,
                             reuse_fit = NULL) {
    if (is.null(reuse_fit)) {
        if (!is.numeric(weights) || length(weights) != nrow(data) ||
            any(!is.finite(weights) | weights < 0) || !any(weights > 0))
            stop("Supply one finite nonnegative weight per row and at least one positive weight.")
        if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda < 0)
            stop("lambda must be a finite nonnegative number.")
        if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1)
            stop("alpha must be between zero and one.")

        frame <- stats::model.frame(character_formula, data, na.action = stats::na.fail)
        y <- stats::model.response(frame)
        if (!is.numeric(y) || any(!is.finite(y) | y < 0 | y > 1))
            stop("The IPCW pseudo-outcome must be finite and between zero and one.")
        terms <- stats::delete.response(stats::terms(frame))
        x <- stats::model.matrix(terms, frame)
        if (!is.null(stats::model.offset(frame))) stop("Offsets are not supported.")
        keep <- weights > 0
        average <- stats::weighted.mean(y, weights)
        varying <- any(apply(x[keep, , drop = FALSE], 2L, function(z) any(z != z[1L])))
        if (!varying || average %in% c(0, 1)) {
            fit <- list(constant = average)
        } else {
            # Two columns retain fractional responses on the binomial scale.
            design <- if (ncol(x) == 1L) cbind(x, 0) else x
            model <- glmnet::glmnet(design[keep, , drop = FALSE],
                                    cbind(1 - y[keep], y[keep]), family = "binomial",
                                    weights = weights[keep], lambda = lambda, alpha = alpha,
                                    intercept = attr(terms, "intercept") == 1L)
            fit <- list(model = model, terms = terms, contrasts = attr(x, "contrasts"),
                        xlevels = lapply(Filter(is.factor, frame), levels))
        }
    } else {
        fit <- reuse_fit$fit
        if (is.null(fit)) stop("reuse_fit must contain a saved fit.")
    }
    if (!is.null(fit$constant)) {
        values <- rep(fit$constant, nrow(intervened_data))
        coefficients <- matrix(stats::qlogis(fit$constant), dimnames = list("(Intercept)", "Estimate"))
    } else {
        frame <- stats::model.frame(fit$terms, intervened_data, xlev = fit$xlevels,
                                    na.action = stats::na.fail)
        x <- stats::model.matrix(fit$terms, frame, contrasts.arg = fit$contrasts)
        if (ncol(x) == 1L) x <- cbind(x, 0)
        values <- as.numeric(stats::predict(fit$model, newx = x, type = "response"))
        coefficients <- as.matrix(stats::coef(fit$model))
    }
    result <- list(predicted_values = values, fit_summary = coefficients)
    if (isTRUE(save_fitted_objects)) result$fit <- fit
    result
}
