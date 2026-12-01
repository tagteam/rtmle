\name{learn_ipcw_glmnet}
\alias{learn_ipcw_glmnet}
\title{Penalized logistic regression for continuous-time IPCW}
\usage{
learn_ipcw_glmnet(character_formula, data, intervened_data, weights,
  lambda = 0.01, alpha = 1, save_fitted_objects = FALSE, reuse_fit = NULL)
}
\arguments{
\item{character_formula}{Regression formula as a character string.}
\item{data}{Training data.}
\item{intervened_data}{Prediction data.}
\item{weights}{Nonnegative inverse censoring weights in training row order.}
\item{lambda}{Nonnegative penalty strength.}
\item{alpha}{Elastic-net mixing parameter. One gives lasso and zero gives ridge.}
\item{save_fitted_objects}{Whether to return a reusable fit.}
\item{reuse_fit}{An earlier learner result containing a saved fit.}
}
\description{Fits a weighted binomial glmnet model to pseudo-outcomes in [0, 1].}
\value{A list of predictions, a fit summary and, if requested, a reusable fit.}
