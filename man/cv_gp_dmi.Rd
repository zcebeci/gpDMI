\name{cv_gp_dmi}
\alias{cv_gp_dmi}
\alias{calc_metrics}
\title{Study-Based Group K-Fold Cross-Validation for gpDMI}
\description{
  Performs Group K-Fold cross-validation grouped by study identifier
  (\code{refID}) to prevent meta-analytic data leakage, reporting
  \eqn{R^2}, RMSE, MAE, and Lin's Concordance Correlation Coefficient (CCC).
}
\usage{
cv_gp_dmi(X, y, groups, breed = NULL, breed_m = NULL, k = 5L, ...)
calc_metrics(y_true, y_pred)
}
\arguments{
  \item{X}{Numeric matrix or data frame of predictors.}
  \item{y}{Numeric vector of observed DMI.}
  \item{groups}{Vector of study identifiers (e.g., \code{refID}).}
  \item{breed}{Optional vector of breed labels.}
  \item{breed_m}{Optional numeric shrinkage parameter for breed encoding.}
  \item{k}{Integer; number of folds.}
  \item{...}{Additional arguments passed to \code{\link{gp_fit}}.}
  \item{y_true}{Numeric vector of observed values.}
  \item{y_pred}{Numeric vector of predicted values.}
}
\value{
  A list containing out-of-fold \code{metrics}, \code{oof_pred}, and fitted
  fold \code{models}.
}
