\name{predict.gp_dmi}
\alias{predict.gp_dmi}
\title{Predict Dry Matter Intake from a Fitted gp_dmi Model}
\description{
  Evaluates the evolved symbolic expression on new observations, automatically
  applying Empirical Bayes breed encoding when the model was fitted with breed information.
}
\usage{
\method{predict}{gp_dmi}(object, newdata, breed = NULL, ...)
}
\arguments{
  \item{object}{A fitted object of class \code{"gp_dmi"}.}
  \item{newdata}{A data frame or matrix containing the predictor columns.}
  \item{breed}{Optional vector of breed labels for new observations.}
  \item{...}{Further arguments passed to or from other methods.}
}
\value{
  A numeric vector of predicted Dry Matter Intake values.
}
