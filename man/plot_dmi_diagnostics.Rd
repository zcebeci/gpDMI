\name{plot_dmi_diagnostics}
\alias{plot_dmi_diagnostics}
\alias{plot.gp_dmi}
\title{Publication-Ready Diagnostic Plots for DMI Prediction Models}
\description{
  Produces a multi-panel diagnostic figure including Observed vs. Predicted
  DMI, Residuals vs. Predicted DMI, Normal Q-Q plot, and optional GP convergence curve.
}
\usage{
plot_dmi_diagnostics(y_true, y_pred, history_rmse = NULL, main_prefix = "")
\method{plot}{gp_dmi}(x, X = NULL, y = NULL, breed = NULL, ...)
}
\arguments{
  \item{y_true}{Numeric vector of observed DMI values.}
  \item{y_pred}{Numeric vector of predicted DMI values.}
  \item{history_rmse}{Optional numeric vector of best RMSE per generation.}
  \item{main_prefix}{Optional character prefix for panel titles.}
  \item{x}{A fitted object of class \code{"gp_dmi"}.}
  \item{X}{Optional predictor matrix/data frame for generating diagnostic plots.}
  \item{y}{Optional observed DMI vector.}
  \item{breed}{Optional breed vector if the model used breed encoding.}
  \item{...}{Additional graphical arguments.}
}
\value{
  Invisibly returns performance metrics or the \code{"gp_dmi"} object.
}
