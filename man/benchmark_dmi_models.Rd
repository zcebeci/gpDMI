\name{benchmark_dmi_models}
\alias{benchmark_dmi_models}
\title{Benchmark gpDMI Fitness Variants Against Classical Equations and Machine Learning Models}
\description{
  Evaluates \code{gpDMI} evolutionary fitness variants (\code{GPF1}--\code{GPF6})
  alongside classical animal nutrition regression equations (\code{CE1}--\code{CE5})
  and machine learning baselines including Full MLR with backward AIC (\code{FMLR}),
  Stepwise MLR (\code{SMLR}), Partial Least Squares (\code{PLS}), CART (\code{CART}),
  MARS (\code{MARS}, \code{degree = 1}, \code{nprune = 5}), study-grouped inner-CV tuned RBF-SVR (\code{SVR}),
  Random Forest (\code{RF}), and XGBoost (\code{XGB}) on identical balanced repeated
  study-based Group K-Fold splits (default \code{k = 5L, r = 30L}).
}
\usage{
benchmark_dmi_models(X, y, groups, k = 5L, r = 30L, seed = 2026L,
                     h_formulas = NULL, fitness = 1L:6L,
                     svm_cost = 10^(-1:3), svm_gamma = 10^(-3:1),
                     verbose = TRUE, ...)
}
\arguments{
  \item{X}{Numeric matrix or data frame of biological predictors.}
  \item{y}{Numeric vector of observed DMI.}
  \item{groups}{Vector of study or animal identifiers (e.g., \code{refID}).}
  \item{k}{Integer; number of Group K-Fold splits (default \code{5L}).}
  \item{r}{Integer; number of CV repeats (default \code{30L}).}
  \item{seed}{Integer; random seed.}
  \item{h_formulas}{Optional named list of formulas for classical \code{CE1}--\code{CE5} and \code{FMLR} models.}
  \item{fitness}{Integer vector in \code{1:6} specifying GP fitness variants (\code{GPF1}--\code{GPF6}).}
  \item{svm_cost}{Numeric vector of cost values for \code{tune.svm}.}
  \item{svm_gamma}{Numeric vector of gamma values for \code{tune.svm}.}
  \item{verbose}{Logical; print progress messages across repeats.}
  \item{...}{Additional arguments passed to \code{\link{gp_fit}}.}
}
\value{
  A list with \code{summary} (data frame sorted by mean RMSE with Mean +/- SD
  metrics, \code{Total_Sec}, \code{Mean_Fold_ms}, and paired Wilcoxon p-values
  against the best GP variant), \code{repeat_metrics}, \code{oof_predictions},
  \code{timings_sec}, and \code{best_gp}.
}
