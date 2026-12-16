\name{gp_fit}
\alias{gp_fit}
\alias{print.gp_dmi}
\title{Fit a Ridge-Regularized Multi-Gene Genetic Programming Model for DMI Prediction}
\description{
  Evolves a symbolic Multi-Gene Genetic Programming (MGGP) model for Dry Matter
  Intake (DMI) prediction using a C++14, LAPACK (\code{dgelsd}) Ridge-regularized
  least-squares solver, Analytic Quotient division, configurable generalization
  fitness functions, and OpenMP parallel backend.
}
\usage{
gp_fit(X, y, breed = NULL, breed_m = NULL, pop_size = 200L, n_gen = 80L,
       n_genes = 4L, max_depth = 2L, parsimony = 1.5, lambda = 1.0,
       n_threads = 4L, seed = 42L, fitness = 1L, groups = NULL)

\method{print}{gp_dmi}(x, ...)
}
\arguments{
  \item{X}{Numeric matrix or data frame of biological predictors.}
  \item{y}{Numeric vector of observed Dry Matter Intake (g/day).}
  \item{breed}{Optional character or factor vector of animal breeds for Empirical Bayes target encoding.}
  \item{breed_m}{Optional numeric smoothing parameter for breed shrinkage.}
  \item{pop_size}{Integer; number of individuals in the GP population.}
  \item{n_gen}{Integer; number of evolutionary generations.}
  \item{n_genes}{Integer; number of symbolic sub-trees (genes) per individual.}
  \item{max_depth}{Integer; maximum initial tree depth per gene.}
  \item{parsimony}{Numeric; complexity penalty per tree node.}
  \item{lambda}{Numeric; L2 (Ridge) regularization penalty on gene weights (intercept unpenalized).}
  \item{n_threads}{Integer; number of OpenMP threads.}
  \item{seed}{Integer; random number generator seed.}
  \item{fitness}{Integer in \code{1:6} selecting the evolutionary fitness objective:
    \code{1} = Generalized Cross-Validation (GCV, default),
    \code{2} = closed-form Leave-One-Out CV (PRESS),
    \code{3} = small-sample AICc with effective degrees of freedom,
    \code{4} = Group-Robust RMSE (study-SD penalized),
    \code{5} = scale-adaptive Pseudo-Huber robust loss,
    \code{6} = classic training RMSE.}
  \item{groups}{Optional vector of study/group identifiers used when \code{fitness = 4}.}
  \item{x}{A fitted object of class \code{"gp_dmi"}.}
  \item{...}{Further arguments passed to or from other methods.}
}
\value{
  \code{gp_fit} returns an object of S3 class \code{"gp_dmi"} containing the evolved
  symbolic \code{expression}, \code{parsed_expr}, LAPACK-solved \code{beta} coefficients,
  \code{train_rmse}, \code{history_rmse}, \code{lambda}, \code{fitness},
  \code{fitness_name}, \code{features}, optional \code{breed_encoder}, and \code{call}.
  \code{print.gp_dmi} invisibly returns \code{x}.
}
