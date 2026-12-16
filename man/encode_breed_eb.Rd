\name{encode_breed_eb}
\alias{encode_breed_eb}
\alias{apply_breed_eb}
\title{Empirical Bayes Random-Effect Encoding for Breed}
\description{
  Computes shrinkage (Empirical Bayes / BLUP-like) target encodings for
  high-cardinality categorical breed variables in animal nutrition meta-analyses.
}
\usage{
encode_breed_eb(breed, y, m = NULL)
apply_breed_eb(encoder, breed)
}
\arguments{
  \item{breed}{Character or factor vector of breed names.}
  \item{y}{Numeric vector of observed DMI values (training set only).}
  \item{m}{Optional positive numeric smoothing parameter.}
  \item{encoder}{An object of class \code{"breed_eb_encoder"} returned by \code{encode_breed_eb}.}
}
\value{
  \code{encode_breed_eb} returns a \code{"breed_eb_encoder"} object.
  \code{apply_breed_eb} returns a numeric vector of encoded breed values.
}
