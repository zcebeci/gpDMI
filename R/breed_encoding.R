encode_breed_eb <- function(breed, y, m = NULL) {
  b_chr <- as.character(breed)
  y_vec <- as.double(y)
  if (length(b_chr) != length(y_vec)) {
    stop("length(breed) must equal length(y).")
  }

  grand_mean <- mean(y_vec)
  counts <- tapply(y_vec, b_chr, length)
  means  <- tapply(y_vec, b_chr, mean)
  n_total <- length(y_vec)
  n_groups <- length(counts)

  if (is.null(m)) {
    if (n_groups > 1L && n_total > n_groups) {
      ss_within <- sum(tapply(y_vec, b_chr, function(v) sum((v - mean(v))^2)))
      ss_between <- sum(counts * (means - grand_mean)^2)
      ms_w <- ss_within / (n_total - n_groups)
      ms_b <- ss_between / (n_groups - 1L)
      n0 <- (n_total - sum(counts^2) / n_total) / (n_groups - 1L)
      var_b <- max(0, (ms_b - ms_w) / n0)
      m_est <- if (var_b > 1e-8) (ms_w / var_b) else 20.0
      m <- max(5.0, min(m_est, 100.0))
    } else {
      m <- 10.0
    }
  }

  eb_map <- (counts * means + m * grand_mean) / (counts + m)
  re_map <- eb_map - grand_mean

  structure(
    list(
      grand_mean = grand_mean,
      m          = as.double(m),
      eb_map     = eb_map,
      re_map     = re_map,
      counts     = counts
    ),
    class = "breed_eb_encoder"
  )
}

apply_breed_eb <- function(encoder, breed) {
  if (!inherits(encoder, "breed_eb_encoder")) {
    stop("encoder must be an object of class 'breed_eb_encoder'.")
  }
  b_chr <- as.character(breed)
  vals <- unname(encoder$eb_map[b_chr])
  vals[is.na(vals)] <- encoder$grand_mean
  as.double(vals)
}
