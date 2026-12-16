make_balanced_group_folds <- function(groups, k = 5L) {
  g_chr  <- as.character(groups)
  counts <- table(g_chr)
  g_ids  <- names(counts)
  g_sz   <- as.integer(counts)
  ng     <- length(g_ids)
  k_eff  <- min(as.integer(k), ng)

  ord   <- order(-g_sz, stats::runif(ng))
  g_ids <- g_ids[ord]
  g_sz  <- g_sz[ord]

  fold_trt <- integer(k_eff)
  fold_st  <- integer(k_eff)
  fold_map <- stats::setNames(integer(ng), g_ids)

  for (i in seq_len(ng)) {
    min_t <- min(fold_trt)
    cand  <- which(fold_trt == min_t)
    if (length(cand) > 1L) {
      min_s <- min(fold_st[cand])
      cand  <- cand[fold_st[cand] == min_s]
    }
    chosen <- if (length(cand) == 1L) cand else sample(cand, 1L)
    fold_map[g_ids[i]] <- chosen
    fold_trt[chosen]   <- fold_trt[chosen] + g_sz[i]
    fold_st[chosen]    <- fold_st[chosen] + 1L
  }

  unname(fold_map[g_chr])
}

gp_fit <- function(X, y, breed = NULL, breed_m = NULL,
                   pop_size = 200L, n_gen = 80L, n_genes = 4L,
                   max_depth = 2L, parsimony = 1.5, lambda = 1.0,
                   n_threads = 4L, seed = 42L,
                   fitness = 1L, groups = NULL) {
  X_mat <- as.matrix(X)
  storage.mode(X_mat) <- "double"
  y_vec <- as.double(y)

  if (nrow(X_mat) < 2L || ncol(X_mat) < 1L) {
    stop("X must have at least 2 rows and 1 column.")
  }
  if (nrow(X_mat) != length(y_vec)) {
    stop("nrow(X) must equal length(y).")
  }
  if (any(!is.finite(X_mat)) || any(!is.finite(y_vec))) {
    stop("X and y must not contain NA, NaN, or Inf values.")
  }
  if (is.null(colnames(X_mat))) {
    colnames(X_mat) <- paste0("X", seq_len(ncol(X_mat)))
  }

  pop_size  <- as.integer(pop_size)[1L]
  n_gen     <- as.integer(n_gen)[1L]
  n_genes   <- as.integer(n_genes)[1L]
  max_depth <- as.integer(max_depth)[1L]
  lambda    <- as.double(lambda)[1L]

  if (is.na(pop_size) || pop_size < 1L || is.na(n_gen) || n_gen < 1L ||
      is.na(n_genes) || n_genes < 1L || is.na(max_depth) || max_depth < 1L) {
    stop("pop_size, n_gen, n_genes, and max_depth must be positive integers.")
  }
  if (!is.finite(lambda) || lambda < 0) {
    stop("lambda must be a finite non-negative number.")
  }

  fitness <- as.integer(fitness)[1L]
  if (is.na(fitness) || !(fitness %in% 1L:6L)) {
    stop("fitness must be an integer in 1:6 (1=GCV, 2=PRESS, 3=AICc, 4=GroupRobust, 5=PseudoHuber, 6=RMSE).")
  }
  fit_labels <- c("GCV", "PRESS", "AICc", "GroupRobust", "PseudoHuber", "RMSE")

  groups_int <- NULL
  if (!is.null(groups)) {
    if (length(groups) != length(y_vec)) {
      stop("length(groups) must equal length(y).")
    }
    groups_int <- as.integer(as.factor(groups)) - 1L
  }

  breed_encoder <- NULL
  if (!is.null(breed)) {
    breed_encoder <- encode_breed_eb(breed, y_vec, m = breed_m)
    breed_eb <- apply_breed_eb(breed_encoder, breed)
    X_mat <- cbind(X_mat, breed_eb = breed_eb)
  }

  raw <- .Call("C_gp_fit", X_mat, y_vec,
               pop_size, n_gen, n_genes, max_depth,
               as.double(parsimony)[1L], lambda,
               as.integer(n_threads)[1L], as.integer(seed)[1L],
               fitness, groups_int,
               PACKAGE = "gpDMI")

  structure(
    list(
      expression    = raw$expression,
      parsed_expr   = parse(text = raw$expression),
      beta          = raw$beta,
      train_rmse    = raw$rmse,
      history_rmse  = raw$history_rmse,
      lambda        = lambda,
      fitness       = fitness,
      fitness_name  = fit_labels[fitness],
      features      = colnames(X_mat),
      breed_encoder = breed_encoder,
      call          = match.call()
    ),
    class = "gp_dmi"
  )
}

predict.gp_dmi <- function(object, newdata, breed = NULL, ...) {
  is_unnamed_mat <- is.matrix(newdata) && is.null(colnames(newdata))
  df <- as.data.frame(newdata)

  if (!is.null(object$features)) {
    num_feats <- if (!is.null(object$breed_encoder)) {
      setdiff(object$features, "breed_eb")
    } else {
      object$features
    }
    if (is_unnamed_mat && ncol(df) == length(num_feats)) {
      colnames(df) <- num_feats
    }
  }

  if (!is.null(object$breed_encoder)) {
    b_vec <- if (!is.null(breed)) breed else df$breed
    if (is.null(b_vec)) {
      stop("Model was fitted with breed encoding; provide 'breed' or a 'breed' column in newdata.")
    }
    df$breed_eb <- apply_breed_eb(object$breed_encoder, b_vec)
  }

  preds <- as.numeric(eval(object$parsed_expr, envir = df, enclos = baseenv()))
  if (length(preds) == 1L && nrow(df) > 1L) {
    preds <- rep(preds, nrow(df))
  }
  preds
}

print.gp_dmi <- function(x, ...) {
  ver <- tryCatch(as.character(utils::packageVersion("gpDMI")), error = function(e) "")
  hdr <- if (nzchar(ver)) paste0(" (gpDMI v", ver, ")") else ""
  cat(paste0("Multi-Gene Genetic Programming DMI Model", hdr, "\n"))
  cat("Train RMSE:", round(x$train_rmse, 3), "| Ridge lambda:", x$lambda,
      "| Fitness:", x$fitness_name, paste0("(", x$fitness, ")"), "\n")
  if (!is.null(x$breed_encoder)) {
    cat("Breed Encoding: Empirical Bayes (m =", round(x$breed_encoder$m, 2), ")\n")
  }
  cat("Symbolic Equation:\n  DMI ~", x$expression, "\n")
  invisible(x)
}

calc_metrics <- function(y_true, y_pred) {
  err <- y_true - y_pred
  rmse <- sqrt(mean(err^2))
  mae  <- mean(abs(err))
  r2   <- 1 - sum(err^2) / sum((y_true - mean(y_true))^2)

  mu_t <- mean(y_true); mu_p <- mean(y_pred)
  v_t  <- stats::var(y_true); v_p <- stats::var(y_pred)
  cov_tp <- stats::cov(y_true, y_pred)
  ccc <- (2 * cov_tp) / (v_t + v_p + (mu_t - mu_p)^2)

  c(R2 = r2, RMSE = rmse, MAE = mae, CCC = ccc)
}

cv_gp_dmi <- function(X, y, groups, breed = NULL, breed_m = NULL, k = 5L, ...) {
  obs_folds <- make_balanced_group_folds(groups, k = k)
  k_eff <- max(obs_folds)

  oof_pred <- numeric(length(y))
  models <- vector("list", k_eff)

  for (f in seq_len(k_eff)) {
    tr <- which(obs_folds != f)
    te <- which(obs_folds == f)
    b_tr <- if (!is.null(breed)) breed[tr] else NULL
    b_te <- if (!is.null(breed)) breed[te] else NULL

    fit <- gp_fit(X[tr, , drop = FALSE], y[tr], breed = b_tr, breed_m = breed_m,
                  groups = groups[tr], ...)
    oof_pred[te] <- stats::predict(fit, X[te, , drop = FALSE], breed = b_te)
    models[[f]] <- fit
  }

  list(
    metrics  = calc_metrics(y, oof_pred),
    oof_pred = oof_pred,
    models   = models
  )
}
