benchmark_dmi_models <- function(X, y, groups, k = 5L, r = 30L, seed = 2026L,
                                 h_formulas = NULL,
                                 fitness = 1L:6L,
                                 svm_cost = 10^(-1:3),
                                 svm_gamma = 10^(-3:1),
                                 verbose = TRUE, ...) {
  X_df  <- as.data.frame(X)
  X_mat <- as.matrix(X_df)
  y_vec <- as.double(y)
  n     <- nrow(X_df)

  fitness <- as.integer(fitness)
  if (length(fitness) < 1L || any(is.na(fitness)) || any(!(fitness %in% 1L:6L))) {
    stop("fitness must be an integer vector with values in 1:6.")
  }
  gp_names <- paste0("GPF", fitness)

  if (is.null(h_formulas)) {
    cols <- colnames(X_df)
    bw_col   <- if ("meanbw" %in% cols) "meanbw" else if ("bw" %in% cols) "bw" else cols[1]
    mbw_col  <- if ("meanbw075" %in% cols) "meanbw075" else paste0("I(", bw_col, "^0.75)")
    adg_col  <- if ("adg" %in% cols) "adg" else NULL
    conc_col <- if ("con_level" %in% cols) "con_level" else if ("week" %in% cols) "week" else NULL

    h_formulas <- list(
      CE1 = stats::as.formula(paste("DMI ~", bw_col)),
      CE2 = stats::as.formula(paste("DMI ~", mbw_col))
    )
    if (!is.null(adg_col)) {
      h_formulas$CE3 <- stats::as.formula(paste("DMI ~", bw_col, "+", adg_col))
      h_formulas$CE4 <- stats::as.formula(paste("DMI ~", mbw_col, "+", adg_col))
      if (!is.null(conc_col)) {
        h_formulas$CE5 <- stats::as.formula(paste("DMI ~", bw_col, "+", adg_col, "+", conc_col))
      }
    }
    h_formulas$FMLR <- stats::as.formula("DMI ~ .")
  }

  has_earth  <- requireNamespace("earth", quietly = TRUE)
  has_e1071  <- requireNamespace("e1071", quietly = TRUE)
  has_ranger <- requireNamespace("ranger", quietly = TRUE)
  has_rf     <- requireNamespace("randomForest", quietly = TRUE)
  has_xgb    <- requireNamespace("xgboost", quietly = TRUE)
  has_rpart  <- requireNamespace("rpart", quietly = TRUE)
  has_pls    <- requireNamespace("pls", quietly = TRUE)

  model_names <- c(gp_names, names(h_formulas), "SMLR")
  if (has_pls)   model_names <- c(model_names, "PLS")
  if (has_rpart) model_names <- c(model_names, "CART")
  if (has_earth) model_names <- c(model_names, "MARS")
  if (has_e1071) model_names <- c(model_names, "SVR")
  if (has_ranger || has_rf) model_names <- c(model_names, "RF")
  if (has_xgb)   model_names <- c(model_names, "XGB")

  total_time <- stats::setNames(numeric(length(model_names)), model_names)
  n_fits     <- stats::setNames(integer(length(model_names)), model_names)

  oof_accum    <- stats::setNames(lapply(model_names, function(x) numeric(n)), model_names)
  fold_records <- list()

  set.seed(seed)
  for (rep_i in seq_len(r)) {
    if (verbose && (rep_i == 1L || rep_i %% 5L == 0L || rep_i == r)) {
      message(sprintf("Benchmark progress: repeat %d / %d (%d-fold)...", rep_i, r, k))
    }

    obs_folds <- make_balanced_group_folds(groups, k = k)
    k_eff <- max(obs_folds)
    rep_preds <- stats::setNames(lapply(model_names, function(x) numeric(n)), model_names)

    for (f in seq_len(k_eff)) {
      tr <- which(obs_folds != f)
      te <- which(obs_folds == f)
      X_tr_m <- X_mat[tr, , drop = FALSE]; X_te_m <- X_mat[te, , drop = FALSE]
      X_tr_d <- X_df[tr, , drop = FALSE];  X_te_d <- X_df[te, , drop = FALSE]
      y_tr   <- y_vec[tr]
      g_tr   <- groups[tr]
      tr_h_df <- cbind(DMI = y_tr, X_tr_d)

      # 1. GP variants (GPF1..GPF6)
      for (fi in seq_along(fitness)) {
        f_id  <- fitness[fi]
        gp_nm <- gp_names[fi]
        t0 <- proc.time()[["elapsed"]]
        fit_gp <- gp_fit(X_tr_m, y_tr, groups = g_tr,
                         fitness = f_id, seed = seed + rep_i * 100L + f, ...)
        rep_preds[[gp_nm]][te] <- stats::predict(fit_gp, X_te_m)
        total_time[gp_nm] <- total_time[gp_nm] + (proc.time()[["elapsed"]] - t0)
        n_fits[gp_nm] <- n_fits[gp_nm] + 1L
      }

      # 2. Classical Equations (CE1-CE5) and Full MLR (FMLR with backward AIC)
      for (hid in names(h_formulas)) {
        t0 <- proc.time()[["elapsed"]]
        fit_h <- stats::lm(h_formulas[[hid]], data = tr_h_df)
        if (hid %in% c("FMLR", "H6")) {
          fit_h <- MASS::stepAIC(fit_h, direction = "backward", trace = 0)
        }
        rep_preds[[hid]][te] <- as.numeric(stats::predict(fit_h, newdata = X_te_d))
        total_time[hid] <- total_time[hid] + (proc.time()[["elapsed"]] - t0)
        n_fits[hid] <- n_fits[hid] + 1L
      }

      # 3. Stepwise MLR (SMLR: both-direction AIC selection from null to full)
      t0 <- proc.time()[["elapsed"]]
      null_lm <- stats::lm(DMI ~ 1, data = tr_h_df)
      full_lm <- stats::lm(DMI ~ ., data = tr_h_df)
      fit_step <- MASS::stepAIC(
        null_lm,
        scope = list(lower = stats::formula(null_lm), upper = stats::formula(full_lm)),
        direction = "both",
        trace = 0
      )
      rep_preds[["SMLR"]][te] <- as.numeric(stats::predict(fit_step, newdata = X_te_d))
      total_time["SMLR"] <- total_time["SMLR"] + (proc.time()[["elapsed"]] - t0)
      n_fits["SMLR"] <- n_fits["SMLR"] + 1L

      # 4. Partial Least Squares Regression (PLS)
      if (has_pls) {
        t0 <- proc.time()[["elapsed"]]
        nc <- min(3L, ncol(X_tr_d))
        fit_pls <- tryCatch(
          pls::plsr(DMI ~ ., data = tr_h_df, ncomp = nc, scale = TRUE, validation = "none"),
          error = function(e) pls::plsr(DMI ~ ., data = tr_h_df, ncomp = nc, scale = FALSE, validation = "none")
        )
        rep_preds[["PLS"]][te] <- as.numeric(stats::predict(fit_pls, newdata = X_te_d, ncomp = nc)[, 1, 1])
        total_time["PLS"] <- total_time["PLS"] + (proc.time()[["elapsed"]] - t0)
        n_fits["PLS"] <- n_fits["PLS"] + 1L
      }

      # 5. CART (Decision Tree via rpart)
      if (has_rpart) {
        t0 <- proc.time()[["elapsed"]]
        fit_cart <- rpart::rpart(
          DMI ~ ., data = tr_h_df,
          method = "anova",
          control = rpart::rpart.control(minbucket = 5)
        )
        rep_preds[["CART"]][te] <- as.numeric(stats::predict(fit_cart, newdata = X_te_d))
        total_time["CART"] <- total_time["CART"] + (proc.time()[["elapsed"]] - t0)
        n_fits["CART"] <- n_fits["CART"] + 1L
      }

      # 6. MARS (degree = 1, forward, nprune = 5)
      if (has_earth) {
        t0 <- proc.time()[["elapsed"]]
        m5 <- earth::earth(x = X_tr_d, y = y_tr, degree = 1, pmethod = "forward", nprune = 5)
        rep_preds[["MARS"]][te] <- as.numeric(stats::predict(m5, newdata = X_te_d))
        total_time["MARS"] <- total_time["MARS"] + (proc.time()[["elapsed"]] - t0)
        n_fits["MARS"] <- n_fits["MARS"] + 1L
      }

      # 7. Tuned SVR via study-grouped inner CV (cost & gamma)
      if (has_e1071) {
        t0 <- proc.time()[["elapsed"]]
        inner_k <- min(3L, length(unique(g_tr)))
        in_folds <- make_balanced_group_folds(g_tr, k = inner_k)
        best_err <- Inf
        best_c <- svm_cost[1L]
        best_g <- svm_gamma[1L]

        for (cc in svm_cost) {
          for (gg in svm_gamma) {
            in_oof <- numeric(length(tr))
            ok <- TRUE
            for (inf in seq_len(inner_k)) {
              itr <- which(in_folds != inf)
              ite <- which(in_folds == inf)
              m_in <- tryCatch(
                e1071::svm(x = X_tr_m[itr, , drop = FALSE], y = y_tr[itr],
                           type = "eps-regression", kernel = "radial",
                           cost = cc, gamma = gg, scale = TRUE),
                error = function(e) NULL
              )
              if (is.null(m_in)) { ok <- FALSE; break }
              in_oof[ite] <- as.numeric(stats::predict(m_in, newdata = X_tr_m[ite, , drop = FALSE]))
            }
            if (ok) {
              er <- sqrt(mean((y_tr - in_oof)^2))
              if (is.finite(er) && er < best_err) {
                best_err <- er; best_c <- cc; best_g <- gg
              }
            }
          }
        }
        fit_svr <- e1071::svm(x = X_tr_m, y = y_tr, type = "eps-regression",
                              kernel = "radial", cost = best_c, gamma = best_g, scale = TRUE)
        rep_preds[["SVR"]][te] <- as.numeric(stats::predict(fit_svr, newdata = X_te_m))
        total_time["SVR"] <- total_time["SVR"] + (proc.time()[["elapsed"]] - t0)
        n_fits["SVR"] <- n_fits["SVR"] + 1L
      }

      # 8. Random Forest (RF)
      if (has_ranger) {
        t0 <- proc.time()[["elapsed"]]
        tr_rf <- cbind(y = y_tr, X_tr_d)
        fit_rf <- ranger::ranger(y ~ ., data = tr_rf, num.trees = 500, seed = seed + rep_i * 100L + f)
        rep_preds[["RF"]][te] <- stats::predict(fit_rf, data = X_te_d)$predictions
        total_time["RF"] <- total_time["RF"] + (proc.time()[["elapsed"]] - t0)
        n_fits["RF"] <- n_fits["RF"] + 1L
      } else if (has_rf) {
        t0 <- proc.time()[["elapsed"]]
        set.seed(seed + rep_i * 100L + f)
        fit_rf <- randomForest::randomForest(x = X_tr_d, y = y_tr, ntree = 500)
        rep_preds[["RF"]][te] <- as.numeric(stats::predict(fit_rf, newdata = X_te_d))
        total_time["RF"] <- total_time["RF"] + (proc.time()[["elapsed"]] - t0)
        n_fits["RF"] <- n_fits["RF"] + 1L
      }

      # 9. XGBoost (XGB)
      if (has_xgb) {
        t0 <- proc.time()[["elapsed"]]
        dtrain <- xgboost::xgb.DMatrix(data = X_tr_m, label = y_tr)
        dtest  <- xgboost::xgb.DMatrix(data = X_te_m)
        fit_xgb <- xgboost::xgb.train(
          params = list(objective = "reg:squarederror", max_depth = 3, eta = 0.1, nthread = 1),
          data = dtrain,
          nrounds = 100,
          verbose = 0
        )
        rep_preds[["XGB"]][te] <- as.numeric(stats::predict(fit_xgb, dtest))
        total_time["XGB"] <- total_time["XGB"] + (proc.time()[["elapsed"]] - t0)
        n_fits["XGB"] <- n_fits["XGB"] + 1L
      }
    }

    for (nm in model_names) {
      oof_accum[[nm]] <- oof_accum[[nm]] + rep_preds[[nm]] / r
      m <- calc_metrics(y_vec, rep_preds[[nm]])
      fold_records[[length(fold_records) + 1L]] <- data.frame(
        Model = nm, Repeat = rep_i,
        R2 = m["R2"], RMSE = m["RMSE"], MAE = m["MAE"], CCC = m["CCC"],
        stringsAsFactors = FALSE
      )
    }
  }

  rec_df <- do.call(rbind, fold_records)

  gp_means <- vapply(gp_names, function(gn) mean(rec_df$RMSE[rec_df$Model == gn]), numeric(1))
  best_gp_nm <- gp_names[which.min(gp_means)]
  gp_rep_rmse <- rec_df$RMSE[rec_df$Model == best_gp_nm]
  gp_ae <- abs(y_vec - oof_accum[[best_gp_nm]])

  classical_set <- setdiff(names(h_formulas), c("FMLR", "H6"))

  rows <- lapply(model_names, function(nm) {
    sub <- rec_df[rec_df$Model == nm, , drop = FALSE]
    pval <- if (nm == best_gp_nm) {
      NA_real_
    } else if (r >= 5L) {
      stats::wilcox.test(gp_rep_rmse, sub$RMSE, paired = TRUE)$p.value
    } else {
      stats::wilcox.test(gp_ae, abs(y_vec - oof_accum[[nm]]), paired = TRUE)$p.value
    }

    type_lbl <- if (nm %in% classical_set) {
      "Classical"
    } else if (nm %in% gp_names) {
      "GP"
    } else {
      "ML"
    }
    mean_ms <- (total_time[nm] / max(1L, n_fits[nm])) * 1000.0

    data.frame(
      Model = nm,
      Type = type_lbl,
      R2 = if (r > 1L) sprintf("%.4f +/- %.4f", mean(sub$R2), stats::sd(sub$R2)) else sprintf("%.4f", mean(sub$R2)),
      RMSE = if (r > 1L) sprintf("%.2f +/- %.2f", mean(sub$RMSE), stats::sd(sub$RMSE)) else sprintf("%.2f", mean(sub$RMSE)),
      MAE = if (r > 1L) sprintf("%.2f +/- %.2f", mean(sub$MAE), stats::sd(sub$MAE)) else sprintf("%.2f", mean(sub$MAE)),
      CCC = if (r > 1L) sprintf("%.4f +/- %.4f", mean(sub$CCC), stats::sd(sub$CCC)) else sprintf("%.4f", mean(sub$CCC)),
      Total_Sec = round(unname(total_time[nm]), 2),
      Mean_Fold_ms = round(unname(mean_ms), 1),
      Wilcoxon_p = round(pval, 4),
      RMSE_num = mean(sub$RMSE),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  })

  summary_df <- do.call(rbind, rows)
  summary_df <- summary_df[order(summary_df$RMSE_num), ]
  summary_df$RMSE_num <- NULL
  rownames(summary_df) <- NULL

  list(
    summary = summary_df,
    repeat_metrics = rec_df,
    oof_predictions = oof_accum,
    timings_sec = total_time,
    best_gp = best_gp_nm
  )
}
