plot_dmi_diagnostics <- function(y_true, y_pred, history_rmse = NULL,
                                 main_prefix = "") {
  y_true <- as.double(y_true)
  y_pred <- as.double(y_pred)
  resid  <- y_true - y_pred
  m      <- calc_metrics(y_true, y_pred)

  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op))

  if (is.null(history_rmse)) {
    graphics::par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.0, 1.5))
  } else {
    graphics::par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.0, 1.5))
  }

  prefix <- if (nzchar(main_prefix)) paste0(main_prefix, " - ") else ""

  lim <- range(c(y_true, y_pred), finite = TRUE)
  graphics::plot(
    y_pred, y_true,
    xlim = lim, ylim = lim,
    pch = 19, col = grDevices::rgb(0.12, 0.35, 0.62, 0.72),
    xlab = "Predicted DMI (g/day)",
    ylab = "Observed DMI (g/day)",
    main = paste0(prefix, "Observed vs. Predicted")
  )
  graphics::abline(0, 1, lty = 2, lwd = 1.6, col = "firebrick")
  fit_op <- stats::lm(y_true ~ y_pred)
  graphics::abline(fit_op, lty = 1, lwd = 1.6, col = "navy")
  graphics::legend(
    "topleft", bty = "n", cex = 0.85,
    legend = c(
      sprintf("R2   = %.3f", m["R2"]),
      sprintf("RMSE = %.1f g/d", m["RMSE"]),
      sprintf("MAE  = %.1f g/d", m["MAE"]),
      sprintf("CCC  = %.3f", m["CCC"])
    )
  )

  sd_r <- stats::sd(resid)
  ylim_r <- range(c(resid, -2.2 * sd_r, 2.2 * sd_r), finite = TRUE)
  graphics::plot(
    y_pred, resid,
    ylim = ylim_r,
    pch = 19, col = grDevices::rgb(0.18, 0.50, 0.35, 0.72),
    xlab = "Predicted DMI (g/day)",
    ylab = "Residuals (Observed - Predicted, g/day)",
    main = paste0(prefix, "Residuals vs. Predicted")
  )
  graphics::abline(h = 0, lty = 2, lwd = 1.5, col = "firebrick")
  graphics::abline(h = c(-2 * sd_r, 2 * sd_r), lty = 3, lwd = 1.2, col = "gray40")
  fit_res <- stats::lm(resid ~ y_pred)
  graphics::abline(fit_res, lty = 1, lwd = 1.4, col = "darkgreen")
  graphics::legend(
    "topright", bty = "n", cex = 0.82,
    legend = c(
      sprintf("Mean Bias = %.2f g/d", mean(resid)),
      sprintf("Slope     = %.3f", stats::coef(fit_res)[2])
    )
  )

  stats::qqnorm(
    resid,
    pch = 19, col = grDevices::rgb(0.45, 0.25, 0.55, 0.72),
    main = paste0(prefix, "Residual Normal Q-Q")
  )
  stats::qqline(resid, col = "firebrick", lwd = 1.6, lty = 2)

  if (!is.null(history_rmse)) {
    graphics::plot(
      seq_along(history_rmse), history_rmse,
      type = "l", lwd = 2, col = "navy",
      xlab = "Generation",
      ylab = "Best Training RMSE (g/day)",
      main = paste0(prefix, "GP Convergence")
    )
    graphics::grid()
  }

  invisible(m)
}

plot.gp_dmi <- function(x, X = NULL, y = NULL, breed = NULL, ...) {
  if (!is.null(X) && !is.null(y)) {
    preds <- stats::predict(x, newdata = X, breed = breed)
    plot_dmi_diagnostics(y, preds, history_rmse = x$history_rmse, ...)
  } else {
    graphics::plot(
      seq_along(x$history_rmse), x$history_rmse,
      type = "l", lwd = 2, col = "navy",
      xlab = "Generation",
      ylab = "Best Training RMSE (g/day)",
      main = "Multi-Gene GP Convergence Curve",
      ...
    )
    graphics::grid()
  }
  invisible(x)
}
