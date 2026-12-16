## Plotting of predicted trait distributions.
##
## Adapted from phylosem:::plot.predict_phylosem (James-Thorson-NOAA/phylosem@dev,
## GPL-3), which is what fishtraitR:::plot.get_traits dispatches to. It is kept
## here so the app does not depend on phylosem: phylosem compiles a large TMB
## model on install, which runs out of memory on Posit Connect Cloud. Only the
## code path used by the app is kept (no observed data / tree overlay).
##
## x: list with `est` (traits x taxa matrix) and `cov` (traits x traits x taxa
##    array), as returned by fishtraitR.
plot_traits <- function(x, variables = 1, plot_legend = TRUE, legend_cex = 1) {
  if (all(is.numeric(variables))) {
    variables <- rownames(x$est)[variables]
  }
  stopifnot(is.character(variables), !anyNA(variables),
            length(variables) %in% 1:2,
            all(variables %in% rownames(x$est)))

  taxa <- dimnames(x$cov)[[3]]
  nj <- dim(x$cov)[[1]]
  ni <- dim(x$cov)[[3]]
  cols <- viridisLite::viridis(n = ni)
  cov <- x$cov + 1e-12 * diag(nj) %o% rep(1, ni)

  if (length(variables) == 1) {
    mu <- x$est[variables, ]
    sd <- sqrt(x$cov[variables, variables, ])
    xval <- seq(min(mu - 3 * sd, na.rm = TRUE),
                max(mu + 3 * sd, na.rm = TRUE), length.out = 1000)
    yval <- sapply(seq_len(ni), function(i) stats::dnorm(xval, mu[i], sd[i]))
    graphics::matplot(x = xval, y = yval, type = "l", lty = "solid",
                      col = cols, ylab = "Distribution for mean",
                      xlab = variables)
  } else {
    make_ellipse <- function(mu, Sigma, n = 200) {
      theta <- seq(0, 2 * pi, length.out = n)
      t(mu + t(chol(Sigma)) %*% rbind(cos(theta), sin(theta)))
    }
    ellipse_i <- array(NA, dim = c(200, 2, ni))
    for (i in seq_len(ni)) {
      ellipse_i[, , i] <- make_ellipse(x$est[variables, i],
                                       cov[variables, variables, i])
    }
    xylim <- apply(ellipse_i, MARGIN = 2, FUN = range, na.rm = TRUE)
    plot(1, type = "n", xlim = xylim[, 1], ylim = xylim[, 2],
         xlab = variables[1], ylab = variables[2])
    for (i in seq_len(ni)) {
      graphics::lines(ellipse_i[, , i], col = cols[i])
      graphics::points(x$est[variables[1], i], x$est[variables[2], i],
                       pch = 3, col = cols[i])
    }
  }

  if (isTRUE(plot_legend)) {
    graphics::legend("topright", fill = cols, legend = taxa, bty = "n",
                     cex = legend_cex)
  }
  invisible(NULL)
}
