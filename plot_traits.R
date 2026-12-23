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
## ylab: label of the y axis for a single variable.
plot_traits <- function(x, variables = 1, ylab = "Distribution for mean") {
  if (all(is.numeric(variables))) {
    variables <- rownames(x$est)[variables]
  }
  stopifnot(is.character(variables), !anyNA(variables),
            length(variables) %in% 1:2,
            all(variables %in% rownames(x$est)))

  nj <- dim(x$cov)[[1]]
  ni <- dim(x$cov)[[3]]
  cols <- taxa_cols(ni)
  cov <- x$cov + 1e-12 * diag(nj) %o% rep(1, ni)

  if (length(variables) == 1) {
    mu <- x$est[variables, ]
    sd <- sqrt(x$cov[variables, variables, ])
    xval <- seq(min(mu - 3 * sd, na.rm = TRUE),
                max(mu + 3 * sd, na.rm = TRUE), length.out = 1000)
    yval <- sapply(seq_len(ni), function(i) stats::dnorm(xval, mu[i], sd[i]))
    graphics::matplot(x = xval, y = yval, type = "l", lty = "solid",
                      col = cols, ylab = "", xlab = "")
    axis_title(trait_label(variables, "model"), "x")
    axis_title(ylab, "y")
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
         xlab = "", ylab = "")
    axis_title(trait_label(variables[1], "model"), "x")
    axis_title(trait_label(variables[2], "model"), "y")
    for (i in seq_len(ni)) {
      graphics::lines(ellipse_i[, , i], col = cols[i])
      graphics::points(x$est[variables[1], i], x$est[variables[2], i],
                       pch = 3, col = cols[i])
    }
  }

  invisible(NULL)
}

## Title of the x or y axis, with smaller text if it does not fit in the panel
axis_title <- function(label, axis) {
  if (!nzchar(label)) return(invisible(NULL))
  cex <- graphics::par("cex.lab")
  available <- 0.95 * graphics::par("fin")[if (axis == "x") 1 else 2]
  width <- graphics::strwidth(label, units = "inches", cex = cex)
  cex <- cex * min(1, available / width)
  if (axis == "x") {
    graphics::title(xlab = label, cex.lab = cex)
  } else {
    graphics::title(ylab = label, cex.lab = cex)
  }
}

## Overlaid histograms, one per taxon, with the same colours as plot_traits.
##
## x: named list with a numeric vector of samples per taxon.
## Transparent fill with bar separators for up to 4 taxa, outlines only for more.
## log_x: bin and show x on a log axis (labels on the original scale).
plot_hist <- function(x, main = "", xlab = "", log_x = FALSE,
                      n_breaks = 30) {
  cols <- taxa_cols(length(x))
  alpha <- if (length(x) <= 4) 0.3 else 0
  fill <- grDevices::adjustcolor(cols, alpha.f = alpha)
  if (log_x) x <- lapply(x, log10)
  ## common breaks, so that the bars are comparable between taxa
  breaks <- pretty(range(unlist(x), finite = TRUE), n = n_breaks)
  h <- lapply(x, graphics::hist, breaks = breaks, plot = FALSE)
  plot(1, type = "n", xlim = range(breaks),
       ylim = c(0, 1.05 * max(sapply(h, function(hi) max(hi$counts)))),
       main = main, xlab = xlab, ylab = "", bty = "n",
       xaxt = if (log_x) "n" else "s")
  if (log_x) {
    at <- grDevices::axisTicks(range(breaks), log = TRUE, nint = 6)
    graphics::axis(1, at = log10(at),
                   labels = format(at, big.mark = ",", scientific = FALSE,
                                   trim = TRUE, drop0trailing = TRUE))
  }
  for (i in seq_along(h)) {
    keep <- h[[i]]$counts > 0
    graphics::rect(breaks[-length(breaks)][keep], 0, breaks[-1][keep],
                   h[[i]]$counts[keep], col = fill[i], border = NA)
  }
  ## vertical lines between bars, in between fill and outline in transparency
  if (alpha > 0) {
    inner <- breaks[-c(1, length(breaks))]
    for (i in seq_along(h)) {
      n <- h[[i]]$counts
      graphics::segments(inner, 0, inner, pmin(n[-1], n[-length(n)]),
                         col = grDevices::adjustcolor(cols[i], alpha.f = 0.5),
                         lwd = 1)
    }
  }
  ## outlines last, so that they are not covered by the other taxa
  for (i in seq_along(h)) {
    graphics::lines(rep(breaks, each = 2), c(0, rep(h[[i]]$counts, each = 2), 0),
                    col = cols[i], lwd = if (alpha == 0) 2.5 else graphics::par("lwd"))
  }
  invisible(NULL)
}

## Colours for up to 8 taxa (the maximum in the app), used by all plots:
## colour-blind safe Okabe-Ito palette without yellow (hard to see on white).
taxa_cols <- function(n) {
  cols <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7",  # blue, vermillion, green, purple
            "#E69F00", "#56B4E9", "#000000", "#999999")  # orange, sky blue, black, grey
  rep_len(cols, n)
}

## Complete figures, used for both the app and the pdf download ----------

## Height in pixels of the legend above the panels, with up to 4 taxa per row
legend_height <- function(n_taxa) 20 + 24 * ceiling(n_taxa / 4)

## Height in pixels of a figure with n panels
fig_height <- function(n_panels, n_taxa, n_cols = 3) {
  max(1, ceiling(n_panels / n_cols)) * 400 + legend_height(n_taxa)
}

## Set up the panels with space for the legend at the top. The figures have 72
## pixels per inch.
set_panels <- function(n_panels, n_taxa, n_cols = 3, mar = c(5, 5, 1, 2),
                       left = 0) {
  n_cols <- min(n_panels, n_cols)
  graphics::par(mfrow = c(ceiling(n_panels / n_cols), n_cols), mar = mar,
                omi = c(0, left, legend_height(n_taxa), 0) / 72,
                cex.axis = 1.3, cex.lab = 1.4, cex.main = 1.4, lwd = 1.5)
}

## Legend above the panels; has to be called after drawing all panels
draw_legend <- function(taxa) {
  graphics::par(fig = c(0, 1, 0, 1), omi = rep(0, 4), mar = rep(0, 4),
                cex = 1, new = TRUE)
  graphics::plot.new()
  graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  args <- list(x = "top", legend = taxa, fill = taxa_cols(length(taxa)),
               border = NA, bty = "n", ncol = min(length(taxa), 4), cex = 1.4)
  ## smaller text if long names do not fit
  width <- do.call(graphics::legend, c(args, plot = FALSE))$rect$w
  args$cex <- args$cex * min(1, 0.98 / width)
  do.call(graphics::legend, args)
  invisible(NULL)
}

## Distribution of each trait
draw_uni <- function(x, traits) {
  n_cols <- 3
  set_panels(length(traits), ncol(x$est), n_cols)
  for (i in seq_along(traits)) {
    ## title of the y axis only for the first panel in each row
    ylab <- if (i %% n_cols == 1) "Distribution for mean" else ""
    plot_traits(x, variables = traits[i], ylab = ylab)
  }
  draw_legend(colnames(x$est))
}

## Covariance of all pairs of traits
draw_bi <- function(x, traits) {
  combs <- utils::combn(traits, 2)
  set_panels(ncol(combs), ncol(x$est))
  for (i in seq_len(ncol(combs))) {
    plot_traits(x, variables = combs[, i])
  }
  draw_legend(colnames(x$est))
}

## Histograms of the derived quantities
##
## samples: list by taxon with a matrix (quantities x samples)
## info: data frame with the columns quantity, label and xlab
draw_derived <- function(samples, info) {
  n_cols <- 2
  set_panels(nrow(info), length(samples), n_cols, mar = c(5, 1, 3, 2),
             left = 48)
  for (i in seq_len(nrow(info))) {
    plot_hist(lapply(samples, function(x) x[info$quantity[i], ]),
              main = info$label[i],
              xlab = info$xlab[i],
              log_x = info$quantity[i] == "mature_biomass_per_recruit")
    if (i %% n_cols == 1) graphics::mtext("Frequency", 2, 3)
  }
  draw_legend(names(samples))
}
