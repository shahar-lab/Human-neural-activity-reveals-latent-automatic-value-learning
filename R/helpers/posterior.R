# Reporting and plotting of posterior distributions (median, 95% HDI, probability of direction).

BASE_SIZE <- 13

`%||%` <- function(a, b) if (is.null(a)) b else a

fmt_pd <- function(pd) if (pd > 99.9) "~100%" else sprintf("%.1f%%", pd)

summarise_posterior <- function(draws, label = "") {
  hdi <- bayestestR::hdi(draws, ci = 0.95)
  tibble(
    term     = label,
    median   = median(draws),
    hdi_low  = hdi$CI_low,
    hdi_high = hdi$CI_high,
    pd       = 100 * max(mean(draws > 0), mean(draws < 0))
  )
}

# Density of the posterior with median, 85% and 95% intervals and a dashed line at 0.
plot_posterior <- function(draws, xlab, xlim = NULL) {
  med_val   <- median(draws)
  pd_val    <- 100 * max(mean(draws > 0), mean(draws < 0))
  dens      <- density(draws, n = 2048)
  zero_h    <- approx(dens$x, dens$y / max(dens$y), xout = 0)$y
  zero_h    <- if (is.na(zero_h)) 0 else zero_h

  p <- ggplot(data.frame(theta = draws), aes(x = theta, y = 0)) +
    ggdist::stat_slab(fill = "gray80") +
    ggdist::stat_pointinterval(.width = c(0.85, 0.95), point_size = 4, linewidth = c(2.5, 1.2)) +
    annotate("segment", x = 0, xend = 0, y = 0, yend = zero_h,
             linetype = "dashed", colour = "grey40", linewidth = 0.7) +
    annotate("segment", x = med_val, xend = med_val, y = 0, yend = 1.0,
             linetype = "dashed", colour = "grey65", linewidth = 0.4) +
    annotation_custom(grid::textGrob(
      label = sprintf("[median = %.2f, pd = %s]", med_val, fmt_pd(pd_val)),
      x = 0.5, y = 0.80, hjust = 0.5, vjust = 0,
      gp = grid::gpar(fontsize = BASE_SIZE - 2, col = "grey40"))) +
    labs(x = xlab) +
    theme_bw(base_size = BASE_SIZE) +
    theme(panel.grid = element_blank(), panel.border = element_blank(),
          axis.line.x = element_line(colour = "black"),
          axis.title.y = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), aspect.ratio = 0.7) +
    coord_cartesian(ylim = c(0, 1.6), clip = "on")
  if (!is.null(xlim)) p <- p + scale_x_continuous(limits = xlim)
  p
}

# brms conditional effect (line + 95% band) for one continuous predictor.
plot_conditional_effect <- function(fit, effect, xlab, ylab, xlim = NULL, ylim = NULL, points = NULL) {
  ce <- brms::conditional_effects(fit, effects = effect)[[1]]
  xlim <- xlim %||% range(ce[[effect]])
  ylim <- ylim %||% range(c(ce$lower__, ce$upper__))
  p <- ggplot(ce, aes(x = .data[[effect]], y = estimate__))
  if (!is.null(points)) p <- p + geom_point(data = points, aes(x = x, y = y), inherit.aes = FALSE,
                                            colour = "grey30", alpha = 0.6, size = 1.8)
  p +
    geom_ribbon(aes(ymin = lower__, ymax = upper__), fill = "grey80", alpha = 0.5) +
    geom_line(colour = "black", linewidth = 1) +
    coord_fixed(ratio = diff(xlim) / diff(ylim), xlim = xlim, ylim = ylim) +
    labs(x = xlab, y = ylab) +
    theme_bw(base_size = BASE_SIZE)
}
