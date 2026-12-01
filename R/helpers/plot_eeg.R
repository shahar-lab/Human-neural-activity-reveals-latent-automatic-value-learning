# Figures of the EEG encoding analyses (Figures 2, 3, S2-S4).
#
# Each panel: the first-level regression weight averaged over all electrodes
# (mean +- SEM across participants), significant clusters shaded with their
# permutation p-value, and below it the scalp distribution of the weight
# averaged over each significant cluster's time span.
# Plotted weights are the unscaled first-level betas (the per-participant SD
# scaling is applied only for the cluster statistics).

fmt_p <- function(p) ifelse(p < 0.001, "p<0.001", sprintf("p=%.3f", p))

sig_clusters <- function(pred_res) {
  sig <- pred_res$clusters %>% filter(significant)
  if (nrow(sig) == 0) return(NULL)
  bind_rows(lapply(seq_len(nrow(sig)), function(i) {
    t_idx <- which(colSums(pred_res$cid_obs == sig$cluster_id[i]) > 0)
    tibble(cluster_id = sig$cluster_id[i], start = min(pred_res$times[t_idx]),
           end = max(pred_res$times[t_idx]), p_perm = sig$p_perm[i])
  })) %>% arrange(start)
}

plot_topo <- function(betas, coords, title, colour_limits) {
  library(eegUtils)
  d <- betas %>% inner_join(coords %>% rename(electrode = label), by = "electrode") %>%
    filter(is.finite(beta))
  elec <- electrode_locations(data.frame(electrode = d$electrode, amplitude = d$beta),
                              custom_montage = d[, c("electrode", "x", "y", "z")])
  topo <- topoplot(elec, values = "amplitude", interp_limit = "head",
                   colour_limits = colour_limits, contours = FALSE) +
    ggtitle(title) + theme_void()
  # replace topoplot's own fill scale (a second scale added with + is ignored)
  topo$scales$scales <- Filter(function(s) !("fill" %in% s$aesthetics), topo$scales$scales)
  # topoplot() also sets a plot-level fill guide titled "Amplitude", which overrides scale guides
  topo + scale_fill_distiller(palette = "RdBu", limits = colour_limits, oob = scales::squish) +
    guides(fill = guide_colourbar(title = expression(beta ~ "(a.u.)")))
}

plot_encoding_panel <- function(res, predictor, title, colour, coords,
                                ylim = c(-1.1, 1.8), colour_limits = c(-1.1, 1.1)) {
  betas <- res$betas_subj %>% mutate(electrode = as.character(electrode))

  tc <- betas %>%
    group_by(subject, time) %>% summarise(beta = mean(.data[[predictor]], na.rm = TRUE), .groups = "drop") %>%
    group_by(time) %>% summarise(mean_beta = mean(beta), sem = sd(beta) / sqrt(n()), .groups = "drop")

  p <- ggplot(tc, aes(time, mean_beta)) +
    geom_ribbon(aes(ymin = mean_beta - sem, ymax = mean_beta + sem), alpha = 0.25, fill = colour) +
    geom_line(linewidth = 1.2, colour = colour) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), labels = seq(0, 1000, 200)) +
    labs(x = "Time from outcome (ms)", y = expression(beta ~ "(a.u.)"), title = title) +
    coord_cartesian(ylim = ylim, clip = "off") +
    theme_classic(base_size = 18)

  clusters <- sig_clusters(res[[predictor]])
  if (is.null(clusters)) return(p)

  for (i in seq_len(nrow(clusters))) {
    p <- p +
      annotate("rect", xmin = clusters$start[i], xmax = clusters$end[i], ymin = -Inf, ymax = Inf,
               alpha = 0.15, fill = colour) +
      annotate("text", x = mean(c(clusters$start[i], clusters$end[i])), y = ylim[2] * 0.9,
               label = fmt_p(clusters$p_perm[i]), size = 5, colour = colour)
  }

  topos <- lapply(seq_len(nrow(clusters)), function(i) {
    b <- betas %>%
      filter(time >= clusters$start[i], time <= clusters$end[i]) %>%
      group_by(electrode) %>% summarise(beta = mean(.data[[predictor]], na.rm = TRUE), .groups = "drop")
    plot_topo(b, coords, sprintf("%.0f–%.0f ms\n%s", clusters$start[i] * 1000, clusters$end[i] * 1000,
                                 fmt_p(clusters$p_perm[i])), colour_limits)
  })
  p / patchwork::wrap_plots(topos, nrow = 1) + patchwork::plot_layout(heights = c(3, 2))
}

# panels: named character vector predictor = title; colours: same names.
plot_encoding_figure <- function(res, panels, colours, coords, file, width, height = 6, ...) {
  library(patchwork)
  figs <- lapply(names(panels), function(p)
    plot_encoding_panel(res, p, panels[[p]], colours[[p]], coords, ...))
  fig <- wrap_plots(figs, nrow = 1)
  save_figure(file, fig, width = width, height = height)
  invisible(fig)
}
