# Step 3.1b - plot parameter recovery (Figure SX)
#
# A: population-level posteriors (grey) against the generating value (dashed)
# B: true vs recovered (posterior mean) subject-level parameters
#
# In:  outputs/03_computational_model/recovery_*.csv (01_parameter_recovery.R)
# Out: figures/FigSX_parameter_recovery.pdf

source("setup.R")
library(ggdist)
library(patchwork)

true_parameters <- read_csv(output_path("03_computational_model", "recovery_true_parameters.csv"), show_col_types = FALSE)
estimates       <- read_csv(output_path("03_computational_model", "recovery_subject_estimates.csv"), show_col_types = FALSE)
mu_draws        <- read_csv(output_path("03_computational_model", "recovery_population_draws.csv"), show_col_types = FALSE)

params    <- c("alpha", "w_card", "w_location", "rho_card", "rho_location")
mu_true   <- c(alpha = plogis(0), w_card = 3, w_location = 0.5, rho_card = 0, rho_location = 0)
labels    <- list(alpha = quote(alpha), w_card = quote(w["card"]), w_location = quote(w["location"]),
                  rho_card = quote(rho["card"]), rho_location = quote(rho["location"]))
xlims     <- list(alpha = c(0, 1), w_card = c(0, 6), w_location = c(-2, 2),
                  rho_card = c(-2, 2), rho_location = c(-2, 2))
col_true  <- "#2B4C8C"
theme_rec <- theme_bw(base_size = 13) + theme(panel.grid = element_blank())

p_pop <- lapply(params, function(p) {
  ggplot(data.frame(theta = mu_draws[[p]]), aes(x = theta, y = 0)) +
    stat_slab(fill = "gray80") +
    stat_pointinterval(point_interval = "median_hdi", .width = 0.95, point_size = 4, linewidth = 1.2) +
    geom_vline(xintercept = mu_true[[p]], linetype = "dashed", colour = col_true, linewidth = 1) +
    labs(x = labels[[p]]) +
    coord_cartesian(xlim = xlims[[p]], ylim = c(0, 1.3)) +
    theme_rec +
    theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), aspect.ratio = 0.7)
})

p_ind <- lapply(params, function(p) {
  d <- estimates %>% filter(parameter == p) %>%
    select(subject, recovered = mean) %>%
    left_join(true_parameters %>% select(subject, true = all_of(p)), by = "subject")
  lims <- range(c(d$true, d$recovered))
  ggplot(d, aes(true, recovered)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(colour = col_true, alpha = 0.7) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.2, vjust = 1.5,
             label = sprintf("r = %.2f", cor(d$true, d$recovered)), colour = "grey30") +
    coord_cartesian(xlim = lims, ylim = lims) +
    labs(x = bquote("true" ~ .(labels[[p]])), y = bquote("recovered" ~ .(labels[[p]]))) +
    theme_rec + theme(aspect.ratio = 1)
})

fig <- (wrap_plots(p_pop, ncol = 3) / wrap_plots(p_ind, ncol = 3)) +
  plot_annotation(tag_levels = list(c("A", rep("", 4), "B")))
save_figure("FigSX_parameter_recovery.pdf", fig, width = 11, height = 12)
