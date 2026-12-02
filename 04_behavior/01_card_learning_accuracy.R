# Step 4.1 - participants learned the cards' values (Supplementary Note 2, Figure S2)
#
# Hierarchical Bayesian logistic regression, per site:
#   accuracy ~ |dEV| + (|dEV| || subject)
# accuracy = chose the card with the higher payoff on this trial (payoff schedule,
#            randomwalk{1,2}.csv; the reward a choice earns);
# |dEV| = absolute difference between the two offered cards' payoffs (points).
#
# In:  per-site trials (data/behavior/{site}_trials.csv)
# Out: outputs/04_behavior/accuracy_ev_{site}.rds, accuracy_ev_summary.csv
#      figures/FigS2_accuracy_ev.pdf

source("setup.R")
library(brms)
library(patchwork)
options(brms.backend = "cmdstanr")

fits <- list()
for (site in SITES) {
  fits[[site]] <- brm(
    accuracy ~ abs_diff_ev + (abs_diff_ev || subject),
    data    = read_trials(site),
    family  = bernoulli(),
    prior   = prior(normal(0, 1), class = "b"),
    chains  = 4, cores = N_CORES, warmup = 2000, iter = 4000,
    seed    = SEED,
    file    = output_path("04_behavior", paste0("accuracy_ev_", site)),
    file_refit = "on_change"
  )
}

draws   <- lapply(fits, function(f) as_draws_df(f)$b_abs_diff_ev)
summary <- bind_rows(lapply(SITES, function(s) summarise_posterior(draws[[s]], s)))
print(summary)
write_csv(summary, output_path("04_behavior", "accuracy_ev_summary.csv"))

post_xlim <- range(unlist(draws)) * c(0.95, 1.05)
panels <- lapply(SITES, function(s) {
  (plot_conditional_effect(fits[[s]], "abs_diff_ev", expression("|" * Delta * "EV|"), "Accuracy",
                          ylim = c(0.45, 0.95)) + ggtitle(SITE_LABELS[[s]])) /
    plot_posterior(draws[[s]], expression(beta["|" * Delta * "EV|"]), post_xlim)
})
save_figure("FigS2_accuracy_ev.pdf", wrap_plots(panels, nrow = 1), width = 8, height = 6)
