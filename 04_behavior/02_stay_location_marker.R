# Step 4.2 - model-independent marker of outcome-irrelevant learning (Figure 1C)
#
# On trials whose two offered cards both differ from the previous trial's
# offered cards, the previous reward is irrelevant to the current choice.
# If credit is assigned to the chosen location, a larger previous reward
# should make repeating the previous location more likely. Per site:
#   stay_location ~ previous reward + (previous reward | subject)
# (hierarchical Bayesian logistic regression; previous reward scaled 0.01-0.99)
#
# In:  per-site trials (data/behavior/{site}_trials.csv)
# Out: outputs/04_behavior/stay_location_{site}.rds, stay_location_summary.csv
#      figures/Fig1C_stay_location.pdf

source("setup.R")
library(brms)
library(patchwork)
options(brms.backend = "cmdstanr")

fits <- list()
for (site in SITES) {
  fits[[site]] <- brm(
    stay_location ~ scaled_reward_oneback + (scaled_reward_oneback | subject),
    data    = read_trials(site) %>% filter(!reoffer_ch_card, !reoffer_unch_card),
    family  = bernoulli(),
    prior   = prior(normal(0, 1), class = "b"),
    chains  = 4, cores = N_CORES, warmup = 2000, iter = 4000,
    control = list(adapt_delta = 0.99),
    seed    = SEED,
    file    = output_path("04_behavior", paste0("stay_location_", site)),
    file_refit = "on_change"
  )
}

draws   <- lapply(fits, function(f) as_draws_df(f)$b_scaled_reward_oneback)
summary <- bind_rows(lapply(SITES, function(s) summarise_posterior(draws[[s]], s)))
print(summary)
write_csv(summary, output_path("04_behavior", "stay_location_summary.csv"))

post_xlim <- c(-1, 1) * max(abs(unlist(draws))) * 1.05
panels <- lapply(SITES, function(s) {
  (plot_conditional_effect(fits[[s]], "scaled_reward_oneback", "Previous reward", "P(stay location)",
                          ylim = c(0.3, 0.6)) + ggtitle(SITE_LABELS[[s]])) /
    plot_posterior(draws[[s]], expression(beta["Previous reward"]), post_xlim)
})
save_figure("Fig1C_stay_location.pdf", wrap_plots(panels, nrow = 1), width = 8, height = 6)
