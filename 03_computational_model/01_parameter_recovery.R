# Step 3.1 - parameter recovery (Methods, "Parameter recovery"; Figure SX)
#
# Simulates 76 agents on the task (400 trials, payoff schedule randomwalk1)
# with parameters drawn from
#   logit(alpha) ~ N(0, 1.5), w_card ~ N(3, 1.5), w_location ~ N(0.5, 1.5),
#   rho_card ~ N(0, 1.5), rho_location ~ N(0, 1.5)
# and fits the hierarchical model to the simulated choices.
#
# In:  data/behavior/randomwalk/randomwalk1.csv
# Out: outputs/03_computational_model/recovery_true_parameters.csv
#      outputs/03_computational_model/recovery_subject_estimates.csv
#      outputs/03_computational_model/recovery_population_draws.csv
# Runtime: several hours (one hierarchical fit). Plot: 01b_plot_parameter_recovery.R

source("setup.R")

n_subjects <- 76
n_trials   <- 400
n_arms     <- 4
n_raffle   <- 2

payoffs <- read.csv(data_path("behavior", "randomwalk", "randomwalk1.csv"))
# card order in the model: 1 circle, 2 star, 3 triangle, 4 square
ev <- as.matrix(payoffs[1:n_trials, c("circle", "star", "triangle", "square")]) / 100

mu_true    <- c(alpha = 0, w_card = 3, w_location = 0.5, rho_card = 0, rho_location = 0)
sigma_true <- c(alpha = 1.5, w_card = 1.5, w_location = 1.5, rho_card = 1.5, rho_location = 1.5)

true_parameters <- tibble(subject = sprintf("sim_%03d", 1:n_subjects))
for (p in names(mu_true)) {
  x <- mu_true[[p]] + sigma_true[[p]] * rnorm(n_subjects)
  true_parameters[[p]] <- if (p == "alpha") plogis(x) else x
}

simulate_agent <- function(par) {
  Q_cards <- rep(0.5, n_arms); Q_locations <- rep(0.5, n_raffle)
  E_cards <- rep(0, n_arms);   E_locations <- rep(0, n_raffle)
  out <- vector("list", n_trials)
  for (t in 1:n_trials) {
    offered <- sample(1:n_arms, 2)                     # random pair, random sides
    card_left <- offered[1]; card_right <- offered[2]
    Qnet <- par$w_card * Q_cards[c(card_left, card_right)] +
            par$w_location * Q_locations +
            E_cards[c(card_left, card_right)] + E_locations
    selected_offer <- rbinom(1, 1, plogis(Qnet[2] - Qnet[1]))   # 0 left, 1 right
    ch_card     <- if (selected_offer == 1) card_right else card_left
    ch_location <- selected_offer + 1
    reward <- ev[t, ch_card]
    Q_cards[ch_card]         <- Q_cards[ch_card]         + par$alpha * (reward - Q_cards[ch_card])
    Q_locations[ch_location] <- Q_locations[ch_location] + par$alpha * (reward - Q_locations[ch_location])
    E_cards <- rep(0, n_arms);   E_cards[ch_card] <- par$rho_card
    E_locations <- rep(0, n_raffle); E_locations[ch_location] <- par$rho_location
    out[[t]] <- data.frame(trial = t, card_left, card_right, ch_card, ch_location,
                           selected_offer, scaled_reward = reward)
  }
  bind_rows(out)
}

simulated <- bind_rows(lapply(1:n_subjects, function(i) {
  simulate_agent(true_parameters[i, ]) %>% mutate(subject = true_parameters$subject[i])
}))

sd_list <- prepare_standata(simulated)
fit <- fit_stan("full", sd_list$standata, output_path("03_computational_model", "fits", "recovery"))

write_csv(true_parameters, output_path("03_computational_model", "recovery_true_parameters.csv"))
write_csv(summarise_subject_parameters(fit, sd_list$subjects),
          output_path("03_computational_model", "recovery_subject_estimates.csv"))

mu_draws <- fit$draws(variables = c("mu_alpha", "mu_beta_card", "mu_beta_key",
                                    "mu_explore_card", "mu_explore_key"),
                      format = "draws_df") %>%
  as_tibble() %>%
  transmute(alpha = plogis(mu_alpha), w_card = mu_beta_card, w_location = mu_beta_key,
            rho_card = mu_explore_card, rho_location = mu_explore_key)
write_csv(mu_draws, output_path("03_computational_model", "recovery_population_draws.csv"))
