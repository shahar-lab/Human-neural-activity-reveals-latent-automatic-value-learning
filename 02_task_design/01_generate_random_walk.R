# Step 2.1 - how the payoff schedules were generated (Methods, Eqs. 1-2)
#
# Each card's mean payoff follows a beta random walk (volatility tau = 4), and
# the reward shown on each trial is drawn around that mean (noise omega = 3);
# both are scaled to 1-99 points. Two schedules were generated this way and
# counterbalanced across participants.
#
# The schedules actually used in the task are on Zenodo
# (data/behavior/randomwalk/); this script documents the procedure and writes a
# NEW example schedule to outputs/02_task_design/ - it does not reproduce the
# original draws.

source("setup.R")

n_trials <- 400
n_arms   <- 4
tau      <- 4
omega    <- 3
cards    <- c("circle", "square", "triangle", "star")

mean_payoff <- matrix(0, n_trials, n_arms, dimnames = list(NULL, cards))
reward      <- matrix(0, n_trials, n_arms, dimnames = list(NULL, cards))

draw_reward <- function(m) rbeta(length(m), 1 + m * exp(omega), 1 + (1 - m) * exp(omega))

mean_payoff[1, ] <- runif(n_arms, 0.01, 0.99)
reward[1, ]      <- draw_reward(mean_payoff[1, ])
for (t in 2:n_trials) {
  prev <- mean_payoff[t - 1, ]
  mean_payoff[t, ] <- rbeta(n_arms, 1 + prev * exp(tau), 1 + (1 - prev) * exp(tau))
  reward[t, ]      <- draw_reward(mean_payoff[t, ])
}

scale_points <- function(x) pmin(pmax(round(x * 100), 1), 99)

write_csv(data.frame(trial = 1:n_trials, scale_points(reward)),
          output_path("02_task_design", "example_randomwalk.csv"))
write_csv(data.frame(trial = 1:n_trials, scale_points(mean_payoff)),
          output_path("02_task_design", "example_randomwalk_means.csv"))
