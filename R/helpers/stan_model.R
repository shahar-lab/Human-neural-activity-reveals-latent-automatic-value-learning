# Helpers for the reinforcement-learning model (03_computational_model).
#
# Stan parameter names -> paper notation:
#   alpha_sbj        alpha           learning rate
#   beta_card_sbj    w_card          weight of card (outcome-relevant) values
#   beta_key_sbj     w_location      weight of location (outcome-irrelevant) values
#   explore_card_sbj rho_card        card perseveration (+) / switching (-)
#   explore_key_sbj  rho_location    location perseveration (+) / switching (-)

STAN_PARAMETERS <- c(
  alpha_sbj        = "alpha",
  beta_card_sbj    = "w_card",
  beta_key_sbj     = "w_location",
  explore_card_sbj = "rho_card",
  explore_key_sbj  = "rho_location"
)

MODELS <- c(full      = "03_computational_model/models/rl_card_location.stan",
            card_only = "03_computational_model/models/rl_card_only.stan")

# Stan data from a per-trial data frame (one row per valid trial).
# Rows are sorted by subject and trial, and subject_trial follows that row
# order, so every trial is fit with its own participant's parameters.
prepare_standata <- function(df) {
  df <- df %>% arrange(subject, trial)
  subjects <- unique(df$subject)
  list(
    subjects = subjects,
    trials   = df %>% select(subject, trial),
    standata = list(
      Ndata          = nrow(df),
      Nsubjects      = length(subjects),
      subject_trial  = match(df$subject, subjects),
      Narms          = 4,
      Nraffle        = 2,
      first_trial    = as.integer(df$subject != lag(df$subject, default = "")),
      card_left      = df$card_left,
      card_right     = df$card_right,
      ch_card        = df$ch_card,
      ch_key         = df$ch_location,
      selected_offer = df$selected_offer,
      scaled_reward  = df$scaled_reward
    )
  )
}

# Hierarchical fit: 4 chains x (2000 warm-up + 2000 samples), as in the paper.
# Draws are kept as cmdstan CSV files in out_dir (several GB per fit).
fit_stan <- function(model, standata, out_dir, iter_warmup = 2000, iter_sampling = 2000) {
  library(cmdstanr)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  mod <- cmdstan_model(MODELS[[model]])
  mod$sample(
    data            = standata,
    chains          = 4,
    parallel_chains = min(4, N_CORES),
    iter_warmup     = iter_warmup,
    iter_sampling   = iter_sampling,
    seed            = SEED,
    output_dir      = out_dir
  )
}

read_fit <- function(out_dir) {
  library(cmdstanr)
  as_cmdstan_fit(list.files(out_dir, pattern = "\\.csv$", full.names = TRUE))
}

# Subject-level posterior summaries in paper notation (one row per subject x parameter).
summarise_subject_parameters <- function(fit, subjects) {
  pars <- intersect(names(STAN_PARAMETERS), fit$metadata()$stan_variables)
  bind_rows(lapply(pars, function(p) {
    d <- fit$draws(variables = p, format = "draws_matrix")
    tibble(
      subject   = subjects,
      parameter = STAN_PARAMETERS[[p]],
      mean      = colMeans(d),
      sd        = apply(d, 2, sd),
      q2.5      = apply(d, 2, quantile, 0.025),
      q97.5     = apply(d, 2, quantile, 0.975)
    )
  }))
}

# Posterior draws of w_location, one column per subject.
w_location_draws <- function(fit, subjects) {
  d <- as.data.frame(unclass(fit$draws(variables = "beta_key_sbj", format = "draws_matrix")))
  names(d) <- subjects
  d
}

# PSIS-LOO on the pointwise log-likelihood. The first trial of each participant
# carries no likelihood (values are reset there) and is dropped.
compute_loo <- function(fit, standata) {
  library(loo)
  keep <- which(standata$first_trial != 1)
  ll <- fit$draws(variables = "log_lik", format = "draws_matrix")[, keep]
  loo(unclass(ll))
}

# Trial-by-trial posterior means of the prediction errors and chosen Q-values.
trial_estimates <- function(fit, trials) {
  m <- function(v) colMeans(fit$draws(variables = v, format = "draws_matrix"))
  trials %>% mutate(
    PE_card           = m("PE_card"),
    PE_location       = m("PE_key"),
    Q_card_chosen     = m("Qcard_ch"),
    Q_location_chosen = m("Qkey_ch")
  )
}
