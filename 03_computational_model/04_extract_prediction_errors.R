# Step 3.4 - trial-by-trial prediction errors (Methods, "Bayesian parameter estimation")
#
# For every trial, averages the posterior draws of the two feature-specific
# prediction errors (PE_card, PE_location) and of the chosen card/location
# Q-values from the full-model fit of each site. These are the regressors of
# the EEG analyses (steps 5-7).
#
# In:  outputs/03_computational_model/fits/{site}_full/   (02_fit_model.R)
#      outputs/01_preprocessing/{site}_trials_filtered.csv (01_create_trials.R)
# Out: outputs/03_computational_model/{site}_trials.csv
#      (same layout as data/behavior/{site}_trials.csv on Zenodo)

source("setup.R")

for (site in SITES) {
  # same input as 02_fit_model.R (the Zenodo trial file minus its model columns if
  # step 1 was not run)
  trials <- read_csv(input_path("01_preprocessing", paste0(site, "_trials_filtered.csv"),
                                file.path("behavior", paste0(site, "_trials.csv"))),
                     show_col_types = FALSE) %>%
    select(-any_of(c("PE_card", "PE_location", "Q_card_chosen", "Q_location_chosen")))
  sd_list <- prepare_standata(trials)
  fit <- read_fit(output_path("03_computational_model", "fits", paste0(site, "_full")))

  estimates <- trial_estimates(fit, sd_list$trials)
  out <- trials %>%
    left_join(estimates, by = c("subject", "trial")) %>%
    arrange(subject, trial)
  stopifnot(!anyNA(out$PE_card), nrow(out) == nrow(trials))

  write_csv(out, output_path("03_computational_model", paste0(site, "_trials.csv")))
  message(site, ": ", nrow(out), " trials, ", n_distinct(out$subject), " participants")
}
