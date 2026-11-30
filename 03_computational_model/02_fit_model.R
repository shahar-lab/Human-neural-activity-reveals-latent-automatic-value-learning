# Step 3.2 - fit the reinforcement-learning model (Results, "Computational modeling";
# Methods, "Computational Model" and "Bayesian parameter estimation")
#
# Two models, each fitted hierarchically to Tel Aviv, Leiden and both sites combined:
#   full       rewards update card AND location values; choice weighs both
#              (w_card, w_location) plus perseveration (rho_card, rho_location)
#   card_only  identical, but w_location is fixed to 0 (Supplementary Note 3)
#
# In:  per-site filtered trials (outputs/01_preprocessing/, or the trial columns
#      of data/behavior/{site}_trials.csv when step 1 was not re-run)
# Out: outputs/03_computational_model/
#        fits/{site}_{model}/            cmdstan draws (CSV, several GB each)
#        {site}_{model}_parameters.csv   subject-level posterior summaries
#        {site}_{model}_loo.rds          PSIS-LOO object
#        {site}_full_w_location_draws.csv
# Runtime: hours per fit (6 fits). Set FITS below to run a subset.

source("setup.R")

FITS <- expand.grid(site = c(SITES, "combined"), model = names(MODELS), stringsAsFactors = FALSE)

trial_columns <- c("subject", "trial", "card_left", "card_right", "ch_card", "ch_location",
                   "selected_offer", "scaled_reward")

read_filtered <- function(site) {
  f <- input_path("01_preprocessing", paste0(site, "_trials_filtered.csv"),
                  file.path("behavior", paste0(site, "_trials.csv")))
  read_csv(f, show_col_types = FALSE) %>% select(all_of(trial_columns))
}

site_data <- function(site) {
  if (site == "combined") bind_rows(lapply(SITES, read_filtered)) else read_filtered(site)
}

for (i in seq_len(nrow(FITS))) {
  site  <- FITS$site[i]
  model <- FITS$model[i]
  name  <- paste0(site, "_", model)
  message("==== Fitting ", name)

  sd_list <- prepare_standata(site_data(site))
  fit <- fit_stan(model, sd_list$standata, output_path("03_computational_model", "fits", name))
  print(fit$diagnostic_summary())

  write_csv(summarise_subject_parameters(fit, sd_list$subjects),
            output_path("03_computational_model", paste0(name, "_parameters.csv")))
  saveRDS(compute_loo(fit, sd_list$standata),
          output_path("03_computational_model", paste0(name, "_loo.rds")))
  if (model == "full") {
    write_csv(w_location_draws(fit, sd_list$subjects),
              output_path("03_computational_model", paste0(site, "_full_w_location_draws.csv")))
  }
}
