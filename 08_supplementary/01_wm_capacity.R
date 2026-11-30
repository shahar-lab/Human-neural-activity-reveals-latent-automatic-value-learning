# Step 8.1 - working-memory capacity and w_location (Supplementary Note 8)
#
# Correlation between visual working-memory capacity (change-detection task,
# Cowan's K averaged over set sizes 4 and 8) and the posterior-mean w_location of
# the combined-data model. Bayesian correlation = residual correlation of a
# bivariate Gaussian model on the z-scored variables.
# Participants excluded on the WM task's own criteria (chance-level accuracy at
# set size 4, or > 1 loss of browser focus) have no capacity value.
#
# In:  data/behavior/participants.csv (wm_capacity), combined_full_parameters.csv
# Out: outputs/08_supplementary/wm_capacity_w_location*.csv, brms fit

source("setup.R")
library(brms)
options(brms.backend = "cmdstanr")

d <- read_csv(data_path("behavior", "participants.csv"), show_col_types = FALSE) %>%
  select(subject, wm_capacity) %>%
  inner_join(read_csv(model_file("combined_full_parameters.csv"), show_col_types = FALSE) %>%
               filter(parameter == "w_location") %>% select(subject, w_location = mean),
             by = "subject") %>%
  filter(!is.na(wm_capacity))
cat("N =", nrow(d), "\n")
print(cor.test(d$wm_capacity, d$w_location))

fit <- brm(
  bf(mvbind(z_wm, z_w_location) ~ 1) + set_rescor(TRUE),
  data   = d %>% mutate(z_wm = as.numeric(scale(wm_capacity)), z_w_location = as.numeric(scale(w_location))),
  family = gaussian(),
  prior  = c(prior(normal(0, 1), class = "Intercept", resp = "zwm"),
             prior(normal(0, 1), class = "Intercept", resp = "zwlocation"),
             prior(lkj(1), class = "rescor")),
  chains = 4, cores = N_CORES, warmup = 2000, iter = 4000, seed = SEED,
  file = output_path("08_supplementary", "wm_capacity_w_location_brms"), file_refit = "on_change"
)
summary <- summarise_posterior(as_draws_df(fit)$rescor__zwm__zwlocation, "r(WM capacity, w_location)")
print(summary)
write_csv(d, output_path("08_supplementary", "wm_capacity_w_location.csv"))
write_csv(summary, output_path("08_supplementary", "wm_capacity_w_location_summary.csv"))
