# Step 3.3 - model comparison (Supplementary Note 3)
#
# Does letting outcome-irrelevant location values influence choice improve
# out-of-sample prediction? Compares the full model with the card_only model
# (w_location = 0) by PSIS-LOO expected log predictive density (elpd), per
# site and for the combined data. "p_better" is the normal-approximation
# probability that the full model predicts better (pnorm(delta_elpd / SE)).
#
# In:  {site}_{model}_loo.rds (02_fit_model.R, or data/model/ from Zenodo)
# Out: outputs/03_computational_model/model_comparison.csv

source("setup.R")
library(loo)

comparison <- bind_rows(lapply(c(SITES, "combined"), function(site) {
  loo_full      <- readRDS(model_file(paste0(site, "_full_loo.rds")))
  loo_card_only <- readRDS(model_file(paste0(site, "_card_only_loo.rds")))
  cmp <- loo_compare(list(full = loo_full, card_only = loo_card_only))
  print(cmp)
  # elpd_diff is relative to the best model; express it as full minus card_only
  delta <- loo_full$estimates["elpd_loo", "Estimate"] - loo_card_only$estimates["elpd_loo", "Estimate"]
  se    <- cmp[2, "se_diff"]
  tibble(site = site, delta_elpd = delta, se = se, p_better = pnorm(delta / se))
}))

print(comparison)
write_csv(comparison, output_path("03_computational_model", "model_comparison.csv"))
