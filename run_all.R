# Runs every R step in paper order (see README for what each step does).
#
# With the defaults, everything is recomputed from the Zenodo data except the
# hierarchical model fits: their compact outputs (subject parameters, LOO
# objects) and the trial-by-trial prediction errors are taken from Zenodo.
# Set the flags to TRUE to recompute them too (about a day, ~80 GB disk).

RUN_MODEL_FITS         <- FALSE   # 03_computational_model/02 + 04
RUN_PARAMETER_RECOVERY <- FALSE   # 03_computational_model/01 + 01b

steps <- c(
  "00_data/download_data.R",
  "01_preprocessing/behavior/01_create_trials.R",
  "02_task_design/02_plot_random_walk.R",
  if (RUN_PARAMETER_RECOVERY) c("03_computational_model/01_parameter_recovery.R",
                                "03_computational_model/01b_plot_parameter_recovery.R"),
  if (RUN_MODEL_FITS) "03_computational_model/02_fit_model.R",
  "03_computational_model/03_model_comparison.R",
  if (RUN_MODEL_FITS) "03_computational_model/04_extract_prediction_errors.R",
  "04_behavior/01_card_learning_accuracy.R",
  "04_behavior/02_stay_location_marker.R",
  "05_eeg_feature_specific_PEs/01_pe_card_location.R",
  "05_eeg_feature_specific_PEs/02_reward_q_values.R",
  "06_eeg_pe_interaction/01_pe_interaction.R",
  "07_latent_learning/01_cluster_effect_vs_wlocation.R",
  "08_supplementary/01_wm_capacity.R"
)

for (s in steps) {
  message("\n######## ", s)
  t0 <- Sys.time()
  source(s, local = new.env())
  message(sprintf("######## %s done in %.1f min", s, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
