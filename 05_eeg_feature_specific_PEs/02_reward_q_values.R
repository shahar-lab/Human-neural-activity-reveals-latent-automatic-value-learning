# Step 5.2 - control for the correlation between the two PEs
# (Supplementary Note 5, Figure S4)
#
# Both PEs share the same reward (PE = reward - Q), so they correlate (r ~ .55).
# Re-parameterized first-level model, on both sites combined:
#   EEG ~ reward + Q_card(chosen) + Q_location(chosen)
# Opposite-signed Q-value effects mirror the opposite-signed PE effects of step 5.1.
#
# In:  data/eeg/, per-site trials with Q-values
# Out: outputs/05_eeg_feature_specific_PEs/clusterperm_reward_q_combined.rds, clusters_reward_q.csv
#      figures/FigS4_reward_q_combined.pdf

source("setup.R")

panels  <- c(scaled_reward = "Reward", Q_card_chosen = "Q card", Q_location_chosen = "Q location")
colours <- c(scaled_reward = "#E69F00", Q_card_chosen = "#56B4E9", Q_location_chosen = "#009E73")

comb <- load_eeg_combined()
message("Correlation of the regressors (trial level):")
print(round(cor(distinct(comb$data, subject, trial, scaled_reward, Q_card_chosen, Q_location_chosen) %>%
                  select(-subject, -trial)), 2))

res <- run_encoding_analysis(comb$data, names(panels), comb$coords)
saveRDS(res, output_path("05_eeg_feature_specific_PEs", "clusterperm_reward_q_combined.rds"))

tab <- cluster_table(res, "combined")
print(tab)
write_csv(tab, output_path("05_eeg_feature_specific_PEs", "clusters_reward_q.csv"))

plot_encoding_figure(res, panels, colours, comb$coords, file = "FigS4_reward_q_combined.pdf",
                     width = 14, ylim = c(-1.1, 1.1))
