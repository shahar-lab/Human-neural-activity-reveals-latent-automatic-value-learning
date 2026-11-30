# Step 7.1 - latent learning in participants whose choices ignore location values
# (Results, "The human brain learns outcome-irrelevant values even when they are
# not used for choice"; Figure 4)
#
# A: posterior of each participant's w_location (influence of location values on choice)
# B: each participant's EEG encoding of PE_card x PE_location, averaged over the
#    electrodes x time points of the significant combined-data cluster (step 6),
#    regressed on w_location (Bayesian linear regression):
#       cluster effect ~ w_location
# C: the intercept = predicted EEG effect for a participant with w_location = 0
#
# In:  outputs/06_eeg_pe_interaction/clusterperm_interaction_combined.rds
#      combined_full_parameters.csv, combined_full_w_location_draws.csv (step 3 / Zenodo)
# Out: outputs/07_latent_learning/cluster_effect_vs_wlocation.csv, ..._summary.csv, brms fit
#      figures/Fig4_latent_learning.pdf

source("setup.R")
library(brms)
library(ggdist)
library(patchwork)
options(brms.backend = "cmdstanr")

res <- readRDS(output_path("06_eeg_pe_interaction", "clusterperm_interaction_combined.rds"))
pred <- res$PE_card_x_location

# ---- per-participant effect in the significant cluster(s) ----
sig_ids <- pred$clusters %>% filter(significant) %>% pull(cluster_id)
stopifnot(length(sig_ids) > 0)
in_cluster <- which(matrix(pred$cid_obs %in% sig_ids, nrow = nrow(pred$cid_obs)), arr.ind = TRUE)
cluster_map <- tibble(electrode = rownames(pred$t_mat)[in_cluster[, "row"]],
                      time      = pred$times[in_cluster[, "col"]])

w_location <- read_csv(model_file("combined_full_parameters.csv"), show_col_types = FALSE) %>%
  filter(parameter == "w_location") %>% select(subject, w_location = mean)

reg_data <- res$betas_subj %>%
  mutate(electrode = as.character(electrode)) %>%
  semi_join(cluster_map, by = c("electrode", "time")) %>%
  group_by(subject) %>%
  summarise(b_cluster = mean(PE_card_x_location, na.rm = TRUE), .groups = "drop") %>%
  inner_join(w_location, by = "subject")
write_csv(reg_data, output_path("07_latent_learning", "cluster_effect_vs_wlocation.csv"))

cat(sprintf("Participants with a positive cluster effect: %d of %d (%.1f%%)\n",
            sum(reg_data$b_cluster > 0), nrow(reg_data), 100 * mean(reg_data$b_cluster > 0)))

# ---- Bayesian regression ----
fit <- brm(
  b_cluster ~ w_location, data = reg_data, family = gaussian(),
  prior = c(prior(normal(0, 1), class = "b"), prior(normal(0, 1), class = "Intercept")),
  chains = 4, cores = N_CORES, warmup = 2000, iter = 4000, seed = SEED,
  file = output_path("07_latent_learning", "cluster_effect_vs_wlocation_brms"), file_refit = "on_change"
)
draws <- as_draws_df(fit)
summary <- bind_rows(summarise_posterior(draws$b_Intercept, "intercept"),
                     summarise_posterior(draws$b_w_location, "slope_w_location"))
print(summary)
write_csv(summary, output_path("07_latent_learning", "cluster_effect_vs_wlocation_summary.csv"))

# ---- Figure 4 ----
w_draws <- read_csv(model_file("combined_full_w_location_draws.csv"), show_col_types = FALSE) %>%
  mutate(draw = row_number()) %>%
  pivot_longer(-draw, names_to = "subject", values_to = "w_location") %>%
  group_by(subject) %>% mutate(subject_mean = mean(w_location)) %>% ungroup() %>%
  mutate(subject = reorder(subject, subject_mean))

p_a <- ggplot(w_draws, aes(x = w_location, y = subject)) +
  stat_pointinterval(point_interval = mean_hdi, .width = 0.95, point_size = 1.5, linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  labs(x = expression("Outcome-irrelevant decision weight (" * w["location"] * ")"),
       y = "Participants (sorted by posterior mean)") +
  theme_bw(base_size = BASE_SIZE) +
  theme(panel.grid = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())

p_b <- plot_conditional_effect(
  fit, "w_location", expression("Outcome-irrelevant decision weight (" * w["location"] * ")"),
  expression("Individual EEG effect " * beta(PE[card] %*% PE[location])),
  xlim = range(c(0, reg_data$w_location)), ylim = range(reg_data$b_cluster),
  points = reg_data %>% transmute(x = w_location, y = b_cluster))

p_c <- plot_posterior(draws$b_Intercept, expression("Predicted EEG effect when " * w["location"] * " = 0"))

fig <- (p_a | (p_b / p_c + plot_layout(heights = c(2, 1)))) + plot_annotation(tag_levels = "A")
save_figure("Fig4_latent_learning.pdf", fig, width = 11, height = 7)
