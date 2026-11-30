# Step 6.1 - interaction between the two prediction errors
# (Results, "Neural activity reflects the interaction between feature-specific
# prediction errors"; Figure 3, Supplementary Note 6 / Figure S4)
#
# The product PE_card x PE_location is positive when both value updates share a
# sign (congruent trials) and negative when they differ (incongruent trials).
# First-level model:
#   EEG ~ PE_card + PE_location + PE_card x PE_location
# (the product is computed on the raw PEs and then z-scored like every predictor)
# Run per site (Figure 3) and on both sites combined (Figure S4; its cluster is
# used in step 7).
#
# In:  data/eeg/, per-site trials with PEs
# Out: outputs/06_eeg_pe_interaction/clusterperm_interaction_{site}.rds, clusters_interaction.csv
#      figures/Fig3_{site}.pdf, figures/FigS4_combined.pdf

source("setup.R")

predictors <- c("PE_card", "PE_location", "PE_card_x_location")
panel   <- c(PE_card_x_location = "PE card × PE location")
colours <- c(PE_card_x_location = "darkblue")

tables <- list()
for (site in c(SITES, "combined")) {
  if (site == "combined") {
    comb <- load_eeg_combined(); d <- comb$data; coords <- comb$coords; rm(comb)
  } else {
    d <- load_eeg(site); coords <- read_channel_locations(site)
  }
  congruent <- d %>% distinct(subject, trial, PE_card, PE_location) %>%
    summarise(congruent = mean(sign(PE_card) == sign(PE_location)))
  message(sprintf("%s: %.0f%% congruent trials", site, 100 * congruent$congruent))

  d <- d %>% mutate(PE_card_x_location = PE_card * PE_location)
  res <- run_encoding_analysis(d, predictors, coords)
  rm(d); gc()
  saveRDS(res, output_path("06_eeg_pe_interaction", paste0("clusterperm_interaction_", site, ".rds")))
  tables[[site]] <- cluster_table(res, site)
  print(tables[[site]])

  plot_encoding_figure(res, panel, colours, coords,
                       file = if (site == "combined") "FigS4_combined.pdf" else paste0("Fig3_", site, ".pdf"),
                       width = 5)
}
write_csv(bind_rows(tables), output_path("06_eeg_pe_interaction", "clusters_interaction.csv"))
