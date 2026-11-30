# Step 5.1 - neural encoding of feature-specific prediction errors
# (Results, "Humans show a neural signature for outcome-irrelevant prediction-error
# coding"; Figure 2, Supplementary Note 4 / Figure S3)
#
# First level, per participant x electrode x time point (0-1000 ms after outcome):
#   EEG ~ PE_card + PE_location        (predictors z-scored within participant)
# Second level: cluster-based permutation test of each weight against zero
# (one-sample t-tests, neighbours within 40 mm, cluster mass = sum |t|,
# 5000 sign-flip permutations of whole participant maps).
# Run per site (Figure 2) and on both sites combined (59 shared electrodes; Figure S3).
#
# In:  data/eeg/, per-site trials with PEs
# Out: outputs/05_eeg_feature_specific_PEs/clusterperm_pe_{site}.rds, clusters_pe.csv
#      figures/Fig2_{site}.pdf, figures/FigS3_combined.pdf
# Runtime: ~1 h per data set; ~30 GB RAM for the combined data.

source("setup.R")

panels  <- c(PE_card = "PE card", PE_location = "PE location")
colours <- c(PE_card = "#2C7FB8", PE_location = "black")
predictors <- names(panels)

tables <- list()
for (site in c(SITES, "combined")) {
  if (site == "combined") {
    comb <- load_eeg_combined(); d <- comb$data; coords <- comb$coords; rm(comb)
  } else {
    d <- load_eeg(site); coords <- read_channel_locations(site)
  }
  res <- run_encoding_analysis(d, predictors, coords)
  rm(d); gc()
  saveRDS(res, output_path("05_eeg_feature_specific_PEs", paste0("clusterperm_pe_", site, ".rds")))
  tables[[site]] <- cluster_table(res, site)
  print(tables[[site]])

  plot_encoding_figure(res, panels, colours, coords,
                       file = if (site == "combined") "FigS3_combined.pdf" else paste0("Fig2_", site, ".pdf"),
                       width = 10)
}
write_csv(bind_rows(tables), output_path("05_eeg_feature_specific_PEs", "clusters_pe.csv"))
