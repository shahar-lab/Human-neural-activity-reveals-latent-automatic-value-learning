# File locations.
#
# Inputs are looked up in outputs/ first (a file you regenerated yourself) and
# in data/ second (the Zenodo copy). This lets every step run from the Zenodo
# data alone, while a full re-run from raw data uses its own results.

data_path <- function(...) file.path(DATA_DIR, ...)

output_path <- function(step, ...) {
  dir.create(file.path(OUTPUT_DIR, step), recursive = TRUE, showWarnings = FALSE)
  file.path(OUTPUT_DIR, step, ...)
}

figure_path <- function(name) {
  dir.create(FIGURE_DIR, showWarnings = FALSE)
  file.path(FIGURE_DIR, name)
}

# cairo_pdf embeds the fonts, so Greek symbols (beta, rho, ...) render in every PDF viewer
save_figure <- function(name, plot, width, height) {
  ggsave(figure_path(name), plot, width = width, height = height, device = cairo_pdf)
}

# regenerated copy if it exists, otherwise the Zenodo copy
input_path <- function(output_step, output_name, data_rel) {
  regenerated <- file.path(OUTPUT_DIR, output_step, output_name)
  if (file.exists(regenerated)) return(regenerated)
  zenodo <- data_path(data_rel)
  if (!file.exists(zenodo))
    stop("Missing input: neither ", regenerated, " nor ", zenodo,
         ". Run 00_data/download_data.R or the earlier step first.")
  zenodo
}

# per-trial behavioral data with the model-estimated prediction errors
trials_file <- function(site) {
  input_path("03_computational_model", paste0(site, "_trials.csv"),
             file.path("behavior", paste0(site, "_trials.csv")))
}

read_trials <- function(site) {
  f <- trials_file(site)
  message("Reading ", f)
  read_csv(f, show_col_types = FALSE)
}

# compact model outputs (subject-level parameters, LOO objects)
model_file <- function(name) {
  input_path("03_computational_model", name, file.path("model", name))
}
