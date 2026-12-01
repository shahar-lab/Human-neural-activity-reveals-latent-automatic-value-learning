# Settings shared by all scripts.
# Every script assumes the working directory is the repository root
# (open the .Rproj file, or setwd() to the folder that contains this file).

# Zenodo record holding the data (see README, "Data").
ZENODO_RECORD <- "24685238"

# Folders (relative to the repository root; override with environment variables
# of the same name to keep data or results elsewhere)
DATA_DIR    <- Sys.getenv("DATA_DIR",   "data")      # downloaded data (00_data/download_data.R)
OUTPUT_DIR  <- Sys.getenv("OUTPUT_DIR", "outputs")   # everything the scripts compute
FIGURE_DIR  <- Sys.getenv("FIGURE_DIR", "figures")   # every figure the scripts draw

SITES <- c("tel_aviv", "leiden")
SITE_LABELS <- c(tel_aviv = "Tel Aviv", leiden = "Leiden")   # figure titles

# Reproducibility / compute
SEED    <- 2026
N_CORES <- 4

# EEG analysis settings (Methods, "Model-based single-trial EEG analysis")
EEG_SRATE          <- 200          # Hz, after preprocessing
EEG_EPOCH_START_MS <- -200         # first sample of each epoch
EEG_TIME_MIN       <- 0            # analysis window (s)
EEG_TIME_MAX       <- 1
MIN_TRIALS         <- 10           # minimum trials for a first-level regression
CLUSTER_FORMING_P  <- 0.05
N_PERM             <- 5000
ALPHA_FWER         <- 0.05
