# Step 0 - get the data
#
# Downloads the Zenodo record (config.R: ZENODO_RECORD), checks every file
# against its MD5 checksum and unpacks it into data/:
#
#   data/behavior/   raw task files, per-trial data with prediction errors,
#                    participants table, payoff random walks
#   data/eeg/        outcome-locked epochs per site + channel locations
#   data/model/      compact outputs of the computational-model fits
#
# Files already present (same name, same MD5) are not downloaded again.
#
# Without internet access, or while the record is still restricted (e.g. during
# peer review, via a share link), download the files by hand and either
#   - put them in data/zenodo_download/ and run this script, or
#   - set the environment variable ZENODO_LOCAL_DIR to the folder that holds them.

source("setup.R")
library(jsonlite)

ZENODO_LOCAL_DIR <- Sys.getenv("ZENODO_LOCAL_DIR", unset = data_path("zenodo_download"))

dir.create(ZENODO_LOCAL_DIR, recursive = TRUE, showWarnings = FALSE)

md5 <- function(f) unname(tools::md5sum(f))

# ---- list the record's files (skipped when the files are already local) ----
record_files <- tryCatch({
  rec <- fromJSON(paste0("https://zenodo.org/api/records/", ZENODO_RECORD), simplifyVector = FALSE)
  lapply(rec$files, function(x) list(
    key = x$key,
    md5 = sub("^md5:", "", x$checksum),
    url = x$links$self
  ))
}, error = function(e) {
  message("Could not reach Zenodo record ", ZENODO_RECORD, " (", conditionMessage(e), ").\n",
          "Using the files found in ", ZENODO_LOCAL_DIR, ".")
  NULL
})

# ---- download what is missing ----
if (!is.null(record_files)) {
  options(timeout = max(3600, getOption("timeout")))
  for (f in record_files) {
    dest <- file.path(ZENODO_LOCAL_DIR, f$key)
    if (file.exists(dest) && md5(dest) == f$md5) {
      message("Already downloaded: ", f$key)
      next
    }
    message("Downloading ", f$key, " ...")
    download.file(f$url, dest, mode = "wb", quiet = FALSE)
    if (md5(dest) != f$md5) stop("Checksum mismatch for ", f$key, "; delete it and run again.")
  }
}

# ---- unpack ----
zips <- list.files(ZENODO_LOCAL_DIR, pattern = "\\.zip$", full.names = TRUE)
if (length(zips) == 0) stop("No .zip files found in ", ZENODO_LOCAL_DIR)
for (z in zips) {
  message("Unpacking ", basename(z))
  unzip(z, exdir = DATA_DIR)
}

expected <- c("behavior/tel_aviv_trials.csv", "behavior/leiden_trials.csv",
              "behavior/participants.csv",
              "eeg/channel_locations_tel_aviv.csv", "eeg/channel_locations_leiden.csv")
missing <- expected[!file.exists(data_path(expected))]
if (length(missing)) stop("After unpacking, missing: ", paste(missing, collapse = ", "))
message("Data ready in ", normalizePath(DATA_DIR))
