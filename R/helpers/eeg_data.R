# Loading the outcome-locked EEG epochs and pairing them with the behavioral trials.
#
# Each data/eeg/{site}/{subject}_outcome.mat holds
#   EEG_data          channels x samples x epochs (uV; 200 Hz; -200 ... 995 ms
#                     around outcome onset; baseline -200-0 ms removed)
#   surviving_trials  task trial number (1-400) of every epoch
# Rows of EEG_data follow data/eeg/channel_locations_{site}.csv.
#
# An epoch enters the analysis when its trial also survived the behavioral
# exclusions, i.e. when (subject, trial) is present in both data sets.

read_channel_locations <- function(site) {
  read_csv(data_path("eeg", paste0("channel_locations_", site, ".csv")), show_col_types = FALSE)
}

eeg_long_file <- function(site) output_path("05_eeg_feature_specific_PEs", paste0("eeg_long_", site, ".rds"))

# Long format (subject, electrode, time, trial, eeg + trial regressors),
# restricted to the analysis window. Cached in outputs/ after the first call;
# the cache is rebuilt when the trial file (and so the regressors) changes.
load_eeg <- function(site, rebuild = FALSE) {
  cache <- eeg_long_file(site)
  source_key <- paste(normalizePath(trials_file(site)), file.mtime(trials_file(site)))
  if (file.exists(cache) && !rebuild) {
    cached <- readRDS(cache)
    if (identical(attr(cached, "trials_source"), source_key)) return(cached)
    message("Trial file changed since ", cache, " was built; rebuilding")
  }

  library(R.matlab)
  trials    <- read_trials(site)
  electrode <- read_channel_locations(site)$label

  out <- lapply(unique(trials$subject), function(subj) {
    mat <- readMat(data_path("eeg", site, paste0(subj, "_outcome.mat")))
    eeg <- mat$EEG.data
    surviving <- as.vector(mat$surviving.trials)
    stopifnot(dim(eeg)[1] == length(electrode), dim(eeg)[3] == length(surviving))

    subj_trials <- trials %>% filter(subject == subj)
    keep <- surviving %in% subj_trials$trial
    times <- round(EEG_EPOCH_START_MS + (seq_len(dim(eeg)[2]) - 1) * 1000 / EEG_SRATE) / 1000
    in_window <- times >= EEG_TIME_MIN & times <= EEG_TIME_MAX
    message(sprintf("%s: %d epochs, %d behavioral trials, %d paired",
                    subj, length(surviving), nrow(subj_trials), sum(keep)))

    expand.grid(electrode = electrode, time = times[in_window], trial = surviving[keep],
                stringsAsFactors = FALSE) %>%
      mutate(eeg = as.vector(eeg[, in_window, keep, drop = FALSE]), subject = subj) %>%
      left_join(subj_trials %>% select(trial, PE_card, PE_location, scaled_reward,
                                       Q_card_chosen, Q_location_chosen),
                by = "trial")
  })
  out <- bind_rows(out)
  attr(out, "trials_source") <- source_key
  saveRDS(out, cache)
  out
}

# Both sites together, on the electrodes recorded at both (Tel Aviv positions).
load_eeg_combined <- function() {
  coords <- lapply(SITES, read_channel_locations)
  shared <- Reduce(intersect, lapply(coords, `[[`, "label"))
  message("Electrodes shared by both sites: ", length(shared))
  list(
    data   = bind_rows(lapply(SITES, function(s) load_eeg(s) %>% filter(electrode %in% shared))),
    coords = coords[[1]] %>% filter(label %in% shared)
  )
}

# Cluster-permutation test (R/helpers/run_cluster_perm_eeg.R) with the paper's settings.
run_encoding_analysis <- function(data, predictors, coords) {
  set.seed(SEED)
  res <- run_cluster_perm_eeg(
    data = data, y_var = "eeg", predictors = predictors,
    subject_var = "subject", electrode_var = "electrode", time_var = "time",
    coords = coords, time_min = EEG_TIME_MIN, time_max = EEG_TIME_MAX,
    min_trials = MIN_TRIALS, cluster_forming_p = CLUSTER_FORMING_P, n_perm = N_PERM
  )
  for (p in predictors) res[[p]]$clusters <- res[[p]]$clusters %>% mutate(significant = p_perm < ALPHA_FWER)
  res
}

# Significant clusters as a table: predictor, time span, p, sign, electrodes.
cluster_table <- function(res, label) {
  preds <- setdiff(names(res), "betas_subj")
  bind_rows(lapply(preds, function(p) {
    r <- res[[p]]
    sig <- r$clusters %>% filter(significant)
    bind_rows(lapply(seq_len(nrow(sig)), function(i) {
      in_cluster <- r$cid_obs == sig$cluster_id[i]
      tt <- range(r$times[colSums(in_cluster) > 0]) * 1000
      tibble(analysis = label, predictor = p,
             start_ms = tt[1], end_ms = tt[2], p_perm = sig$p_perm[i],
             sign = sign(mean(r$t_mat[in_cluster])),
             n_electrodes = sum(rowSums(in_cluster) > 0), mass = sig$mass[i])
    }))
  }))
}
