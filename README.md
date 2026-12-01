# Human neural activity reveals latent automatic value learning

Code for Ben Artzi, Daw, Censor, Wurm & Shahar, *Human neural activity reveals latent automatic value learning*.

Participants at two sites (Tel Aviv, N = 40; Leiden, N = 36) chose between shape cards for monetary reward while EEG was recorded. Reward depended only on the chosen card. The card's screen location (left/right) was random, and participants were told so. A reinforcement-learning model estimates, for every trial, a prediction error for the chosen card (PE<sub>card</sub>, outcome-relevant) and one for the chosen location (PE<sub>location</sub>, outcome-irrelevant). Both are encoded in the outcome-locked EEG. The location PE is encoded even in participants whose choices are barely influenced by location values.

The data are on Zenodo: **[10.5281/zenodo.24685238](https://doi.org/10.5281/zenodo.24685238)**. See [Data](#data).

## Repository layout

The folders follow the order of the analyses in the paper. Every script starts with a header that says which part of the paper it reproduces, what it reads, and what it writes.

| Step | Script | Paper |
|---|---|---|
| **0 Data** | [00_data/download_data.R](00_data/download_data.R) | Downloads and unpacks the Zenodo record into `data/` |
| **1 Preprocessing** | [01_preprocessing/behavior/01_create_trials.R](01_preprocessing/behavior/01_create_trials.R) | Methods, *Data Treatment*: trial coding, RT/omission exclusions, participant exclusions |
| | [01_preprocessing/eeg_tel_aviv/](01_preprocessing/eeg_tel_aviv/) (MATLAB) | Methods, *EEG Recording / Preprocessing* (Tel Aviv). Needs the raw EEG, which is not shared; [see below](#eeg-preprocessing). |
| **2 Task** | [02_task_design/01_generate_random_walk.R](02_task_design/01_generate_random_walk.R) | Methods, Eqs. 1–2: how the payoff schedules were generated |
| | [02_task_design/02_plot_random_walk.R](02_task_design/02_plot_random_walk.R) | Figure 1B |
| **3 Model** | [03_computational_model/01_parameter_recovery.R](03_computational_model/01_parameter_recovery.R), [01b_plot…](03_computational_model/01b_plot_parameter_recovery.R) | Methods, *Parameter recovery* (Figure SX) |
| | [03_computational_model/02_fit_model.R](03_computational_model/02_fit_model.R) | Results, *Computational modeling*; Methods, Eqs. 3–8 |
| | [03_computational_model/03_model_comparison.R](03_computational_model/03_model_comparison.R) | Supplementary Note 3 |
| | [03_computational_model/04_extract_prediction_errors.R](03_computational_model/04_extract_prediction_errors.R) | Trial-by-trial PE<sub>card</sub>, PE<sub>location</sub> (posterior means) |
| **4 Behavior** | [04_behavior/01_card_learning_accuracy.R](04_behavior/01_card_learning_accuracy.R) | Supplementary Note 2, Figure S1 |
| | [04_behavior/02_stay_location_marker.R](04_behavior/02_stay_location_marker.R) | Figure 1C (model-independent marker) |
| **5 EEG: PEs** | [05_eeg_feature_specific_PEs/01_pe_card_location.R](05_eeg_feature_specific_PEs/01_pe_card_location.R) | Figure 2; Supplementary Note 4, Figure S3 |
| | [05_eeg_feature_specific_PEs/02_reward_q_values.R](05_eeg_feature_specific_PEs/02_reward_q_values.R) | Supplementary Note 5, Figure S2 |
| **6 EEG: interaction** | [06_eeg_pe_interaction/01_pe_interaction.R](06_eeg_pe_interaction/01_pe_interaction.R) | Figure 3; Supplementary Note 6, Figure S4 |
| **7 Latent learning** | [07_latent_learning/01_cluster_effect_vs_wlocation.R](07_latent_learning/01_cluster_effect_vs_wlocation.R) | Figure 4 |
| **8 Supplementary** | [08_supplementary/01_wm_capacity.R](08_supplementary/01_wm_capacity.R) | Supplementary Note 8 |

Shared code is in [R/helpers/](R/helpers/):
- [stan_model.R](R/helpers/stan_model.R): Stan data, fitting, posterior summaries.
- [run_cluster_perm_eeg.R](R/helpers/run_cluster_perm_eeg.R): first-level regressions and the cluster-based permutation test.
- [eeg_data.R](R/helpers/eeg_data.R): loads the epochs and pairs them with trials.
- [plot_eeg.R](R/helpers/plot_eeg.R) and [posterior.R](R/helpers/posterior.R): figures.

Settings (seed, number of permutations, cores, folders) are in [config.R](config.R).

## How to run

Requirements:
- **R** ≥ 4.3 with CmdStan via `cmdstanr` (the paper used CmdStan 2.35.0).
- R packages: `dplyr`, `tidyr`, `readr`, `ggplot2`, `patchwork`, `ggdist`, `brms` (2.23), `cmdstanr` (0.8.1), `posterior`, `loo`, `bayestestR`, `R.matlab`, `eegUtils` (0.8.0), `scales`, `jsonlite`, and `rstan` (used by brms).
- **MATLAB** with EEGLAB 2024.2.1 and ICLabel 1.7, only for the EEG preprocessing.

Installing the R packages:

```r
install.packages(c("dplyr", "tidyr", "readr", "tibble", "ggplot2", "patchwork", "ggdist",
                   "brms", "posterior", "loo", "bayestestR", "R.matlab", "scales",
                   "jsonlite", "rstan", "remotes"))
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan(version = "2.35.0")
remotes::install_github("craddm/eegUtils")   # the paper used eegUtils 0.8.0
```

Open the project with the repository root as the working directory, then either:

```r
source("run_all.R")      # all R analysis steps, in paper order
```

or run the scripts one by one, in the order of the table above. `run_all.R` does not run the MATLAB preprocessing (the raw EEG is not shared) or `02_task_design/01_generate_random_walk.R` (the schedules used are on Zenodo), and runs parameter recovery only when `RUN_PARAMETER_RECOVERY <- TRUE`.

Starting points:
- **From the Zenodo data (default).** The Zenodo record contains the trial-by-trial prediction errors and compact outputs of the model fits. Steps 4–8 therefore run without refitting the model. The EEG steps (5–7) take about 7–8 hours in total (5000 permutations per analysis), and the combined-site analyses need about 30 GB of RAM.
- **Refitting the model.** Set `RUN_MODEL_FITS <- TRUE` in [run_all.R](run_all.R). This adds six hierarchical fits (about 5 hours each with 4 free cores, the combined fits longer; the cmdstan draws need about 80 GB of disk: ~10 GB per site fit, ~20 GB per combined fit). On Windows, keep the repository at a short path: cmdstan cannot write output files whose full path exceeds 260 characters, and cmdstanr then reports only "File does not exist". Every later step then uses your fits automatically: scripts look for an input in `outputs/` first and fall back to `data/`.

Results go to `outputs/<step>/` (tables, model objects) and `figures/` (one PDF per figure; Figures 2 and 3 have one PDF per site). Each analysis prints the numbers reported in the paper and saves them as CSV.

### Expected results

Running from the Zenodo data with the seeds in [config.R](config.R) gives these significant clusters (cluster-based permutation test, 0–1000 ms, 5000 permutations):

| Paper | Analysis | Predictor | Cluster | p |
|---|---|---|---|---|
| Figure 2 | Tel Aviv | PE<sub>card</sub> (+) | 60–565 ms | .002 |
| | Tel Aviv | PE<sub>location</sub> (−) | 450–790 ms | .038 |
| | Leiden | PE<sub>card</sub> (+) | 160–995 ms | < .001 |
| | Leiden | PE<sub>location</sub> (−) | 445–935 ms | .004 |
| Figure 3 | Tel Aviv | PE<sub>card</sub> × PE<sub>location</sub> (+) | 165–995 ms | < .001 |
| | Leiden | PE<sub>card</sub> × PE<sub>location</sub> (+) | 425–920 ms | < .001 |
| Figure S3 | Combined | PE<sub>card</sub> (+) | 145–995 ms | < .001 |
| | Combined | PE<sub>location</sub> (−) | 445–940 ms | .002 |
| Figure S2 | Combined | reward (+) | 75–620 ms | < .001 |
| | Combined | Q<sub>card</sub> (−) | 135–995 ms | < .001 |
| | Combined | Q<sub>location</sub> (+) | 315–785 ms | .007 |
| Figure S4 | Combined | PE<sub>card</sub> × PE<sub>location</sub> (+) | 205–995 ms | < .001 |

Figure 4: 68 of 76 participants show a positive PE<sub>card</sub> × PE<sub>location</sub> cluster effect; intercept 0.80 [0.45, 1.14], slope on w<sub>location</sub> −0.38 [−1.24, 0.45] (95% HDI). Supplementary Note 3: Δelpd (full vs. card-only model) 6.36 (SE 4.05) in Tel Aviv, 5.90 (3.87) in Leiden, 12.96 (5.50) combined.

Cluster times are sample times (5 ms steps). The permutation p-values depend on the random sign flips and can differ in the third decimal on other systems or R versions.

## Data

The Zenodo record ([10.5281/zenodo.24685238](https://doi.org/10.5281/zenodo.24685238)) holds:

| File | Content |
|---|---|
| `behavior.zip` | Raw task logs per participant, per-trial data with model-estimated prediction errors (`tel_aviv_trials.csv`, `leiden_trials.csv`), `participants.csv` (inclusion, exclusion reason, working-memory capacity) and the two payoff schedules |
| `eeg_tel_aviv.zip`, `eeg_leiden.zip` | Outcome-locked, preprocessed EEG epochs (−200 to 995 ms, 200 Hz), one `.mat` file per participant, plus channel locations |
| `model.zip` | Subject-level posterior summaries, posterior draws of w<sub>location</sub>, and PSIS-LOO objects of the full and card-only models |
| `README.md` | Column-by-column description of every file |

`00_data/download_data.R` downloads the record through the Zenodo API, checks the checksums and unpacks it into `data/`.

**While the record is restricted (e.g. during review):**
1. Download the files through the share link.
2. Put them in `data/zenodo_download/`, or point the environment variable `ZENODO_LOCAL_DIR` to them.
3. Run the script; it unpacks local files without going online.

Participant IDs are pseudonyms (`tlv_001`…, `lei_001`…). They are used consistently across behavior, EEG and model files.

## EEG preprocessing

**Tel Aviv** ([01_preprocessing/eeg_tel_aviv/](01_preprocessing/eeg_tel_aviv/)) has three MATLAB/EEGLAB steps:

1. **Filter, re-reference, ICA** ([step1_filter_reref_ica.m](01_preprocessing/eeg_tel_aviv/step1_filter_reref_ica.m)):
   - stamps the task trial number (1–400) on every event;
   - removes breaks and no-response trials;
   - band-pass filters 0.5–35 Hz;
   - re-references to the averaged mastoids (average reference for two participants with unusable mastoids);
   - resamples to 200 Hz;
   - runs extended Infomax ICA.
2. **Remove artifact components** ([step2_iclabel_remove.m](01_preprocessing/eeg_tel_aviv/step2_iclabel_remove.m)): removes ICs whose summed ICLabel artifact probability is > .70 and whose brain probability is < .20.
3. **Epoch** ([step3_epoch_outcome.m](01_preprocessing/eeg_tel_aviv/step3_epoch_outcome.m)):
   - cuts −200 to 1000 ms around outcome onset and drops the EOG channel;
   - interpolates bad channels (kurtosis, joint probability, spectrum);
   - rejects epochs exceeding ±300 µV;
   - subtracts the −200–0 ms baseline.

   It saves `EEG_data` together with `surviving_trials`, the task trial number of each epoch, which is how epochs are paired with behavior.

The raw recordings are not shared. A few recordings needed participant-specific repairs before step 1 (merging a recording split in two files; reconstructing event markers). Those one-off scripts are not included.

**Leiden** data were preprocessed at Leiden University following the protocol described in the Methods (EEGLAB 2025.0.0; 64-channel BioSemi, referenced to the averaged mastoids). The resulting epochs were then trimmed to −200…995 ms, baseline-corrected (−200–0 ms) and resampled to 200 Hz. Those scripts are not part of this repository.

## Changes relative to the original analysis code

The analyses were re-organized for this repository. The statistical procedures are the ones described in the paper. Where the original code differed, the repository was corrected and the reported results were regenerated with it:
- **Subject index of the Stan data.** The Tel Aviv-only fit had trial rows and the trial→participant index in different orders, so 5% of trials were evaluated with a neighbouring participant's parameters. Rows are now sorted and indexed consistently ([R/helpers/stan_model.R](R/helpers/stan_model.R)).
- **Average re-reference.** For participants without usable mastoids, the EOG channel is now excluded from the average reference by label. A fixed channel index had excluded AF7 instead. This affected one analysed participant, who was re-preprocessed.
- **Reproducibility.**
  - Every stochastic step has a fixed seed (`config.R`), including MCMC, sign-flip permutations and ICA (`'rndreset','no'`).
  - Parameter recovery uses 76 simulated agents, as stated in the paper.
- **EEG time axis.** Epoch samples are labelled with their exact times (−200, −195, … 995 ms).

## License and citation

Code: MIT ([LICENSE](LICENSE)). Please cite the article ([CITATION.cff](CITATION.cff)).
