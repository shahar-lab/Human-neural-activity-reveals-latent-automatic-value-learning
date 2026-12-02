# Tel Aviv EEG preprocessing (MATLAB / EEGLAB)

These scripts turned the raw Tel Aviv recordings into the epochs shared on Zenodo (`data/eeg/tel_aviv/`). The raw recordings are not public (available upon request; see the main README), so this folder documents the processing. The analyses (steps 5–7) start from the Zenodo epochs.

Requirements: MATLAB, EEGLAB 2024.2.1 with the ICLabel 1.7 plug-in.

1. Edit [config_paths.m](config_paths.m): `EEG_ROOT` is the folder containing `data_raw/` (keep it outside the repository), `EEGLAB_PATH` is your EEGLAB installation, and `AVG_REF_SUBJECTS` lists the raw-file numbers of participants with unusable mastoids (two in our data).
2. Run, from this folder:

```matlab
step1_filter_reref_ica   % filter, re-reference, resample, ICA  -> step1_ica/
step2_iclabel_remove     % remove ICLabel artifact components   -> step2_ica_cleaned/
step3_epoch_outcome      % epoch, interpolate, reject, baseline -> step3_outcome_locked_mat/
```

Set `onlySubjects = {'<number>'};` (raw-file numbers) before a step to process a subset of participants.

| Step | Settings (Methods, *Preprocessing* and *Data Treatment*) |
|---|---|
| 1 | Breaks and no-response trials removed; `pop_eegfiltnew` 0.5–35 Hz; reference = mean of M1/M2 (average reference, EOG excluded, for two participants with unusable mastoids); resampled to 200 Hz; `runica` extended Infomax |
| 2 | ICLabel; a component is removed if P(muscle + eye + heart + line noise + channel noise) > .70 and P(brain) < .20 |
| 3 | Epochs −200…1000 ms around reward onset; EOG channel dropped; bad channels (`pop_rejchan`: kurtosis \|z\| > 5, joint probability \|z\| > 5, spectrum \|z\| > 3) interpolated (spherical); epochs exceeding ±300 µV rejected; baseline −200–0 ms |

Each output file holds `EEG_data` (channels × samples × epochs) and `surviving_trials` (task trial 1–400 of each epoch). On Zenodo the files are renamed to the participant pseudonyms.

The channel positions are in [cap_channel_locations_tel_aviv.elc](cap_channel_locations_tel_aviv.elc). M1/M2 are removed by the re-reference and EOG is dropped in step 3, which leaves the 61 channels listed in `data/eeg/channel_locations_tel_aviv.csv`.
