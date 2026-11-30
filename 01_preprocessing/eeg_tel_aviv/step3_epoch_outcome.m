% ========================================================================
% STEP 3: OUTCOME-LOCKED EPOCHING
% ========================================================================
%
% What this script does:
%   1. Loads ICA-cleaned continuous data (output of step2)
%   2. Epochs around outcome_test events (-200 to 1000 ms)
%   3. Removes EOG channel
%   4. Detects and interpolates bad channels
%   5. Rejects trials exceeding ±300 µV amplitude
%   6. Applies baseline correction (-200 to 0 ms)
%   7. Saves the epochs as .set and as .mat
%
% The .mat file (the format shared on Zenodo) holds:
%   - EEG_data:         electrodes x timepoints x trials
%   - surviving_trials: original trial numbers (1-400) for each epoch,
%                       extracted from the trial_number field stamped in
%                       step1. Used in R to pair EEG epochs with the
%                       behavioral trials.
%
% Input:  step2_ica_cleaned/subject_XX_cleaned.set
% Output: step3_outcome_locked_set/subject_XX_outcome.set
%         step3_outcome_locked_mat/subject_XX_outcome.mat
% ========================================================================

% Define input/output folders
config_paths;   % sets EEG_ROOT and adds EEGLAB to the path
cleanedFolder     = fullfile(EEG_ROOT, 'step2_ica_cleaned');
epochFolderSet    = fullfile(EEG_ROOT, 'step3_outcome_locked_set');
epochFolderMat    = fullfile(EEG_ROOT, 'step3_outcome_locked_mat');

if ~exist(epochFolderSet,   'dir'), mkdir(epochFolderSet);   end
if ~exist(epochFolderMat,   'dir'), mkdir(epochFolderMat);   end

files = dir(fullfile(cleanedFolder, '*.set'));

% optional: process only these subject numbers (e.g. {'<number>'}); empty = all
if ~exist('onlySubjects', 'var'), onlySubjects = {}; end
if ~isempty(onlySubjects)
    files = files(ismember(regexp({files.name}, '\d+', 'match', 'once'), onlySubjects));
end

[ALLEEG, EEG, CURRENTSET, ALLCOM] = eeglab;

for fileIdx = 1:length(files)

    % ============================
    % Load ICA-cleaned dataset
    % ============================
    filePath = fullfile(files(fileIdx).folder, files(fileIdx).name);
    EEG = pop_loadset(filePath);
    disp(['Processing file: ', files(fileIdx).name]);

    [~, name, ~] = fileparts(files(fileIdx).name);
    subject_number = regexp(name, '\d+', 'match', 'once');

    % ============================
    % Epoch around outcome
    % ============================
    EEG = pop_epoch(EEG, {'outcome_test'}, [-0.2 1.0], ...
                    'newname', 'Epoch Outcome Locked', 'epochinfo', 'yes');

    % ============================
    % Extract trial numbers BEFORE rejection
    % Each epoch's eventtrial_number comes from the trial_number field
    % stamped in step1, giving the original 1-400 trial index.
    % ============================
    trial_numbers_before_rejection = zeros(1, EEG.trials);
    for i = 1:EEG.trials
        % eventtrial_number is a cell array; take the first element
        % (the outcome_test event at latency 0)
        tn = EEG.epoch(i).eventtrial_number;
        if iscell(tn)
            % find the entry corresponding to latency 0 (the epoch-locking event)
            lats = cell2mat(EEG.epoch(i).eventlatency);
            [~, zero_idx] = min(abs(lats));
            trial_numbers_before_rejection(i) = tn{zero_idx};
        else
            trial_numbers_before_rejection(i) = tn;
        end
    end

    % --- Remove EOG channel ---
    EEG = pop_select(EEG, 'nochannel', {'EOG'});

    % ============================
    % Bad channel detection & interpolation (no removal)
    % ============================
    orig_chanlocs = EEG.chanlocs;

    [~, bad_kurt] = pop_rejchan(EEG, 'threshold', 5, 'norm', 'on', 'measure', 'kurt');
    [~, bad_prob] = pop_rejchan(EEG, 'threshold', 5, 'norm', 'on', 'measure', 'prob');
    [~, bad_spec] = pop_rejchan(EEG, 'threshold', 3, 'norm', 'on', 'measure', 'spec');

    badchans = unique([bad_kurt bad_prob bad_spec]);
    disp(['Bad channels detected: ' mat2str(badchans)]);

    if ~isempty(badchans)
        EEG = pop_interp(EEG, orig_chanlocs(badchans), 'spherical');
        disp('Interpolated bad EEG channels');
    else
        disp('No EEG channels interpolated.');
    end

    % ============================
    % Trial rejection: mark first, record survivors, then remove
    % ============================
    EEG = pop_eegthresh(EEG, 1, 1:EEG.nbchan, -300, 300, -0.2, 1.0, 1, 0);
    surviving_idx = find(~EEG.reject.rejthresh);  % indices into pre-rejection epoch list
    EEG = pop_rejepoch(EEG, EEG.reject.rejthresh, 0);

    % Map surviving epoch indices to original trial numbers (1-400)
    surviving_trials = trial_numbers_before_rejection(surviving_idx);

    disp(['Remaining epochs: ' num2str(EEG.trials)]);
    disp(['Surviving trial numbers (first 10): ' mat2str(surviving_trials(1:min(10,end)))]);

    % ============================
    % Baseline correction (-200 to 0 ms) for ERP
    % ============================
    EEG = pop_rmbase(EEG, [-200 0]);

    % ============================
    % Save baseline-corrected EEG
    % ============================
    outputFilenameSet = fullfile(epochFolderSet, ['subject_' subject_number '_outcome.set']);
    EEG = pop_saveset(EEG, 'filename', outputFilenameSet);
    disp(['Saved epoched .set: ', outputFilenameSet]);

    outputFilenameMat = fullfile(epochFolderMat, ['subject_' subject_number '_outcome.mat']);
    EEG_data = EEG.data;
    save(outputFilenameMat, 'EEG_data', 'surviving_trials');
    disp(['Saved ERP matrix (baseline-corrected): ', outputFilenameMat]);

end

disp('Step 3 complete: outcome-locked epoching + trial alignment.');
