% ========================================================================
% STEP 1: PREPROCESSING + ICA
% ========================================================================
%
% What this script does:
%   1. Loads raw EEG files (.xdf or .set) for all subjects
%   2. Stamps a trial_number field (1-400) onto every EEG event
%      based on stimuli_test order. This number travels with the data
%      through all subsequent steps and is used in R to align EEG
%      epochs with behavioral data (df$trial).
%   3. Removes too_slow trials and break segments from the continuous data
%   4. Filters (0.5-35 Hz), re-references to the averaged mastoids
%      (average reference, EOG excluded, for the two participants with
%      unusable mastoid channels), resamples to 200 Hz
%   5. Runs extended Infomax ICA (fixed random seed)
%
% Input:  EEG_ROOT/data_raw/*.xdf or *.set (see config_paths.m)
% Output: EEG_ROOT/step1_ica/subject_XX_ica.set
%
% NOTE: The trial_number field is preserved automatically by EEGLAB
%       through step2 (ICA removal) and step3 (outcome epoching).
% ========================================================================

clearvars -except onlySubjects; clc;

% ----------------------------------------------
% FOLDERS
% ----------------------------------------------
config_paths;   % sets EEG_ROOT and adds EEGLAB to the path
rawFolder = fullfile(EEG_ROOT, 'data_raw');
icaFolder = fullfile(EEG_ROOT, 'step1_ica');

% optional: process only these subject numbers (e.g. {'<number>'}); empty = all
if ~exist('onlySubjects', 'var'), onlySubjects = {}; end

if ~exist(icaFolder, 'dir')
    mkdir(icaFolder);
end

% ----------------------------------------------
% FIND ALL FILES WE CAN PROCESS
% ----------------------------------------------
allEntries = dir(rawFolder);
allEntries = allEntries(~[allEntries.isdir]);

isXDF = ~cellfun(@isempty, regexpi({allEntries.name}, '\.xdf$'));
isSET = ~cellfun(@isempty, regexpi({allEntries.name}, '\.set$'));

allFiles = allEntries(isXDF | isSET);

[~, uniqueIdx] = unique(lower({allFiles.name}));
allFiles = allFiles(uniqueIdx);

if isempty(allFiles)
    error('No .xdf or .set files found.');
end

disp('Files to preprocess:');
disp({allFiles.name}');

% ----------------------------------------------
% START EEGLAB
% ----------------------------------------------
[ALLEEG, EEG, CURRENTSET, ALLCOM] = eeglab;

% ----------------------------------------------
% MAIN LOOP
% ----------------------------------------------
for f = 1:length(allFiles)

    filename = allFiles(f).name;
    folder   = allFiles(f).folder;
    fullpath = fullfile(folder, filename);

    [~, nameOnly, ext] = fileparts(filename);

    if ~isempty(onlySubjects) && ~ismember(regexp(nameOnly, '\d+', 'match', 'once'), onlySubjects)
        continue;
    end

    disp('---------------------------------------------');
    disp(['Processing: ' filename]);
    disp('---------------------------------------------');

    % ----------------------------
    % LOAD
    % ----------------------------
    switch lower(ext)
        case '.xdf'
            EEG = pop_loadxdf(fullpath, 'streamtype', 'EEG');
        case '.set'
            EEG = pop_loadset('filename', fullpath);
        otherwise
            disp(['Skipping unknown file type: ' ext]);
            continue;
    end

    EEG = eeg_checkset(EEG);

    % ----------------------------
    % EXTRACT SUBJECT NUMBER
    % ----------------------------
    subj_num = regexp(nameOnly, '\d+', 'match', 'once');
    if isempty(subj_num)
        subj_num = 'unknown';
    end

    % ----------------------------
    % STAMP TRIAL NUMBERS (1-400)
    % ----------------------------
    % Assign trial_number to every event based on stimuli_test order.
    % trial_number = 0 for events before the first trial (e.g. practice).
    % This field is preserved by EEGLAB through all subsequent steps,
    % allowing R to align EEG epochs with df$trial.
    trial_num = 0;
    for i = 1:length(EEG.event)
        if strcmp(EEG.event(i).type, 'stimuli_test')
            trial_num = trial_num + 1;
        end
        EEG.event(i).trial_number = trial_num;
    end
    disp(['Stamped trial numbers 1-' num2str(trial_num) ' onto events']);

    % ----------------------------
    % PREPROCESSING
    % ----------------------------

    EEG.data = EEG.data * 1e6;

    % remove last 2 channels
    EEG = pop_select(EEG, 'channel', 1:(size(EEG.data,1)-2));

    % cut before first fixation_test
    fx = find(strcmp({EEG.event.type}, 'fixation_test'));
    if ~isempty(fx)
        EEG = pop_select(EEG, 'point', [EEG.event(fx(1)).latency EEG.pnts]);
    end

    % remove too_slow + break segments
    removeSeg  = [];
    breakIdx   = find(strcmp({EEG.event.type}, 'break'));
    slowIdx    = find(strcmp({EEG.event.type}, 'too_slow'));
    fixIdx     = find(strcmp({EEG.event.type}, 'fixation_test'));

    for i = 1:length(fixIdx)-1
        t1 = EEG.event(fixIdx(i)).latency;
        t2 = EEG.event(fixIdx(i+1)).latency;
        ts = find([EEG.event(slowIdx).latency] > t1 & [EEG.event(slowIdx).latency] < t2);
        if ~isempty(ts)
            removeSeg = [removeSeg; t1/EEG.srate t2/EEG.srate];
        end
    end

    for i = 1:length(breakIdx)
        b1 = EEG.event(breakIdx(i)).latency;
        if breakIdx(i) < length(EEG.event)
            b2 = EEG.event(breakIdx(i)+1).latency;
        else
            b2 = EEG.xmax;
        end
        removeSeg = [removeSeg; b1/EEG.srate b2/EEG.srate];
    end

    if ~isempty(removeSeg)
        EEG = pop_select(EEG, 'notime', removeSeg);
    end

    % cut after last outcome_test
    out = find(strcmp({EEG.event.type}, 'outcome_test'));
    if ~isempty(out)
        lastLat = EEG.event(out(end)).latency;
        EEG = pop_select(EEG, 'point', [1 lastLat + 1.5*EEG.srate]);
    end

    % channel locations
    EEG = pop_chanedit(EEG, 'load', { ...
        fullfile(fileparts(mfilename('fullpath')), 'cap_channel_locations_tel_aviv.elc') ...
        'filetype' 'elc' });

    % filter
    EEG = pop_eegfiltnew(EEG, 'locutoff', 0.5, 'hicutoff', 35);

    % rereference
    % Participants with unusable mastoids (AVG_REF_SUBJECTS, config_paths.m)
    % get an average reference instead.
    if ismember(subj_num, AVG_REF_SUBJECTS)
        EEG = pop_select(EEG, 'nochannel', {'M1','M2'});
        % exclude EOG from the average by label (after removing M1/M2 it is
        % channel 30; a hardcoded 31 pointed to AF7)
        EEG = pop_reref(EEG, [], 'exclude', find(strcmpi({EEG.chanlocs.labels}, 'EOG')));
    else
        EEG = pop_reref(EEG, {'M1','M2'});
    end

    % resample
    EEG = pop_resample(EEG, 200);

    % ICA
    % rndreset 'no' = fixed random seed, so the decomposition is reproducible
    EEG = pop_runica(EEG, 'icatype', 'runica', 'extended', 1, 'rndreset','no');

    % ----------------------------
    % SAVE
    % ----------------------------
    outfile = fullfile(icaFolder, ['subject_' subj_num '_ica.set']);
    EEG = pop_saveset(EEG, 'filename', outfile);
    disp(['Saved: ' outfile]);
end

disp('Step 1 complete: preprocessing + ICA + trial numbers stamped.');
