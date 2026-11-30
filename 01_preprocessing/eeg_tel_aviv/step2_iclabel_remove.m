% ========================================================================
% STEP 2: ICLABEL ARTIFACT REMOVAL
% ========================================================================
%
% What this script does:
%   1. Loads the ICA decompositions of step 1 (step1_ica/)
%   2. Classifies the components with ICLabel
%   3. Removes a component when P(muscle + eye + heart + line noise +
%      channel noise) > .70 and P(brain) < .20
%   4. Saves the cleaned continuous data (step2_ica_cleaned/)
% ========================================================================

clearvars -except onlySubjects; clc;

% Define input/output folders
config_paths;   % sets EEG_ROOT and adds EEGLAB to the path
icaFolder     = fullfile(EEG_ROOT, 'step1_ica');
cleanedFolder = fullfile(EEG_ROOT, 'step2_ica_cleaned');

if ~exist(cleanedFolder, 'dir')
    mkdir(cleanedFolder);
end

files = dir(fullfile(icaFolder, '*.set'));

% optional: process only these subject numbers (e.g. {'<number>'}); empty = all
if ~exist('onlySubjects', 'var'), onlySubjects = {}; end
if ~isempty(onlySubjects)
    files = files(ismember(regexp({files.name}, '\d+', 'match', 'once'), onlySubjects));
end

[ALLEEG, EEG, CURRENTSET, ALLCOM] = eeglab;

for fileIdx = 1:length(files)

    filePath = fullfile(files(fileIdx).folder, files(fileIdx).name);
    EEG = pop_loadset(filePath);

    disp(['Processing ', files(fileIdx).name]);

    [~, name, ~] = fileparts(files(fileIdx).name);
    subject_number = regexp(name, '\d+', 'match', 'once');

    % Run ICLabel
    EEG = pop_iclabel(EEG, 'default');
    ic = EEG.etc.ic_classification.ICLabel.classifications;

    brain_prob    = ic(:,1);
    artifact_prob = sum(ic(:,2:6), 2);

    bad_comps = find(artifact_prob > 0.70 & brain_prob < 0.20);

    disp(['Detected components for removal: ', mat2str(bad_comps')]);

    % Remove components
    EEG = pop_subcomp(EEG, bad_comps, 0);
    
    % Save cleaned dataset
    outputFilename = fullfile(cleanedFolder, ['subject_' subject_number '_cleaned.set']);
    pop_saveset(EEG, 'filename', outputFilename);

    disp(['Saved cleaned: ', outputFilename]);
end

disp('Step 2: ICA components removed for all subjects');
