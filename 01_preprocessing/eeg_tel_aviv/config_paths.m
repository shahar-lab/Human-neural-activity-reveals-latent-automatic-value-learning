% Paths for the Tel Aviv EEG preprocessing (steps 1-3). Edit before running.
%
% EEG_ROOT must contain data_raw/ with the raw recordings (.xdf, or .set for
% recordings whose event markers had to be repaired by hand). The raw data are
% not part of the Zenodo deposit (see README); the steps write their outputs
% to subfolders of EEG_ROOT.

EEG_ROOT    = fullfile(pwd, 'eeg_tel_aviv_raw');   % ignored by git; better kept outside the repository
EEGLAB_PATH = 'C:\path\to\eeglab2024.2.1';   % EEGLAB 2024.2.1 with ICLabel 1.7

% Raw-file numbers (as strings) of participants whose mastoid channels were
% unusable; step 1 gives them an average reference (EOG excluded) instead of
% the M1/M2 reference. Two participants in our data.
AVG_REF_SUBJECTS = {};

if ~exist('eeglab', 'file')
    addpath(EEGLAB_PATH);
end
