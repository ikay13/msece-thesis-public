%% run_96.m -- empirical r-theta mapping, 96-image final calibration (canonical)
here = fileparts(mfilename('fullpath'));
orig = fullfile(here, '..', '..', '..', 'data');
f96 = fullfile(orig, 'calibration_96.mat');
R96 = empirical_core('96', f96, f96, here, 500);
