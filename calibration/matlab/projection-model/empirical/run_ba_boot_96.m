%% run_ba_boot_96.m -- extra bootstrap resamples (new seed) of the BA sine-family k, 96-image calibration
here = fileparts(mfilename('fullpath'));
orig = fullfile(here, '..', '..', '..', 'data');
f96 = fullfile(orig, 'calibration_96.mat');
B = ba_core('96', f96, f96, here, 380, 300, 'bootonly', 7);
