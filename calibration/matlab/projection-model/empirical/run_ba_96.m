%% run_ba_96.m -- bundle-adjustment independence test, 96-image calibration
here = fileparts(mfilename('fullpath'));
orig = fullfile(here, '..', '..', '..', 'data');
f96 = fullfile(orig, 'calibration_96.mat');
BA96 = ba_core('96', f96, f96, here, 330, 40);
