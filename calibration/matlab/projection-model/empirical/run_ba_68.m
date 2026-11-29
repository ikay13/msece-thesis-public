%% run_ba_68.m -- bundle-adjustment independence test, 68-image calibration (robustness)
here = fileparts(mfilename('fullpath'));
orig = fullfile(here, '..', '..', '..', 'data');
BA68 = ba_core('68', fullfile(orig, 'calibration_68.mat'), fullfile(orig, 'calibration_68.mat'), here, 330, 40);
