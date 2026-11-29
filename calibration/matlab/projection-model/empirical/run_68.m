%% run_68.m -- empirical r-theta mapping, 68-image calibration (Dec 3), robustness check
here = fileparts(mfilename('fullpath'));
orig = fullfile(here, '..', '..', '..', 'data');
R68 = empirical_core('68', fullfile(orig, 'calibration_68.mat'), fullfile(orig, 'calibration_68.mat'), here, 500);
