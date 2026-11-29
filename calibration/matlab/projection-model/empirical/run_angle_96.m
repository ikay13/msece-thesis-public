%% run_angle_96.m -- repair round: angle-domain check, definition-free shape measures, k definitions (96-image)
here = fileparts(mfilename('fullpath'));
orig = fullfile(here, '..', '..', '..', 'data');
f96 = fullfile(orig, 'calibration_96.mat');
A96 = angle_domain_core('96', f96, f96, here, 500, 900, 215);   % 215 = resample count of the first run (reproduces it)
