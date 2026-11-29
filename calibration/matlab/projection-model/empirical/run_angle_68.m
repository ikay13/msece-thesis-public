%% run_angle_68.m -- repair round: angle-domain check, definition-free shape measures, k definitions (68-image)
here = fileparts(mfilename('fullpath'));
orig = fullfile(here, '..', '..', '..', 'data');
A68 = angle_domain_core('68', fullfile(orig, 'calibration_68.mat'), fullfile(orig, 'calibration_68.mat'), here, 500, 420, 120);
