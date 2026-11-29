function M = rf_models()
%RF_MODELS Candidate projection models. mp(1) is f (px) except for 'scaramuzza' (normalised b).
% mpScale = internal optimiser scaling of each model parameter (not a prior).
% core = requested in the task; the others are supplementary.
def = {
% id             name                                     np  seed            mpScale                     core
 'equidistant',   'equidistant r=f*th',                     1, 2000,           10,                         true
 'equisolid',     'equisolid r=2f*sin(th/2)',               1, 2000,           10,                         true
 'stereographic', 'stereographic r=2f*tan(th/2)',           1, 2000,           10,                         true
 'orthographic',  'orthographic r=f*sin(th)',               1, 2000,           10,                         true
 'rectilinear',   'rectilinear r=f*tan(th)',                1, 2000,           10,                         true
 'sine',          'sine family r=(f/k)sin(k*th)',           2, [2000 0.25],    [10 0.01],                  true
 'tangent',       'tangent family r=(f/k)tan(k*th)',        2, [2000 0],       [10 0.01],                  true
 'kb1',           'equidistant+k1*th^3 (KB1)',              2, [2000 0],       [10 0.001],                 true
 'equisolid1',    'equisolid+d1*u^3, u=2sin(th/2)',         2, [2000 0],       [10 0.001],                 true
 'scaramuzza',    'Scaramuzza a0,a2,a3,a4 (own refit)',     4, [NaN NaN NaN NaN], [0.005 0.001 0.001 0.001], true
 'kb2',           'equidistant+k1*th^3+k2*th^5 (KB2)',      3, [2000 0 0],     [10 0.001 0.001],           false
 'equisolid2',    'equisolid+d1*u^3+d2*u^5',                3, [2000 0 0],     [10 0.001 0.001],           false
 'stereo1',       'stereographic+d1*u^3, u=2tan(th/2)',     2, [2000 0],       [10 0.001],                 false
};
M = struct('id', def(:, 1), 'name', def(:, 2), 'np', def(:, 3), 'seed', def(:, 4), 'mpScale', def(:, 5), 'core', def(:, 6));
for j = 1:numel(M)
    M(j).pure = any(strcmp(M(j).id, {'equidistant', 'equisolid', 'stereographic', 'orthographic', 'rectilinear'}));
end
end
