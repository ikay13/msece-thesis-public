%% verify_angles.m
% Identifiability of the r-theta mapping: how far apart are the per-pixel incidence angles implied by
% models that fit the 96-image corners about equally well (refit bundle adjustments, each with its own
% centre, stretch and poses)? Compares every model's theta(pixel) with the Scaramuzza refit (= MATLAB's
% calibration) inside the detected range and in the extrapolated ring. Read-only on inputs.
here = fileparts(mfilename('fullpath'));
base = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..');
refitDir = fullfile(base, 'matlab', 'projection-model', 'refit');
addpath(refitDir);
t00 = tic;
fprintf('verify_angles | %s\n', char(datetime('now')));
W = 3840; H = 2160;
L = load(fullfile(refitDir, 'refit_results.mat'), 'RES'); L3 = load(fullfile(refitDir, 'refit_stage3_results.mat'), 'OUT');
S96 = load(fullfile(base, 'data', 'calibration_96.mat'), 'cameraParams');
intr = S96.cameraParams.Intrinsics;
R = L.RES(1); M = R.M; st = R.stats; ids = {M.id}; D = R.D;
thDmax = max(D.thRef);
[UU, VV] = meshgrid(30:60:W, 30:60:H);
P = [UU(:) VV(:); 0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5];
nP = size(P, 1); iC = nP - 3:nP;
% MATLAB's model directly
c = intr.DistortionCenter; a = intr.MappingCoefficients;
uv = (intr.StretchMatrix \ (P - c)')'; rr = hypot(uv(:, 1), uv(:, 2));
thML = atan2(rr, a(1) + a(2) * rr.^2 + a(3) * rr.^3 + a(4) * rr.^4);
jS = find(strcmp(ids, 'scaramuzza'));
thS = rf_theta_of_pixel(P, st{jS}.xG, M(jS));
fprintf('Scaramuzza refit vs MATLAB model: max |dtheta| %.2e deg over %d pixels; data max theta %.4f rad\n', max(abs(rad2deg(thS - thML))), nP, thDmax);
in = thML <= thDmax; out = thML > thDmax;
fprintf('pixels: %d inside detected range, %d beyond (%.2f %%)\n', nnz(in), nnz(out), 100 * mean(out(1:end - 4)));
M5 = struct('id', 'equisolid5', 'name', 'equisolid+d5*u^5', 'np', 2, 'seed', [2000 0], 'mpScale', [10 0.001], 'core', false, 'pure', false);
list = {'kb2', 'equisolid2', 'equisolid5', 'tangent', 'sine', 'kb1', 'equisolid1', 'equisolid', 'equidistant'};
binsDeg = [10 20 30 40 50 57.3 59.47];
fprintf('\ntheta_model(pixel) - theta_MATLAB(pixel), deg; "near X" = mean over pixels with MATLAB theta within 0.5 deg of X\n');
fprintf('%-12s %8s | %8s %8s | %8s %8s | %s | %s\n', 'model', 'f', 'maxIn', 'rmsIn', 'maxOut', 'TLcorner', strjoin(arrayfun(@(b) sprintf('near%5.1f', b), binsDeg, 'UniformOutput', false), ' '), 'DFOV-change');
for s = list
    if strcmp(s{1}, 'equisolid5'), xG = L3.OUT(1).S5.xG; Mj = M5; f = L3.OUT(1).S5.f;
    else, j = find(strcmp(ids, s{1})); xG = st{j}.xG; Mj = M(j); f = st{j}.f; end
    th = rf_theta_of_pixel(P, xG, Mj);
    dd = rad2deg(th - thML);
    nb = arrayfun(@(b) mean(dd(abs(rad2deg(thML) - b) < 0.5)), binsDeg);
    % DFOV TL-BR through each model's own rays vs MATLAB's
    [~, ray] = rf_theta_of_pixel(P(iC([1 4]), :), xG, Mj);
    dfov = acosd(dot(ray(1, :), ray(2, :)));
    fprintf('%-12s %8.2f | %8.3f %8.3f | %8.3f %8.3f | %s | %8.3f\n', s{1}, f, max(abs(dd(in))), sqrt(mean(dd(in).^2)), max(abs(dd(out))), dd(iC(1)), ...
        sprintf('%9.3f ', nb), dfov);
end
% MATLAB DFOV
uvC = (intr.StretchMatrix \ (P(iC([1 4]), :) - c)')'; rC = hypot(uvC(:, 1), uvC(:, 2)); zC = a(1) + a(2) * rC.^2 + a(3) * rC.^3 + a(4) * rC.^4;
rays = [uvC zC]; rays = rays ./ vecnorm(rays, 2, 2);
fprintf('MATLAB DFOV(TL-BR) %.3f deg\n', acosd(dot(rays(1, :), rays(2, :))));
% equisolid with f = a0 and with f = 2067.13 (curve frame fit) on MATLAB's centre/stretch
for fe = [a(1) 2067.13 st{strcmp(ids, 'equisolid')}.f]
    th = 2 * asin(min(1, rr / (2 * fe))); dd = rad2deg(th - thML);
    nb = arrayfun(@(b) mean(dd(abs(rad2deg(thML) - b) < 0.5)), binsDeg);
    fprintf('equisolid f=%.2f on MATLAB centre: maxIn %.3f | %s | TL corner %.3f\n', fe, max(abs(dd(in))), sprintf('%9.3f ', nb), dd(iC(1)));
end
fprintf('done %.1f s\n', toc(t00));
