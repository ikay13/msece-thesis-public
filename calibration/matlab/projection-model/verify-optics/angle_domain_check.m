%% angle_domain_check.m  (verify-optics)  read-only on inputs
% If a pure closed-form model replaces MATLAB's polynomial as the pixel -> ray mapping (same centre and
% stretch), how wrong are the ray angles, and the frame FOVs? Reprojection RMS after re-fitting poses hides
% this, because the poses absorb part of a wrong model.
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here, '..', '..', '..', 'data', 'calibration_96.mat'), 'cameraParams');
intr = S.cameraParams.Intrinsics; c = intr.DistortionCenter; a = intr.MappingCoefficients; Sm = intr.StretchMatrix; a0 = a(1);
W = 3840; H = 2160; d2r = pi / 180;
P = @(r) a(1) + a(2) * r.^2 + a(3) * r.^3 + a(4) * r.^4;
thPoly = @(r) atan2(r, P(r));
models = {
    'equisolid f = a0 = 2059.17',              @(r) 2 * asin(min(1, r / (2 * a0)));
    'equisolid f = 2064.42 (best on data rng)', @(r) 2 * asin(min(1, r / (2 * 2064.42)));
    'equisolid f = 2099.85 (refit BA)',        @(r) 2 * asin(min(1, r / (2 * 2099.851)));
    'equisolid f = 2101.97 (empirical BA)',    @(r) 2 * asin(min(1, r / (2 * 2101.97)));
    'sine k 0.4481 f 2044.97 (refit BA)',      @(r) asin(min(1, 0.4481 * r / 2044.969)) / 0.4481;
    'sine k 0.4730 f = a0 (curve, data rng)',  @(r) asin(min(1, 0.4730 * r / a0)) / 0.4730;
    'equisolid+u^5 d5 .00731 f 2053.34 (refit)', [];
    'equidistant f = 1854.57 (refit BA)',      @(r) r / 1854.574;
    'equidistant f = a0',                      @(r) r / a0};
% equisolid + d5 u^5 : r = f (u + d5 u^5), u = 2 sin(theta/2) -> invert numerically
fq = 2053.344; d5 = 0.00731;
models{7, 2} = @(r) arrayfun(@(rr) 2 * asin(min(1, fzero(@(u) fq * (u + d5 * u^5) - rr, [0 1.6]) / 2)), r);
rhoData = 2055.9; rhoCorner = 2247.1;
thGrid = [10 20 30 40 50 rad2deg(1) 59.47 65.40];
rhoGrid = arrayfun(@(t) fzero(@(r) thPoly(r) - t * d2r, [0 4000]), thGrid);
fprintf('Angle error (model - polynomial, deg) for the pixel whose polynomial angle is theta (MATLAB centre and stretch)\n');
fprintf('%-42s', 'theta (deg) ->'); fprintf('%7.2f', thGrid); fprintf(' | max|err| 0-59.47  0-65.40 | HFOV   VFOV   DFOV(TL-BR)\n');
rs = linspace(0, rhoCorner, 3000);
edgePix = [0.5 c(2); W + 0.5 c(2); c(1) 0.5; c(1) H + 0.5; 0.5 0.5; W + 0.5 H + 0.5];
uvE = (Sm \ (edgePix - c)')'; rhoE = vecnorm(uvE, 2, 2); phiE = atan2(uvE(:, 2), uvE(:, 1));
fovOf = @(thf) local_fov(thf(rhoE), phiE);
fprintf('%-42s', 'MATLAB polynomial (reference)'); z = repmat({'0'}, 1, numel(thGrid)); fprintf('%7s', z{:});
fv = fovOf(thPoly); fprintf(' | %8s %8s       | %6.2f %6.2f %6.2f\n', '-', '-', fv);
for j = 1:size(models, 1)
    g = models{j, 2};
    e = (g(rhoGrid) - thPoly(rhoGrid)) / d2r;
    eAll = (g(rs) - thPoly(rs)) / d2r;
    fv = fovOf(g);
    fprintf('%-42s', models{j, 1}); fprintf('%+7.3f', e);
    fprintf(' | %8.3f %8.3f       | %6.2f %6.2f %6.2f\n', max(abs(eAll(rs <= rhoData))), max(abs(eAll)), fv);
end

function fv = local_fov(th, phi)
% unit rays from (theta, phi); FOV = angle between opposite edge rays
R = [sin(th) .* cos(phi), sin(th) .* sin(phi), cos(th)];
fv = [acosd(dot(R(1, :), R(2, :))), acosd(dot(R(3, :), R(4, :))), acosd(dot(R(5, :), R(6, :)))];
end
