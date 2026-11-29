%% verify_fov_matlab_model.m
% Field of view of the Vantrue N4 Pro (3840x2160) computed with MATLAB's own fisheye model
% (Computer Vision Toolbox, Scaramuzza polynomial), from the saved calibrations. Read-only on inputs.
% Method: back-project edge pixels to unit rays with the fitted model, FOV = angle between opposite rays.
%   ray ~ [u; v; a0 + a2*rho^2 + a3*rho^3 + a4*rho^4],  [u; v] = StretchMatrix \ (p - DistortionCenter)
% Cross-checks: (1) MATLAB's worldToImage must project each ray back to its pixel;
%               (2) undistortFisheyePoints (MATLAB's own inverse) must give the same angles.
here = fileparts(mfilename('fullpath'));
orig = fullfile(here, '..', 'data');
cals = {
    '96-image final (A)', fullfile(orig, 'calibration_96.mat')
    '68-image (Dec 3)',   fullfile(orig, 'calibration_68.mat')
};
W = 3840; H = 2160;
for k = 1:size(cals, 1)
    S = load(cals{k, 2}, 'cameraParams');
    intr = S.cameraParams.Intrinsics;
    c = intr.DistortionCenter; a = intr.MappingCoefficients; Sm = intr.StretchMatrix;
    ray = @(p) local_ray(p, c, a, Sm);
    edges = struct( ...
        'left', [0.5 c(2)], 'right', [W+0.5 c(2)], 'top', [c(1) 0.5], 'bottom', [c(1) H+0.5], ...
        'tl', [0.5 0.5], 'br', [W+0.5 H+0.5], 'tr', [W+0.5 0.5], 'bl', [0.5 H+0.5]);
    ang = @(p, q) acosd(max(-1, min(1, dot(ray(p), ray(q)))));
    off = @(p) acosd(ray(p)' * [0; 0; 1]);   % angle from the optical axis
    fprintf('\n=== %s  (%s)\n', cals{k, 1}, cals{k, 2});
    fprintf('a0 = %.4f px | centre = (%.4f, %.4f) | stretch = [%g %g; %g %g]\n', a(1), c, Sm');
    fprintf('HFOV  = %.3f deg  (left %.3f, right %.3f)\n', ang(edges.left, edges.right), off(edges.left), off(edges.right));
    fprintf('VFOV  = %.3f deg  (top %.3f, bottom %.3f)\n', ang(edges.top, edges.bottom), off(edges.top), off(edges.bottom));
    fprintf('DFOV  = %.3f deg (TL-BR), %.3f deg (TR-BL)\n', ang(edges.tl, edges.br), ang(edges.tr, edges.bl));
    fprintf('Equidistant approximation (as in another_compareFOV...): H %.3f, V %.3f deg\n', rad2deg(W/a(1)), rad2deg(H/a(1)));
    % Cross-check 1: MATLAB's forward model reprojects each edge ray to its pixel
    fn = fieldnames(edges); err = zeros(numel(fn), 1);
    for j = 1:numel(fn)
        p = edges.(fn{j}); r = ray(p);
        q = worldToImage(intr, rigidtform3d, 1000 * r');
        err(j) = norm(q - p);
    end
    fprintf('Round-trip check via worldToImage: max reprojection difference %.2e px\n', max(err));
    % Cross-check 2: MATLAB's inverse (undistortFisheyePoints) gives the same left/right angles
    [up, ci] = undistortFisheyePoints([edges.left; edges.right; edges.top; edges.bottom], intr);
    xn = (up - ci.PrincipalPoint) ./ ci.FocalLength;
    rr = [xn ones(4, 1)]; rr = rr ./ vecnorm(rr, 2, 2);
    fprintf('undistortFisheyePoints: HFOV %.3f, VFOV %.3f deg\n', acosd(dot(rr(1, :), rr(2, :))), acosd(dot(rr(3, :), rr(4, :))));
end

function r = local_ray(p, c, a, Sm)
uv = Sm \ (p(:) - c(:));
rho = norm(uv);
r = [uv; a(1) + a(2) * rho^2 + a(3) * rho^3 + a(4) * rho^4];
r = r / norm(r);
end
