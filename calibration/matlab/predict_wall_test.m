%% predict_wall_test.m
% Predict where the image-frame boundary lands on the wall/floor in James's 2025-11-12 wall test,
% using MATLAB's fitted fisheye model (96-image final calibration), and compare with his measurements.
% World frame (James's convention): X right, Y up, Z toward the wall. Camera lens at (0, 573, 0) mm,
% optical axis along +Z, perpendicular to the wall at Z = 921.23 mm, no tilt. Floor is Y = 0.
% Camera frame: x right, y down, z forward  ->  world dir = [rx, -ry, rz].
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here, '..', 'data', 'calibration_96.mat'), 'cameraParams');
intr = S.cameraParams.Intrinsics;
W = 3840; H = 2160; h = 573; Dw = 921.23;
c = intr.DistortionCenter; a = intr.MappingCoefficients; Sm = intr.StretchMatrix;

hit = @(p) local_hit(p, c, a, Sm, h, Dw);
fprintf('Camera at (0, %g, 0) mm, wall at Z = %g mm, axis perpendicular, no tilt.\n\n', h, Dw);
pts = {'top-left corner', [0.5 0.5]; 'top-right corner', [W+0.5 0.5]; 'bottom-left corner', [0.5 H+0.5];
       'bottom-right corner', [W+0.5 H+0.5]; 'top edge, centre', [c(1) 0.5]; 'bottom edge, centre', [c(1) H+0.5];
       'left edge, centre row', [0.5 c(2)]; 'right edge, centre row', [W+0.5 c(2)]};
keys = {'TL','TR','BL','BR','Tc','Bc','Lc','Rc'};
fprintf('%-24s %9s %9s %9s  surface\n', 'image point', 'X', 'Y(up)', 'Z');
P = struct();
for k = 1:size(pts, 1)
    [X, Y, Z, surf] = hit(pts{k, 2});
    P.(keys{k}) = [X Y Z];
    fprintf('%-24s %9.1f %9.1f %9.1f  %s\n', pts{k, 1}, X, Y, Z, surf);
end

% Boundary polylines (dense) to find wall/floor crossings, widths and curve lengths
n = 4000;
left = [0.5 * ones(n, 1), linspace(0.5, H + 0.5, n)'];
right = [(W + 0.5) * ones(n, 1), linspace(0.5, H + 0.5, n)'];
bottom = [linspace(0.5, W + 0.5, n)', (H + 0.5) * ones(n, 1)];
top = [linspace(0.5, W + 0.5, n)', 0.5 * ones(n, 1)];
L = local_poly(left, hit); R = local_poly(right, hit); B = local_poly(bottom, hit); T = local_poly(top, hit);

fprintf('\n--- Comparison with the measurements (mm)\n');
cmp = @(name, pred, meas) fprintf('%-46s predicted %8.1f   measured %8s   diff %+7.1f\n', name, pred, meas, pred - str2double(meas));
cmp('Top width (top-left to top-right corner, X)', P.TR(1) - P.TL(1), '3598');
cmp('Middle width (left-right edge, camera height)', P.Rc(1) - P.Lc(1), '2640');
cmp('Bottom corners straight-line distance', norm(P.BR - P.BL), '2245');
cmp('Top corners: X magnitude', P.TR(1), '1799');
cmp('Top corners: height above camera (|Y|-573?)', P.TR(2) - h, '831.25');
cmp('Top corners: height above floor', P.TR(2), '');
cmp('Top edge centre: height above floor', P.Tc(2), '1059');
iL = find(L(:, 4) == 0, 1);   % first point of the left edge that lands on the floor
iB = find(B(:, 4) == 1, 1);   % first point of the bottom edge back on the wall
cmp('Left edge meets wall/floor line: |X|', abs(L(iL, 1)), '1365');
cmp('Bottom edge meets wall/floor line: |X|', abs(B(iB, 1)), '845.5');
cmp('Bottom corners on floor: |X|', abs(P.BL(1)), '1122.5');
cmp('Bottom corners on floor: Z', P.BL(3), '726.23');
cmp('Bottom corners: distance out from wall', Dw - P.BL(3), '195');
cmp('Bottom curve length (floor + wall)', sum(vecnorm(diff(B(:, 1:3)), 2, 2)), '2500');
cmp('Left edge length on wall (top corner to floor)', sum(vecnorm(diff(L(1:iL, 1:3)), 2, 2)), '1980');
fprintf('\nAngles (from the same model): HFOV %.2f, VFOV %.2f deg; top-corner horizontal angle atan(X/Z) = %.2f deg each side\n', ...
    acosd(dot(local_ray([0.5 c(2)], c, a, Sm), local_ray([W+0.5 c(2)], c, a, Sm))), ...
    acosd(dot(local_ray([c(1) 0.5], c, a, Sm), local_ray([c(1) H+0.5], c, a, Sm))), atand(P.TR(1) / Dw));

function r = local_ray(p, c, a, Sm)
uv = Sm \ (p(:) - c(:)); rho = norm(uv);
r = [uv; a(1) + a(2) * rho^2 + a(3) * rho^3 + a(4) * rho^4]; r = r / norm(r);
end

function [X, Y, Z, surf] = local_hit(p, c, a, Sm, h, Dw)
r = local_ray(p, c, a, Sm); d = [r(1); -r(2); r(3)];          % world direction
tW = Dw / d(3); Yw = h + tW * d(2);
if Yw >= 0, X = tW * d(1); Y = Yw; Z = Dw; surf = 'wall';
else, tF = h / -d(2); X = tF * d(1); Y = 0; Z = tF * d(3); surf = 'floor'; end
end

function Q = local_poly(px, hit)
Q = zeros(size(px, 1), 4);
for k = 1:size(px, 1)
    [X, Y, Z, s] = hit(px(k, :)); Q(k, :) = [X Y Z strcmp(s, 'wall')];
end
end
