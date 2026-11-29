%% fov_definitions.m
% "Where is the FOV measured from?" -- James's question, 2026-11-17.
% For the Vantrue N4 Pro (3840x2160) and MATLAB's fitted fisheye model (96-image final calibration),
% measure the horizontal FOV along EVERY image row and the vertical FOV along EVERY image column,
% three ways:
%   chord angle : true 3-D angle between the two rays at the ends of that row/column
%   wall angle  : what tape on a square-on wall gives, atan(X/D) left + atan(X/D) right
%                 (for vertical: atan(Y/D) up + down). This is the angle projected onto the
%                 floor plane (or onto the vertical plane, for VFOV).
%   wall length : width/height of that row/column on an infinite wall at D = 921.23 mm
% Standard HFOV/VFOV use the row/column through the optical centre, where chord = wall angle.
% Coordinates: camera x right, y down, z forward; wall X right, Y up, origin where the optical
% axis meets the wall (camera height). No tilt. Floor ignored (infinite wall). Read-only on inputs.
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here, '..', 'data', 'calibration_96.mat'), 'cameraParams');
intr = S.cameraParams.Intrinsics;
c = intr.DistortionCenter; a = intr.MappingCoefficients; Sm = intr.StretchMatrix;
W = 3840; H = 2160; D = 921.23;
ray = @(P) local_rays(P, c, a, Sm);
toWall = @(Rr) [D * Rr(:, 1) ./ Rr(:, 3), -D * Rr(:, 2) ./ Rr(:, 3)];

% ---------- horizontal: every image row (left edge pixel -> right edge pixel)
v = unique([linspace(0.5, H + 0.5, 2161)'; c(2)]);
L = ray([0.5 * ones(size(v)), v]); R = ray([(W + 0.5) * ones(size(v)), v]);
hChord = acosd(min(1, sum(L .* R, 2)));
hWallAng = atan2d(R(:, 1), R(:, 3)) - atan2d(L(:, 1), L(:, 3));
hWallLen = D * (R(:, 1) ./ R(:, 3) - L(:, 1) ./ L(:, 3));
iCh = find(v == c(2));

% ---------- vertical: every image column (top edge pixel -> bottom edge pixel)
u = unique([linspace(0.5, W + 0.5, 3841)'; c(1)]);
T = ray([u, 0.5 * ones(size(u))]); B = ray([u, (H + 0.5) * ones(size(u))]);
vChord = acosd(min(1, sum(T .* B, 2)));
vWallAng = atan2d(-T(:, 2), T(:, 3)) - atan2d(-B(:, 2), B(:, 3));
vWallLen = D * (B(:, 2) ./ B(:, 3) - T(:, 2) ./ T(:, 3));
iCv = find(u == c(1));

nearestIdx = @(vec, x) interp1(vec, (1:numel(vec))', x, 'nearest');
fprintf('Optical centre (distortion centre) = (%.2f, %.2f) px; image %dx%d; wall at D = %.2f mm\n\n', c, W, H, D);

fprintf('HORIZONTAL: left edge to right edge, one image row at a time\n');
fprintf('%-22s %8s %12s %12s %16s\n', 'image row', 'v (px)', 'chord (deg)', 'wall (deg)', 'wall width (mm)');
rowsSel = [0.5, H / 4, c(2), 3 * H / 4, H + 0.5];
rowNames = {'top edge', '1/4 down', 'through optical centre', '3/4 down', 'bottom edge'};
for k = 1:numel(rowsSel)
    i = nearestIdx(v, rowsSel(k));
    fprintf('%-22s %8.1f %12.2f %12.2f %16.0f\n', rowNames{k}, v(i), hChord(i), hWallAng(i), hWallLen(i));
end
local_minmax('chord angle (deg)', hChord, v, 'row');
local_minmax('wall angle (deg)', hWallAng, v, 'row');
local_minmax('wall width (mm)', hWallLen, v, 'row');

fprintf('\nVERTICAL: top edge to bottom edge, one image column at a time\n');
fprintf('%-22s %8s %12s %12s %16s\n', 'image column', 'u (px)', 'chord (deg)', 'wall (deg)', 'wall height (mm)');
colsSel = [0.5, W / 4, c(1), 3 * W / 4, W + 0.5];
colNames = {'left edge', '1/4 across', 'through optical centre', '3/4 across', 'right edge'};
for k = 1:numel(colsSel)
    i = nearestIdx(u, colsSel(k));
    fprintf('%-22s %8.1f %12.2f %12.2f %16.0f\n', colNames{k}, u(i), vChord(i), vWallAng(i), vWallLen(i));
end
local_minmax('chord angle (deg)', vChord, u, 'column');
local_minmax('wall angle (deg)', vWallAng, u, 'column');
local_minmax('wall height (mm)', vWallLen, u, 'column');

% ---------- diagonal and the envelope of the whole frame
dTLBR = acosd(dot(ray([0.5 0.5]), ray([W + 0.5 H + 0.5])));
dTRBL = acosd(dot(ray([W + 0.5 0.5]), ray([0.5 H + 0.5])));
nb = 4000;
bnd = [linspace(0.5, W + 0.5, nb)', 0.5 * ones(nb, 1);
       (W + 0.5) * ones(nb, 1), linspace(0.5, H + 0.5, nb)';
       linspace(W + 0.5, 0.5, nb)', (H + 0.5) * ones(nb, 1);
       0.5 * ones(nb, 1), linspace(H + 0.5, 0.5, nb)'];
Rb = ray(bnd);
az = atan2d(Rb(:, 1), Rb(:, 3)); el = atan2d(-Rb(:, 2), Rb(:, 3)); off = acosd(Rb(:, 3));
[azL, iL] = min(az); [azR, iR] = max(az); [elU, iU] = max(el); [elD, iD] = min(el); [offMax, iO] = max(off);
fprintf('\nSTANDARD (through the optical centre): HFOV %.3f, VFOV %.3f, DFOV %.3f (TL-BR) / %.3f (TR-BL) deg\n', ...
    hChord(iCh), vChord(iCv), dTLBR, dTRBL);
fprintf('  check: at the centre row chord - wall angle = %.1e deg; at the centre column = %.1e deg\n', ...
    hChord(iCh) - hWallAng(iCh), vChord(iCv) - vWallAng(iCv));
fprintf('ENVELOPE of the whole frame (wall angles, anywhere on the border):\n');
fprintf('  horizontal: %.2f left (at pixel %.0f,%.0f) + %.2f right (at %.0f,%.0f) = %.2f deg\n', ...
    -azL, bnd(iL, :), azR, bnd(iR, :), azR - azL);
fprintf('  vertical:   %.2f up (at pixel %.0f,%.0f) + %.2f down (at %.0f,%.0f) = %.2f deg\n', ...
    elU, bnd(iU, :), -elD, bnd(iD, :), elU - elD);
fprintf('  farthest ray from the optical axis: %.2f deg at pixel (%.0f, %.0f)\n', offMax, bnd(iO, :));

% ---------- wall test at the centre row: what 2640 mm implies, and how sensitive it is
tL = -L(iCh, 1) / L(iCh, 3); tR = R(iCh, 1) / R(iCh, 3);
hf = @(Dd, Ww) atand(Ww * tL / (tL + tR) / Dd) + atand(Ww * tR / (tL + tR) / Dd);
Wm = 2640;
fprintf('\nWALL TEST, centre row: measured width %.0f mm at D = %.2f mm -> HFOV %.2f deg (model %.2f)\n', ...
    Wm, D, hf(D, Wm), hChord(iCh));
fprintf('  distance at which 2640 mm matches the model exactly: %.1f mm (%.1f mm closer than %.2f)\n', ...
    Wm / (tL + tR), D - Wm / (tL + tR), D);
fprintf('  sensitivity: %+.3f deg per +1 mm of distance; %+.3f deg per +1 mm of total width\n', ...
    hf(D + 0.5, Wm) - hf(D - 0.5, Wm), hf(D, Wm + 0.5) - hf(D, Wm - 0.5));

% ---------- check of projectionMapOnWall.m's ray construction (line 84: dirsCam = [ptsUnd, 1])
[pu, ci] = undistortFisheyePoints([0.5 c(2); W + 0.5 c(2); c], intr);
fprintf('\nundistortFisheyePoints output for left-edge, right-edge, centre pixels:\n');
fprintf('  (%.1f, %.1f)  (%.1f, %.1f)  (%.1f, %.1f)   virtual camera f = (%.1f, %.1f), pp = (%.1f, %.1f)\n', ...
    pu', ci.FocalLength, ci.PrincipalPoint);
xnCorrect = (pu - ci.PrincipalPoint) ./ ci.FocalLength;
fprintf('  correct normalised x for the left/right edge: %.4f / %.4f  -> wall X at D: %.1f / %.1f mm\n', ...
    xnCorrect(1:2, 1), D * xnCorrect(1:2, 1));
fprintf('  as projectionMapOnWall uses them (pixels as normalised coords): x = %.1f / %.1f -> wall X %.0f / %.0f mm\n', ...
    pu(1:2, 1), D * pu(1:2, 1));

% ---------- figure
f = figure('Visible', 'off', 'Position', [0 0 1900 600], 'Color', 'w');
try, theme(f, 'light'); catch, end   % R2025a+ defaults figures to the desktop's dark theme
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); axis(ax, 'equal'); grid(ax, 'on');
for fr = (1:7) / 8
    pr = toWall(ray([linspace(0.5, W + 0.5, 400)', fr * H * ones(400, 1)]));
    plot(ax, pr(:, 1), pr(:, 2), 'Color', [0.70 0.75 0.90]);
    pc = toWall(ray([fr * W * ones(400, 1), linspace(0.5, H + 0.5, 400)']));
    plot(ax, pc(:, 1), pc(:, 2), 'Color', [0.90 0.72 0.72]);
end
pb = toWall(Rb); plot(ax, pb([1:end 1], 1), pb([1:end 1], 2), 'k-', 'LineWidth', 1.6);
pr = toWall(ray([linspace(0.5, W + 0.5, 400)', c(2) * ones(400, 1)])); plot(ax, pr(:, 1), pr(:, 2), 'b-', 'LineWidth', 2.2);
pc = toWall(ray([c(1) * ones(400, 1), linspace(0.5, H + 0.5, 400)'])); plot(ax, pc(:, 1), pc(:, 2), 'r-', 'LineWidth', 2.2);
iTop = nearestIdx(v, 0.5); iBot = nearestIdx(v, H + 0.5); iLft = nearestIdx(u, 0.5); iRgt = nearestIdx(u, W + 0.5);
pTop = toWall(T(iCv, :)); pBot = toWall(B(iCv, :));
text(ax, 0, pTop(2) + 60, sprintf('top edge: %.0f mm, %.1f%s chord', hWallLen(iTop), hChord(iTop), char(176)), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
text(ax, -700, 70, sprintf('centre row: %.0f mm = HFOV %.1f%s', hWallLen(iCh), hChord(iCh), char(176)), ...
    'Color', 'b', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9, 'FontWeight', 'bold', ...
    'BackgroundColor', 'w', 'Margin', 1);
text(ax, 0, pBot(2) - 60, sprintf('bottom edge: %.0f mm, %.1f%s chord', hWallLen(iBot), hChord(iBot), char(176)), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 9);
text(ax, 60, -250, sprintf('centre column: %.0f mm\n= VFOV %.1f%s', vWallLen(iCv), vChord(iCv), char(176)), ...
    'Color', 'r', 'FontSize', 9, 'FontWeight', 'bold', 'BackgroundColor', 'w', 'Margin', 1);
text(ax, min(pb(:, 1)), 0, sprintf('left edge\n%.0f mm tall', vWallLen(iLft)), 'FontSize', 9, 'HorizontalAlignment', 'left');
text(ax, max(pb(:, 1)), 0, sprintf('right edge\n%.0f mm tall', vWallLen(iRgt)), 'FontSize', 9, 'HorizontalAlignment', 'right');
xlabel(ax, 'X on wall (mm), 0 = optical axis'); ylabel(ax, 'Y on wall (mm, up), 0 = camera height');
title(ax, sprintf('Image frame on a square-on wall, D = %.0f mm (floor ignored)', D));
ax2 = nexttile(tl); hold(ax2, 'on'); grid(ax2, 'on');
plot(ax2, v, hWallAng, 'b-', 'LineWidth', 1.6); plot(ax2, v, hChord, 'k--', 'LineWidth', 1.6);
xline(ax2, c(2), ':', 'optical centre row', 'LabelVerticalAlignment', 'bottom');
xlabel(ax2, 'image row v (px), 0 = top'); ylabel(ax2, 'horizontal angle (deg)'); xlim(ax2, [0 H]);
legend(ax2, {'wall/tape angle: atan(X_L/D) + atan(X_R/D)', 'true 3-D angle between the two end rays'}, 'Location', 'north');
title(ax2, 'Horizontal FOV measured along each image row');
ax3 = nexttile(tl); hold(ax3, 'on'); grid(ax3, 'on');
plot(ax3, u, vWallAng, 'r-', 'LineWidth', 1.6); plot(ax3, u, vChord, 'k--', 'LineWidth', 1.6);
xline(ax3, c(1), ':', 'optical centre column', 'LabelVerticalAlignment', 'bottom');
xlabel(ax3, 'image column u (px), 0 = left'); ylabel(ax3, 'vertical angle (deg)'); xlim(ax3, [0 W]);
legend(ax3, {'wall/tape angle: atan(Y_{up}/D) + atan(Y_{down}/D)', 'true 3-D angle between the two end rays'}, 'Location', 'north');
title(ax3, 'Vertical FOV measured along each image column');
exportgraphics(f, fullfile(here, 'fov_definitions.png'), 'Resolution', 150);
close(f);
fprintf('\nFigure: %s\n', fullfile(here, 'fov_definitions.png'));

function Rr = local_rays(P, c, a, Sm)
% Unit rays (camera frame) for N-by-2 pixel positions, MATLAB/Scaramuzza fisheye model.
UV = (Sm \ (P - c)')';
rho = vecnorm(UV, 2, 2);
Rr = [UV, a(1) + a(2) * rho .^ 2 + a(3) * rho .^ 3 + a(4) * rho .^ 4];
Rr = Rr ./ vecnorm(Rr, 2, 2);
end

function local_minmax(label, val, pos, what)
[mn, imn] = min(val); [mx, imx] = max(val);
fprintf('  %-18s min %8.2f at %s %7.1f | max %8.2f at %s %7.1f\n', label, mn, what, pos(imn), mx, what, pos(imx));
end
