function R = empirical_core(tag, camFile, ptsFile, outDir, nBoot)
%EMPIRICAL_CORE  Empirical r-theta mapping of the Vantrue N4 Pro from the detected ChArUco corners.
%   R = empirical_core(tag, camFile, ptsFile, outDir, nBoot)
%   tag      label used in file names ('96' or '68')
%   camFile  .mat with cameraParams (fisheyeParameters, MATLAB/Scaramuzza model)
%   ptsFile  .mat with imagePoints [54x2xN], worldPoints [54x2], imageFileNames
%   For every detected corner: theta_true = off-axis angle of the board point in the camera frame
%   (from the calibration extrinsics), rho_meas = radius of the detected pixel from the distortion
%   centre after the stretch correction. Then: coverage, least-squares fits of the classical
%   projections and of the sine / tangent one-parameter families, bootstrap over images.
%   Read-only on the inputs; writes only into outDir.

rng(20261117, 'twister');
S = load(camFile, 'cameraParams');
P = load(ptsFile, 'imagePoints', 'worldPoints', 'imageFileNames');
cp = S.cameraParams; intr = cp.Intrinsics;
c = intr.DistortionCenter; a = intr.MappingCoefficients; Sm = intr.StretchMatrix; a0 = a(1);
H = intr.ImageSize(1); W = intr.ImageSize(2);
nI = cp.NumPatterns; nP = size(P.worldPoints, 1);
assert(size(P.imagePoints, 3) == nI, 'imagePoints / cameraParams image count mismatch');
wp3 = [P.worldPoints, zeros(nP, 1)];
names = cellfun(@local_base, P.imageFileNames, 'UniformOutput', false);
fprintf('=== %s-image calibration | %s\n', tag, local_base(camFile));
fprintf('a = [%.4f %.6g %.6g %.6g] | c = (%.4f, %.4f) | Sm = [%.6f %.6f; %.6f %.6f] | %d images x %d corners\n', ...
    a, c, Sm', nI, nP);

%% ---------- 1. per-corner theta_true and rho_meas, with the extrinsics convention validated
N = nI * nP;
img = zeros(N, 1); pid = zeros(N, 1); XY = zeros(N, 2); pix = zeros(N, 2); Pc = zeros(N, 3);
eW2I = zeros(N, 1); eStored = zeros(N, 1);
for i = 1:nI
    Rm = rotvec2mat3d(cp.RotationVectors(i, :)); t = cp.TranslationVectors(i, :);
    Pcam = (Rm * wp3' + t')';                         % pattern -> camera, x right, y down, z optical axis
    q = worldToImage(intr, rigidtform3d(Rm, t), wp3);
    p = P.imagePoints(:, :, i);
    idx = (i - 1) * nP + (1:nP);
    img(idx) = i; pid(idx) = 1:nP; XY(idx, :) = P.worldPoints; pix(idx, :) = p; Pc(idx, :) = Pcam;
    eW2I(idx) = vecnorm(q - p, 2, 2);
    eStored(idx) = vecnorm(cp.ReprojectionErrors(:, :, i), 2, 2);
end
ok = all(~isnan(pix), 2);
img = img(ok); pid = pid(ok); XY = XY(ok, :); pix = pix(ok, :); Pc = Pc(ok, :); eW2I = eW2I(ok); eStored = eStored(ok);
n = numel(img);
uv = (Sm \ (pix - c)')';
rho = vecnorm(uv, 2, 2);
th = atan2(vecnorm(Pc(:, 1:2), 2, 2), Pc(:, 3));
thDeg = rad2deg(th);
polyv = @(r) a(1) + a(2) * r.^2 + a(3) * r.^3 + a(4) * r.^4;
thPoly = atan2(rho, polyv(rho));                      % angle the Scaramuzza model assigns to the detected pixel
rhoPoly = local_poly_rho(th, a);                      % radius the Scaramuzza model predicts for theta_true
daz = angle(exp(1i * (atan2(uv(:, 2), uv(:, 1)) - atan2(Pc(:, 2), Pc(:, 1)))));
tang = rho .* daz;                                    % tangential (azimuth) mismatch in px
fprintf('\n[1] extrinsics: P_cam = rotvec2mat3d(RotationVectors(i,:)) * [X;Y;0] + TranslationVectors(i,:)''  (rigidtform3d(R,t))\n');
fprintf('    detected corners used: %d of %d (NaN-free)\n', n, N);
fprintf('    worldToImage reprojection vs detected: mean %.4f px, RMS %.4f, max %.4f | MATLAB MeanReprojectionError %.4f\n', ...
    mean(eW2I), sqrt(mean(eW2I .^ 2)), max(eW2I), cp.MeanReprojectionError);
fprintf('    vs stored cameraParams.ReprojectionErrors: max |difference of norms| %.2e px; P_cam z range %.0f..%.0f mm\n', ...
    max(abs(eW2I - eStored)), min(Pc(:, 3)), max(Pc(:, 3)));
sel = rho > 200;
fprintf('    azimuth check (rho > 200 px, n=%d): |dphi| median %.4f deg, 99th pct %.4f, max %.4f; tangential offset RMS %.3f px, max %.3f px\n', ...
    nnz(sel), median(abs(rad2deg(daz(sel)))), prctile(abs(rad2deg(daz(sel))), 99), max(abs(rad2deg(daz(sel)))), ...
    sqrt(mean(tang .^ 2)), max(abs(tang)));
fprintf('    radial check: rho_meas - rho_poly(theta_true) RMS %.3f px, mean %+.3f, max |.| %.3f px; theta_true - theta_poly(pixel) RMS %.3f mrad\n', ...
    sqrt(mean((rho - rhoPoly) .^ 2)), mean(rho - rhoPoly), max(abs(rho - rhoPoly)), 1e3 * sqrt(mean((th - thPoly) .^ 2)));

%% ---------- 2. coverage
edges = 0:5:5 * ceil(max(thDeg) / 5);
cnt = histcounts(thDeg, edges);
big = th > 1;
cornersPix = [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5];
cornerTh = atan2(vecnorm((Sm \ (cornersPix - c)')', 2, 2), polyv(vecnorm((Sm \ (cornersPix - c)')', 2, 2)));
[gu, gv] = meshgrid(linspace(0.5, W + 0.5, 769), linspace(0.5, H + 0.5, 433));
guv = (Sm \ ([gu(:) gv(:)] - c)')'; gr = vecnorm(guv, 2, 2); gth = reshape(atan2(gr, polyv(gr)), size(gu));
fprintf('\n[2] coverage: max theta_true %.3f deg = %.4f rad (image %d, %s, corner %d); max rho_meas %.1f px\n', ...
    max(thDeg), max(th), img(thDeg == max(thDeg)), names{img(thDeg == max(thDeg))}, pid(thDeg == max(thDeg)), max(rho));
fprintf('    frame corners (Scaramuzza model): TL %.2f, TR %.2f, BL %.2f, BR %.2f deg; frame area beyond 1 rad: %.2f %% of pixels\n', ...
    rad2deg(cornerTh), 100 * mean(gth(:) > 1));
fprintf('    points per 5-deg bin:');
for j = 1:numel(cnt), fprintf(' %d-%d:%d', edges(j), edges(j + 1), cnt(j)); end
fprintf('\n    theta > 1 rad: %d of %d points (%.2f %%), from %d of %d images; theta > 60 deg: %d points\n', ...
    nnz(big), n, 100 * nnz(big) / n, numel(unique(img(big))), nI, nnz(thDeg > 60));
q = [nnz(big & pix(:, 1) < c(1) & pix(:, 2) < c(2)), nnz(big & pix(:, 1) >= c(1) & pix(:, 2) < c(2)), ...
     nnz(big & pix(:, 1) < c(1) & pix(:, 2) >= c(2)), nnz(big & pix(:, 1) >= c(1) & pix(:, 2) >= c(2))];
fprintf('    > 1 rad points by frame quadrant: TL %d, TR %d, BL %d, BR %d\n', q);
ub = unique(img(big));
cb = arrayfun(@(i) nnz(big & img == i), ub); mb = arrayfun(@(i) max(thDeg(img == i)), ub);
[~, o] = sort(cb, 'descend'); ub = ub(o); cb = cb(o); mb = mb(o);
fprintf('    images with > 1 rad points [index: file (count, max theta deg)]:');
for j = 1:numel(ub)
    if mod(j - 1, 3) == 0, fprintf('\n     '); end
    fprintf(' %3d:%s (%d, %.2f)', ub(j), strrep(names{ub(j)}, '_N_A.JPG', ''), cb(j), mb(j));
end
fprintf('\n');

%% ---------- 3. fits
gS = @(x, s) local_gsin(x, s); gT = @(x, s) local_gtan(x, s);
M = struct('name', {'rectilinear', 'stereographic', 'equidistant', 'equisolid', 'orthographic', 'sine family', 'tangent family'}, ...
    'g', {@(x, s) tan(x), @(x, s) 2 * tan(x / 2), @(x, s) x, @(x, s) 2 * sin(x / 2), @(x, s) sin(x), gS, gT}, ...
    'fam', {false, false, false, false, false, true, true}, ...
    'srange', {[], [], [], [], [], [-1 1.5], [-1 1]});
binsR = {th < 0.5, th >= 0.5 & th <= 1, th > 1};
rows = {};
fitRes = struct();
for m = 1:numel(M)
    for fmode = 1:2
        fFix = []; if fmode == 2, fFix = a0; end
        if M(m).fam
            [s, f] = local_fitfam(th, rho, M(m).g, fFix, M(m).srange);
        else
            s = NaN; g = M(m).g(th, 0);
            if isempty(fFix), f = (g' * rho) / (g' * g); else, f = fFix; end
        end
        res = rho - f * M(m).g(th, s);
        st = local_stats(res, binsR);
        key = sprintf('m%d_f%d', m, fmode);
        fitRes.(key) = struct('name', M(m).name, 'fmode', fmode, 'f', f, 's', s, 'k', local_k(s), 'stats', st, 'res', res);
        rows(end + 1, :) = {M(m).name, fmode, f, local_kstr(s), st}; %#ok<AGROW>
    end
end
resP = rho - rhoPoly; stP = local_stats(resP, binsR);
fprintf('\n[3] least-squares fits of rho_meas(theta_true)  [residual = rho_meas - model, px; bins in rad]\n');
fprintf('    %-15s %-7s %10s %16s %7s %8s %7s %8s %7s %9s\n', 'model', 'f', 'f (px)', 'k', 'RMS', 'max|r|', 'RMS<.5', 'RMS.5-1', 'RMS>1', 'mean>1');
for r = 1:size(rows, 1)
    st = rows{r, 5};
    fprintf('    %-15s %-7s %10.2f %16s %7.2f %8.2f %7.2f %8.2f %7.2f %+9.2f\n', rows{r, 1}, local_fstr(rows{r, 2}), rows{r, 3}, rows{r, 4}, ...
        st.rms, st.maxabs, st.rmsBin(1), st.rmsBin(2), st.rmsBin(3), st.meanBin(3));
end
fprintf('    %-15s %-7s %10.2f %16s %7.2f %8.2f %7.2f %8.2f %7.2f %+9.2f\n', 'Scaramuzza poly', 'MATLAB', a0, '-', stP.rms, stP.maxabs, ...
    stP.rmsBin(1), stP.rmsBin(2), stP.rmsBin(3), stP.meanBin(3));
fprintf('    points per bin: <0.5 rad %d | 0.5-1 rad %d | >1 rad %d\n', nnz(binsR{1}), nnz(binsR{2}), nnz(binsR{3}));

% local k: for each 5-deg bin (theta >= 15 deg) the sine-family k that matches the bin with f = a0
locEdges = 15:5:edges(end);
locK = local_localk(th, rho, a0, locEdges);

%% ---------- bootstrap over images
idxOf = accumarray(img, (1:n)', [nI 1], @(v) {v});
B = struct('sF', nan(nBoot, 2), 'sA', nan(nBoot, 1), 'tF', nan(nBoot, 2), 'tA', nan(nBoot, 1), ...
    'fEqs', nan(nBoot, 1), 'fEqd', nan(nBoot, 1), 'locK', nan(nBoot, numel(locEdges) - 1), 'nBig', nan(nBoot, 1));
tB = tic;
for b = 1:nBoot
    ii = randi(nI, nI, 1);
    sb = vertcat(idxOf{ii});
    x = th(sb); y = rho(sb);
    [s1, f1] = local_fitfam(x, y, gS, [], [-1 1.5]); B.sF(b, :) = [local_k(s1) f1];
    B.sA(b) = local_k(local_fitfam(x, y, gS, a0, [-1 1.5]));
    [s3, f3] = local_fitfam(x, y, gT, [], [-1 1]); B.tF(b, :) = [local_k(s3) f3];
    B.tA(b) = local_k(local_fitfam(x, y, gT, a0, [-1 1]));
    g = 2 * sin(x / 2); B.fEqs(b) = (g' * y) / (g' * g);
    B.fEqd(b) = (x' * y) / (x' * x);
    B.locK(b, :) = local_localk(x, y, a0, locEdges);
    B.nBig(b) = nnz(x > 1);
end
fprintf('\n    bootstrap over images: %d resamples of %d images (%.1f s); points > 1 rad per resample: median %d, range %d-%d\n', ...
    nBoot, nI, toc(tB), median(B.nBig), min(B.nBig), max(B.nBig));
local_bootline('sine family, f free:  k', fitRes.m6_f1.k, B.sF(:, 1));
local_bootline('sine family, f free:  f', fitRes.m6_f1.f, B.sF(:, 2));
fprintf('      corr(k, f) over resamples (sine family, f free) = %.3f\n', corr(B.sF(:, 1), B.sF(:, 2)));
local_bootline('sine family, f = a0:  k', fitRes.m6_f2.k, B.sA);
local_bootline('tangent fam, f free:  k', fitRes.m7_f1.k, B.tF(:, 1));
local_bootline('tangent fam, f = a0:  k', fitRes.m7_f2.k, B.tA);
local_bootline('equisolid f (free)     ', fitRes.m4_f1.f, B.fEqs);
local_bootline('equidistant f (free)   ', fitRes.m3_f1.f, B.fEqd);
fprintf('      (k < 0 printed for the tangent family means k^2 < 0: the tanh continuation, i.e. compressing faster than equidistant;\n');
fprintf('       the best physical member k >= 0 of the tangent family is then k = 0 = equidistant.)\n');
fprintf('    fraction of resamples with sine-family k (f free) >= 0.5: %.3f; with k (f = a0) >= 0.5: %.3f\n', mean(B.sF(:, 1) >= 0.5), mean(B.sA >= 0.5));
fprintf('\n    local sine-family k per theta bin (f = a0 = %.2f px): estimate [bootstrap SD]\n     ', a0);
for j = 1:numel(locK)
    fprintf(' %d-%d:%.3f[%.3f]', locEdges(j), locEdges(j + 1), locK(j), std(B.locK(:, j), 'omitnan'));
    if mod(j, 6) == 0 && j < numel(locK), fprintf('\n     '); end
end
fprintf('\n');

%% ---------- figures
cols = lines(7); cols(8, :) = [0 0 0];
thG = linspace(0, deg2rad(max(max(thDeg), max(rad2deg(cornerTh))) + 3), 400)';
oneRad = rad2deg(1);
grey = [0.62 0.62 0.62]; hl = [0.85 0.33 0.10];
% Figure A: rho vs theta and deviation from a0*theta
f1 = figure('Visible', 'off', 'Position', [0 0 1700 680], 'Color', 'w'); try, theme(f1, 'light'); catch, end
tl = tiledlayout(f1, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
scatter(ax, thDeg(~big), rho(~big), 3, grey, 'filled', 'HandleVisibility', 'off');
scatter(ax, thDeg(big), rho(big), 6, hl, 'filled', 'DisplayName', sprintf('detected corners, \\theta > 1 rad (n=%d)', nnz(big)));
for m = 1:numel(M)
    fr = fitRes.(sprintf('m%d_f1', m));
    plot(ax, rad2deg(thG), fr.f * M(m).g(thG, fr.s), '-', 'Color', cols(m, :), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('%s (f=%.0f%s)', M(m).name, fr.f, local_kshort(fr.s)));
end
plot(ax, rad2deg(thG), local_poly_rho(thG, a), 'k--', 'LineWidth', 1.2, 'DisplayName', 'Scaramuzza polynomial (MATLAB)');
xline(ax, oneRad, '--', '1 rad', 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
xline(ax, max(rad2deg(cornerTh)), ':', 'frame corner', 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'middle');
ylim(ax, [0 1.12 * max(rho)]); xlim(ax, [0 rad2deg(thG(end))]);
xlabel(ax, '\theta_{true} (deg) from calibration extrinsics'); ylabel(ax, '\rho_{meas} (px) from distortion centre');
legend(ax, 'Location', 'northwest', 'FontSize', 8);
title(ax, sprintf('%s-image calibration: detected corners and least-squares fits (f free)', tag));
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
scatter(ax, thDeg(~big), rho(~big) - a0 * th(~big), 3, grey, 'filled', 'HandleVisibility', 'off');
scatter(ax, thDeg(big), rho(big) - a0 * th(big), 6, hl, 'filled', 'HandleVisibility', 'off');
for m = 1:numel(M)
    fr = fitRes.(sprintf('m%d_f1', m));
    plot(ax, rad2deg(thG), fr.f * M(m).g(thG, fr.s) - a0 * thG, '-', 'Color', cols(m, :), 'LineWidth', 1.4, 'DisplayName', M(m).name);
end
plot(ax, rad2deg(thG), local_poly_rho(thG, a) - a0 * thG, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Scaramuzza polynomial');
plot(ax, rad2deg(thG), a0 * (2 * sin(thG / 2) - thG), ':', 'Color', cols(4, :), 'LineWidth', 1.6, 'DisplayName', 'equisolid with f = a0');
[bc, bm, bs] = local_binmed(thDeg, rho - a0 * th, 0:2.5:edges(end));
errorbar(ax, bc, bm, bs, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4, 'DisplayName', 'data: median per 2.5-deg bin (\pm IQR/2)');
xline(ax, oneRad, '--', '1 rad', 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
xline(ax, max(rad2deg(cornerTh)), ':', 'frame corner', 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'middle');
yl = [min(rho - a0 * th) max(rho - a0 * th)]; yl = yl + [-0.6 0.4] * diff(yl);
ylim(ax, yl); xlim(ax, [0 rad2deg(thG(end))]);
xlabel(ax, '\theta_{true} (deg)'); ylabel(ax, sprintf('\\rho - a_0\\theta (px), a_0 = %.1f px', a0));
legend(ax, 'Location', 'southwest', 'FontSize', 8);
title(ax, 'Deviation from the paraxial equidistant line r = a_0\theta');
fnA = fullfile(outDir, sprintf('rtheta_scatter_%s.png', tag)); exportgraphics(f1, fnA, 'Resolution', 150); close(f1);
% Figure B: residuals per model (f free)
f2 = figure('Visible', 'off', 'Position', [0 0 1900 820], 'Color', 'w'); try, theme(f2, 'light'); catch, end
tl = tiledlayout(f2, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for m = 1:numel(M) + 1
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
    if m <= numel(M)
        fr = fitRes.(sprintf('m%d_f1', m)); rr = fr.res; ttl = sprintf('%s, f = %.1f px%s', M(m).name, fr.f, local_kshort(fr.s)); st = fr.stats;
    else
        rr = resP; ttl = 'Scaramuzza polynomial (MATLAB)'; st = stP;
    end
    scatter(ax, thDeg(~big), rr(~big), 3, grey, 'filled');
    scatter(ax, thDeg(big), rr(big), 6, hl, 'filled');
    [bc, bm] = local_binmed(thDeg, rr, 0:2.5:edges(end));
    plot(ax, bc, bm, 'k-o', 'MarkerSize', 3, 'LineWidth', 1.2);
    yline(ax, 0, 'k-'); xline(ax, oneRad, '--', '1 rad', 'LabelVerticalAlignment', 'bottom');
    L = max(3, prctile(abs(rr), 99.7)); ylim(ax, [-1.15 1.15] * L); xlim(ax, [0 edges(end)]);
    title(ax, {ttl, sprintf('RMS %.2f | <0.5 rad %.2f | 0.5-1 %.2f | >1 rad %.2f px', st.rms, st.rmsBin)}, 'FontSize', 9);
    xlabel(ax, '\theta_{true} (deg)'); ylabel(ax, '\rho_{meas} - model (px)');
end
title(tl, sprintf('%s-image calibration: residuals vs \\theta (f free; orange = \\theta > 1 rad; black = median per 2.5-deg bin)', tag));
fnB = fullfile(outDir, sprintf('residuals_vs_theta_%s.png', tag)); exportgraphics(f2, fnB, 'Resolution', 150); close(f2);
% Figure C: coverage
f3 = figure('Visible', 'off', 'Position', [0 0 1800 640], 'Color', 'w'); try, theme(f3, 'light'); catch, end
tl = tiledlayout(f3, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
ctr = edges(1:end - 1) + 2.5;
bh = bar(ax, ctr, cnt, 1, 'FaceColor', [0.55 0.65 0.85], 'EdgeColor', 'w');
cntBig = histcounts(thDeg(big), edges); bar(ax, ctr, cntBig, 1, 'FaceColor', hl, 'EdgeColor', 'w');
for j = 1:numel(cnt), text(ax, ctr(j), cnt(j), sprintf('%d', cnt(j)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8); end
xline(ax, oneRad, '--', '1 rad', 'LabelVerticalAlignment', 'top');
xline(ax, max(rad2deg(cornerTh)), ':', 'frame corner', 'LabelVerticalAlignment', 'middle');
xlabel(ax, '\theta_{true} (deg), 5-deg bins'); ylabel(ax, 'detected corners');
legend(ax, [bh], {'all corners'}, 'Location', 'northwest');
title(ax, sprintf('Coverage: %d of %d corners (%.2f %%) beyond 1 rad, max %.2f deg', nnz(big), n, 100 * nnz(big) / n, max(thDeg)));
xlim(ax, [0 max(edges(end), ceil(max(rad2deg(cornerTh)) / 5) * 5) + 2]);
ax = nexttile(tl); hold(ax, 'on');
scatter(ax, pix(:, 1), pix(:, 2), 4, thDeg, 'filled');
plot(ax, pix(big, 1), pix(big, 2), 'o', 'Color', hl, 'MarkerSize', 4);
contour(ax, gu, gv, gth, [1 1], 'k--', 'LineWidth', 1.4);
contour(ax, gu, gv, rad2deg(gth), 10:10:60, 'Color', [0.6 0.6 0.6], 'ShowText', 'on', 'LabelSpacing', 600);
rectangle(ax, 'Position', [0.5 0.5 W H], 'EdgeColor', 'k', 'LineWidth', 1.2);
plot(ax, c(1), c(2), 'k+', 'MarkerSize', 12, 'LineWidth', 1.5);
set(ax, 'YDir', 'reverse'); axis(ax, 'equal'); xlim(ax, [-50 W + 50]); ylim(ax, [-50 H + 50]);
colormap(ax, parula); cb = colorbar(ax); cb.Label.String = '\theta_{true} (deg)';
xlabel(ax, 'u (px)'); ylabel(ax, 'v (px)');
title(ax, 'Detected corners in the frame (orange ring: \theta > 1 rad; dashed: model \theta = 1 rad; grey: 10-deg contours)');
fnC = fullfile(outDir, sprintf('coverage_%s.png', tag)); exportgraphics(f3, fnC, 'Resolution', 150); close(f3);
% Figure D: bootstrap k and local k
f4 = figure('Visible', 'off', 'Position', [0 0 1800 560], 'Color', 'w'); try, theme(f4, 'light'); catch, end
tl = tiledlayout(f4, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
histogram(ax, B.sF(:, 1), 'BinWidth', 2e-4, 'FaceColor', cols(6, :), 'EdgeColor', 'none', 'DisplayName', sprintf('f free: k = %.4f, 95%% CI [%.4f, %.4f]', ...
    fitRes.m6_f1.k, prctile(B.sF(:, 1), 2.5), prctile(B.sF(:, 1), 97.5)));
histogram(ax, B.sA, 'BinWidth', 2e-4, 'FaceColor', cols(2, :), 'EdgeColor', 'none', 'DisplayName', sprintf('f = a_0: k = %.4f, 95%% CI [%.4f, %.4f]', ...
    fitRes.m6_f2.k, prctile(B.sA, 2.5), prctile(B.sA, 97.5)));
xline(ax, 0.5, 'k--', 'equisolid k = 0.5', 'HandleVisibility', 'off', 'LineWidth', 1.5);
xlim(ax, [min([B.sF(:, 1); B.sA]) - 0.01, 0.51]);
legend(ax, 'Location', 'north', 'FontSize', 8); xlabel(ax, 'k   (0 = equidistant, 0.5 = equisolid, 1 = orthographic)'); ylabel(ax, 'bootstrap resamples');
title(ax, sprintf('Sine family r = (f/k) sin(k\\theta), %d bootstrap resamples over images', nBoot));
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
histogram(ax, B.tF(:, 1), 'BinWidth', 2e-4, 'FaceColor', cols(7, :), 'EdgeColor', 'none', 'DisplayName', sprintf('f free: k = %.4f, 95%% CI [%.4f, %.4f]', ...
    fitRes.m7_f1.k, prctile(B.tF(:, 1), 2.5), prctile(B.tF(:, 1), 97.5)));
histogram(ax, B.tA, 'BinWidth', 2e-4, 'FaceColor', cols(5, :), 'EdgeColor', 'none', 'DisplayName', sprintf('f = a_0: k = %.4f, 95%% CI [%.4f, %.4f]', ...
    fitRes.m7_f2.k, prctile(B.tA, 2.5), prctile(B.tA, 97.5)));
xlim(ax, [min([B.tF(:, 1); B.tA]) - 0.01, max([B.tF(:, 1); B.tA]) + 0.01]);
legend(ax, 'Location', 'north', 'FontSize', 8); xlabel(ax, 'signed k (k < 0 means k^2 < 0: tanh continuation)'); ylabel(ax, 'bootstrap resamples');
title(ax, {'Tangent family r = (f/k) tan(k\theta): best fit lies OUTSIDE k \geq 0', '(k = 0 equidistant, 0.5 stereographic, 1 rectilinear)'});
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
lc = locEdges(1:end - 1) + 2.5;
errorbar(ax, lc, locK, 2 * std(B.locK, 0, 1, 'omitnan'), 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'local k per 5-deg bin (\pm 2 bootstrap SD)');
yline(ax, 0.5, 'k--', 'equisolid', 'HandleVisibility', 'off', 'LineWidth', 1.5);
yline(ax, fitRes.m6_f2.k, '-', sprintf('global fit, f = a_0: %.3f', fitRes.m6_f2.k), 'Color', cols(2, :), 'HandleVisibility', 'off');
xline(ax, oneRad, '--', '1 rad', 'HandleVisibility', 'off');
ylim(ax, [0.44 0.53]); xlim(ax, [locEdges(1) - 2, max(locEdges(end), 62)]);
xlabel(ax, '\theta bin centre (deg)'); ylabel(ax, sprintf('local k with f = a_0 = %.1f px', a0));
legend(ax, 'Location', 'southwest', 'FontSize', 8);
title(ax, {'Local sine-family k per 5-deg bin', '(a lens that is exactly in the family has constant k)'});
fnD = fullfile(outDir, sprintf('k_bootstrap_%s.png', tag)); exportgraphics(f4, fnD, 'Resolution', 150); close(f4);

%% ---------- save
T = table(img, pid, XY(:, 1), XY(:, 2), pix(:, 1), pix(:, 2), Pc(:, 1), Pc(:, 2), Pc(:, 3), th, rho, thPoly, rhoPoly, rad2deg(daz), eW2I, ...
    'VariableNames', {'image', 'corner', 'X_mm', 'Y_mm', 'u_px', 'v_px', 'Xc_mm', 'Yc_mm', 'Zc_mm', 'theta_true_rad', 'rho_meas_px', ...
    'theta_poly_rad', 'rho_poly_px', 'dazimuth_deg', 'reproj_err_px'});
fnT = fullfile(outDir, sprintf('rtheta_points_%s.csv', tag)); writetable(T, fnT);
R = struct('tag', tag, 'a', a, 'c', c, 'Sm', Sm, 'fit', fitRes, 'poly', stP, 'boot', B, 'locEdges', locEdges, 'locK', locK, ...
    'maxThetaDeg', max(thDeg), 'nBig', nnz(big), 'n', n, 'imagesBig', ub, 'cornerThetaDeg', rad2deg(cornerTh));
fnM = fullfile(outDir, sprintf('results_%s.mat', tag)); save(fnM, 'R', 'T');
fprintf('\n    wrote %s, %s, %s, %s, %s, %s\n', local_base(fnA), local_base(fnB), local_base(fnC), local_base(fnD), local_base(fnT), local_base(fnM));
end

%% ======================================================================= helpers
function y = local_gsin(x, s)
if s > 1e-10, k = sqrt(s); y = sin(k * x) / k;
elseif s < -1e-10, k = sqrt(-s); y = sinh(k * x) / k;
else, y = x - s * x .^ 3 / 6;
end
end
function y = local_gtan(x, s)
if s > 1e-10, k = sqrt(s); y = tan(k * x) / k;
elseif s < -1e-10, k = sqrt(-s); y = tanh(k * x) / k;
else, y = x + s * x .^ 3 / 3;
end
end
function k = local_k(s)
k = sign(s) * sqrt(abs(s));
end
function str = local_kstr(s)
if isnan(s), str = '-'; else, str = sprintf('%.4f', local_k(s)); end
end
function str = local_kshort(s)
if isnan(s), str = ''; else, str = sprintf(', k=%.3f', local_k(s)); end
end
function str = local_fstr(fmode)
if fmode == 1, str = 'free'; else, str = '=a0'; end
end
function [s, f, sse] = local_fitfam(x, y, gfun, fFix, srange)
% least squares over s = signed k^2 (f profiled out analytically when free)
obj = @(s) local_sse(x, y, gfun, fFix, s);
sg = linspace(srange(1), srange(2), 51);
v = arrayfun(obj, sg);
[~, j] = min(v);
lo = sg(max(1, j - 1)); hi = sg(min(numel(sg), j + 1));
s = fminbnd(obj, lo, hi, optimset('TolX', 1e-10));
[sse, f] = obj(s);
end
function [sse, f] = local_sse(x, y, gfun, fFix, s)
g = gfun(x, s);
if isempty(fFix), f = (g' * y) / (g' * g); else, f = fFix; end
sse = sum((y - f * g) .^ 2);
end
function st = local_stats(res, bins)
st.rms = sqrt(mean(res .^ 2)); st.maxabs = max(abs(res));
st.rmsBin = cellfun(@(b) sqrt(mean(res(b) .^ 2)), bins);
st.meanBin = cellfun(@(b) mean(res(b)), bins);
st.n = cellfun(@nnz, bins);
end
function k = local_localk(th, rho, a0, edgesDeg)
k = nan(1, numel(edgesDeg) - 1);
thd = rad2deg(th);
for j = 1:numel(k)
    b = thd >= edgesDeg(j) & thd < edgesDeg(j + 1);
    if nnz(b) < 5, continue; end
    x = th(b); y = rho(b);
    obj = @(s) sum((y - a0 * local_gsin(x, s)) .^ 2);
    s = fminbnd(obj, -3, 2.4, optimset('TolX', 1e-9));
    k(j) = local_k(s);
end
end
function local_bootline(label, est, v)
v = v(~isnan(v));
fprintf('      %s = %.4f | bootstrap median %.4f, SD %.4f, 95%% CI [%.4f, %.4f]\n', label, est, median(v), std(v), prctile(v, 2.5), prctile(v, 97.5));
end
function [bc, bm, bs] = local_binmed(x, y, e)
bc = []; bm = []; bs = [];
for j = 1:numel(e) - 1
    b = x >= e(j) & x < e(j + 1);
    if nnz(b) < 5, continue; end
    bc(end + 1) = (e(j) + e(j + 1)) / 2; bm(end + 1) = median(y(b)); bs(end + 1) = iqr(y(b)) / 2; %#ok<AGROW>
end
end
function rho = local_poly_rho(th, a)
% radius the Scaramuzza polynomial assigns to off-axis angle th: solve rho*cos(th) = poly(rho)*sin(th)
rho = a(1) * th;
for it = 1:40
    pol = a(1) + a(2) * rho .^ 2 + a(3) * rho .^ 3 + a(4) * rho .^ 4;
    dpol = 2 * a(2) * rho + 3 * a(3) * rho .^ 2 + 4 * a(4) * rho .^ 3;
    g = rho .* cos(th) - pol .* sin(th); dg = cos(th) - dpol .* sin(th);
    rho = rho - g ./ dg;
end
end
function b = local_base(f)
[~, b, e] = fileparts(f); b = [b e];
end
