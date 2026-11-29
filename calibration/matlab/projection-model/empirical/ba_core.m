function BA = ba_core(tag, camFile, ptsFile, outDir, bootBudgetSec, nBootMax, mode, seed)
%BA_CORE  Independence test for the empirical r-theta analysis.
%   The extrinsics used for theta_true were estimated jointly with MATLAB's Scaramuzza polynomial.
%   Here every board pose is re-estimated together with a CLASSICAL projection (bundle adjustment:
%   f, optional k, optional distortion centre, and 6 pose parameters per image; StretchMatrix fixed
%   to MATLAB's value), starting from MATLAB's poses. If the r-theta conclusion were imprinted by the
%   polynomial's extrinsics, the classical-model calibrations would disagree with it.
%   Outputs: reprojection error per model, the k of the sine/tangent families with their own poses,
%   the RMS-vs-k profile, a bootstrap over images (time-budgeted), and an "imprint" test: the
%   empirical sine-family fit repeated with theta_true taken from each model's own extrinsics.
%   Read-only on the inputs; writes only into outDir.
%   mode 'bootonly' (with a different seed) runs only the extra bootstrap resamples of the BA sine-family k.

if nargin < 7, mode = 'full'; end
if nargin < 8, seed = 20261118; end
bootOnly = strcmp(mode, 'bootonly');
rng(seed, 'twister');
S = load(camFile, 'cameraParams'); P = load(ptsFile, 'imagePoints', 'worldPoints');
cp = S.cameraParams; intr = cp.Intrinsics;
ctx.c0 = intr.DistortionCenter; ctx.a = intr.MappingCoefficients; ctx.Sm = intr.StretchMatrix; a0 = ctx.a(1);
ctx.nI = cp.NumPatterns; ctx.nP = size(P.worldPoints, 1);
ctx.wp3 = [P.worldPoints, zeros(ctx.nP, 1)];
ctx.obs = P.imagePoints;
assert(~any(isnan(ctx.obs(:))), 'this test assumes every corner was detected (no NaN)');
ctx.R0 = zeros(3, 3, ctx.nI);
for i = 1:ctx.nI, ctx.R0(:, :, i) = rotvec2mat3d(cp.RotationVectors(i, :)); end
ctx.t0 = cp.TranslationVectors;
thRef = local_theta(ctx, zeros(6 * ctx.nI, 1));          % theta_true from MATLAB's extrinsics (nP*nI x 1)
uvRef = (ctx.Sm \ (reshape(permute(ctx.obs, [1 3 2]), [], 2) - ctx.c0)')';
rhoRef = vecnorm(uvRef, 2, 2);
fprintf('=== Bundle-adjustment independence test, %s-image calibration (%d images, %d corners)\n', tag, ctx.nI, ctx.nI * ctx.nP);
fprintf('    StretchMatrix fixed to MATLAB''s; poses start from MATLAB''s; residual = reprojected - detected (px)\n');

gS = @(x, s) local_gsin(x, s); gT = @(x, s) local_gtan(x, s);
cls = {'rectilinear', @(x, s) tan(x); 'stereographic', @(x, s) 2 * tan(x / 2); 'equidistant', @(x, s) x; ...
       'equisolid', @(x, s) 2 * sin(x / 2); 'orthographic', @(x, s) sin(x)};
specs = struct('name', {}, 'kind', {}, 'g', {}, 'sFix', {}, 'cFree', {}, 's0', {}, 'srange', {});
specs(end + 1) = struct('name', 'Scaramuzza poly (MATLAB coeffs, fixed)', 'kind', 'poly', 'g', [], 'sFix', NaN, 'cFree', false, 's0', NaN, 'srange', []);
for cf = [true false]
    for m = 1:size(cls, 1)
        specs(end + 1) = struct('name', cls{m, 1}, 'kind', 'class', 'g', cls{m, 2}, 'sFix', NaN, 'cFree', cf, 's0', NaN, 'srange', []); %#ok<AGROW>
    end
    specs(end + 1) = struct('name', 'sine family', 'kind', 'fam', 'g', gS, 'sFix', NaN, 'cFree', cf, 's0', 0.2, 'srange', [-1 1.5]); %#ok<AGROW>
    specs(end + 1) = struct('name', 'tangent family', 'kind', 'fam', 'g', gT, 'sFix', NaN, 'cFree', cf, 's0', 0, 'srange', [-1 1.5]); %#ok<AGROW>
end
jS = find(strcmp({specs.name}, 'sine family') & [specs.cFree], 1);
if bootOnly
    out = cell(numel(specs), 1); out{jS} = local_run(specs(jS), ctx, [], []);
    fprintf('    bootstrap-only run (seed %d): full-data BA sine family k = %.4f, f = %.2f\n', seed, local_k(out{jS}.s), out{jS}.f);
else
binsTh = {thRef < 0.5, thRef >= 0.5 & thRef <= 1, thRef > 1};
fprintf('\n    %-38s %-5s %9s %17s %20s %6s %6s %6s %6s %6s %6s %8s %7s %5s\n', 'model', 'c', 'f (px)', 'k (+-SE)', 'centre (px)', 'mean', 'RMS', 'max', '<.5', '.5-1', '>1', 'dth RMS', 'maxth', 's');
out = cell(numel(specs), 1);
for j = 1:numel(specs)
    out{j} = local_run(specs(j), ctx, [], []);
    o = out{j};
    e = o.err; dth = o.th - thRef;
    rb = cellfun(@(b) sqrt(mean(e(b) .^ 2)), binsTh);
    if strcmp(specs(j).kind, 'fam'), ks = sprintf('%.4f +- %.4f', local_k(o.s), o.kSE); else, ks = '-'; end
    if specs(j).cFree, cs = 'free'; else, cs = 'fixed'; end
    fprintf('    %-38s %-5s %9.2f %17s %9.2f,%9.2f %6.3f %6.3f %6.2f %6.3f %6.3f %6.3f %8.3f %7.2f %5.1f\n', specs(j).name, cs, o.f, ks, o.c, ...
        mean(e), sqrt(mean(e .^ 2)), max(e), rb, 1e3 * sqrt(mean(dth .^ 2)), rad2deg(max(o.th)), o.time);
end
fprintf('    columns: mean/RMS/max of |reprojection error| (px); RMS per theta bin (rad, bins from MATLAB extrinsics);\n');
fprintf('    dth RMS = RMS change of theta_true vs MATLAB''s extrinsics (mrad); maxth = max theta_true with the model''s own poses (deg); s = seconds\n');
fprintf('    MATLAB''s own calibration: mean %.4f px (MeanReprojectionError), RMS %.4f px\n', cp.MeanReprojectionError, ...
    sqrt(mean(vecnorm(reshape(permute(cp.ReprojectionErrors, [1 3 2]), [], 2), 2, 2) .^ 2)));

% ---------- imprint test: empirical sine/tangent-family fits with theta_true from each model's own extrinsics (c fixed => same rho)
fprintf('\n    imprint test: empirical fit of rho_meas(theta_true) (f free) with theta_true from different extrinsics (centre fixed to MATLAB''s)\n');
fprintf('    %-44s %12s %10s %8s %14s %10s\n', 'extrinsics source', 'sine k', 'f (px)', 'RMS', 'tangent k', 'RMS');
src = [{'MATLAB calibration (Scaramuzza, joint)'}, {thRef}];
for j = 1:numel(specs)
    if ~specs(j).cFree && any(strcmp(specs(j).name, {'Scaramuzza poly (MATLAB coeffs, fixed)', 'stereographic', 'equidistant', 'equisolid', 'orthographic', 'sine family', 'tangent family'}))
        src(end + 1, :) = {sprintf('BA with %s', specs(j).name), out{j}.th}; %#ok<AGROW>
    end
end
imp = zeros(size(src, 1), 4);
for j = 1:size(src, 1)
    [s1, f1, e1] = local_fitfam(src{j, 2}, rhoRef, gS, [], [-1 1.5]);
    [s2, ~, e2] = local_fitfam(src{j, 2}, rhoRef, gT, [], [-1 1]);
    imp(j, :) = [local_k(s1), f1, local_k(s2), sqrt(e1 / numel(rhoRef))];
    fprintf('    %-44s %12.4f %10.2f %8.3f %14.4f %10.3f\n', src{j, 1}, local_k(s1), f1, sqrt(e1 / numel(rhoRef)), local_k(s2), sqrt(e2 / numel(rhoRef)));
end

% ---------- profile of reprojection RMS over the sine-family k (f, centre, poses re-optimised for each k)
kGrid = [0 0.1 0.2 0.3 0.4 0.45 0.5 0.55 0.6 0.7 0.8 0.9];
prof = nan(numel(kGrid), 3);
jS = find(strcmp({specs.name}, 'sine family') & [specs.cFree], 1);
warm = out{jS}.x;
tP = tic;
for q = 1:numel(kGrid)
    sp = specs(jS); sp.sFix = kGrid(q) ^ 2;
    o = local_run(sp, ctx, [warm(1); warm(3:end)], []);
    prof(q, :) = [sqrt(mean(o.err .^ 2)), mean(o.err), o.f];
end
fprintf('\n    profile, sine family with k fixed (f, centre, poses free), RMS reprojection error (px) [%.0f s]:\n     ', toc(tP));
for q = 1:numel(kGrid)
    fprintf(' k=%.2f:%.4f', kGrid(q), prof(q, 1));
    if mod(q, 6) == 0 && q < numel(kGrid), fprintf('\n     '); end
end
fprintf('\n');
dRMS = @(kq) interp1(kGrid, prof(:, 1), kq);
fprintf('    RMS at k=0 (equidistant) %.4f, k=0.5 (equisolid) %.4f, best k=%.4f: %.4f px\n', dRMS(0), dRMS(0.5), local_k(out{jS}.s), sqrt(mean(out{jS}.err .^ 2)));
end

% ---------- bootstrap over images of the BA sine-family k (time-budgeted)
kb = nan(nBootMax, 2); tB = tic; nb = 0;
while nb < nBootMax && toc(tB) < bootBudgetSec
    ii = randi(ctx.nI, ctx.nI, 1);
    cb = ctx; cb.obs = ctx.obs(:, :, ii); cb.R0 = ctx.R0(:, :, ii); cb.t0 = ctx.t0(ii, :); cb.nI = numel(ii);
    o = local_run(specs(jS), cb, [], out{jS}.x(1:4));
    nb = nb + 1; kb(nb, :) = [local_k(o.s), o.f];
end
kb = kb(1:nb, :);
fprintf('\n    bootstrap over images, BA sine family (f, k, centre, poses free): %d resamples in %.0f s\n', nb, toc(tB));
fprintf('      k = %.4f | bootstrap median %.4f, SD %.4f, 95%% CI [%.4f, %.4f]; f median %.2f, SD %.2f\n', local_k(out{jS}.s), ...
    median(kb(:, 1)), std(kb(:, 1)), prctile(kb(:, 1), 2.5), prctile(kb(:, 1), 97.5), median(kb(:, 2)), std(kb(:, 2)));
fprintf('      fraction of resamples with k >= 0.5: %.3f\n', mean(kb(:, 1) >= 0.5));
if bootOnly
    fnb = fullfile(outDir, sprintf('ba_boot_%s_seed%d.mat', tag, seed));
    save(fnb, 'kb', 'seed');
    fprintf('    wrote %s\n', fnb);
    BA = struct('tag', tag, 'kboot', kb, 'seed', seed);
    return
end

% ---------- figure
f = figure('Visible', 'off', 'Position', [0 0 1900 600], 'Color', 'w'); try, theme(f, 'light'); catch, end
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
plot(ax, kGrid, prof(:, 1), 'k-o', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
xline(ax, 0.5, '--', 'equisolid'); xline(ax, 0, ':', 'equidistant');
xline(ax, local_k(out{jS}.s), '-', sprintf('BA best k = %.3f', local_k(out{jS}.s)), 'Color', [0.85 0.33 0.1], 'LabelVerticalAlignment', 'middle');
yline(ax, sqrt(mean(out{1}.err .^ 2)), '-.', 'Scaramuzza poly (MATLAB)', 'Color', [0 0.45 0.74]);
xlabel(ax, 'sine-family k (fixed)'); ylabel(ax, 'RMS reprojection error (px)');
ylim(ax, [0.5 max(prof(:, 1)) * 1.05]);
title(ax, 'Re-calibration with r = (f/k) sin(k\theta): f, centre and all poses re-fitted per k');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
cf = find([specs.cFree]); nm = {specs(cf).name};
rmsF = cellfun(@(o) sqrt(mean(o.err .^ 2)), out(cf));
cx = find(~[specs.cFree] & ~strcmp({specs.kind}, 'poly'));
rmsX = cellfun(@(o) sqrt(mean(o.err .^ 2)), out(cx));
bh = barh(ax, 1:numel(cf), [rmsF(:) rmsX(:)], 'grouped');
set(ax, 'YTick', 1:numel(cf), 'YTickLabel', nm); xline(ax, sqrt(mean(out{1}.err .^ 2)), '-.', 'Scaramuzza poly', 'LabelVerticalAlignment', 'top');
for q = 1:numel(cf)
    text(ax, rmsF(q) + 0.05, q - 0.15, sprintf('%.3f', rmsF(q)), 'FontSize', 8);
    text(ax, rmsX(q) + 0.05, q + 0.15, sprintf('%.3f', rmsX(q)), 'FontSize', 8);
end
xlim(ax, [0 1.15 * max([rmsF(:); rmsX(:)])]);
legend(ax, bh, {'centre free', 'centre fixed'}, 'Location', 'southeast');
xlabel(ax, 'RMS reprojection error (px)'); title(ax, 'Bundle adjustment with each projection model');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
jEq = find(strcmp({specs.name}, 'equisolid') & ~[specs.cFree], 1); jEd = find(strcmp({specs.name}, 'equidistant') & ~[specs.cFree], 1);
scatter(ax, rad2deg(thRef), 1e3 * (out{jEq}.th - thRef), 3, [0.85 0.33 0.1], 'filled', 'DisplayName', 'equisolid poses');
scatter(ax, rad2deg(thRef), 1e3 * (out{jEd}.th - thRef), 3, [0 0.45 0.74], 'filled', 'DisplayName', 'equidistant poses');
xline(ax, rad2deg(1), '--', '1 rad', 'HandleVisibility', 'off'); yline(ax, 0, 'k-', 'HandleVisibility', 'off');
xlabel(ax, '\theta_{true} from MATLAB extrinsics (deg)'); ylabel(ax, '\Delta\theta_{true} (mrad), model poses - MATLAB poses');
legend(ax, 'Location', 'northwest'); title(ax, 'How much the board poses move when the model changes (centre fixed)');
fn = fullfile(outDir, sprintf('ba_independence_%s.png', tag)); exportgraphics(f, fn, 'Resolution', 150); close(f);
BA = struct('tag', tag, 'specs', specs, 'out', {out}, 'kGrid', kGrid, 'prof', prof, 'kboot', kb, 'imprint', imp, 'imprintSrc', {src(:, 1)});
for j = 1:numel(BA.out), BA.out{j} = rmfield(BA.out{j}, 'J'); end
save(fullfile(outDir, sprintf('ba_results_%s.mat', tag)), 'BA');
fprintf('\n    wrote %s and ba_results_%s.mat\n', fn, tag);
end

%% ======================================================================= helpers
function o = local_run(spec, ctx, xPose0, xShared0)
% one bundle adjustment with lsqnonlin (trust-region-reflective, sparse finite-difference Jacobian)
nI = ctx.nI; nP = ctx.nP;
[x0s, lb, ub] = local_shared0(spec, ctx);
if ~isempty(xShared0), x0s = xShared0(1:numel(x0s)); end
if isempty(xPose0), x0 = [x0s; zeros(6 * nI, 1)]; else, x0 = [x0s; xPose0(numel(x0s) + 1:end)]; if numel(x0) ~= numel(x0s) + 6 * nI, x0 = [x0s; zeros(6 * nI, 1)]; end, end
nS = numel(x0s);
[ri, ci] = deal([]);
for i = 1:nI
    rows = (i - 1) * 2 * nP + (1:2 * nP)';
    [rr, cc] = ndgrid(rows, [1:nS, nS + 6 * (i - 1) + (1:6)]);
    ri = [ri; rr(:)]; ci = [ci; cc(:)]; %#ok<AGROW>
end
JP = sparse(ri, ci, 1, 2 * nP * nI, nS + 6 * nI);
opts = optimoptions('lsqnonlin', 'Algorithm', 'trust-region-reflective', 'JacobPattern', JP, 'Display', 'off', ...
    'FunctionTolerance', 1e-14, 'StepTolerance', 1e-12, 'OptimalityTolerance', 1e-10, 'MaxIterations', 400, ...
    'MaxFunctionEvaluations', 1e7, 'SubproblemAlgorithm', 'factorization');
lbAll = [lb; -Inf(6 * nI, 1)]; ubAll = [ub; Inf(6 * nI, 1)];
tt = tic;
[x, resn, res, flag, outp, ~, J] = lsqnonlin(@(x) local_res(x, spec, ctx), x0, lbAll, ubAll, opts); %#ok<ASGLU>
o.time = toc(tt); o.x = x; o.flag = flag; o.iter = outp.iterations; o.J = J;
[o.f, o.s, o.c] = local_unpack(x(1:nS), spec, ctx);
r2 = reshape(res, nP, 2, nI);
o.err = reshape(squeeze(vecnorm(r2, 2, 2)), [], 1);
o.th = local_theta(ctx, x(nS + 1:end));
o.kSE = NaN;
if strcmp(spec.kind, 'fam') && isnan(spec.sFix)
    sig2 = sum(res .^ 2) / (numel(res) - numel(x));
    Jf = full(J' * J);
    C = sig2 * inv(Jf); %#ok<MINV>
    sSE = sqrt(C(2, 2));
    o.kSE = sSE / (2 * max(sqrt(abs(o.s)), 1e-6));
end
end
function [x0, lb, ub] = local_shared0(spec, ctx)
x0 = []; lb = []; ub = [];
if ~strcmp(spec.kind, 'poly'), x0 = ctx.a(1) / 1000; lb = 0.5; ub = 5; end
if strcmp(spec.kind, 'fam') && isnan(spec.sFix), x0 = [x0; spec.s0]; lb = [lb; spec.srange(1)]; ub = [ub; spec.srange(2)]; end
if spec.cFree, x0 = [x0; ctx.c0(:) / 1000]; lb = [lb; -Inf; -Inf]; ub = [ub; Inf; Inf]; end
end
function [f, s, c] = local_unpack(xs, spec, ctx)
j = 0; f = NaN; s = NaN; c = ctx.c0;
if ~strcmp(spec.kind, 'poly'), j = j + 1; f = 1000 * xs(j); end
if strcmp(spec.kind, 'fam')
    if isnan(spec.sFix), j = j + 1; s = xs(j); else, s = spec.sFix; end
end
if spec.cFree, c = 1000 * xs(j + (1:2))'; end
end
function r = local_res(x, spec, ctx)
nI = ctx.nI; nP = ctx.nP;
nS = numel(x) - 6 * nI;
[f, s, c] = local_unpack(x(1:nS), spec, ctx);
r = zeros(2 * nP, nI);
for i = 1:nI
    p = x(nS + 6 * (i - 1) + (1:6));
    Ri = local_rod(p(1:3)) * ctx.R0(:, :, i); ti = ctx.t0(i, :) + 10 * p(4:6)';
    Pc = ctx.wp3 * Ri' + ti;
    rxy = max(vecnorm(Pc(:, 1:2), 2, 2), 1e-12);
    th = atan2(rxy, Pc(:, 3));
    if strcmp(spec.kind, 'poly'), rr = local_poly_rho(th, ctx.a); else, rr = f * spec.g(th, s); end
    uv = (rr ./ rxy) .* Pc(:, 1:2);
    d = uv * ctx.Sm' + c - ctx.obs(:, :, i);
    r(:, i) = d(:);
end
r = r(:);
end
function th = local_theta(ctx, xp)
th = zeros(ctx.nP, ctx.nI);
for i = 1:ctx.nI
    p = xp(6 * (i - 1) + (1:6));
    Ri = local_rod(p(1:3)) * ctx.R0(:, :, i); ti = ctx.t0(i, :) + 10 * p(4:6)';
    Pc = ctx.wp3 * Ri' + ti;
    th(:, i) = atan2(vecnorm(Pc(:, 1:2), 2, 2), Pc(:, 3));
end
th = th(:);
end
function R = local_rod(w)
K = [0 -w(3) w(2); w(3) 0 -w(1); -w(2) w(1) 0];
a = norm(w);
if a < 1e-6, R = eye(3) + K + 0.5 * (K * K);
else, R = eye(3) + sin(a) / a * K + (1 - cos(a)) / a ^ 2 * (K * K);
end
end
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
function [s, f, sse] = local_fitfam(x, y, gfun, fFix, srange)
obj = @(s) local_sse(x, y, gfun, fFix, s);
sg = linspace(srange(1), srange(2), 51);
v = arrayfun(obj, sg);
[~, j] = min(v);
s = fminbnd(obj, sg(max(1, j - 1)), sg(min(numel(sg), j + 1)), optimset('TolX', 1e-10));
[sse, f] = obj(s);
end
function [sse, f] = local_sse(x, y, gfun, fFix, s)
g = gfun(x, s);
if isempty(fFix), f = (g' * y) / (g' * g); else, f = fFix; end
sse = sum((y - f * g) .^ 2);
end
function rho = local_poly_rho(th, a)
rho = a(1) * th;
for it = 1:40
    pol = a(1) + a(2) * rho .^ 2 + a(3) * rho .^ 3 + a(4) * rho .^ 4;
    dpol = 2 * a(2) * rho + 3 * a(3) * rho .^ 2 + 4 * a(4) * rho .^ 3;
    g = rho .* cos(th) - pol .* sin(th); dg = cos(th) - dpol .* sin(th);
    rho = rho - g ./ dg;
end
end
