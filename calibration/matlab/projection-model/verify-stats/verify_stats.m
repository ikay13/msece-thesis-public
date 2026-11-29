%% verify_stats.m
% Adversarial review (identifiability / statistics) of the three projection-model analyses
% (curve, empirical, refit) for the Vantrue N4 Pro front camera. Read-only on all inputs;
% writes only into this folder.
%  1. inputs: which images the 96- and 68-image calibrations share
%  2. coverage of detected corners by back-projection through MATLAB's model (no poses needed)
%  3. per-image (cluster-level) paired comparison of the refit models, from refit_results.mat
%  4. per-fold paired comparison of the refit cross-validation, from refit_cv_results.mat
%  5. radial residual by quadrant and theta bin (is the departure from equisolid azimuthally consistent?)
%  6. delete-group jackknife of MATLAB's OWN estimator (estimateFisheyeParameters) propagated to the
%     curve approach's quantities (sine-family k, d(theta) = r_poly - 2 a0 sin(theta/2), secant k)
here = fileparts(mfilename('fullpath'));
base = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..');
orig = fullfile(base, 'data');
refitDir = fullfile(base, 'matlab', 'projection-model', 'refit');
t00 = tic;
fprintf('verify_stats | %s | MATLAB %s\n', char(datetime('now')), version);
W = 3840; H = 2160;

%% ---------------- 1. inputs and image overlap
S96 = load(fullfile(orig, 'calibration_96.mat'));
cp96 = S96.cameraParams; ip96 = S96.imagePoints; wp = S96.worldPoints;
S68a = load(fullfile(orig, 'calibration_68.mat'), 'cameraParams'); cp68 = S68a.cameraParams;
S68b = load(fullfile(orig, 'calibration_68.mat'));
fprintf('\n[1] vars matlab_workspace.mat: %s\n    vars N4Pro_charuco_fisheye.mat: %s\n', strjoin(fieldnames(S96)', ', '), strjoin(fieldnames(S68b)', ', '));
used68 = logical(S68b.imagesUsed); ip68 = S68b.imagePoints(:, :, used68);
fprintf('    96: %d images; 68: %d of %d detected images used; NaN corners 96/68: %d/%d\n', size(ip96, 3), size(ip68, 3), numel(used68), nnz(isnan(ip96(:, 1, :))), nnz(isnan(ip68(:, 1, :))));
bname = @(s) regexprep(regexprep(string(s(:)), '^.*[\\/]', ''), '\.[^.]*$', '');
b96 = bname(S96.imageFileNames);
if isfield(S68b, 'imageFileNames')
    n68 = string(S68b.imageFileNames(:)); n68 = n68(used68); b68 = bname(n68);
    common = intersect(b96, b68);
    fprintf('    file-name overlap: %d of the 68 images are also among the 96\n', numel(common));
else
    fprintf('    no imageFileNames in the 68-image file; numerical matching only\n');
end
nMatch = 0; dmin = zeros(size(ip68, 3), 1);
for j = 1:size(ip68, 3)
    dd = squeeze(max(max(abs(ip96 - ip68(:, :, j)), [], 1), [], 2));
    dmin(j) = min(dd); nMatch = nMatch + (dmin(j) < 0.05);
end
fprintf('    numerical overlap: %d of 68 images have a 96-image twin with max |d imagePoints| < 0.05 px (median min-diff %.3g px)\n', nMatch, median(dmin));

%% ---------------- 2. coverage by back-projection
for d = 1:2
    if d == 1, cp = cp96; ip = ip96; nm = '96'; else, cp = cp68; ip = ip68; nm = '68'; end
    intr = cp.Intrinsics; nI = size(ip, 3);
    P = reshape(permute(ip, [1 3 2]), [], 2); img = repmat(1:nI, size(ip, 1), 1); img = img(:);
    ok = ~isnan(P(:, 1)); P = P(ok, :); img = img(ok);
    th = local_theta(intr, P); c = intr.DistortionCenter;
    q = 1 + (P(:, 1) >= c(1)) + 2 * (P(:, 2) >= c(2));   % 1 TL 2 TR 3 BL 4 BR
    g1 = th > 1;
    thC = local_theta(intr, [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5]);
    fprintf('\n[2] %s-image coverage (back-projected through MATLAB''s model, no poses): N = %d, max theta %.4f rad (%.2f deg)\n', nm, numel(th), max(th), rad2deg(max(th)));
    fprintf('    theta > 1 rad: %d (%.2f %%) in %d images; by quadrant TL/TR/BL/BR %d/%d/%d/%d; 0.9-1 rad: %d; theta > 1.04 rad: %d\n', nnz(g1), 100 * mean(g1), ...
        numel(unique(img(g1))), nnz(g1 & q == 1), nnz(g1 & q == 2), nnz(g1 & q == 3), nnz(g1 & q == 4), nnz(th > 0.9 & th <= 1), nnz(th > 1.04));
    fprintf('    frame-corner theta TL/TR/BL/BR (deg) %.2f/%.2f/%.2f/%.2f\n', rad2deg(thC));
    for qq = 1:4
        fprintf('    quadrant %d: max detected theta %.4f rad vs frame corner %.4f rad; corners > 0.9 rad: %d\n', qq, max(th(q == qq)), thC(qq), nnz(th > 0.9 & q == qq));
    end
end

%% ---------------- 3. per-image paired comparison of refit models (in-sample, model's own poses)
L = load(fullfile(refitDir, 'refit_results.mat'), 'RES');
pairs = {'equisolid', 'sine'; 'equisolid', 'tangent'; 'equisolid', 'scaramuzza'; 'equisolid', 'equidistant'; 'sine', 'scaramuzza'; ...
         'equidistant', 'sine'; 'equisolid', 'kb2'; 'stereographic', 'equisolid'};
for d = 1:2
    R = L.RES(d); D = R.D; ids = {R.M.id};
    ssr = zeros(D.nImg, numel(ids));
    for j = 1:numel(ids), ssr(:, j) = accumarray(D.img, R.stats{j}.e .^ 2, [D.nImg 1]); end
    fprintf('\n[3] %s: per-image SSR difference A - B (px^2), model''s own poses; positive = A worse\n', R.name);
    fprintf('    %-26s %6s %9s %9s %8s %10s %12s\n', 'A vs B', 'A worse', 'mean', 'SE(img)', 't', 'sign p', 'top5 share');
    for k = 1:size(pairs, 1)
        ja = find(strcmp(ids, pairs{k, 1})); jb = find(strcmp(ids, pairs{k, 2}));
        if isempty(ja) || isempty(jb), continue; end
        dl = ssr(:, ja) - ssr(:, jb); n = numel(dl); np = nnz(dl > 0);
        se = std(dl) / sqrt(n); x = min(np, n - np); ps = min(1, 2 * betainc(0.5, n - x, x + 1));   % two-sided sign test
        sd = sort(dl, 'descend'); share = sum(sd(1:5)) / sum(dl);
        fprintf('    %-26s %3d/%-3d %9.3f %9.3f %8.2f %10.2e %12.2f\n', [pairs{k, 1} ' vs ' pairs{k, 2}], np, n, mean(dl), se, mean(dl) / se, ps, share);
    end
end

%% ---------------- 4. per-fold paired CV comparison
C = load(fullfile(refitDir, 'refit_cv_results.mat'), 'CV', 'fold');
cvIds = {C.CV.id};
fprintf('\n[4] cross-validation held-out RMS per fold (96-image, folds sizes %s)\n', mat2str(accumarray(C.fold, 1)'));
show = {'scaramuzza', 'kb2', 'equisolid2', 'tangent', 'sine', 'equisolid', 'equidistant'};
for s = show
    j = find(strcmp(cvIds, s{1})); fprintf('    %-12s %s\n', s{1}, sprintf('%8.4f', C.CV(j).teRMS));
end
for pr = {'equisolid', 'sine'; 'equisolid', 'scaramuzza'; 'sine', 'scaramuzza'; 'equidistant', 'equisolid'}'
    ja = find(strcmp(cvIds, pr{1})); jb = find(strcmp(cvIds, pr{2}));
    dl = C.CV(ja).teRMS - C.CV(jb).teRMS;
    fprintf('    %-11s - %-11s per fold %s | worse in %d/5 folds\n', pr{1}, pr{2}, sprintf('%+8.4f', dl), nnz(dl > 0));
end

%% ---------------- 5. radial residual (projected - detected, along the radius) by quadrant and theta bin
R = L.RES(1); D = R.D; ids = {R.M.id};
edges = [0 0.5 0.7 0.8 0.9 1.0 Inf];
fprintf('\n[5] 96-image: mean radial residual (px; + = model puts the point farther out than detected), model''s own poses and centre\n');
for s = {'scaramuzza', 'equisolid', 'sine', 'equidistant'}
    j = find(strcmp(ids, s{1})); S = R.stats{j}; c = S.c;
    v = D.ip - c; u = v ./ vecnorm(v, 2, 2); rr = sum(S.res .* u, 2);
    q = 1 + (D.ip(:, 1) >= c(1)) + 2 * (D.ip(:, 2) >= c(2));
    fprintf('    %-12s theta bins (rad) %s\n', s{1}, strjoin(arrayfun(@(a, b) sprintf('%4.1f-%-4.1f', a, b), edges(1:end - 1), edges(2:end), 'UniformOutput', false), '   '));
    for qq = 1:4
        row = '';
        for b = 1:numel(edges) - 1
            in = q == qq & D.thRef >= edges(b) & D.thRef < edges(b + 1);
            if nnz(in) >= 3, row = [row sprintf('%+6.2f(%4d) ', mean(rr(in)), nnz(in))]; else, row = [row sprintf('%6s(%4d) ', '-', nnz(in))]; end %#ok<AGROW>
        end
        fprintf('      Q%d %s\n', qq, row);
    end
end

%% ---------------- 6. delete-group jackknife of MATLAB's own calibration -> curve-approach quantities
Pall = reshape(permute(ip96, [1 3 2]), [], 2);
thGridDeg = 10:1:65;
Q0 = local_quant(cp96.Intrinsics, Pall, W, H, thGridDeg);
fprintf('\n[6] curve quantities from the saved 96-image calibration (my re-implementation):\n');
local_print(Q0, [], thGridDeg, []);
imgSize = [H W];
t1 = tic;
[cpF, usedF] = estimateFisheyeParameters(ip96, wp, imgSize, 'EstimateAlignment', true, 'WorldUnits', 'millimeters');
tcal = toc(t1);
aF = cpF.Intrinsics.MappingCoefficients; a96 = cp96.Intrinsics.MappingCoefficients;
fprintf('    re-run estimateFisheyeParameters (96 images): %.1f s, %d used, a0 %.4f (saved %.4f), a2 %.6e (saved %.6e), c (%.4f, %.4f) (saved %.4f, %.4f), mean err %.4f (saved %.4f)\n', ...
    tcal, nnz(usedF), aF(1), a96(1), aF(2), a96(2), cpF.Intrinsics.DistortionCenter, cp96.Intrinsics.DistortionCenter, cpF.MeanReprojectionError, cp96.MeanReprojectionError);
QF = local_quant(cpF.Intrinsics, Pall, W, H, thGridDeg);
fprintf('    reproduced calibration: kFrameA0 %.4f kDataA0 %.4f kFrameFree %.4f d@dataMax %.2f px\n', QF.kFrameA0, QF.kDataA0, QF.kFrameFree, QF.dDataMax);
budget = 420;
G = min(96, floor(budget / max(tcal * 1.1, 0.5)));
if G < 8
    fprintf('    one calibration takes %.1f s: jackknife skipped (G would be %d)\n', tcal, G);
else
    rng(7, 'twister'); perm = randperm(96); grp = zeros(96, 1); grp(perm) = mod(0:95, G) + 1;
    fprintf('    delete-group jackknife: G = %d groups (sizes %d-%d images)\n', G, min(accumarray(grp, 1)), max(accumarray(grp, 1)));
    QJ = cell(G, 1); tj = tic;
    for g = 1:G
        keep = grp ~= g;
        cpg = estimateFisheyeParameters(ip96(:, :, keep), wp, imgSize, 'EstimateAlignment', true, 'WorldUnits', 'millimeters');
        QJ{g} = local_quant(cpg.Intrinsics, Pall, W, H, thGridDeg);
    end
    fprintf('    jackknife done in %.0f s\n', toc(tj));
    fn = {'a0', 'kFrameA0', 'kDataA0', 'kFrameFree', 'fFrameFree', 'kDataFree', 'thTLdeg', 'dDataMax', 'd1rad', 'dFrame', 'kSec20', 'kSec40', 'kSec57', 'kSec65', 'kParax'};
    SE = struct();
    for i = 1:numel(fn)
        v = cellfun(@(Q) Q.(fn{i}), QJ); SE.(fn{i}) = sqrt((G - 1) / G * sum((v - mean(v)).^2));
    end
    Dg = cell2mat(cellfun(@(Q) Q.dGrid(:)', QJ, 'UniformOutput', false));
    SE.dGrid = sqrt((G - 1) / G * sum((Dg - mean(Dg, 1)).^2, 1));
    v = G - 1; tq = fzero(@(t) 1 - 0.5 * betainc(v / (v + t^2), v / 2, 0.5) - 0.975, [1.5 20]);
    fprintf('    jackknife (image-clustered) SE and 95%% half-width (t_%d = %.3f):\n', G - 1, tq);
    local_print(Q0, SE, thGridDeg, tq);
    save(fullfile(here, 'verify_stats_jackknife.mat'), 'Q0', 'QF', 'QJ', 'SE', 'G', 'grp', 'tcal', 'thGridDeg');
end
fprintf('\n[7] a0 difference 68 - 96: %.3f px; iid SEs %.3f/%.3f -> z %.2f; refit robust SEs 6.131/8.723 -> z %.2f\n', ...
    cp68.Intrinsics.MappingCoefficients(1) - a96(1), 1.903, 2.107, (cp68.Intrinsics.MappingCoefficients(1) - a96(1)) / hypot(1.903, 2.107), ...
    (cp68.Intrinsics.MappingCoefficients(1) - a96(1)) / hypot(6.131, 8.723));
fprintf('done %.1f s\n', toc(t00));

%% ---------------- local functions
function th = local_theta(intr, P)
c = intr.DistortionCenter; a = intr.MappingCoefficients; Sm = intr.StretchMatrix;
uv = (Sm \ (P - c)')'; r = hypot(uv(:, 1), uv(:, 2));
th = atan2(r, a(1) + a(2) * r.^2 + a(3) * r.^3 + a(4) * r.^4);
end

function rho = local_rho(intr, P)
uv = (intr.StretchMatrix \ (P - intr.DistortionCenter)')'; rho = hypot(uv(:, 1), uv(:, 2));
end

function y = gsin(th, s)
if s > 1e-12, k = sqrt(s); y = sin(k * th) / k;
elseif s < -1e-12, k = sqrt(-s); y = sinh(k * th) / k;
else, y = th; end
end

function Q = local_quant(intr, Pdata, W, H, thGridDeg)
a = intr.MappingCoefficients; a0 = a(1);
zf = @(r) a(1) + a(2) * r.^2 + a(3) * r.^3 + a(4) * r.^4;
rhoF = max(local_rho(intr, [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5]));
rhoD = max(local_rho(intr, Pdata(~isnan(Pdata(:, 1)), :)));
o = optimset('TolX', 1e-10);
% sine-family fits, least squares in r over uniformly sampled rho (curve convention)
fitk = @(rmax, freeF) local_fitk(rmax, freeF, zf, a0, o);
[Q.kFrameA0] = fitk(rhoF, false); [Q.kDataA0] = fitk(rhoD, false);
[Q.kFrameFree, Q.fFrameFree] = fitk(rhoF, true); [Q.kDataFree] = fitk(rhoD, true);
Q.a0 = a0;
rg = linspace(0, rhoF * 1.03, 20001); thv = atan2(rg, zf(rg));
assert(all(diff(thv) > 0), 'theta(rho) not monotonic');
rp = @(thr) interp1(thv, rg, thr);
Q.thTLdeg = rad2deg(atan2(rhoF, zf(rhoF)));
thD = atan2(rhoD, zf(rhoD)); thF = atan2(rhoF, zf(rhoF));
dfun = @(thr) rp(thr) - 2 * a0 * sin(thr / 2);
Q.dDataMax = dfun(thD); Q.d1rad = dfun(1); Q.dFrame = dfun(thF);
Q.dGrid = dfun(deg2rad(thGridDeg));
sec = @(thr) local_secant(thr, rp(thr), a0);
Q.kSec20 = sec(deg2rad(20)); Q.kSec40 = sec(deg2rad(40)); Q.kSec57 = sec(1); Q.kSec65 = sec(deg2rad(65));
s2 = -6 * a0 * a(2) - 2; Q.kParax = sign(s2) * sqrt(abs(s2));
Q.thD = thD; Q.thF = thF; Q.rhoD = rhoD; Q.rhoF = rhoF;
end

function [k, f] = local_fitk(rmax, freeF, zf, a0, o)
rg = linspace(0, rmax, 4001); th = atan2(rg, zf(rg));
if freeF
    obj = @(s) local_sse_free(s, th, rg);
else
    obj = @(s) sum((a0 * gsin(th, s) - rg).^2);
end
s = fminbnd(obj, -0.5, 1, o); k = sign(s) * sqrt(abs(s));
g = gsin(th, s);
if freeF, f = (g * rg') / (g * g'); else, f = a0; end
end

function e = local_sse_free(s, th, rg)
g = gsin(th, s); f = (g * rg') / (g * g'); e = sum((f * g - rg).^2);
end

function k = local_secant(th, r, a0)
h = @(s) a0 * gsin(th, s) - r;
s = fzero(h, [-0.5 1]); k = sign(s) * sqrt(abs(s));
end

function local_print(Q, SE, thGridDeg, tq)
fn = {'a0', 'kFrameA0', 'kDataA0', 'kFrameFree', 'fFrameFree', 'kDataFree', 'thTLdeg', 'dDataMax', 'd1rad', 'dFrame', 'kSec20', 'kSec40', 'kSec57', 'kSec65', 'kParax'};
for i = 1:numel(fn)
    if isempty(SE)
        fprintf('      %-11s %12.5f\n', fn{i}, Q.(fn{i}));
    else
        v = Q.(fn{i}); s = SE.(fn{i});
        extra = '';
        if startsWith(fn{i}, 'k'), extra = sprintf(' | z vs 0.5: %+.2f', (v - 0.5) / s); end
        if startsWith(fn{i}, 'd'), extra = sprintf(' | z vs 0: %+.2f', v / s); end
        fprintf('      %-11s %12.5f  SE_jk %10.5f  95%% +-%9.5f  [%.5f, %.5f]%s\n', fn{i}, v, s, tq * s, v - tq * s, v + tq * s, extra);
    end
end
if isempty(SE)
    fprintf('      thD %.4f rad, thF %.4f rad, rhoD %.1f, rhoF %.1f\n', Q.thD, Q.thF, Q.rhoD, Q.rhoF);
    fprintf('      d(theta) px at 10:5:65 deg: %s\n', sprintf('%.2f ', Q.dGrid(1:5:end)));
else
    z = Q.dGrid ./ SE.dGrid;
    fprintf('      d(theta) / SE_jk at 10:5:65 deg: %s\n', sprintf('%.2f ', z(1:5:end)));
    fprintf('      SE_jk of d (px) at 10:5:65 deg:  %s\n', sprintf('%.2f ', SE.dGrid(1:5:end)));
    exc = abs(z) > tq; on = NaN;
    for i = 1:numel(exc), if all(exc(i:end)), on = thGridDeg(i); break; end, end
    exc2 = abs(z) > 1.96; on2 = NaN;
    for i = 1:numel(exc2), if all(exc2(i:end)), on2 = thGridDeg(i); break; end, end
    fprintf('      equisolid (d = 0) excluded at 95%% from %g deg (t) / %g deg (1.96) up to 65 deg (curve iid value: 31.0 deg)\n', on, on2);
end
end
