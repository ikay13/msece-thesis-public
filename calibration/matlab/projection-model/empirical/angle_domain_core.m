function A = angle_domain_core(tag, camFile, ptsFile, outDir, nBoot, baBootSec, nBAmax)
%ANGLE_DOMAIN_CORE  Repair round: what the empirical r-theta results mean as a PIXEL -> ANGLE mapping.
%   A = angle_domain_core(tag, camFile, ptsFile, outDir, nBoot, baBootSec, nBAmax)
%   nBAmax: number of BA bootstrap resamples (stops earlier if baBootSec runs out); default 400
%   Reprojection RMS after each model re-fits its own board poses hides model error, because the poses
%   absorb part of it. This function therefore measures, for every candidate model and every way of
%   choosing its f, the ray angle it assigns to a pixel minus the angle MATLAB's calibrated Scaramuzza
%   polynomial assigns to the same pixel (inside the detected data range and out to the frame corners),
%   and the HFOV / VFOV / DFOV it implies. It also adds:
%     - per-corner angle residuals theta_model(rho_meas) - theta_true, against MATLAB's poses and
%       against each self-calibrated model's own poses (shows the absorption directly);
%     - definition-free shape measures: equal-area index J(theta) = r r' / (f0^2 sin theta)
%       (J = 1 exactly for equisolid, theta/sin(theta) for equidistant) and the fraction q(theta) of
%       equisolid's edge compression that the lens achieves (q = 1 equisolid, 0 equidistant);
%     - a 2-parameter equisolid + d5*u^5 model (u = 2 sin(theta/2)): empirical fit and self-calibrated
%       bundle adjustment (BA) with its own poses;
%     - a bootstrap over images of the self-calibrated pure-equisolid f, its angle error and its DFOV;
%     - every sine-family k definition used in this folder, side by side.
%   Inputs: camFile/ptsFile as in empirical_core; results_<tag>.mat and ba_results_<tag>.mat from the
%   earlier runs in outDir. Read-only on the inputs; writes only into outDir.

t00 = tic;
if nargin < 7, nBAmax = 400; end
rng(20261119, 'twister');
S = load(camFile, 'cameraParams'); P = load(ptsFile, 'imagePoints', 'worldPoints');
cp = S.cameraParams; intr = cp.Intrinsics;
c = intr.DistortionCenter; a = intr.MappingCoefficients; Sm = intr.StretchMatrix; a0 = a(1);
H = intr.ImageSize(1); W = intr.ImageSize(2);
E = load(fullfile(outDir, sprintf('results_%s.mat', tag)), 'R', 'T'); Rr = E.R; T = E.T;
Bf = load(fullfile(outDir, sprintf('ba_results_%s.mat', tag)), 'BA'); BA = Bf.BA;
th = T.theta_true_rad; rho = T.rho_meas_px; img = T.image; pixD = [T.u_px T.v_px];
n = numel(th); nI = max(img); d2r = pi / 180; thMax = max(th);
polyv = @(r) a(1) + a(2) * r .^ 2 + a(3) * r .^ 3 + a(4) * r .^ 4;
thPolyR = @(r) atan2(r, polyv(r));
uvChk = (Sm \ (pixD - c)')';
assert(max(abs(vecnorm(uvChk, 2, 2) - rho)) < 1e-6, 'stored rho_meas does not match the calibration');
fprintf('=== Angle-domain check, %s-image calibration (%d corners, %d images); max theta_true %.3f deg\n', tag, n, nI, thMax / d2r);
fprintf('    reference = MATLAB''s Scaramuzza polynomial: a0 = %.4f px, centre (%.4f, %.4f)\n', a0, c);

% ---------- frame geometry
cornersPix = [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5];          % TL TR BL BR
fovPix = [0.5 c(2); W + 0.5 c(2); c(1) 0.5; c(1) H + 0.5; cornersPix];        % HL HR VT VB TL TR BL BR
cornerTh = thPolyR(vecnorm((Sm \ (cornersPix - c)')', 2, 2));
thCorner = max(cornerTh);
[gu, gv] = meshgrid(5:10:W, 5:10:H); G = [gu(:) gv(:); cornersPix]; iTL = size(G, 1) - 3;
thGpoly = thPolyR(vecnorm((Sm \ (G - c)')', 2, 2));
inData = thGpoly <= thMax;
fprintf('    frame: %d grid pixels, %.2f %% beyond the detected range (theta_poly > %.3f deg); TL corner %.2f deg\n', ...
    numel(thGpoly) - 4, 100 * mean(~inData(1:end - 4)), thMax / d2r, cornerTh(1) / d2r);

% ---------- earlier BA results (own poses)
nm = {BA.specs.name}; cf = [BA.specs.cFree];
jEqF = find(strcmp(nm, 'equisolid') & cf); jEqX = find(strcmp(nm, 'equisolid') & ~cf);
jSinF = find(strcmp(nm, 'sine family') & cf); jSinX = find(strcmp(nm, 'sine family') & ~cf);
jTanF = find(strcmp(nm, 'tangent family') & cf);
jEdX = find(strcmp(nm, 'equidistant') & ~cf); jPoly = find(strcmp({BA.specs.kind}, 'poly'));
rmsBA = @(j) sqrt(mean(BA.out{j}.err .^ 2));

% ---------- new BA: equisolid + d5*u^5 (2 parameters), and a re-run of pure equisolid as a code check
ctx.c0 = c; ctx.a = a; ctx.Sm = Sm; ctx.nI = cp.NumPatterns; ctx.nP = size(P.worldPoints, 1);
ctx.wp3 = [P.worldPoints, zeros(ctx.nP, 1)]; ctx.obs = P.imagePoints;
assert(~any(isnan(ctx.obs(:))), 'BA assumes every corner was detected');
ctx.R0 = zeros(3, 3, ctx.nI);
for i = 1:ctx.nI, ctx.R0(:, :, i) = rotvec2mat3d(cp.RotationVectors(i, :)); end
ctx.t0 = cp.TranslationVectors;
spEqF = struct('name', 'equisolid', 'kind', 'class', 'g', @(x, s) 2 * sin(x / 2), 'sFix', NaN, 'cFree', true, 's0', NaN, 'srange', []);
spE5F = struct('name', 'equisolid+d5u^5', 'kind', 'fam', 'g', @(x, s) local_e5g(x, s), 'sFix', NaN, 'cFree', true, 's0', 0, 'srange', [-0.5 0.5]);
spE5X = spE5F; spE5X.cFree = false;
oEqF = local_run(spEqF, ctx, [], []);
oE5F = local_run(spE5F, ctx, [], []);
oE5X = local_run(spE5X, ctx, [], []);
binsR = {th < 0.5, th >= 0.5 & th <= 1, th > 1};
fprintf('\n[A] self-calibrated bundle adjustments (f, d5, centre, 6 poses/image; Sm fixed); |reprojection error| px, bins from MATLAB poses\n');
fprintf('    %-34s %9s %16s %20s %7s %7s %7s %7s %7s\n', 'model', 'f (px)', 'd5 or k', 'centre (px)', 'RMS', '<.5', '.5-1', '>1', 'dth mrad');
local_baline('Scaramuzza poly (MATLAB, fixed)', NaN, '-', c, BA.out{jPoly}.err, binsR, BA.out{jPoly}.th - th);
local_baline('equisolid, centre free [earlier]', BA.out{jEqF}.f, '-', BA.out{jEqF}.c, BA.out{jEqF}.err, binsR, BA.out{jEqF}.th - th);
local_baline('equisolid, centre free [re-run]', oEqF.f, '-', oEqF.c, oEqF.err, binsR, oEqF.th - th);
local_baline('equisolid, centre fixed [earlier]', BA.out{jEqX}.f, '-', BA.out{jEqX}.c, BA.out{jEqX}.err, binsR, BA.out{jEqX}.th - th);
local_baline('equisolid+d5u^5, centre free', oE5F.f, sprintf('d5 %.5f+-%.5f', oE5F.s, oE5F.sSE), oE5F.c, oE5F.err, binsR, oE5F.th - th);
local_baline('equisolid+d5u^5, centre fixed', oE5X.f, sprintf('d5 %.5f+-%.5f', oE5X.s, oE5X.sSE), oE5X.c, oE5X.err, binsR, oE5X.th - th);
local_baline('sine family, centre free [earlier]', BA.out{jSinF}.f, sprintf('k %.4f', sqrt(BA.out{jSinF}.s)), BA.out{jSinF}.c, BA.out{jSinF}.err, binsR, BA.out{jSinF}.th - th);
local_baline('equidistant, centre fixed [earlier]', BA.out{jEdX}.f, '-', BA.out{jEdX}.c, BA.out{jEdX}.err, binsR, BA.out{jEdX}.th - th);
fprintf('    f along the BA sine-family profile (k fixed; f, centre, poses re-fitted):');
for q = 1:numel(BA.kGrid), fprintf(' k=%.2f:%.1f', BA.kGrid(q), BA.prof(q, 3)); end
fprintf('\n');

% ---------- empirical fits on MATLAB's poses (centre fixed): equisolid f in the angle domain, equisolid+u^5, flexible odd polynomial
u = 2 * sin(th / 2);
fAngC = fminbnd(@(f) sum((2 * asin(min(1, rho / (2 * f))) - th) .^ 2), 1900, 2300, optimset('TolX', 1e-8));
b5 = [u u .^ 5] \ rho; fE5e = b5(1); d5e = b5(2) / b5(1);
Xo = [th th .^ 3 th .^ 5 th .^ 7]; bo = Xo \ rho;                       % flexible empirical interpolant
resO = rho - Xo * bo; resE5 = rho - [u u .^ 5] * b5;
fprintf('\n[B] empirical fits on MATLAB''s poses (rho_meas vs theta_true, centre fixed)\n');
fprintf('    equisolid + d5 u^5: f = %.2f px, d5 = %.5f; radial RMS %.3f px, max %.2f, RMS > 1 rad %.3f\n', fE5e, d5e, ...
    sqrt(mean(resE5 .^ 2)), max(abs(resE5)), sqrt(mean(resE5(binsR{3}) .^ 2)));
fprintf('    odd polynomial f*t + b3 t^3 + b5 t^5 + b7 t^7: f = %.2f px, b = [%.3f %.3f %.3f]; radial RMS %.3f px, max %.2f, RMS > 1 rad %.3f\n', ...
    bo(1), bo(2:4), sqrt(mean(resO .^ 2)), max(abs(resO)), sqrt(mean(resO(binsR{3}) .^ 2)));
fprintf('    equisolid f fitted in the ANGLE domain to the corners: %.2f px (radial-domain fit gave %.2f px)\n', fAngC, Rr.fit.m4_f1.f);

% ---------- equisolid f fitted to the polynomial curve over the data range (uniform in theta)
tg = linspace(0, thMax, 1200)'; rg = local_poly_rho(tg, a);
eEs = @(f) 2 * asin(min(1, rg / (2 * f))) - tg;
fLS = fminbnd(@(f) sum(eEs(f) .^ 2), 1950, 2200, optimset('TolX', 1e-8));
fMM = fminbnd(@(f) max(abs(eEs(f))), 1950, 2200, optimset('TolX', 1e-8));

% ---------- model list (pixel -> angle mappings)
M = struct('name', {}, 'cen', {}, 'thOf', {}, 'rhoOf', {}, 'f', {}, 'par', {}, 'reproj', {}, 'thOwn', {});
M(end + 1) = local_m('Scaramuzza polynomial (reference)', c, thPolyR, @(t) local_poly_rho(t, a), a0, '-', sqrt(mean(BA.out{jPoly}.err .^ 2)), BA.out{jPoly}.th);
eqs = {'equisolid f = a0 (paraxial)', a0, c, NaN, [];
       'equisolid f LS-fit to poly angles, data range', fLS, c, NaN, [];
       'equisolid f minimax vs poly, data range', fMM, c, NaN, [];
       'equisolid f radial fit, corners, MATLAB poses', Rr.fit.m4_f1.f, c, NaN, [];
       'equisolid f angle fit, corners, MATLAB poses', fAngC, c, NaN, [];
       'equisolid self-calibrated (BA, c fixed)', BA.out{jEqX}.f, BA.out{jEqX}.c, rmsBA(jEqX), BA.out{jEqX}.th;
       'equisolid self-calibrated (BA, c free)', BA.out{jEqF}.f, BA.out{jEqF}.c, rmsBA(jEqF), BA.out{jEqF}.th};
for q = 1:size(eqs, 1)
    fq = eqs{q, 2};
    M(end + 1) = local_m(eqs{q, 1}, eqs{q, 3}, @(r) 2 * asin(min(1, r / (2 * fq))), @(t) 2 * fq * sin(t / 2), fq, '-', eqs{q, 4}, eqs{q, 5}); %#ok<AGROW>
end
kS1 = Rr.fit.m6_f1.k; fS1 = Rr.fit.m6_f1.f; kS2 = Rr.fit.m6_f2.k; kSB = sqrt(BA.out{jSinF}.s); fSB = BA.out{jSinF}.f;
M(end + 1) = local_m('sine f free, corners, MATLAB poses', c, @(r) asin(min(1, kS1 * r / fS1)) / kS1, @(t) fS1 / kS1 * sin(kS1 * t), fS1, sprintf('k=%.4f', kS1), NaN, []);
M(end + 1) = local_m('sine f = a0, corners, MATLAB poses', c, @(r) asin(min(1, kS2 * r / a0)) / kS2, @(t) a0 / kS2 * sin(kS2 * t), a0, sprintf('k=%.4f', kS2), NaN, []);
M(end + 1) = local_m('sine self-calibrated (BA, c free)', BA.out{jSinF}.c, @(r) asin(min(1, kSB * r / fSB)) / kSB, @(t) fSB / kSB * sin(kSB * t), fSB, sprintf('k=%.4f', kSB), rmsBA(jSinF), BA.out{jSinF}.th);
M(end + 1) = local_m('equisolid+d5u^5 fit, corners, MATLAB poses', c, @(r) local_e5inv(r, fE5e, d5e), @(t) fE5e * local_e5g(t, d5e), fE5e, sprintf('d5=%.5f', d5e), NaN, []);
M(end + 1) = local_m('equisolid+d5u^5 self-calibrated (BA, c free)', oE5F.c, @(r) local_e5inv(r, oE5F.f, oE5F.s), @(t) oE5F.f * local_e5g(t, oE5F.s), oE5F.f, sprintf('d5=%.5f', oE5F.s), sqrt(mean(oE5F.err .^ 2)), oE5F.th);
M(end + 1) = local_m('odd poly t..t^7 fit, corners, MATLAB poses', c, @(r) local_oddinv(r, bo), @(t) [t t .^ 3 t .^ 5 t .^ 7] * bo, bo(1), 'flexible', NaN, []);
M(end + 1) = local_m('equidistant f = a0', c, @(r) r / a0, @(t) a0 * t, a0, '-', NaN, []);
fEdB = BA.out{jEdX}.f;
M(end + 1) = local_m('equidistant self-calibrated (BA, c fixed)', BA.out{jEdX}.c, @(r) r / fEdB, @(t) fEdB * t, fEdB, '-', rmsBA(jEdX), BA.out{jEdX}.th);

% ---------- [C] angle-domain table
Xdeg = [10 20 30 40 50 rad2deg(1) thMax / d2r];
rX = local_poly_rho(Xdeg' * d2r, a);
fprintf('\n[C] ray-angle error = theta_model(pixel) - theta_polynomial(pixel), deg.  At theta = X: the pixel radius the polynomial maps to X\n');
fprintf('    (radial; a model''s own centre shift is ignored there). maxIn/maxAll/TL: over all frame pixels with each model''s own centre.\n');
fprintf('    drho = model radius - polynomial radius at theta = %.2f deg (px). FOV through MATLAB''s centre row/column (deg).\n', thMax / d2r);
fprintf('    %-46s %8s %10s %7s |', 'model', 'f (px)', 'param', 'reprRMS');
fprintf('%7.2f', Xdeg); fprintf(' | %6s %6s %6s | %6s | %6s %6s %6s %6s\n', 'maxIn', 'maxAll', 'TLcor', 'drho', 'HFOV', 'VFOV', 'D-TLBR', 'D-TRBL');
A.tab = nan(numel(M), numel(Xdeg) + 8);
for m = 1:numel(M)
    eX = (M(m).thOf(rX) - Xdeg' * d2r) / d2r;
    thG = M(m).thOf(vecnorm((Sm \ (G - M(m).cen)')', 2, 2)); eG = (thG - thGpoly) / d2r;
    fv = local_fov(M(m), fovPix, Sm);
    dr = M(m).rhoOf(thMax) - local_poly_rho(thMax, a);
    A.tab(m, :) = [eX' max(abs(eG(inData))) max(abs(eG)) eG(iTL) dr fv];
    fprintf('    %-46s %8.2f %10s %7s |', M(m).name, M(m).f, M(m).par, local_num(M(m).reproj, '%7.3f'));
    fprintf('%+7.3f', eX); fprintf(' | %6.3f %6.3f %+6.3f | %+6.2f | %6.2f %6.2f %6.2f %6.2f\n', A.tab(m, numel(Xdeg) + 1:end));
end

% ---------- [D] per-corner angle residuals (data, not curves)
fprintf('\n[D] per-corner angle residual theta_model(rho_meas) - theta_true, deg (rho_meas from each model''s own centre)\n');
fprintf('    vs MATLAB''s poses, and vs the model''s OWN poses for self-calibrated models (the own-pose residual is what reprojection sees)\n');
fprintf('    %-46s | %7s %7s %7s %7s %8s | %7s %7s %7s %8s\n', 'model', 'RMS', '<.5', '.5-1', '>1', 'mean>1', 'ownRMS', 'own.5-1', 'own>1', 'ownMean>1');
A.cornerRes = cell(numel(M), 2);
for m = 1:numel(M)
    rm = vecnorm((Sm \ (pixD - M(m).cen)')', 2, 2);
    e1 = (M(m).thOf(rm) - th) / d2r;
    A.cornerRes{m, 1} = e1;
    fprintf('    %-46s | %7.4f %7.4f %7.4f %7.4f %+8.4f |', M(m).name, sqrt(mean(e1 .^ 2)), cellfun(@(b) sqrt(mean(e1(b) .^ 2)), binsR), mean(e1(binsR{3})));
    if ~isempty(M(m).thOwn)
        e2 = (M(m).thOf(rm) - M(m).thOwn) / d2r; A.cornerRes{m, 2} = e2;
        fprintf(' %7.4f %7.4f %7.4f %+8.4f\n', sqrt(mean(e2 .^ 2)), sqrt(mean(e2(binsR{2}) .^ 2)), sqrt(mean(e2(binsR{3}) .^ 2)), mean(e2(binsR{3})));
    else
        fprintf(' %7s %7s %7s %8s\n', '-', '-', '-', '-');
    end
end

% ---------- [E] definition-free shape: equal-area index J and fraction of equisolid compression q
Jdeg = [10 20 30 40 50 rad2deg(1) thMax / d2r thCorner / d2r];
tJ = Jdeg' * d2r;
Jpoly = local_Jpoly(tJ, a);
[Jodd, qodd] = local_Jodd(tJ, bo);
JE5 = @(t, d5) (1 + d5 * (2 * sin(t / 2)) .^ 4) .* (1 + 5 * d5 * (2 * sin(t / 2)) .^ 4);
qE5 = @(t, d5) 1 - d5 * (2 * sin(t / 2)) .^ 5 ./ (t - 2 * sin(t / 2));
Jsin = @(t, k) sin(2 * k * t) ./ (2 * k * sin(t));
qsin = @(t, k) (t - sin(k * t) / k) ./ (t - 2 * sin(t / 2));
rP = local_poly_rho(tJ, a); qpoly = (a0 * tJ - rP) ./ (a0 * tJ - 2 * a0 * sin(tJ / 2));
% bootstrap over images of the flexible empirical fit
idxOf = accumarray(img, (1:n)', [nI 1], @(v) {v});
JB = nan(nBoot, numel(tJ)); qB = JB;
for b = 1:nBoot
    sb = vertcat(idxOf{randi(nI, nI, 1)});
    bb = [th(sb) th(sb) .^ 3 th(sb) .^ 5 th(sb) .^ 7] \ rho(sb);
    [JB(b, :), qB(b, :)] = local_Jodd(tJ, bb);
end
fprintf('\n[E] definition-free shape measures (no fitted k):\n');
fprintf('    equal-area index J = r r''/(f0^2 sin theta), f0 = paraxial focal length; printed as (J - 1) in %%: 0 = equisolid (equal-area) exactly,\n');
fprintf('    theta/sin(theta) - 1 for equidistant. q = (f0 theta - r)/(f0 theta - 2 f0 sin(theta/2)) = fraction of equisolid''s compression (1 = equisolid, 0 = equidistant)\n');
fprintf('    last column (%.2f deg = TL frame corner) is EXTRAPOLATED for every model\n', thCorner / d2r);
fprintf('    %-44s', '(J - 1) %   theta (deg) ->'); fprintf('%8.2f', Jdeg); fprintf('\n');
local_rowp('Scaramuzza polynomial (f0 = a0)', 100 * (Jpoly - 1));
local_rowp('odd-poly fit to corners (MATLAB poses)', 100 * (Jodd - 1));
local_rowp(sprintf('   bootstrap 2.5 %% (%d resamples)', nBoot), 100 * (prctile(JB, 2.5, 1)' - 1));
local_rowp('   bootstrap 97.5 %', 100 * (prctile(JB, 97.5, 1)' - 1));
local_rowp(sprintf('equisolid+d5u^5 BA (d5 = %.5f)', oE5F.s), 100 * (JE5(tJ, oE5F.s) - 1));
local_rowp(sprintf('sine k = %.4f (BA, own poses)', kSB), 100 * (Jsin(tJ, kSB) - 1));
local_rowp(sprintf('sine k = %.4f (MATLAB poses, f free)', kS1), 100 * (Jsin(tJ, kS1) - 1));
local_rowp(sprintf('sine k = %.4f (MATLAB poses, f = a0)', kS2), 100 * (Jsin(tJ, kS2) - 1));
local_rowp('equidistant', 100 * (tJ ./ sin(tJ) - 1));
local_rowp('equisolid', zeros(size(tJ)));
fprintf('    %-44s', 'q (fraction of equisolid compression)'); fprintf('%8.2f', Jdeg); fprintf('\n');
local_rowq('Scaramuzza polynomial (f0 = a0)', qpoly);
local_rowq('odd-poly fit to corners (MATLAB poses)', qodd);
local_rowq('   bootstrap 2.5 %', prctile(qB, 2.5, 1)');
local_rowq('   bootstrap 97.5 %', prctile(qB, 97.5, 1)');
local_rowq(sprintf('equisolid+d5u^5 BA (d5 = %.5f)', oE5F.s), qE5(tJ, oE5F.s));
local_rowq(sprintf('sine k = %.4f (BA, own poses)', kSB), qsin(tJ, kSB));
local_rowq(sprintf('sine k = %.4f (MATLAB poses, f = a0)', kS2), qsin(tJ, kS2));
A.J = struct('deg', Jdeg, 'poly', Jpoly, 'odd', Jodd, 'oddCI', prctile(JB, [2.5 97.5], 1), 'qpoly', qpoly, 'qodd', qodd, 'qoddCI', prctile(qB, [2.5 97.5], 1));

% ---------- [F] every sine-family k definition
fprintf('\n[F] sine-family k under each definition (k is definition-dependent; a constant-k sine curve does not match the lens shape)\n');
tD = linspace(1e-4, thMax, 1200)'; tF = linspace(1e-4, cornerTh(1), 1200)';
kdefs = {};
for rng_ = {'data range', tD; 'frame range (to TL corner, extrapolated)', tF}'
    tt = rng_{2}; rr = local_poly_rho(tt, a);
    [s1, f1] = local_fitfam(tt, rr, @local_gsin, a0, [0 1.5]);
    [s2, f2] = local_fitfam(tt, rr, @local_gsin, [], [0 1.5]);
    kdefs(end + 1, :) = {sprintf('polynomial curve, %s, f = a0', rng_{1}), sqrt(s1), f1}; %#ok<AGROW>
    kdefs(end + 1, :) = {sprintf('polynomial curve, %s, f free', rng_{1}), sqrt(s2), f2}; %#ok<AGROW>
end
kdefs(end + 1, :) = {'corners, MATLAB poses, f = a0', kS2, a0};
kdefs(end + 1, :) = {'corners, MATLAB poses, f free', kS1, fS1};
kdefs(end + 1, :) = {'self-calibrated BA (own poses), centre free', kSB, fSB};
kdefs(end + 1, :) = {'self-calibrated BA (own poses), centre fixed', sqrt(BA.out{jSinX}.s), BA.out{jSinX}.f};
for q = 1:size(kdefs, 1), fprintf('    %-58s k = %.4f  (f = %.2f px)\n', kdefs{q, :}); end
kk = cell2mat(kdefs(:, 2));
fprintf('    range over these %d definitions: k = %.4f to %.4f; all below 0.5: %d\n', numel(kk), min(kk), max(kk), all(kk < 0.5));
fprintf('    local k per 5-deg bin (corners, MATLAB poses, f = a0): %.3f to %.3f (bins %d-%d deg)\n', min(Rr.locK), max(Rr.locK), Rr.locEdges(1), Rr.locEdges(end));
A.kdefs = kdefs;

% ---------- [G] bootstrap over images of the self-calibrated pure equisolid and equisolid+d5u^5 (centre free)
nMax = nBAmax; bq = nan(nMax, 7); tB = tic; nb = 0;
while nb < nMax && toc(tB) < baBootSec
    ii = randi(ctx.nI, ctx.nI, 1);
    cb = ctx; cb.obs = ctx.obs(:, :, ii); cb.R0 = ctx.R0(:, :, ii); cb.t0 = ctx.t0(ii, :); cb.nI = numel(ii);
    o1 = local_run(spEqF, cb, [], oEqF.x(1:3));
    o2 = local_run(spE5F, cb, [], oE5F.x(1:4));
    m1 = local_m('', o1.c, @(r) 2 * asin(min(1, r / (2 * o1.f))), [], o1.f, '', NaN, []);
    m2 = local_m('', o2.c, @(r) local_e5inv(r, o2.f, o2.s), [], o2.f, '', NaN, []);
    fv1 = local_fov(m1, fovPix, Sm); fv2 = local_fov(m2, fovPix, Sm);
    nb = nb + 1;
    bq(nb, :) = [o1.f, (m1.thOf(rX(end)) - thMax) / d2r, fv1(3), o2.f, o2.s, (m2.thOf(rX(end)) - thMax) / d2r, fv2(3)];
end
bq = bq(1:nb, :);
fprintf('\n[G] bootstrap over images of the self-calibrated BA (centre and poses free), %d resamples in %.0f s\n', nb, toc(tB));
local_bl('pure equisolid f (px)', oEqF.f, bq(:, 1));
local_bl(sprintf('pure equisolid angle error at %.2f deg', thMax / d2r), A.tab(8, numel(Xdeg)), bq(:, 2));
local_bl('pure equisolid DFOV TL-BR (deg)', A.tab(8, end - 1), bq(:, 3));
local_bl('equisolid+d5u^5 f (px)', oE5F.f, bq(:, 4));
local_bl('equisolid+d5u^5 d5', oE5F.s, bq(:, 5));
local_bl(sprintf('equisolid+d5u^5 angle error at %.2f deg', thMax / d2r), A.tab(13, numel(Xdeg)), bq(:, 6));
local_bl('equisolid+d5u^5 DFOV TL-BR (deg)', A.tab(13, end - 1), bq(:, 7));
fprintf('    fraction of resamples with d5 > 0 (edge less compressed than equisolid): %.3f\n', mean(bq(:, 5) > 0));
A.boot = bq;

% ---------- figure
plotSet = [2 4 6 7 8 9 11 13 14];
cols = [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125; 0.494 0.184 0.556; 0.466 0.674 0.188; 0.301 0.745 0.933; 0.635 0.078 0.184; 0 0 0; 0.5 0.5 0.5];
f1 = figure('Visible', 'off', 'Position', [0 0 2000 640], 'Color', 'w'); try, theme(f1, 'light'); catch, end
tl = tiledlayout(f1, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
tc = linspace(0.2, thCorner / d2r, 400)'; rc = local_poly_rho(tc * d2r, a);
patch(ax, [thMax thCorner thCorner thMax] / d2r, [-1.4 -1.4 1.4 1.4], [0.9 0.9 0.9], 'EdgeColor', 'none', 'HandleVisibility', 'off');
text(ax, thMax / d2r + 0.3, 1.3, 'no data', 'FontSize', 8);
for q = 1:numel(plotSet)
    m = plotSet(q); e = (M(m).thOf(rc) - tc * d2r) / d2r;
    ls = '-'; if contains(M(m).name, 'BA'), ls = '--'; end
    plot(ax, tc, e, ls, 'Color', cols(q, :), 'LineWidth', 1.5, 'DisplayName', sprintf('%s (f %.1f)', M(m).name, M(m).f));
end
yline(ax, 0, 'k-', 'HandleVisibility', 'off'); xline(ax, rad2deg(1), 'k:', '1 rad', 'HandleVisibility', 'off');
ylim(ax, [-1.4 1.4]); xlim(ax, [0 thCorner / d2r]);
xlabel(ax, '\theta assigned by the polynomial (deg)'); ylabel(ax, '\theta_{model} - \theta_{polynomial} (deg), same pixel');
legend(ax, 'Location', 'southwest', 'FontSize', 7);
title(ax, {sprintf('%s images: ray-angle error of each pixel-to-angle model', tag), '(dashed = self-calibrated with own poses; equidistant models off scale, see table)'}, 'FontSize', 9);
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
tj = linspace(1, thCorner / d2r, 300)' * d2r;
[Jo, ~] = local_Jodd(tj, bo);
JBc = nan(nBoot, numel(tj)); rng(20261120, 'twister');
for b = 1:min(nBoot, 200)
    sb = vertcat(idxOf{randi(nI, nI, 1)}); bb = [th(sb) th(sb) .^ 3 th(sb) .^ 5 th(sb) .^ 7] \ rho(sb);
    JBc(b, :) = local_Jodd(tj, bb);
end
lo = prctile(JBc, 2.5, 1)'; hi = prctile(JBc, 97.5, 1)';
patch(ax, [tj; flipud(tj)] / d2r, 100 * ([lo; flipud(hi)] - 1), [0.75 0.85 1], 'EdgeColor', 'none', 'DisplayName', 'odd-poly fit to corners, 95 % bootstrap band');
plot(ax, tj / d2r, 100 * (Jo - 1), 'b-', 'LineWidth', 1.4, 'DisplayName', 'odd-poly fit to corners (MATLAB poses)');
plot(ax, tj / d2r, 100 * (local_Jpoly(tj, a) - 1), 'k--', 'LineWidth', 1.4, 'DisplayName', 'Scaramuzza polynomial');
plot(ax, tj / d2r, 100 * (JE5(tj, oE5F.s) - 1), '-', 'Color', [0.85 0.33 0.1], 'LineWidth', 1.4, 'DisplayName', sprintf('equisolid+d5u^5 BA, d5 = %.4f', oE5F.s));
plot(ax, tj / d2r, 100 * (Jsin(tj, kSB) - 1), ':', 'Color', [0.47 0.67 0.19], 'LineWidth', 1.6, 'DisplayName', sprintf('sine k = %.3f (BA)', kSB));
plot(ax, tj / d2r, 100 * (Jsin(tj, kS2) - 1), '-.', 'Color', [0.49 0.18 0.56], 'LineWidth', 1.4, 'DisplayName', sprintf('sine k = %.3f (f = a0)', kS2));
plot(ax, tj / d2r, 100 * (tj ./ sin(tj) - 1), '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2, 'DisplayName', 'equidistant');
yline(ax, 0, 'k-', 'equisolid (equal-area)', 'LineWidth', 1.2, 'HandleVisibility', 'off', 'LabelHorizontalAlignment', 'left');
xline(ax, thMax / d2r, 'k:', 'data limit', 'HandleVisibility', 'off'); xline(ax, rad2deg(1), 'k:', '1 rad', 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
ylim(ax, [-4 25]); xlim(ax, [0 thCorner / d2r]);
xlabel(ax, '\theta (deg)'); ylabel(ax, 'J - 1 (%): pixel area per steradian relative to the axis');
legend(ax, 'Location', 'northwest', 'FontSize', 7);
title(ax, {'Equal-area index (definition-free; equisolid = 0 at every \theta)'}, 'FontSize', 9);
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
pr = {2, 1, 'equisolid f = a0, vs MATLAB poses', '-'; 8, 1, 'equisolid BA (c free), vs MATLAB poses', '-'; 8, 2, 'equisolid BA (c free), vs its OWN poses', '--';
      11, 2, 'sine BA, vs its own poses', '--'; 1, 1, 'polynomial, vs MATLAB poses', '-'};
cc = lines(size(pr, 1));
for q = 1:size(pr, 1)
    e = A.cornerRes{pr{q, 1}, pr{q, 2}};
    [bc, bm] = local_binmed(th / d2r, e, 0:2.5:62.5);
    plot(ax, bc, bm, [pr{q, 4} 'o'], 'Color', cc(q, :), 'MarkerFaceColor', cc(q, :), 'MarkerSize', 3, 'LineWidth', 1.4, 'DisplayName', pr{q, 3});
end
yline(ax, 0, 'k-', 'HandleVisibility', 'off'); xline(ax, rad2deg(1), 'k:', '1 rad', 'HandleVisibility', 'off');
xlabel(ax, '\theta_{true} (deg)'); ylabel(ax, 'median \theta_{model}(\rho_{meas}) - \theta_{true} per 2.5-deg bin (deg)');
legend(ax, 'Location', 'southwest', 'FontSize', 7); xlim(ax, [0 62.5]);
title(ax, {'Per-corner angle residuals: own poses absorb the error', 'that a fixed pixel-to-angle mapping keeps'}, 'FontSize', 9);
fnF = fullfile(outDir, sprintf('angle_domain_%s.png', tag)); exportgraphics(f1, fnF, 'Resolution', 150); close(f1);
A.models = rmfield(M, {'thOf', 'rhoOf', 'thOwn'}); A.Xdeg = Xdeg; A.fLS = fLS; A.fMM = fMM; A.fAngC = fAngC;
A.e5emp = [fE5e d5e]; A.e5BA = struct('cfree', rmfield(oE5F, 'J'), 'cfixed', rmfield(oE5X, 'J')); A.oddCoef = bo;
save(fullfile(outDir, sprintf('angle_domain_%s.mat', tag)), 'A');
fprintf('\n    wrote angle_domain_%s.png and angle_domain_%s.mat (%.0f s total)\n', tag, tag, toc(t00));
end

%% ======================================================================= helpers
function m = local_m(name, cen, thOf, rhoOf, f, par, reproj, thOwn)
m = struct('name', name, 'cen', cen, 'thOf', thOf, 'rhoOf', rhoOf, 'f', f, 'par', par, 'reproj', reproj, 'thOwn', thOwn);
end
function s = local_num(x, fmt)
if isnan(x), s = '-'; else, s = sprintf(fmt, x); end
end
function fv = local_fov(m, fovPix, Sm)
uv = (Sm \ (fovPix - m.cen)')'; r = vecnorm(uv, 2, 2); t = m.thOf(r); ph = atan2(uv(:, 2), uv(:, 1));
R = [sin(t) .* cos(ph), sin(t) .* sin(ph), cos(t)];
ang = @(i, j) acosd(min(1, dot(R(i, :), R(j, :))));
fv = [ang(1, 2), ang(3, 4), ang(5, 8), ang(6, 7)];
end
function y = local_e5g(x, s)
u = 2 * sin(x / 2); y = u + s * u .^ 5;
end
function t = local_e5inv(r, f, d5)
u = r / f;
for it = 1:40
    g = f * (u + d5 * u .^ 5) - r; dg = f * (1 + 5 * d5 * u .^ 4);
    u = min(2, max(0, u - g ./ dg));
end
t = 2 * asin(min(1, u / 2));
end
function t = local_oddinv(r, b)
t = r / b(1);
for it = 1:60
    g = b(1) * t + b(2) * t .^ 3 + b(3) * t .^ 5 + b(4) * t .^ 7 - r;
    dg = b(1) + 3 * b(2) * t .^ 2 + 5 * b(3) * t .^ 4 + 7 * b(4) * t .^ 6;
    t = t - g ./ dg;
end
end
function J = local_Jpoly(t, a)
r = local_poly_rho(t, a);
P = a(1) + a(2) * r .^ 2 + a(3) * r .^ 3 + a(4) * r .^ 4;
dP = 2 * a(2) * r + 3 * a(3) * r .^ 2 + 4 * a(4) * r .^ 3;
dr = (r .* sin(t) + P .* cos(t)) ./ (cos(t) - dP .* sin(t));   % implicit derivative of r cos t = P(r) sin t
J = r .* dr ./ (a(1) ^ 2 * sin(t));
end
function [J, q] = local_Jodd(t, b)
t = t(:);
r = b(1) * t + b(2) * t .^ 3 + b(3) * t .^ 5 + b(4) * t .^ 7;
dr = b(1) + 3 * b(2) * t .^ 2 + 5 * b(3) * t .^ 4 + 7 * b(4) * t .^ 6;
J = r .* dr ./ (b(1) ^ 2 * sin(t));
q = (b(1) * t - r) ./ (b(1) * t - 2 * b(1) * sin(t / 2));
end
function local_rowp(lbl, v)
fprintf('    %-44s', lbl); fprintf('%+8.2f', v); fprintf('\n');
end
function local_rowq(lbl, v)
fprintf('    %-44s', lbl); v(1) = NaN; fprintf('%8.3f', v); fprintf('\n');
end
function local_bl(lbl, est, v)
fprintf('    %-44s full data %10.4f | bootstrap median %10.4f, SD %8.4f, 95%% CI [%.4f, %.4f]\n', lbl, est, median(v), std(v), prctile(v, 2.5), prctile(v, 97.5));
end
function local_baline(lbl, f, par, cen, err, bins, dth)
fprintf('    %-34s %9.2f %16s %9.2f,%9.2f %7.3f %7.3f %7.3f %7.3f %7.2f\n', lbl, f, par, cen, sqrt(mean(err .^ 2)), ...
    cellfun(@(b) sqrt(mean(err(b) .^ 2)), bins), 1e3 * sqrt(mean(dth .^ 2)));
end
function [bc, bm] = local_binmed(x, y, e)
bc = []; bm = [];
for j = 1:numel(e) - 1
    b = x >= e(j) & x < e(j + 1);
    if nnz(b) < 5, continue; end
    bc(end + 1) = (e(j) + e(j + 1)) / 2; bm(end + 1) = median(y(b)); %#ok<AGROW>
end
end
function y = local_gsin(x, s)
if s > 1e-10, k = sqrt(s); y = sin(k * x) / k; else, y = x - s * x .^ 3 / 6; end
end
function [s, f, sse] = local_fitfam(x, y, gfun, fFix, srange)
obj = @(s) local_sse(x, y, gfun, fFix, s);
sg = linspace(srange(1), srange(2), 61); v = arrayfun(obj, sg); [~, j] = min(v);
s = fminbnd(obj, sg(max(1, j - 1)), sg(min(numel(sg), j + 1)), optimset('TolX', 1e-12));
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
% ---- bundle adjustment (same code as ba_core.m, plus the SE of the second shared parameter)
function o = local_run(spec, ctx, xPose0, xShared0)
nI = ctx.nI; nP = ctx.nP;
[x0s, lb, ub] = local_shared0(spec, ctx);
if ~isempty(xShared0), x0s = xShared0(1:numel(x0s)); end
x0 = [x0s; zeros(6 * nI, 1)];
if ~isempty(xPose0) && numel(xPose0) == numel(x0), x0 = xPose0; end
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
[x, ~, res, flag, outp, ~, J] = lsqnonlin(@(x) local_res(x, spec, ctx), x0, lbAll, ubAll, opts);
o.time = toc(tt); o.x = x; o.flag = flag; o.iter = outp.iterations; o.J = J;
[o.f, o.s, o.c] = local_unpack(x(1:nS), spec, ctx);
r2 = reshape(res, nP, 2, nI);
o.err = reshape(squeeze(vecnorm(r2, 2, 2)), [], 1);
o.th = local_theta(ctx, x(nS + 1:end));
o.sSE = NaN;
if strcmp(spec.kind, 'fam') && isnan(spec.sFix)
    sig2 = sum(res .^ 2) / (numel(res) - numel(x));
    C = sig2 * inv(full(J' * J)); %#ok<MINV>
    o.sSE = sqrt(C(2, 2));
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
