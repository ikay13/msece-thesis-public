%% verify_code.m  (adversarial review, lens: code correctness)
% Independent recomputation of headline numbers of the three projection-model approaches
% (curve / empirical / refit), with code written from scratch. Read-only on the inputs; writes
% only into this folder.
%  [0] back-projection convention checked against MATLAB's own undistortFisheyePoints; coverage
%  [A] curve:     sine-family k and equisolid misfit vs the polynomial r(theta), uniform rho (and uniform theta)
%  [B] empirical: rho_meas vs theta_true from MATLAB's board poses (pose convention via worldToImage)
%  [C] refit:     own bundle adjustment per model (gauge fixed by holding S21, not the antisymmetric part)
%  [D] uncertainty of the polynomial r(theta): formal vs image-clustered (sandwich) covariance
%  [E] angular mapping of the re-calibrated pure equisolid vs the polynomial
outDir = fileparts(mfilename('fullpath'));
root = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'data');
rng(7, 'twister'); tAll = tic;
W = 3840; H = 2160;
Pp = @(r, a) a(1) + a(2) * r.^2 + a(3) * r.^3 + a(4) * r.^4;
fprintf('verify_code.m | %s | MATLAB %s\n', char(datetime('now')), version('-release'));
L96 = load(fullfile(root, 'calibration_96.mat'), 'cameraParams', 'imagePoints', 'worldPoints');
L68c = load(fullfile(root, 'calibration_68.mat'), 'cameraParams');
L68p = load(fullfile(root, 'calibration_68.mat'), 'imagePoints', 'worldPoints', 'imagesUsed');
SETS = {'96-image', L96.cameraParams, L96.imagePoints, L96.worldPoints; ...
        '68-image', L68c.cameraParams, L68p.imagePoints(:, :, logical(L68p.imagesUsed)), L68p.worldPoints};
OUT = struct();
for ds = 1:2
    name = SETS{ds, 1}; cp = SETS{ds, 2}; ip = SETS{ds, 3}; wp3 = [SETS{ds, 4}, zeros(size(SETS{ds, 4}, 1), 1)];
    intr = cp.Intrinsics; a = intr.MappingCoefficients; c = intr.DistortionCenter; Sm = intr.StretchMatrix;
    nP = size(ip, 1); nI = size(ip, 3);
    fprintf('\n################ %s: %d images x %d corners, NaN %d | a0 %.4f\n', name, nI, nP, nnz(isnan(ip)), a(1));
    %% [0] back-projection convention and coverage
    pts = reshape(permute(ip, [1 3 2]), [], 2); img = repelem((1:nI)', nP);
    uv = (Sm \ (pts - c)')'; rho = hypot(uv(:, 1), uv(:, 2)); thPix = atan2(rho, Pp(rho, a));
    uvW = (pts - c) * Sm'; rW = hypot(uvW(:, 1), uvW(:, 2)); thW = atan2(rW, Pp(rW, a));
    thU = local_theta_undist(pts, intr);
    corners = [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5];
    uvC = (Sm \ (corners - c)')'; rhoC = hypot(uvC(:, 1), uvC(:, 2)); thC = atan2(rhoC, Pp(rhoC, a));
    thCU = local_theta_undist(corners, intr);
    fprintf('[0] own Sm\\(p-c) vs undistortFisheyePoints: max|dtheta| %.1e rad (corners), %.1e rad (frame corners); with Sm*(p-c) instead: %.1e rad\n', ...
        max(abs(thPix - thU)), max(abs(thC - thCU)), max(abs(thW - thU)));
    [thMax, iMax] = max(thPix);
    fprintf('    max theta %.4f rad (%.2f deg), rho %.1f px, image %d, pixel (%.1f, %.1f); theta > 1 rad: %d of %d in %d images\n', ...
        thMax, rad2deg(thMax), rho(iMax), img(iMax), pts(iMax, :), nnz(thPix > 1), numel(thPix), numel(unique(img(thPix > 1))));
    [U, V] = meshgrid(1:2:W, 1:2:H); uvG = (Sm \ ([U(:) V(:)] - c)')'; rG = hypot(uvG(:, 1), uvG(:, 2));
    fprintf('    frame corners TL/TR/BL/BR %.2f/%.2f/%.2f/%.2f deg (undistortFisheyePoints %.2f/%.2f/%.2f/%.2f); rho_TL %.1f px; frame area > 1 rad %.2f %%\n', ...
        rad2deg(thC), rad2deg(thCU), rhoC(1), 100 * mean(atan2(rG, Pp(rG, a)) > 1));
    clear U V uvG rG
    rhoDmax = max(rho); rhoFmax = max(rhoC);
    %% [A] curve approach: least squares in r against the polynomial
    if ds == 1
        fprintf('\n[A] polynomial r(theta): paraxial k = sqrt(-6 a0 a2 - 2) = %.4f\n', sqrt(-6 * a(1) * a(2) - 2));
        rngs = {'data', rhoDmax; 'frame', rhoFmax};
        for j = 1:2
            rr = linspace(0, rngs{j, 2}, 4001)'; tt = atan2(rr, Pp(rr, a));
            kA0 = fminbnd(@(k) sum((a(1) * sin(k * tt) / k - rr).^2), 0.05, 1.2, optimset('TolX', 1e-12));
            [kFr, fFr] = local_sine_free(tt, rr);
            eq = 2 * a(1) * sin(tt / 2) - rr; eS = a(1) * sin(kA0 * tt) / kA0 - rr;
            tu = linspace(0, tt(end), 4001)'; ru = local_rpoly(tu, a);
            kA0u = fminbnd(@(k) sum((a(1) * sin(k * tu) / k - ru).^2), 0.05, 1.2, optimset('TolX', 1e-12));
            fprintf('    %-5s range 0..%.2f deg: sine k(f=a0) %.4f (RMS %.2f px); sine f free k %.4f f %.2f; equisolid f=a0 RMS %.2f max %.2f px; uniform-theta k(f=a0) %.4f\n', ...
                rngs{j, 1}, rad2deg(tt(end)), kA0, sqrt(mean(eS.^2)), kFr, fFr, sqrt(mean(eq.^2)), max(abs(eq)), kA0u);
            if j == 2
                b = {tt < 0.5, tt >= 0.5 & tt < 1, tt >= 1};
                fprintf('    equisolid f=a0 band RMS <0.5 / 0.5-1 / >1 rad (frame sampling): %.2f / %.2f / %.2f px\n', cellfun(@(m) sqrt(mean(eq(m).^2)), b));
            end
        end
        r1 = local_rpoly(1, a); kSec1 = fzero(@(k) a(1) * sin(k) / k - r1, [0.2 0.8]);
        fprintf('    secant k at 1 rad (f=a0) %.4f, r_poly(1 rad) %.2f px; d = r_poly - 2a0 sin(th/2): %.2f px at max detected, %.2f px at TL frame corner\n', ...
            kSec1, r1, local_rpoly(thMax, a) - 2 * a(1) * sin(thMax / 2), rhoC(1) - 2 * a(1) * sin(thC(1) / 2));
        %% [B] empirical approach: rho_meas vs theta_true from MATLAB's board poses
        thT = zeros(nP * nI, 1); eRep = thT; eWrong = thT;
        for i = 1:nI
            idx = (i - 1) * nP + (1:nP);
            tf = rigidtform3d(cp.RotationMatrices(:, :, i)', cp.TranslationVectors(i, :));
            Xc = transformPointsForward(tf, wp3);
            thT(idx) = atan2(hypot(Xc(:, 1), Xc(:, 2)), Xc(:, 3));
            eRep(idx) = vecnorm(worldToImage(intr, tf, wp3) - ip(:, :, i), 2, 2);
            try
                eWrong(idx) = vecnorm(worldToImage(intr, rigidtform3d(cp.RotationMatrices(:, :, i), cp.TranslationVectors(i, :)), wp3) - ip(:, :, i), 2, 2);
            catch
                eWrong(idx) = NaN;
            end
        end
        kB0 = fminbnd(@(k) sum((a(1) * sin(k * thT) / k - rho).^2), 0.05, 1.2, optimset('TolX', 1e-12));
        [kBf, fBf] = local_sine_free(thT, rho);
        gE = 2 * sin(thT / 2); fE = (gE' * rho) / (gE' * gE); eE = rho - fE * gE;
        gD = thT; fD = (gD' * rho) / (gD' * gD); eD = rho - fD * gD;
        fprintf('\n[B] poses rigidtform3d(RotationMatrices'', t): worldToImage mean reproj %.4f px (RotationMatrices unchanged: %.2f px)\n', mean(eRep), mean(eWrong, 'omitnan'));
        fprintf('    sine k f free %.4f (f %.2f), f=a0 %.4f | equisolid f free %.2f RMS %.2f, mean >1 rad %+.2f px | equidistant f free %.2f RMS %.2f px\n', ...
            kBf, fBf, kB0, fE, sqrt(mean(eE.^2)), mean(eE(thT > 1)), fD, sqrt(mean(eD.^2)));
    end
    %% [C] own bundle adjustment per model
    D.nI = nI; D.nP = nP; D.wp3 = wp3; D.s21 = Sm(2, 1);
    D.obsU = squeeze(ip(:, 1, :)); D.obsV = squeeze(ip(:, 2, :));
    D.R0 = zeros(3, 3, nI); D.t0 = zeros(3, nI);
    for i = 1:nI, D.R0(:, :, i) = cp.RotationMatrices(:, :, i)'; D.t0(:, i) = cp.TranslationVectors(i, :)'; end
    xS0 = [c(:); Sm(1, 1); Sm(1, 2); a(1); a(2) * 1e4; a(3) * 1e9; a(4) * 1e12; zeros(6 * nI, 1)];
    e0 = local_err(ba_res(xS0, D, 'scaramuzza'), nP, nI);
    fprintf('\n[C] own projector at MATLAB''s solution: RMS %.4f px, mean %.4f px (gauge: S21 held at %.6f)\n', sqrt(mean(e0.^2)), mean(e0), D.s21);
    bins = {thPix < 0.5, thPix >= 0.5 & thPix < 1, thPix >= 1};
    if ds == 1, models = {'scaramuzza', 'equisolid', 'equidistant', 'stereographic', 'orthographic', 'rectilinear', 'sine', 'tangent'};
    else, models = {'scaramuzza', 'equisolid', 'equidistant', 'sine'}; end
    BA = struct();
    for m = 1:numel(models)
        id = models{m};
        switch id
            case 'scaramuzza', mp0 = [a(1); a(2) * 1e4; a(3) * 1e9; a(4) * 1e12]; ms = [1; 0.01; 1; 0.3];
            case 'sine', mp0 = [a(1); 0.47]; ms = [1; 1e-3];
            case 'tangent', mp0 = [a(1); -0.1]; ms = [1; 1e-3];
            otherwise, g = local_radius(id, thPix', 1)'; mp0 = (g' * rho) / (g' * g); ms = 1;
        end
        x0 = [c(:); Sm(1, 1); Sm(1, 2); mp0; zeros(6 * nI, 1)];
        sc = [1; 1; 1e-4; 1e-4; ms; repmat([1e-3; 1e-3; 1e-3; 0.1; 0.1; 0.1], nI, 1)];
        F = ba_fit(x0, sc, D, id);
        [F.covF, F.covR] = ba_cov(F, nP, nI);
        e = local_err(F.res, nP, nI); F.rms = sqrt(mean(e.^2)); F.rmsBin = cellfun(@(b) sqrt(mean(e(b).^2)), bins);
        mp = F.x(5:F.nG); kstr = '';
        if strcmp(id, 'sine')
            kstr = sprintf(' k %.4f (SE formal %.4f, image-clustered %.4f; z vs 0.5 = %.1f)', mp(2), sqrt(F.covF(6, 6)), sqrt(F.covR(6, 6)), (mp(2) - 0.5) / sqrt(F.covR(6, 6)));
        elseif strcmp(id, 'tangent')
            kstr = sprintf(' k %.4f (q %.5f)', sign(mp(2)) * sqrt(abs(mp(2))), mp(2));
        elseif strcmp(id, 'scaramuzza')
            kstr = sprintf(' a = [%.3f %.5e %.5e %.5e]; a0 SE formal %.3f clustered %.3f', mp(1), mp(2) * 1e-4, mp(3) * 1e-9, mp(4) * 1e-12, sqrt(F.covF(5, 5)), sqrt(F.covR(5, 5)));
        end
        fprintf('    %-13s RMS %.4f | <0.5 %.4f 0.5-1 %.4f >1 %.4f | f %.2f%s | c (%.2f, %.2f) s11 %.5f s12 %.5f | exit %d it %d opt %.1e %.0fs\n', ...
            id, F.rms, F.rmsBin, mp(1), kstr, F.x(1), F.x(2), F.x(3), F.x(4), F.flag, F.iter, F.fo, F.time);
        F = rmfield(F, 'J'); BA.(id) = F;
    end
    %% [D] uncertainty of the polynomial r(theta): formal vs image-clustered covariance (Monte Carlo on a0..a4)
    Fs = BA.scaramuzza; ia = 5:8; xa = Fs.x(ia)';
    unsc = @(z) [z(:, 1), z(:, 2) * 1e-4, z(:, 3) * 1e-9, z(:, 4) * 1e-12];
    aHat = unsc(xa); thG = deg2rad((0:0.5:66)'); NMC = 3000;
    inD = thG >= deg2rad(10) & thG <= thMax; inF = thG >= deg2rad(10) & thG <= thC(1);
    rrD = linspace(0, rhoDmax, 1001)'; rrF = linspace(0, rhoFmax, 1001)';
    dHat = local_rpoly(thG, aHat) - 2 * aHat(1) * sin(thG / 2);
    fprintf('\n[D] d(theta) = r_poly - 2 a0 sin(theta/2) of own Scaramuzza refit: %.2f px at %.2f deg (max detected), %.2f px at %.2f deg (frame corner)\n', ...
        interp1(thG, dHat, thMax), rad2deg(thMax), interp1(thG, dHat, thC(1)), rad2deg(thC(1)));
    covs = {'formal', Fs.covF(ia, ia); 'image-clustered', Fs.covR(ia, ia)};
    for q = 1:2
        Cq = (covs{q, 2} + covs{q, 2}') / 2; Lq = chol(Cq, 'lower');
        Z = xa + (Lq * randn(4, NMC))'; A = unsc(Z);
        Dm = zeros(NMC, numel(thG)); kD = zeros(NMC, 1); kF = kD;
        for n = 1:NMC
            an = A(n, :);
            Dm(n, :) = (local_rpoly(thG, an) - 2 * an(1) * sin(thG / 2))';
            tD = atan2(rrD, Pp(rrD, an)); tF = atan2(rrF, Pp(rrF, an));
            kD(n) = fminbnd(@(k) sum((an(1) * sin(k * tD) / k - rrD).^2), 0.2, 0.8, optimset('TolX', 1e-8));
            kF(n) = fminbnd(@(k) sum((an(1) * sin(k * tF) / k - rrF).^2), 0.2, 0.8, optimset('TolX', 1e-8));
        end
        lo = prctile(Dm, 2.5, 1)'; hi = prctile(Dm, 97.5, 1)'; excl = lo > 0 | hi < 0;
        jj = find(inF & ~excl, 1, 'last'); jl = find(inF, 1, 'last');
        if isempty(jj), on = 'over the whole 10 deg..frame range'; elseif jj < jl, on = sprintf('from %.1f deg', rad2deg(thG(jj + 1))); else, on = 'never'; end
        fprintf('    %-15s half-width of 95%% band %.2f px at max detected, %.2f px at frame corner; equisolid inside band for %.0f %% of 10 deg..max detected; band excludes equisolid %s to the frame corner\n', ...
            covs{q, 1}, interp1(thG, (hi - lo) / 2, thMax), interp1(thG, (hi - lo) / 2, thC(1)), 100 * mean(~excl(inD)), on);
        fprintf('    %-15s sine k (f=a0) data range: %.4f [95%% %.4f, %.4f]; frame range: %.4f [95%% %.4f, %.4f]\n', covs{q, 1}, ...
            mean(kD), prctile(kD, 2.5), prctile(kD, 97.5), mean(kF), prctile(kF, 2.5), prctile(kF, 97.5));
    end
    %% [E] pure equisolid re-calibration vs the polynomial: angles assigned to the same pixel
    Fe = BA.equisolid; xe = Fe.x; Sme = [xe(3) xe(4); D.s21 1]; ce = xe(1:2)'; fe = xe(5);
    P2 = [pts(iMax, :); corners];
    uvE = (Sme \ (P2 - ce)')'; rE = hypot(uvE(:, 1), uvE(:, 2)); thE = 2 * asin(rE / (2 * fe));
    thPoly = [thMax; thC];
    fprintf('\n[E] equisolid re-calibration (f %.2f) minus polynomial, angle of the same pixel (deg): max-detected %.3f; TL %.3f TR %.3f BL %.3f BR %.3f\n', ...
        fe, rad2deg(thE - thPoly));
    fprintf('    radial gap 2 f_eq sin(th/2) - r_poly(th) at max detected: %.2f px (each in its own rho units)\n', 2 * fe * sin(thMax / 2) - local_rpoly(thMax, aHat));
    OUT(ds).name = name; OUT(ds).BA = BA; OUT(ds).thMax = thMax; OUT(ds).thC = thC;
end
save(fullfile(outDir, 'verify_results.mat'), 'OUT', '-v7');
fprintf('\nsaved verify_results.mat; total %.0f s\n', toc(tAll));

%% ======================= local functions =======================
function th = local_theta_undist(p, intr)
[up, ci] = undistortFisheyePoints(p, intr);
fx = ci.FocalLength(1); fy = ci.FocalLength(2); pp = ci.PrincipalPoint; s = ci.Skew;
y = (up(:, 2) - pp(2)) / fy; x = (up(:, 1) - pp(1) - s * y) / fx;
th = atan(hypot(x, y));
end

function r = local_rpoly(th, a)
% radius of the Scaramuzza polynomial at off-axis angle th: r cos(th) = P(r) sin(th), Newton
ct = cos(th); st = sin(th); r = a(1) * th;
for it = 1:60
    Pv = a(1) + a(2) * r.^2 + a(3) * r.^3 + a(4) * r.^4;
    dPv = 2 * a(2) * r + 3 * a(3) * r.^2 + 4 * a(4) * r.^3;
    dr = (r .* ct - Pv .* st) ./ (ct - dPv .* st); r = r - dr;
    if max(abs(dr(:))) < 1e-11, break; end
end
end

function [k, f] = local_sine_free(th, r)
obj = @(k) sum(r.^2) - (r' * (sin(k * th) / k))^2 / sum((sin(k * th) / k).^2);
k = fminbnd(obj, 0.05, 1.2, optimset('TolX', 1e-12));
h = sin(k * th) / k; f = (h' * r) / (h' * h);
end

function r = local_radius(id, th, mp)
switch id
    case 'equisolid', r = 2 * mp(1) * sin(th / 2);
    case 'equidistant', r = mp(1) * th;
    case 'stereographic', r = 2 * mp(1) * tan(th / 2);
    case 'orthographic', r = mp(1) * sin(th);
    case 'rectilinear', r = mp(1) * tan(th);
    case 'sine', k = mp(2); r = mp(1) * sin(k * th) / k;
    case 'tangent'
        q = mp(2);
        if q > 1e-12, k = sqrt(q); r = mp(1) * tan(k * th) / k;
        elseif q < -1e-12, k = sqrt(-q); r = mp(1) * tanh(k * th) / k;
        else, r = mp(1) * (th + q * th.^3 / 3); end
    case 'scaramuzza', r = local_rpoly(th, [mp(1), mp(2) * 1e-4, mp(3) * 1e-9, mp(4) * 1e-12]);
end
end

function R = local_rodr(w)
t = norm(w); K = [0 -w(3) w(2); w(3) 0 -w(1); -w(2) w(1) 0];
if t < 1e-8, R = eye(3) + K + K * K / 2;
else, R = eye(3) + sin(t) / t * K + (1 - cos(t)) / t^2 * (K * K); end
end

function r = ba_res(x, D, id)
% x = [cx cy s11 s12 mp(:) poses(6*nI)]; pose i = [dw(3) dt(3)] with R = rodr(dw)*R0_i, t = t0_i + dt
nG = numel(x) - 6 * D.nI; mp = x(5:nG);
Xc = zeros(3, D.nP, D.nI);
for i = 1:D.nI
    pz = x(nG + 6 * (i - 1) + (1:6));
    Xc(:, :, i) = local_rodr(pz(1:3)) * D.R0(:, :, i) * D.wp3' + (D.t0(:, i) + pz(4:6));
end
Xc = reshape(Xc, 3, []);
rxy = hypot(Xc(1, :), Xc(2, :)); th = atan2(rxy, Xc(3, :));
rr = local_radius(id, th, mp);
u = rr ./ rxy .* Xc(1, :); v = rr ./ rxy .* Xc(2, :);
pu = x(3) * u + x(4) * v + x(1); pv = D.s21 * u + v + x(2);
du = reshape(pu, D.nP, D.nI) - D.obsU; dv = reshape(pv, D.nP, D.nI) - D.obsV;
r = reshape([du; dv], [], 1);
end

function e = local_err(r, nP, nI)
R = reshape(r, 2 * nP, nI); e = hypot(R(1:nP, :), R(nP + 1:end, :)); e = e(:);
end

function F = ba_fit(x0, sc, D, id)
nX = numel(x0); nG = nX - 6 * D.nI; nR = 2 * D.nP * D.nI;
rows = cell(D.nI, 1); cols = rows;
for i = 1:D.nI
    [R_, C_] = ndgrid((i - 1) * 2 * D.nP + (1:2 * D.nP)', [1:nG, nG + 6 * (i - 1) + (1:6)]);
    rows{i} = R_(:); cols{i} = C_(:);
end
JP = sparse(vertcat(rows{:}), vertcat(cols{:}), 1, nR, nX);
opt = optimoptions('lsqnonlin', 'Algorithm', 'trust-region-reflective', 'JacobPattern', JP, 'FiniteDifferenceType', 'central', ...
    'SubproblemAlgorithm', 'factorization', 'Display', 'off', 'MaxIterations', 400, 'MaxFunctionEvaluations', 1e7, ...
    'FunctionTolerance', 1e-14, 'StepTolerance', 1e-12, 'OptimalityTolerance', 1e-10);
tt = tic;
[z, ~, res, flag, out, ~, Jz] = lsqnonlin(@(z) ba_res(x0 + z .* sc, D, id), zeros(nX, 1), [], [], opt);
F.x = x0 + z .* sc; F.res = res; F.flag = flag; F.iter = out.iterations; F.fo = out.firstorderopt; F.time = toc(tt);
F.J = Jz * spdiags(1 ./ sc, 0, nX, nX); F.nG = nG;
end

function [covF, covR] = ba_cov(F, nP, nI)
% formal (iid) and image-clustered sandwich covariance of the global parameters
J = F.J; r = F.res; [m, p] = size(J);
JtJ = full(J' * J); B = JtJ \ eye(p);
covF = sum(r.^2) / (m - p) * B;
meat = zeros(p);
for i = 1:nI
    rr = (i - 1) * 2 * nP + (1:2 * nP);
    g = full(J(rr, :)' * r(rr)); meat = meat + g * g';
end
covR = B * meat * B * nI / (nI - 1);
nG = F.nG; covF = covF(1:nG, 1:nG); covR = covR(1:nG, 1:nG);
end
