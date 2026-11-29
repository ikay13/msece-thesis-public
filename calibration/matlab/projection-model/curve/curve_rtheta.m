%% curve_rtheta.m  (approach "curve"; repair round 1, 2026-11-17)
% Vantrue N4 Pro front camera, 3840x2160. Treat MATLAB's fitted Scaramuzza polynomial as the
% interpolant of the lens's r-theta mapping and test which classical projection it follows.
%   back-projection: uv = S \ (p - c)', rho = |uv|, theta = atan2(rho, a0 + a2 rho^2 + a3 rho^3 + a4 rho^4)
%   r = rho (px, after the stretch correction); theta = off-axis angle (rad)
% Classical models: rectilinear f tan(t), stereographic 2f tan(t/2), equidistant f t,
%   equisolid 2f sin(t/2), orthographic f sin(t). Families: sine (f/k) sin(k t), tangent (f/k) tan(k t),
%   parameterised by s = k^2 (s < 0 = sinh / tanh branch, reported as k = -sqrt(-s)).
% Repair round 1:
%  - Uncertainty: MATLAB's independent SEs (as asked), the formal (iid) bundle covariance, and as the
%    headline an IMAGE-CLUSTERED sandwich covariance (CR1) built from the same bundle Jacobian, plus a
%    delete-one-image jackknife (each image and its pose removed, all intrinsics and the other poses
%    re-estimated by fixed-Jacobian Gauss-Newton iterations from MATLAB's solution).
%  - d(theta) = r_poly - 2 a0 sin(theta/2) is evaluated at the exact angles (largest detected corner,
%    1 rad, frame corner) instead of as a maximum over the 0.5-deg plotting grid.
%  - Band tests on a 0.1-deg grid. k is reported per definition. Definition-free descriptions are added:
%    the equal-area index J(theta) = r (dr/dtheta) / (a0^2 sin theta) (equisolid with f = a0 gives 1)
%    and a 2-parameter equisolid + u^5 fit.
% Inputs are read-only. Every output is written to outDir.
outDir = fileparts(mfilename('fullpath'));
root = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'data');
cals = struct('name', {'96-image', '68-image'}, 'tag', {'96', '68'}, ...
    'paramFile', {fullfile(root, 'calibration_96.mat'), fullfile(root, 'calibration_68.mat')}, ...
    'pointFile', {fullfile(root, 'calibration_96.mat'), fullfile(root, 'calibration_68.mat')});
W = 3840; H = 2160; NMC = 2000; NG = 4001; NGMC = 1201; NJIT = 4;
if exist('NMC_OVERRIDE', 'var'), NMC = NMC_OVERRIDE; end        % quick test runs only
if exist('OUTDIR_OVERRIDE', 'var'), outDir = OUTDIR_OVERRIDE; end
models = {'rectilinear', 'stereographic', 'equidistant', 'equisolid', 'orthographic', 'sine', 'tangent'};
cols = [0.85 0.33 0.10; 0.93 0.62 0.00; 0.00 0.45 0.74; 0.30 0.65 0.15; 0.49 0.18 0.56];
thQ = deg2rad([20 40 rad2deg(1) 65])';
thPlot = deg2rad((0:0.5:66)');
thB = deg2rad((0:0.1:66)');           % band grid
thKb = deg2rad((3:0.1:66)');          % secant-k band grid
thK = deg2rad((3:1:66)');             % local-slope k curve
parNames = {'a0', 'a2', 'a3', 'a4', 'cx', 'cy', 'S11', 'S12', 'S21'};
qNames = {'k sine a0 data', 'k sine a0 frame', 'k sine free data', 'k sine free frame', 'f sine free frame', ...
    'k sine a0 <0.6rad', 'k sine free <0.6rad', 'k sine a0 <0.8rad', 'k sine free <0.8rad', 'k paraxial (a2)', ...
    'k secant 20deg', 'k secant 40deg', 'k secant 1rad', 'k secant 65deg', ...
    'd at thD (px)', 'd at 1rad (px)', 'd at thF (px)', ...
    'J 20deg', 'J 40deg', 'J 50deg', 'J 1rad', 'J thD', 'J thF', ...
    'dth eqs(a0) thD deg', 'dth eqs(a0) 1rad deg', 'theta_D (deg)', 'theta_F (deg)', 'a0 (px)'};
mcNames = {'indepSE', 'formal', 'clustered'};
rng(20261117, 'twister');
t00 = tic;
fprintf('curve_rtheta.m (repair 1) | %s | MATLAB %s | NMC = %d\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), version('-release'), NMC);
fitRows = {}; kRows = {}; mcRows = {}; seRows = {}; bandRows = {}; extRows = {}; Rall = struct();

for ic = 1:numel(cals)
    C = cals(ic);
    Pf = load(C.paramFile, 'cameraParams', 'estimationErrors');
    Df = load(C.pointFile, 'imagePoints', 'worldPoints', 'imagesUsed');
    cp = Pf.cameraParams; intr = cp.Intrinsics; ie = Pf.estimationErrors.IntrinsicsErrors;
    a = intr.MappingCoefficients; c = intr.DistortionCenter; Sm = intr.StretchMatrix;
    q0 = [a(:)', c(:)', Sm(1, 1), Sm(1, 2), Sm(2, 1)];
    ip = Df.imagePoints;
    if isfield(Df, 'imagesUsed') && numel(Df.imagesUsed) == size(ip, 3) && ~all(Df.imagesUsed)
        ip = ip(:, :, logical(Df.imagesUsed));
    end
    nI = size(ip, 3); nP = size(ip, 1);
    fprintf('\n==================== %s calibration ====================\n', C.name);
    fprintf('a = [%.4f %.6e %.6e %.6e]; centre = (%.4f, %.4f); S11 S12 S21 = %.6f %.6f %.6f\n', q0);
    fprintf('images %d, corners/image %d, NaN corners %d, MATLAB mean reproj. error %.4f px\n', nI, nP, nnz(isnan(ip(:, 1, :))), cp.MeanReprojectionError);

    % ---------------- extrinsics: validate the convention
    RM = cp.RotationMatrices; TV = cp.TranslationVectors;
    wp3 = [Df.worldPoints, zeros(nP, 1)];
    eT = nan(nP, nI); eN = eT;
    for i = 1:nI
        eT(:, i) = vecnorm(proj_pts(q0, RM(:, :, i)', TV(i, :), wp3) - ip(:, :, i), 2, 2);
        eN(:, i) = vecnorm(proj_pts(q0, RM(:, :, i), TV(i, :), wp3) - ip(:, :, i), 2, 2);
    end
    useT = mean(eT, 'all', 'omitnan') <= mean(eN, 'all', 'omitnan');
    Rpre = zeros(3, 3, nI);
    for i = 1:nI
        if useT, Rpre(:, :, i) = RM(:, :, i)'; else, Rpre(:, :, i) = RM(:, :, i); end
    end
    dML = NaN;
    try
        dML = 0;
        for i = 1:nI
            pw = worldToImage(intr, rigidtform3d(Rpre(:, :, i), TV(i, :)), wp3);
            dML = max(dML, max(vecnorm(pw - proj_pts(q0, Rpre(:, :, i), TV(i, :), wp3), 2, 2)));
        end
    catch ME
        fprintf('worldToImage cross-check failed: %s\n', ME.message);
    end
    fprintf('extrinsics: mean reproj. error with R'' (camera = world*R + t) %.4f px, with R %.4f px -> using %s; own projector vs worldToImage max %.2e px\n', ...
        mean(eT, 'all', 'omitnan'), mean(eN, 'all', 'omitnan'), ternary(useT, 'R''', 'R'), dML);

    % ---------------- 1. coverage
    pts = reshape(permute(ip, [1 3 2]), [], 2);
    imgIdx = repelem((1:nI)', nP);
    ok = all(isfinite(pts), 2);
    [rhoObs, thObs] = pix2rt(pts(ok, :), q0);
    thPose = zeros(nP, nI);
    for i = 1:nI
        Xc = wp3 * Rpre(:, :, i)' + TV(i, :);
        thPose(:, i) = atan2(hypot(Xc(:, 1), Xc(:, 2)), Xc(:, 3));
    end
    thPose = thPose(:); thPose = thPose(ok);
    okIdx = find(ok);
    [rhoDmax, iDm] = max(rhoObs); thDmax = thObs(iDm);
    nb = 2000;
    bnd = [linspace(0.5, W + 0.5, nb)', 0.5 * ones(nb, 1); (W + 0.5) * ones(nb, 1), linspace(0.5, H + 0.5, nb)';
           linspace(W + 0.5, 0.5, nb)', (H + 0.5) * ones(nb, 1); 0.5 * ones(nb, 1), linspace(H + 0.5, 0.5, nb)'];
    [rhoB, thBd] = pix2rt(bnd, q0); [rhoF, iF] = max(rhoB); thF = thBd(iF);
    corners = [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5];
    [~, thC] = pix2rt(corners, q0);
    rho1 = th2rho(1, q0(1:4));
    [U, V] = meshgrid(2:4:W, 2:4:H); [~, thGridPix] = pix2rt([U(:) V(:)], q0);
    nGt1 = nnz(thObs > 1);
    imgGt1 = unique(imgIdx(okIdx(thObs > 1)));
    fprintf('\n[coverage]\n');
    fprintf('rho_data_max = %.1f px at theta_D = %.4f rad (%.2f deg): image %d, pixel (%.1f, %.1f); max pose theta %.4f rad\n', rhoDmax, thDmax, rad2deg(thDmax), ...
        imgIdx(okIdx(iDm)), pts(okIdx(iDm), :), max(thPose));
    fprintf('detected corners with theta > 1 rad: %d of %d (%.2f %%) in %d of %d images; theta median %.1f, 90th pct %.1f, 99th pct %.1f deg\n', ...
        nGt1, numel(thObs), 100 * nGt1 / numel(thObs), numel(imgGt1), nI, rad2deg(pct(thObs, 50)), rad2deg(pct(thObs, 90)), rad2deg(pct(thObs, 99)));
    fprintf('frame: rho_frame_max = %.1f px at pixel (%.1f, %.1f), theta_F = %.4f rad (%.2f deg); corners TL %.2f TR %.2f BL %.2f BR %.2f deg\n', ...
        rhoF, bnd(iF, :), thF, rad2deg(thF), rad2deg(thC));
    fprintf('rho at 1 rad: %.1f px; frame pixels beyond 1 rad: %.2f %%; interpolated for theta <= %.2f deg, extrapolated %.2f-%.2f deg\n', ...
        rho1, 100 * mean(thGridPix > 1), rad2deg(thDmax), rad2deg(thDmax), rad2deg(thF));
    k2par = -6 * a(1) * a(2) - 2; kpar_ = sgnsqrt(k2par);

    % ---------------- 2. least-squares fits in r over (a) data range and (b) full frame
    rhoA = linspace(0, rhoDmax, NG)'; thA = rho2th(rhoA, a);
    rhoBg = linspace(0, rhoF, NG)'; thBg = rho2th(rhoBg, a);
    assert(all(diff(thBg) > 0), 'theta(rho) is not monotonic');
    rng_ = {'data', rhoA, thA; 'frame', rhoBg, thBg};
    fm_ = {'a0', 'free'};
    bands = {thBg < 0.5, thBg >= 0.5 & thBg < 1, thBg >= 1};
    fits = struct();
    fprintf('\n[fits] least squares in r, rho uniform (%d pts); fit = over the fit range; band RMS over the full frame 0..%.2f deg (band max in fit_table.csv)\n', NG, rad2deg(thF));
    fprintf('%-13s %-5s %-4s %8s %7s | %7s %7s | %7s %7s %7s\n', 'model', 'range', 'f', 'f(px)', 'k', 'fitRMS', 'fitMax', '<.5RMS', '.5-1RMS', '>1RMS');
    for ir = 1:2
        for fm = 1:2
            for im = 1:numel(models)
                F = fit_model(models{im}, rng_{ir, 3}, rng_{ir, 2}, fm_{fm}, a(1));
                e = F.f * shape(models{im}, rng_{ir, 3}, F.s) - rng_{ir, 2};
                eB = F.f * shape(models{im}, thBg, F.s) - rhoBg;
                bm = zeros(1, 6);
                for b = 1:3
                    if any(bands{b}), bm(2 * b - 1) = sqrt(mean(eB(bands{b}) .^ 2)); bm(2 * b) = max(abs(eB(bands{b})));
                    else, bm(2 * b - 1) = NaN; bm(2 * b) = NaN; end
                end
                fprintf('%-13s %-5s %-4s %8.2f %7.4f | %7.2f %7.2f | %7.2f %7.2f %7.2f%s\n', models{im}, rng_{ir, 1}, fm_{fm}, ...
                    F.f, F.k, sqrt(mean(e .^ 2)), max(abs(e)), bm(1), bm(3), bm(5), ternary(F.edge, ' (k at search bound)', ''));
                fitRows(end + 1, :) = {C.name, models{im}, rng_{ir, 1}, fm_{fm}, F.f, F.k, sqrt(mean(e .^ 2)), max(abs(e)), bm(1), bm(2), bm(3), bm(4), bm(5), bm(6), max(abs(eB))}; %#ok<SAGROW>
                fits.(rng_{ir, 1}).(fm_{fm}).(models{im}) = F;
            end
        end
    end
    Fd0 = fit_model('sine', thPose, rhoObs, 'a0', a(1)); Fdf = fit_model('sine', thPose, rhoObs, 'free', a(1));
    fprintf('detected corners (r measured, theta from pose): sine k (f=a0) = %.4f, (f free) k = %.4f, f = %.2f; RMS r_obs - r_poly(theta_pose) = %.3f px\n', ...
        Fd0.k, Fdf.k, Fdf.f, sqrt(mean((rhoObs - th2rho(thPose, a)) .^ 2)));
    % equisolid + u^5 (2 parameters) fitted to the polynomial
    U5 = struct();
    for ir = 1:2
        th_ = rng_{ir, 3}; r_ = rng_{ir, 2}; u = 2 * sin(th_ / 2);
        cf = [u, u .^ 5] \ r_; e = [u, u .^ 5] * cf - r_;
        dth = rad2deg(inv_u5(r_, cf) - th_);
        U5.(rng_{ir, 1}) = cf;
        fprintf('equisolid+u^5 r = f u + g u^5, u = 2 sin(theta/2), %-5s range: f %.2f px, c5 = g/f %.5f, RMS %.3f px, max %.3f px, max |theta_model - theta| %.4f deg\n', ...
            rng_{ir, 1}, cf(1), cf(2) / cf(1), sqrt(mean(e .^ 2)), max(abs(e)), max(abs(dth)));
        extRows(end + 1, :) = {C.name, 'equisolid+u^5', rng_{ir, 1}, cf(1), cf(2) / cf(1), sqrt(mean(e .^ 2)), max(abs(e)), max(abs(dth))}; %#ok<SAGROW>
    end

    % ---------------- 3. effective local k(theta)
    rQ = th2rho(thQ, a);
    kSec = sgnsqrt(solve_s(thQ, rQ / a(1), 'sine'));
    [kLoc, fLoc] = local_k(thQ, rQ, a);
    fprintf('\n[k(theta)] secant (f = a0): (a0/k) sin(k theta) = r_poly(theta); local slope: r/(dr/dtheta) = tan(k theta)/k; paraxial k from a2: %.4f\n', kpar_);
    fprintf('%9s %10s %10s %10s %10s %s\n', 'theta deg', 'r_poly px', 'k secant', 'k local', 'f_loc px', 'note');
    for q = 1:numel(thQ)
        note = '-'; if thQ(q) > thF, note = 'beyond the frame corner'; elseif thQ(q) > thDmax, note = 'beyond the detected corners (extrapolated)'; end
        fprintf('%9.3f %10.2f %10.4f %10.4f %10.2f %s\n', rad2deg(thQ(q)), rQ(q), kSec(q), kLoc(q), fLoc(q), note);
        kRows(end + 1, :) = {C.name, rad2deg(thQ(q)), thQ(q), rQ(q), kSec(q), kLoc(q), fLoc(q), note}; %#ok<SAGROW>
    end
    [kLocCurve, ~] = local_k(thK, th2rho(thK, a), a);
    kStereoCurve = sgnsqrt(solve_s(thK, 2 * tan(thK / 2), 'sine'));

    % ---------------- 4. uncertainty: formal and image-clustered covariance, delete-one-image jackknife
    seML = abs([ie.MappingCoefficientsError(:)', ie.DistortionCenterError(:)', ie.StretchMatrixError(:)']);
    [Jb, res0, cl] = bundle_jac(q0, Rpre, TV, wp3, ip);
    keepC = true(1, size(Jb, 2)); keepC(9) = false;              % gauge: hold S21
    [xFull, resFull, lsFull] = chord_refit(Jb, cl, keepC, 0, q0, Rpre, TV, wp3, ip, NJIT);
    [CovF, CovR, info] = bundle_cov(Jb, res0, resFull, cl, keepC, nI);
    seF = sqrt(diag(CovF(1:9, 1:9)))'; seR = sqrt(diag(CovR(1:9, 1:9)))';
    Qjk = zeros(nI, 9); jkConv = zeros(nI, 1);
    for g = 1:nI
        [xg, ~, lsg] = chord_refit(Jb, cl, keepC, g, q0, Rpre, TV, wp3, ip, NJIT);
        Qjk(g, :) = q0 + xg(1:9)'; jkConv(g) = max(abs(lsg(1:8)' ./ seF(1:8)));
    end
    seJ = sqrt((nI - 1) / nI * sum((Qjk - mean(Qjk, 1)) .^ 2, 1));
    fprintf('\n[t = %.0f s] fits, bundle Jacobian and jackknife refits done', toc(t00));
    fprintf('\n[uncertainty] own bundle Jacobian at MATLAB''s solution: N = %d residuals, P = %d, sigma = %.4f px; 1-D gauge (smallest scaled eigenvalues %s) fixed by holding S21\n', ...
        info.N, info.P, info.sigma, mat2str(info.evFull, 3));
    fprintf('full-data refit (fixed-Jacobian Gauss-Newton, %d it.) moves the intrinsics by <= %.3f formal SE (last step %.1e SE)\n', ...
        NJIT, max(abs(xFull(1:8)' ./ seF(1:8))), max(abs(lsFull(1:8)' ./ seF(1:8))));
    fprintf('formal = sigma^2 (J''J)^-1 (independent residuals); clustered = (J''J)^-1 [sum over images of s_i s_i''] (J''J)^-1 x %.4f (CR1, %d image clusters);\n', info.cCR1, nI);
    fprintf('jackknife = %d delete-one-image refits of all intrinsics and remaining poses (%d it., last step <= %.1e SE), SE = sqrt((G-1)/G sum (x_i - mean)^2)\n', nI, NJIT, max(jkConv));
    fprintf('%-4s %15s %11s %11s %11s %11s %6s %6s\n', 'par', 'value', 'SE MATLAB', 'SE formal', 'SE clust.', 'SE jackkn.', 'cl/fo', 'jk/fo');
    for k = 1:9
        fprintf('%-4s %15.7g %11.4g %11.4g %11.4g %11.4g %6.2f %6.2f\n', parNames{k}, q0(k), seML(k), seF(k), seR(k), seJ(k), seR(k) / seF(k), seJ(k) / seF(k));
        seRows(end + 1, :) = {C.name, parNames{k}, q0(k), seML(k), seF(k), seR(k), seJ(k)}; %#ok<SAGROW>
    end
    cF = CovF(1:4, 1:4) ./ (seF(1:4)' * seF(1:4)); cR = CovR(1:4, 1:4) ./ (seR(1:4)' * seR(1:4));
    fprintf('correlations a2-a3 / a3-a4 / a2-a4: formal %.3f / %.3f / %.3f, clustered %.3f / %.3f / %.3f\n', cF(2, 3), cF(3, 4), cF(2, 4), cR(2, 3), cR(3, 4), cR(2, 4));

    % Monte Carlo (2000 draws each); the first two use the same random stream as the previous round
    Lf = cov_factor(CovF(1:9, 1:9), 1:8); Lr = cov_factor(CovR(1:9, 1:9), 1:8);
    Zs = cell(1, 3);
    Zs{1} = q0 + randn(NMC, 9) .* seML;
    Zs{2} = q0 + randn(NMC, 9) * Lf';
    rs2 = RandStream('mt19937ar', 'Seed', 20261117 + ic);
    Zs{3} = q0 + randn(rs2, NMC, 9) * Lr';
    QP = struct('thQ', thQ, 'thDn', thDmax, 'thFn', thF, 'thJ', [deg2rad([20; 40; 50]); 1; thDmax; thF], ...
        'thR', [0.6 0.8], 'thB', thB, 'thKb', thKb, 'nq', numel(qNames));
    [V0, dB0, kB0, JB0] = curve_quant(q0, pts(ok, :), bnd, QP, NG);
    dB0 = dB0(:); kB0 = kB0(:); JB0 = JB0(:);
    [Vjk, dBjk, kBjk, ~] = curve_quant(Qjk, pts(ok, :), bnd, QP, NGMC);
    seJq = sqrt((nI - 1) / nI * sum((Vjk - mean(Vjk, 1)) .^ 2, 1));
    seJd = sqrt((nI - 1) / nI * sum((dBjk - mean(dBjk, 1)) .^ 2, 1))';
    seJk = sqrt((nI - 1) / nI * sum((kBjk - mean(kBjk, 1)) .^ 2, 1))';
    MCo = struct();
    for t = 1:3
        [Vt, dBt, kBt, JBt] = curve_quant(Zs{t}, pts(ok, :), bnd, QP, NGMC);
        v_ = all(isfinite(Vt), 2);
        MCo.(mcNames{t}) = struct('V', Vt, 'valid', v_, 'dlo', pct_cols(dBt(v_, :), 2.5)', 'dhi', pct_cols(dBt(v_, :), 97.5)', ...
            'klo', pct_cols(kBt(v_, :), 2.5)', 'khi', pct_cols(kBt(v_, :), 97.5)', 'Jlo', pct_cols(JBt(v_, :), 2.5)', 'Jhi', pct_cols(JBt(v_, :), 97.5)');
        fprintf('[t = %.0f s] MC %s done\n', toc(t00), mcNames{t});
    end
    Vi = MCo.indepSE.V(MCo.indepSE.valid, :); Vf = MCo.formal.V(MCo.formal.valid, :); Vr = MCo.clustered.V(MCo.clustered.valid, :);
    fprintf('\n[curve quantities] theta_D = %.2f deg (largest detected corner), theta_F = %.2f deg (frame corner); valid draws indepSE %d, formal %d, clustered %d of %d; jackknife %d\n', ...
        rad2deg(thDmax), rad2deg(thF), size(Vi, 1), size(Vf, 1), size(Vr, 1), NMC, nI);
    fprintf('%-20s %10s | %-21s | %-42s | %s\n', 'quantity', 'value', 'formal MC 95%', 'image-clustered MC: mean, sd, 95%', 'jackknife SE (x formal sd)');
    for q = 1:numel(qNames)
        fprintf('%-20s %10.4f | %10.4f %10.4f | %10.4f %8.4f [%10.4f %10.4f] | %8.4f (x%.2f)\n', qNames{q}, V0(q), pct(Vf(:, q), 2.5), pct(Vf(:, q), 97.5), ...
            mean(Vr(:, q)), std(Vr(:, q)), pct(Vr(:, q), 2.5), pct(Vr(:, q), 97.5), seJq(q), seJq(q) / std(Vf(:, q)));
        VV = {Vi, Vf, Vr};
        for t = 1:3
            x = VV{t}(:, q);
            mcRows(end + 1, :) = {C.name, mcNames{t}, qNames{q}, V0(q), mean(x), std(x), pct(x, 2.5), pct(x, 97.5), numel(x)}; %#ok<SAGROW>
        end
        mcRows(end + 1, :) = {C.name, 'jackknife', qNames{q}, V0(q), mean(Vjk(:, q)), seJq(q), V0(q) - 1.96 * seJq(q), V0(q) + 1.96 * seJq(q), nI}; %#ok<SAGROW>
    end
    fprintf('indepSE MC 95%% (MATLAB SEs, correlations ignored): k a0 data [%.4f %.4f], a0 frame [%.4f %.4f], free data [%.4f %.4f], free frame [%.4f %.4f]; d at thD [%.2f %.2f] px\n', ...
        pct(Vi(:, 1), 2.5), pct(Vi(:, 1), 97.5), pct(Vi(:, 2), 2.5), pct(Vi(:, 2), 97.5), pct(Vi(:, 3), 2.5), pct(Vi(:, 3), 97.5), ...
        pct(Vi(:, 4), 2.5), pct(Vi(:, 4), 97.5), pct(Vi(:, 15), 2.5), pct(Vi(:, 15), 97.5));

    % ---------------- equisolid inside the uncertainty band? (0.1-deg grid, 10 deg .. frame corner)
    dEqdB = a(1) * thB - 2 * a(1) * sin(thB / 2); dStgB = 2 * a(1) * tan(thB / 2) - 2 * a(1) * sin(thB / 2);
    fprintf('\n[equisolid test] d = r_poly - 2 a0 sin(theta/2) at the exact angles: %.2f px at theta_D = %.2f deg, %.2f px at 1 rad, %.2f px at theta_F = %.2f deg (extrapolated)\n', ...
        V0(15), rad2deg(thDmax), V0(16), V0(17), rad2deg(thF));
    bDef = {'indepSE', MCo.indepSE.dlo, MCo.indepSE.dhi, MCo.indepSE.klo, MCo.indepSE.khi, (pct(Vi(:, 15), 97.5) - pct(Vi(:, 15), 2.5)) / 2, (pct(Vi(:, 17), 97.5) - pct(Vi(:, 17), 2.5)) / 2;
            'formal', MCo.formal.dlo, MCo.formal.dhi, MCo.formal.klo, MCo.formal.khi, (pct(Vf(:, 15), 97.5) - pct(Vf(:, 15), 2.5)) / 2, (pct(Vf(:, 17), 97.5) - pct(Vf(:, 17), 2.5)) / 2;
            'clustered', MCo.clustered.dlo, MCo.clustered.dhi, MCo.clustered.klo, MCo.clustered.khi, (pct(Vr(:, 15), 97.5) - pct(Vr(:, 15), 2.5)) / 2, (pct(Vr(:, 17), 97.5) - pct(Vr(:, 17), 2.5)) / 2;
            'jackknife', dB0 - 1.96 * seJd, dB0 + 1.96 * seJd, kB0 - 1.96 * seJk, kB0 + 1.96 * seJk, 1.96 * seJq(15), 1.96 * seJq(17)};
    for b = 1:size(bDef, 1)
        BT = band_test(bDef{b, 2}, bDef{b, 3}, bDef{b, 4}, bDef{b, 5}, thB, thKb, thDmax, thF, dEqdB, dStgB);
        fprintf('  %-9s 95%% half-width of d %.2f px at theta_D, %.2f px at theta_F | equisolid inside for %.0f %% of 10 deg..theta_D (%.0f %% to theta_F) | excluded %s | secant k excludes 0.5 %s | equidistant / stereographic inside %.0f / %.0f %%\n', ...
            bDef{b, 1}, bDef{b, 6}, bDef{b, 7}, 100 * BT.fracEqD, 100 * BT.fracEqF, onset_str(BT.onEq), onset_str(BT.onK), 100 * BT.fracEdF, 100 * BT.fracStF);
        bandRows(end + 1, :) = {C.name, bDef{b, 1}, bDef{b, 6}, bDef{b, 7}, BT.fracEqD, BT.fracEqF, rad2deg(BT.onEq), rad2deg(BT.onK), BT.fracEdF, BT.fracStF}; %#ok<SAGROW>
    end

    % ---------------- equal-area index (definition-free departure from equisolid)
    thJ = QP.thJ; Jlab = {'20', '40', '50', '57.30', sprintf('%.2f', rad2deg(thDmax)), sprintf('%.2f', rad2deg(thF))};
    Jsin = @(F) (F.f / a(1)) ^ 2 * sin(2 * F.k * thJ) ./ (2 * F.k * sin(thJ));
    fprintf('\n[equal-area index] J = r (dr/dtheta) / (a0^2 sin theta) = pixel area per steradian relative to the axis; equisolid with f = a0 gives J = 1\n');
    fprintf('%-36s%s\n', 'theta (deg)', sprintf('%9s', Jlab{:}));
    fprintf('%-36s%s\n', 'lens (polynomial)', sprintf('%9.4f', V0(18:23)));
    fprintf('%-36s%s\n', '  clustered MC 2.5 %', sprintf('%9.4f', pct_cols(Vr(:, 18:23), 2.5)));
    fprintf('%-36s%s\n', '  clustered MC 97.5 %', sprintf('%9.4f', pct_cols(Vr(:, 18:23), 97.5)));
    fprintf('%-36s%s\n', 'equidistant f = a0', sprintf('%9.4f', thJ ./ sin(thJ)));
    fprintf('%-36s%s\n', sprintf('sine k=%.4f f=a0 (frame fit)', fits.frame.a0.sine.k), sprintf('%9.4f', Jsin(fits.frame.a0.sine)));
    fprintf('%-36s%s\n', sprintf('sine k=%.4f f=a0 (data fit)', fits.data.a0.sine.k), sprintf('%9.4f', Jsin(fits.data.a0.sine)));
    fprintf('%-36s%s\n', sprintf('sine k=%.4f f=%.1f (free, frame)', fits.frame.free.sine.k, fits.frame.free.sine.f), sprintf('%9.4f', Jsin(fits.frame.free.sine)));

    % ---------------- 5. figure
    rPlot = th2rho(thPlot, a);
    dPoly = rPlot - 2 * a(1) * sin(thPlot / 2);
    dEqd = a(1) * thPlot - 2 * a(1) * sin(thPlot / 2);
    dStg = 2 * a(1) * tan(thPlot / 2) - 2 * a(1) * sin(thPlot / 2);
    sF = fits.frame.a0.sine.s; dSin = a(1) * shape('sine', thPlot, sF) - 2 * a(1) * sin(thPlot / 2);
    uP = 2 * sin(thPlot / 2); dU5 = U5.data(1) * uP + U5.data(2) * uP .^ 5 - 2 * a(1) * sin(thPlot / 2);
    f1 = figure('Visible', 'off', 'Position', [0 0 1750 1720], 'Color', 'w');
    try, theme(f1, 'light'); catch, end
    tl = tiledlayout(f1, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('Vantrue N4 Pro, %s calibration: r(\\theta) of the fitted Scaramuzza polynomial vs classical projections (f = a_0 = %.1f px)', ...
        C.name, a(1)), 'FontWeight', 'bold');
    thDeg = rad2deg(thPlot); tB = rad2deg(thB); tk = rad2deg(thKb);
    iD = find(thPlot <= thDmax, 1, 'last'); iFr = find(thPlot <= thF, 1, 'last');
    vl = @(ax) [xline(ax, rad2deg(1), '-', '1 rad', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom'), ...
                xline(ax, rad2deg(thDmax), '-.', sprintf('max detected corner %.1f%s', rad2deg(thDmax), char(176)), 'Color', [0.8 0 0], 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'middle'), ...
                xline(ax, rad2deg(thF), ':', sprintf('frame corner %.1f%s', rad2deg(thF), char(176)), 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'top')];
    nm = {'rectilinear  f tan\theta', 'stereographic  2f tan(\theta/2)', 'equidistant  f\theta', 'equisolid  2f sin(\theta/2)', 'orthographic  f sin\theta'};
    % panel 1: r vs theta
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    scatter(ax, rad2deg(thPose), rhoObs, 3, [0.72 0.72 0.72], 'filled', 'DisplayName', 'detected corners (r measured, \theta from board pose)');
    for im = 1:5, plot(ax, thDeg, a(1) * shape(models{im}, thPlot, NaN), 'Color', cols(im, :), 'LineWidth', 1.4, 'DisplayName', nm{im}); end
    plot(ax, thDeg, a(1) * shape('sine', thPlot, sF), '--', 'Color', [0.85 0 0.85], 'LineWidth', 1.6, ...
        'DisplayName', sprintf('sine-family fit (f = a_0, frame range): k = %.3f', fits.frame.a0.sine.k));
    plot(ax, thDeg(1:iD), rPlot(1:iD), 'k-', 'LineWidth', 2.4, 'DisplayName', 'polynomial (data-supported)');
    plot(ax, thDeg(iD:iFr), rPlot(iD:iFr), 'k--', 'LineWidth', 2.4, 'DisplayName', 'polynomial extrapolated to frame corner');
    plot(ax, thDeg(iFr:end), rPlot(iFr:end), 'k:', 'LineWidth', 2.4, 'DisplayName', 'polynomial beyond the frame');
    vl(ax); xlim(ax, [0 66]); ylim(ax, [0 2800]);
    xlabel(ax, '\theta off-axis (deg)'); ylabel(ax, 'r (px, after stretch correction)');
    legend(ax, 'Location', 'northwest', 'FontSize', 8); title(ax, 'r vs \theta');
    % panel 2: model - polynomial
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    for im = 1:5, plot(ax, thDeg, a(1) * shape(models{im}, thPlot, NaN) - rPlot, 'Color', cols(im, :), 'LineWidth', 1.4, 'DisplayName', nm{im}); end
    plot(ax, thDeg, a(1) * shape('sine', thPlot, sF) - rPlot, '--', 'Color', [0.85 0 0.85], 'LineWidth', 1.6, 'DisplayName', sprintf('sine fit k = %.3f', fits.frame.a0.sine.k));
    yline(ax, 0, 'k-', 'HandleVisibility', 'off');
    vl(ax); xlim(ax, [0 66]); ylim(ax, [-450 450]);
    xlabel(ax, '\theta off-axis (deg)'); ylabel(ax, 'r_{model} - r_{poly} (px)');
    legend(ax, 'Location', 'southwest', 'FontSize', 8); title(ax, 'Model minus polynomial (f = a_0); rectilinear leaves the axis above 30 deg');
    % panel 3: difference from equisolid with uncertainty bands
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    fill(ax, [tB; flipud(tB)], [MCo.indepSE.dlo; flipud(MCo.indepSE.dhi)], [0.86 0.86 0.86], 'EdgeColor', 'none', 'FaceAlpha', 0.6, 'DisplayName', '95% band, MATLAB SEs (correlations ignored)');
    fill(ax, [tB; flipud(tB)], [MCo.clustered.dlo; flipud(MCo.clustered.dhi)], [0.55 0.55 0.55], 'EdgeColor', 'none', 'FaceAlpha', 0.6, 'DisplayName', '95% band, image-clustered covariance');
    plot(ax, tB, MCo.formal.dlo, 'k:', 'LineWidth', 1.0, 'DisplayName', '95% band, formal (iid) covariance');
    plot(ax, tB, MCo.formal.dhi, 'k:', 'LineWidth', 1.0, 'HandleVisibility', 'off');
    plot(ax, thDeg, dEqd, 'Color', cols(3, :), 'LineWidth', 1.4, 'DisplayName', 'equidistant');
    plot(ax, thDeg, dStg, 'Color', cols(2, :), 'LineWidth', 1.4, 'DisplayName', 'stereographic');
    plot(ax, thDeg, dSin, '--', 'Color', [0.85 0 0.85], 'LineWidth', 1.6, 'DisplayName', sprintf('sine fit k = %.3f (f = a_0)', fits.frame.a0.sine.k));
    plot(ax, thDeg, dU5, '-.', 'Color', [0 0.6 0.6], 'LineWidth', 1.4, 'DisplayName', sprintf('equisolid + u^5 fit (data range), c_5 = %.4f', U5.data(2) / U5.data(1)));
    plot(ax, thDeg(1:iD), dPoly(1:iD), 'k-', 'LineWidth', 2.2, 'DisplayName', 'polynomial');
    plot(ax, thDeg(iD:iFr), dPoly(iD:iFr), 'k--', 'LineWidth', 2.2, 'HandleVisibility', 'off');
    plot(ax, thDeg(iFr:end), dPoly(iFr:end), 'k:', 'LineWidth', 2.2, 'HandleVisibility', 'off');
    dObs = rhoObs - 2 * a(1) * sin(thPose / 2);
    ed = 0:2.5:67.5; xc = []; md = []; q1 = []; q3 = [];
    for b = 1:numel(ed) - 1
        s_ = thPose >= deg2rad(ed(b)) & thPose < deg2rad(ed(b + 1));
        if nnz(s_) >= 10, xc(end + 1) = (ed(b) + ed(b + 1)) / 2; md(end + 1) = pct(dObs(s_), 50); q1(end + 1) = pct(dObs(s_), 25); q3(end + 1) = pct(dObs(s_), 75); end %#ok<SAGROW>
    end
    errorbar(ax, xc, md, md - q1, q3 - md, 'o', 'Color', [0.8 0 0], 'MarkerFaceColor', [0.8 0 0], 'MarkerSize', 4, 'DisplayName', 'detected corners: median (IQR) per 2.5 deg bin');
    yline(ax, 0, '-', 'equisolid', 'Color', cols(4, :), 'LineWidth', 1.6, 'HandleVisibility', 'off');
    mFr = thB <= thF;
    yl = min(200, max(15, 1.3 * max(abs([dB0(mFr); MCo.clustered.dlo(mFr); MCo.clustered.dhi(mFr)])))); ylim(ax, [-yl yl]);
    vl(ax); xlim(ax, [0 66]);
    xlabel(ax, '\theta off-axis (deg)'); ylabel(ax, 'd = r - 2 a_0 sin(\theta/2)  (px)');
    legend(ax, 'Location', 'southwest', 'FontSize', 8); title(ax, 'Difference from equisolid (f = a_0), Monte Carlo 95% bands');
    % panel 4: k(theta)
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    fill(ax, [tk; flipud(tk)], [MCo.clustered.klo; flipud(MCo.clustered.khi)], [0.55 0.55 0.55], 'EdgeColor', 'none', 'FaceAlpha', 0.6, 'DisplayName', '95% band, image-clustered covariance');
    plot(ax, tk, MCo.formal.klo, 'k:', 'LineWidth', 1.0, 'DisplayName', '95% band, formal (iid) covariance');
    plot(ax, tk, MCo.formal.khi, 'k:', 'LineWidth', 1.0, 'HandleVisibility', 'off');
    plot(ax, tk, kB0, 'k-', 'LineWidth', 2.2, 'DisplayName', 'secant k(\theta), f = a_0');
    plot(ax, rad2deg(thK), kLocCurve, 'k--', 'LineWidth', 1.4, 'DisplayName', 'local-slope k(\theta), f free');
    yline(ax, 0.5, '-', 'equisolid k = 0.5', 'Color', cols(4, :), 'LineWidth', 1.6, 'HandleVisibility', 'off');
    plot(ax, 0, kpar_, 'kd', 'MarkerFaceColor', 'y', 'MarkerSize', 7, 'DisplayName', sprintf('paraxial k from a_2: %.3f', kpar_));
    vl(ax); xlim(ax, [0 66]); ylim(ax, [0.30 0.60]);
    xlabel(ax, '\theta off-axis (deg)'); ylabel(ax, 'sine-family k');
    legend(ax, 'Location', 'southwest', 'FontSize', 8);
    title(ax, sprintf('Effective sine-family k(\\theta)  [off-scale: equidistant 0, orthographic 1, stereographic %.2f to %.2f]', kStereoCurve(1), kStereoCurve(end)));
    % panel 5: equal-area index
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    m1 = thB >= deg2rad(1);
    fill(ax, [tB(m1); flipud(tB(m1))], [MCo.clustered.Jlo(m1); flipud(MCo.clustered.Jhi(m1))], [0.55 0.55 0.55], 'EdgeColor', 'none', 'FaceAlpha', 0.6, 'DisplayName', '95% band, image-clustered covariance');
    plot(ax, tB(m1), thB(m1) ./ sin(thB(m1)), 'Color', cols(3, :), 'LineWidth', 1.4, 'DisplayName', 'equidistant');
    Jcur = @(F, th) (F.f / a(1)) ^ 2 * sin(2 * F.k * th) ./ (2 * F.k * sin(th));
    plot(ax, tB(m1), Jcur(fits.frame.a0.sine, thB(m1)), '--', 'Color', [0.85 0 0.85], 'LineWidth', 1.4, 'DisplayName', sprintf('sine k = %.4f, f = a_0 (frame fit)', fits.frame.a0.sine.k));
    plot(ax, tB(m1), Jcur(fits.frame.free.sine, thB(m1)), ':', 'Color', [0.85 0 0.85], 'LineWidth', 1.6, 'DisplayName', sprintf('sine k = %.4f, f = %.1f (free, frame fit)', fits.frame.free.sine.k, fits.frame.free.sine.f));
    plot(ax, tB(m1 & thB <= thDmax), JB0(m1 & thB <= thDmax), 'k-', 'LineWidth', 2.2, 'DisplayName', 'polynomial');
    plot(ax, tB(thB >= thDmax), JB0(thB >= thDmax), 'k--', 'LineWidth', 2.2, 'HandleVisibility', 'off');
    yline(ax, 1, '-', 'equisolid (f = a_0)', 'Color', cols(4, :), 'LineWidth', 1.6, 'HandleVisibility', 'off');
    vl(ax); xlim(ax, [0 66]); ylim(ax, [0.97 1.27]);
    xlabel(ax, '\theta off-axis (deg)'); ylabel(ax, 'J = r r'' / (a_0^2 sin\theta)');
    legend(ax, 'Location', 'northwest', 'FontSize', 8); title(ax, 'Equal-area index: pixel area per steradian relative to the axis (equisolid = 1)');
    % panel 6: jackknife replicates
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, tB, dBjk', '-', 'Color', [0.55 0.7 0.95], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    plot(ax, NaN, NaN, '-', 'Color', [0.55 0.7 0.95], 'DisplayName', sprintf('%d delete-one-image refits', nI));
    plot(ax, tB, dB0, 'k-', 'LineWidth', 2.0, 'DisplayName', 'all images');
    plot(ax, tB, dB0 - 1.96 * seJd, 'r--', 'LineWidth', 1.2, 'DisplayName', '\pm1.96 jackknife SE');
    plot(ax, tB, dB0 + 1.96 * seJd, 'r--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    plot(ax, tB, MCo.clustered.dlo, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2, 'DisplayName', 'clustered MC 95% band');
    plot(ax, tB, MCo.clustered.dhi, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    yline(ax, 0, '-', 'equisolid', 'Color', cols(4, :), 'LineWidth', 1.6, 'HandleVisibility', 'off');
    vl(ax); xlim(ax, [0 66]); ylim(ax, [-yl yl]);
    xlabel(ax, '\theta off-axis (deg)'); ylabel(ax, 'd = r - 2 a_0 sin(\theta/2)  (px)');
    legend(ax, 'Location', 'northwest', 'FontSize', 8); title(ax, 'Delete-one-image jackknife of the calibration');
    figPath = fullfile(outDir, sprintf('fig_rtheta_%s.png', C.tag));
    exportgraphics(f1, figPath, 'Resolution', 150); close(f1);
    fprintf('[t = %.0f s] figure: %s\n', toc(t00), figPath);

    % ---------------- curve samples to CSV
    iP = round(thDeg * 10) + 1;
    T = table(thDeg, thPlot, rPlot, a(1) * thPlot, 2 * a(1) * sin(thPlot / 2), 2 * a(1) * tan(thPlot / 2), a(1) * sin(thPlot), a(1) * tan(thPlot), ...
        a(1) * shape('sine', thPlot, sF), MCo.clustered.dlo(iP) + 2 * a(1) * sin(thPlot / 2), MCo.clustered.dhi(iP) + 2 * a(1) * sin(thPlot / 2), ...
        MCo.formal.dlo(iP) + 2 * a(1) * sin(thPlot / 2), MCo.formal.dhi(iP) + 2 * a(1) * sin(thPlot / 2), JB0(iP), MCo.clustered.Jlo(iP), MCo.clustered.Jhi(iP), ...
        'VariableNames', {'theta_deg', 'theta_rad', 'r_poly', 'r_equidistant', 'r_equisolid', 'r_stereographic', 'r_orthographic', 'r_rectilinear', ...
        'r_sine_fit', 'r_poly_lo95_clustered', 'r_poly_hi95_clustered', 'r_poly_lo95_formal', 'r_poly_hi95_formal', 'J_poly', 'J_lo95_clustered', 'J_hi95_clustered'});
    writetable(T, fullfile(outDir, sprintf('rtheta_curve_%s.csv', C.tag)));
    MCs = MCo;
    Rall.(['c' C.tag]) = struct('q0', q0, 'seMATLAB', seML, 'seFormal', seF, 'seClustered', seR, 'seJackknife', seJ, ...
        'CovF', CovF(1:9, 1:9), 'CovR', CovR(1:9, 1:9), 'Qjk', Qjk, 'rhoDmax', rhoDmax, 'thDmax', thDmax, 'rhoF', rhoF, 'thF', thF, ...
        'nGt1', nGt1, 'nPts', numel(thObs), 'fits', fits, 'U5', U5, 'kSec', kSec, 'kLoc', kLoc, 'qNames', {qNames}, 'V0', V0, 'Vjk', Vjk, ...
        'seJq', seJq, 'MC', MCs, 'thB', thB, 'dB0', dB0, 'JB0', JB0, 'kB0', kB0, 'thKb', thKb, 'seJd', seJd, ...
        'Rpre', Rpre, 'TV', TV, 'wp3', wp3, 'ip', ip, 'thPlot', thPlot, 'rPlot', rPlot);
end

writetable(cell2table(fitRows, 'VariableNames', {'dataset', 'model', 'range', 'f_mode', 'f_px', 'k', 'rms_fit_px', 'max_fit_px', ...
    'rms_lt0p5_px', 'max_lt0p5_px', 'rms_0p5to1_px', 'max_0p5to1_px', 'rms_gt1_px', 'max_gt1_px', 'max_fullframe_px'}), fullfile(outDir, 'fit_table.csv'));
writetable(cell2table(kRows, 'VariableNames', {'dataset', 'theta_deg', 'theta_rad', 'r_poly_px', 'k_secant_f_a0', 'k_local_slope', 'f_local_px', 'note'}), ...
    fullfile(outDir, 'k_theta.csv'));
writetable(cell2table(mcRows, 'VariableNames', {'dataset', 'method', 'quantity', 'point', 'mean', 'sd_or_se', 'p2_5', 'p97_5', 'n'}), fullfile(outDir, 'mc_summary.csv'));
writetable(cell2table(seRows, 'VariableNames', {'dataset', 'param', 'value', 'se_matlab', 'se_formal', 'se_clustered', 'se_jackknife'}), fullfile(outDir, 'se_table.csv'));
writetable(cell2table(bandRows, 'VariableNames', {'dataset', 'method', 'halfwidth_d_thD_px', 'halfwidth_d_thF_px', 'frac_eqs_inside_10_to_thD', ...
    'frac_eqs_inside_10_to_thF', 'eqs_excluded_from_deg', 'k_excludes_0p5_from_deg', 'frac_equidistant_inside', 'frac_stereographic_inside'}), fullfile(outDir, 'band_tests.csv'));
writetable(cell2table(extRows, 'VariableNames', {'dataset', 'model', 'range', 'f_px', 'c5', 'rms_px', 'max_px', 'max_dtheta_deg'}), fullfile(outDir, 'ext_fits.csv'));
save(fullfile(outDir, 'curve_results.mat'), 'Rall', '-v7.3');
fprintf('\nwrote fit_table, k_theta, mc_summary, se_table, band_tests, ext_fits, rtheta_curve_96/68 (.csv), curve_results.mat; %.0f s\n', toc(t00));

%% ======================= local functions =======================
function th = rho2th(rho, a)
th = atan2(rho, a(1) + a(2) * rho .^ 2 + a(3) * rho .^ 3 + a(4) * rho .^ 4);
end

function [rho, th] = pix2rt(p, q)
Sm = [q(7) q(8); q(9) 1];
uv = (Sm \ (p - q(5:6))')';
rho = vecnorm(uv, 2, 2);
th = rho2th(rho, q(1:4));
end

function rho = th2rho(th, a)
lo = zeros(size(th)); hi = 3500 * ones(size(th));
for it = 1:64
    mid = (lo + hi) / 2; up = rho2th(mid, a) < th;
    lo(up) = mid(up); hi(~up) = mid(~up);
end
rho = (lo + hi) / 2;
end

function th = inv_u5(r, cf)
lo = zeros(size(r)); hi = 1.6 * ones(size(r));
for it = 1:60
    mid = (lo + hi) / 2; u = 2 * sin(mid / 2); up = cf(1) * u + cf(2) * u .^ 5 < r;
    lo(up) = mid(up); hi(~up) = mid(~up);
end
th = (lo + hi) / 2;
end

function p = proj_pts(q, Rpre, t, Xw)
a = q(1:4); Sm = [q(7) q(8); q(9) 1];
Xc = Xw * Rpre' + t(:)';
x = Xc(:, 1); y = Xc(:, 2); z = Xc(:, 3); rxy = hypot(x, y);
rho = a(1) * atan2(rxy, z);
for it = 1:60
    P = a(1) + a(2) * rho .^ 2 + a(3) * rho .^ 3 + a(4) * rho .^ 4;
    dP = 2 * a(2) * rho + 3 * a(3) * rho .^ 2 + 4 * a(4) * rho .^ 3;
    step = (rxy .* P - z .* rho) ./ (rxy .* dP - z);
    rho = rho - step;
    if max(abs(step)) < 1e-12, break; end
end
sc = rho ./ rxy; sc(rxy == 0) = 0;
p = [sc .* x, sc .* y] * Sm' + q(5:6);
end

function r = resid(q, R, t, wp3, ipi)
r = reshape(proj_pts(q, R, t, wp3) - ipi, [], 1);
end

function R = rotm_exp(w)
th = norm(w);
if th == 0, R = eye(3); return; end
k = w / th; K = [0 -k(3) k(2); k(3) 0 -k(1); -k(2) k(1) 0];
R = eye(3) + sin(th) * K + (1 - cos(th)) * K * K;
end

function [J, res, cl] = bundle_jac(q0, Rpre, T, wp3, ip)
% Jacobian of the stacked reprojection residuals (image by image: x of all corners, then y) w.r.t.
% the 9 intrinsics and, per image, a left rotation increment w (3) and a translation increment (3)
nI = size(ip, 3); nP = size(wp3, 1);
rowsOf = @(i) (i - 1) * 2 * nP + (1:2 * nP)';
N = 2 * nP * nI; nE = 6 * nI;
res = zeros(N, 1);
for i = 1:nI, res(rowsOf(i)) = resid(q0, Rpre(:, :, i), T(i, :), wp3, ip(:, :, i)); end
assert(all(isfinite(res)), 'non-finite residuals');
hq = [1e-3 1e-9 1e-12 1e-15 1e-3 1e-3 1e-7 1e-7 1e-7];
Jq = zeros(N, 9);
for k = 1:9
    dq = zeros(1, 9); dq(k) = hq(k);
    for i = 1:nI
        Jq(rowsOf(i), k) = (resid(q0 + dq, Rpre(:, :, i), T(i, :), wp3, ip(:, :, i)) - resid(q0 - dq, Rpre(:, :, i), T(i, :), wp3, ip(:, :, i))) / (2 * hq(k));
    end
end
nz = 2 * nP * nE; Ii = zeros(nz, 1); Jj = Ii; Vv = Ii; ptr = 0;
for i = 1:nI
    for k = 1:6
        if k <= 3
            w = zeros(3, 1); w(k) = 1e-6; h = 1e-6;
            Rp = rotm_exp(w) * Rpre(:, :, i); Rm = rotm_exp(-w) * Rpre(:, :, i); tp = T(i, :); tm = tp;
        else
            d = zeros(1, 3); d(k - 3) = 1e-4; h = 1e-4;
            Rp = Rpre(:, :, i); Rm = Rp; tp = T(i, :) + d; tm = T(i, :) - d;
        end
        col = (resid(q0, Rp, tp, wp3, ip(:, :, i)) - resid(q0, Rm, tm, wp3, ip(:, :, i))) / (2 * h);
        idx = ptr + (1:2 * nP); Ii(idx) = rowsOf(i); Jj(idx) = (i - 1) * 6 + k; Vv(idx) = col; ptr = ptr + 2 * nP;
    end
end
J = [sparse(Jq), sparse(Ii, Jj, Vv, N, nE)];
cl = repelem((1:nI)', 2 * nP);
end

function [CovF, CovR, info] = bundle_cov(J, res, resS, cl, keep, nI)
% formal covariance sigma^2 (J'J)^-1 from res; image-clustered sandwich (CR1) from the cluster scores
% J_i' r_i evaluated with resS (residuals at the refitted optimum, where sum_i J_i' r_i = 0)
JtJf = full(J' * J); df = sqrt(diag(JtJf)); Af = JtJf ./ (df * df');
ev = sort(eig((Af + Af') / 2)); info.evFull = ev(1:3)';
Jr = J(:, keep);
JtJ = full(Jr' * Jr);
d = sqrt(diag(JtJ)); A = JtJ ./ (d * d'); A = (A + A') / 2;
Ainv = inv(A);
N = numel(res); NP = size(Jr, 2);
sigma2 = sum(res .^ 2) / (N - NP);
CovF = zeros(size(J, 2)); CovF(keep, keep) = sigma2 * Ainv ./ (d * d');
Sg = full(Jr' * sparse((1:N)', cl, resS, N, nI));
Bs = (Sg * Sg') ./ (d * d');
cCR1 = nI / (nI - 1) * (N - 1) / (N - NP);
CovR = zeros(size(J, 2)); CovR(keep, keep) = cCR1 * (Ainv * Bs * Ainv) ./ (d * d');
info.sigma = sqrt(sigma2); info.N = N; info.P = NP; info.cond = cond(A); info.cCR1 = cCR1;
end

function [x, r, lastStep] = chord_refit(J, cl, keep, excl, q0, Rpre, T, wp3, ip, nIter)
% least-squares refit without image excl (0 = keep all), all intrinsics (S21 held) and the remaining
% poses free, by Gauss-Newton iterations with the Jacobian fixed at MATLAB's solution
nI = size(ip, 3);
rowsK = cl ~= excl;
cols = keep; if excl > 0, cols(9 + (excl - 1) * 6 + (1:6)) = false; end
Jg = J(rowsK, cols);
A = full(Jg' * Jg); d = sqrt(diag(A)); As = A ./ (d * d'); As = (As + As') / 2;
Rc = chol(As);
x = zeros(size(J, 2), 1);
imgs = setdiff(1:nI, excl);
lastStep = zeros(nnz(cols), 1);
for it = 1:nIter
    r = all_resid(x, q0, Rpre, T, wp3, ip, imgs);
    dx = -(Rc \ (Rc' \ ((Jg' * r) ./ d))) ./ d;
    x(cols) = x(cols) + dx;
    lastStep = dx;
end
r = all_resid(x, q0, Rpre, T, wp3, ip, imgs);
end

function r = all_resid(x, q0, Rpre, T, wp3, ip, imgs)
nP = size(wp3, 1); q = q0 + x(1:9)';
r = zeros(2 * nP * numel(imgs), 1);
for m = 1:numel(imgs)
    i = imgs(m); e = x(9 + (i - 1) * 6 + (1:6));
    r((m - 1) * 2 * nP + (1:2 * nP)) = resid(q, rotm_exp(e(1:3)) * Rpre(:, :, i), T(i, :) + e(4:6)', wp3, ip(:, :, i));
end
end

function L = cov_factor(Cov, kp)
L = zeros(size(Cov, 1));
Cc = (Cov(kp, kp) + Cov(kp, kp)') / 2;
[Lc, flag] = chol(Cc, 'lower');
if flag, [Ve, De] = eig(Cc); Lc = Ve * diag(sqrt(max(diag(De), 0))); end
L(kp, kp) = Lc;
end

function h = shape(m, th, s)
th = th(:);
switch m
    case 'rectilinear', h = tan(th);
    case 'stereographic', h = 2 * tan(th / 2);
    case 'equidistant', h = th;
    case 'equisolid', h = 2 * sin(th / 2);
    case 'orthographic', h = sin(th);
    case 'sine', h = famfun(th, s, @sin, @sinh);
    case 'tangent', h = famfun(th, s, @tan, @tanh);
end
end

function h = famfun(th, s, fp, fn)
s = s(:)'; k = sqrt(abs(s)); X = th .* k;
h = repmat(th, 1, numel(s));
pos = s > 1e-14; neg = s < -1e-14;
if any(pos), h(:, pos) = fp(X(:, pos)) ./ k(pos); end
if any(neg), h(:, neg) = fn(X(:, neg)) ./ k(neg); end
end

function v = fam_el(th, s, fam)
k = sqrt(abs(s)); X = th .* k; v = th;
p = s > 1e-14; n = s < -1e-14;
if strcmp(fam, 'sine'), v(p) = sin(X(p)) ./ k(p); v(n) = sinh(X(n)) ./ k(n);
else, v(p) = tan(X(p)) ./ k(p); v(n) = tanh(X(n)) ./ k(n); end
end

function s = solve_s(th, target, fam)
th = th(:); target = target(:);
lo = -6 * ones(size(th));
if strcmp(fam, 'sine'), hi = min(9, 0.999 * (pi ./ th) .^ 2); else, hi = 0.999 * (pi / 2 ./ th) .^ 2; end
for it = 1:80
    mid = (lo + hi) / 2; v = fam_el(th, mid, fam);
    if strcmp(fam, 'sine'), up = v > target; else, up = v < target; end
    lo(up) = mid(up); hi(~up) = mid(~up);
end
s = (lo + hi) / 2;
end

function drdth = drdtheta(r, a)
P = a(1) + a(2) * r .^ 2 + a(3) * r .^ 3 + a(4) * r .^ 4;
dP = 2 * a(2) * r + 3 * a(3) * r .^ 2 + 4 * a(4) * r .^ 3;
drdth = (r .^ 2 + P .^ 2) ./ (P - r .* dP);
end

function Jv = Jindex(th, r, a)
Jv = r .* drdtheta(r, a) ./ (a(1) ^ 2 * sin(th));
end

function [kL, fL] = local_k(th, r, a)
th = th(:); r = r(:);
drdth = drdtheta(r, a);
s = solve_s(th, r ./ drdth, 'tangent');
kL = sgnsqrt(s);
cs = cos(sqrt(abs(s)) .* th); cs(s < 0) = cosh(sqrt(-s(s < 0)) .* th(s < 0));
fL = drdth ./ cs;
end

function k = sgnsqrt(s)
k = sign(s) .* sqrt(abs(s));
end

function F = fit_model(m, th, r, fmode, a0)
th = th(:); r = r(:);
F = struct('f', NaN, 's', NaN, 'k', NaN, 'edge', false);
if any(strcmp(m, {'sine', 'tangent'}))
    if strcmp(m, 'sine'), sr = [-3 3]; else, sr = [-3, 0.98 * (pi / 2 / max(th)) ^ 2]; end
    sg = linspace(sr(1), sr(2), 601);
    Hm = shape(m, th, sg);
    if strcmp(fmode, 'a0'), ssr = sum((r - a0 * Hm) .^ 2, 1);
    else, ssr = sum(r .^ 2) - (r' * Hm) .^ 2 ./ sum(Hm .^ 2, 1); end
    [~, j] = min(ssr);
    F.edge = (j == 1 || j == numel(sg));
    lo = sg(max(j - 1, 1)); hi = sg(min(j + 1, numel(sg)));
    F.s = fminbnd(@(s) ssr_one(m, th, r, fmode, a0, s), lo, hi, optimset('TolX', 1e-12, 'Display', 'off'));
    F.k = sgnsqrt(F.s);
end
h = shape(m, th, F.s);
if strcmp(fmode, 'a0'), F.f = a0; else, F.f = (h' * r) / (h' * h); end
end

function v = ssr_one(m, th, r, fmode, a0, s)
h = shape(m, th, s);
if strcmp(fmode, 'a0'), v = sum((r - a0 * h) .^ 2); else, v = sum(r .^ 2) - (h' * r) ^ 2 / (h' * h); end
end

function [k, f] = fit_fast(th, r, a0, fmode)
sg = linspace(-1.5, 2, 71);
Hm = famfun(th, sg, @sin, @sinh);
if strcmp(fmode, 'a0'), ssr = sum((r - a0 * Hm) .^ 2, 1); else, ssr = sum(r .^ 2) - (r' * Hm) .^ 2 ./ sum(Hm .^ 2, 1); end
[~, j] = min(ssr);
s = fminbnd(@(s) ssr_one('sine', th, r, fmode, a0, s), sg(max(j - 1, 1)), sg(min(j + 1, end)), optimset('TolX', 1e-10, 'Display', 'off'));
k = sgnsqrt(s);
h = famfun(th, s, @sin, @sinh);
if strcmp(fmode, 'a0'), f = a0; else, f = (h' * r) / (h' * h); end
end

function [V, dB, kB, JB] = curve_quant(Z, ptsD, bnd, QP, NG)
% curve quantities for each parameter row of Z = [a0 a2 a3 a4 cx cy S11 S12 S21] (order = qNames)
n = size(Z, 1);
V = nan(n, QP.nq); dB = nan(n, numel(QP.thB)); kB = nan(n, numel(QP.thKb)); JB = dB;
for j = 1:n
    q = Z(j, :); a = q(1:4);
    if ~isreal(q) || any(~isfinite(q)), continue; end
    rhoD = pix2rt(ptsD, q); rhoB = pix2rt(bnd, q);
    rDm = max(rhoD); rFm = max(rhoB);
    rg = linspace(0, rFm, NG)'; tg = rho2th(rg, a);
    Pg = a(1) + a(2) * rg .^ 2 + a(3) * rg .^ 3 + a(4) * rg .^ 4;
    if any(diff(tg) <= 0) || any(Pg <= 0), continue; end
    rgA = linspace(0, rDm, NG)'; tgA = rho2th(rgA, a);
    v = nan(1, QP.nq);
    v(1) = fit_fast(tgA, rgA, a(1), 'a0'); v(2) = fit_fast(tg, rg, a(1), 'a0');
    v(3) = fit_fast(tgA, rgA, a(1), 'free'); [v(4), v(5)] = fit_fast(tg, rg, a(1), 'free');
    for L = 1:numel(QP.thR)
        rl = th2rho(QP.thR(L), a); rgL = linspace(0, rl, NG)'; tgL = rho2th(rgL, a);
        v(4 + 2 * L) = fit_fast(tgL, rgL, a(1), 'a0'); v(5 + 2 * L) = fit_fast(tgL, rgL, a(1), 'free');
    end
    v(10) = sgnsqrt(-6 * a(1) * a(2) - 2);
    v(11:14) = sgnsqrt(solve_s(QP.thQ, th2rho(QP.thQ, a) / a(1), 'sine'))';
    thE = [QP.thDn; 1; QP.thFn]; rE = th2rho(thE, a);
    v(15:17) = (rE - 2 * a(1) * sin(thE / 2))';
    v(18:23) = Jindex(QP.thJ, th2rho(QP.thJ, a), a)';
    v(24:25) = rad2deg(2 * asin(rE(1:2) / (2 * a(1))) - thE(1:2))';
    v(26) = rad2deg(rho2th(rDm, a)); v(27) = rad2deg(tg(end)); v(28) = a(1);
    V(j, :) = v;
    rB = th2rho(QP.thB, a);
    dB(j, :) = (rB - 2 * a(1) * sin(QP.thB / 2))';
    JB(j, :) = Jindex(QP.thB, rB, a)';
    kB(j, :) = sgnsqrt(solve_s(QP.thKb, th2rho(QP.thKb, a) / a(1), 'sine'))';
end
end

function B = band_test(lo, hi, klo, khi, thB, thKb, thD, thF, dEqd, dStg)
mD = thB >= deg2rad(10) & thB <= thD; mF = thB >= deg2rad(10) & thB <= thF;
inEq = lo <= 0 & hi >= 0; inEd = lo <= dEqd & hi >= dEqd; inSt = lo <= dStg & hi >= dStg;
B.fracEqD = mean(inEq(mD)); B.fracEqF = mean(inEq(mF)); B.fracEdF = mean(inEd(mF)); B.fracStF = mean(inSt(mF));
B.onEq = onset_of(~inEq, thB, mF);
mK = thKb >= deg2rad(10) & thKb <= thF;
B.onK = onset_of(klo > 0.5 | khi < 0.5, thKb, mK);
end

function on = onset_of(excl, th, m)
% smallest grid angle from which the band excludes the model at every grid angle up to the frame corner
idx = find(m); e = excl(idx);
if all(e), on = th(idx(1)); elseif ~e(end), on = NaN; else, j = find(~e, 1, 'last'); on = th(idx(j + 1)); end
end

function s = onset_str(on)
if isnan(on), s = 'nowhere up to the frame corner'; else, s = sprintf('from %.1f deg to the frame corner', rad2deg(on)); end
end

function v = pct(x, p)
x = sort(x(isfinite(x))); n = numel(x);
if n == 0, v = NaN; return; end
pos = 1 + (n - 1) * p / 100; lo = floor(pos); hi = ceil(pos);
v = x(lo) + (pos - lo) * (x(hi) - x(lo));
end

function v = pct_cols(X, p)
v = zeros(1, size(X, 2));
for j = 1:size(X, 2), v(j) = pct(X(:, j), p); end
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
