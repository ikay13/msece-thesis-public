%% angle_error.m  (approach "curve", supplement; repair round 1, 2026-11-17)
% How large is the angular error of replacing the lens mapping (MATLAB's fitted Scaramuzza polynomial)
% by a closed-form model, and how does it depend on how f is chosen?
% (A) radial, on MATLAB's centre and stretch: for theta, r = r_poly(theta); error = theta_model(r) - theta.
%     Equisolid with f = a0, f fitted to the polynomial (data / frame range) and f self-calibrated (part B);
%     equidistant f = a0; sine-family fits; equisolid + u^5 fit (data range).
% (B) self-calibration: bundle adjustment of all detected corners with a pure equisolid model and with the
%     sine family (f and k free), each with its own centre and stretch (S21 held at MATLAB's value, which
%     fixes the exact roll/skew/scale gauge) and its own poses, started from MATLAB's poses. Each model's
%     ray angle is compared with MATLAB's model pixel by pixel, and the diagonal FOV is computed.
% Reads curve_results.mat written by curve_rtheta.m. Writes angle_error.csv, ba_fits.csv, pixel_angle_error.csv,
% fig_angle_error_96/68.png. Read-only otherwise.
outDir = fileparts(mfilename('fullpath'));
if exist('OUTDIR_OVERRIDE', 'var'), outDir = OUTDIR_OVERRIDE; end
L = load(fullfile(outDir, 'curve_results.mat'), 'Rall');
W = 3840; H = 2160; NIT = 60;
rows = {}; baRows = {}; pxRows = {}; t00 = tic;
fprintf('angle_error.m (repair 1) | %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
for tg = {'96', '68'}
    R = L.Rall.(['c' tg{1}]); q0 = R.q0; a = q0(1:4); a0 = a(1); ds = [tg{1} '-image'];
    nI = size(R.ip, 3); nP = size(R.ip, 1);
    fprintf('\n==================== %s calibration (a0 = %.2f px) ====================\n', ds, a0);
    % ---------- (B) self-calibration of pure models
    rML = zeros(2 * nP * nI, 1);
    for i = 1:nI, rML((i - 1) * 2 * nP + (1:2 * nP)) = reshape(proj_pts(q0, R.Rpre(:, :, i), R.TV(i, :), R.wp3) - R.ip(:, :, i), [], 1); end
    BA = struct();
    BA.equisolid = ba_fit('equisolid', [R.fits.frame.free.equisolid.f, q0(5:8)], q0(9), R.Rpre, R.TV, R.wp3, R.ip, NIT);
    BA.sine = ba_fit('sine', [R.fits.frame.free.sine.f, R.fits.frame.free.sine.s, q0(5:8)], q0(9), R.Rpre, R.TV, R.wp3, R.ip, NIT);
    fprintf('[B: self-calibration] bundle adjustment of %d corners, own centre / stretch (S21 held) / poses; SE = formal / image-clustered (CR1)\n', nP * nI);
    fprintf('  RMS = sqrt(mean over corners of dx^2 + dy^2); MATLAB Scaramuzza at its own solution (reference): RMS %.4f px\n', sqrt(2 * mean(rML .^ 2)));
    for m = {'equisolid', 'sine'}
        B = BA.(m{1}); ks = '';
        if strcmp(m{1}, 'sine'), ks = sprintf(', k %.4f (SE %.4f / %.4f)', B.k, B.seK(1), B.seK(2)); end
        fprintf('  %-9s RMS %.4f px (mean %.4f px), %d it., last rel. SSR change %.1e: f %.2f px (SE %.2f / %.2f)%s, c (%.2f, %.2f), S11 %.6f, S12 %.6f\n', ...
            m{1}, B.rms, B.meanErr, B.it, B.rel, B.f, B.seF(1), B.seF(2), ks, B.c, B.S(1), B.S(2));
        baRows(end + 1, :) = {ds, m{1}, B.rms, B.meanErr, B.it, B.f, B.seF(1), B.seF(2), B.k, B.seK(1), B.seK(2), B.c(1), B.c(2), B.S(1), B.S(2)}; %#ok<SAGROW>
    end

    % ---------- (A) radial angle error on MATLAB's centre: theta_model(r_poly(theta)) - theta
    thL = [deg2rad([10 20 30 40 50])'; 1; R.thDmax; R.thF];
    lab = {'10', '20', '30', '40', '50', '57.30 (1 rad)', sprintf('%.2f (max detected)', rad2deg(R.thDmax)), sprintf('%.2f (frame corner)', rad2deg(R.thF))};
    fE = [a0, R.fits.data.free.equisolid.f, R.fits.frame.free.equisolid.f, BA.equisolid.f];
    Fs1 = R.fits.frame.a0.sine; Fs2 = R.fits.frame.free.sine; Bs = BA.sine;
    mdl = {sprintf('equisolid f = a0 = %.2f', fE(1)), @(r) 2 * asin(r / (2 * fE(1)));
           sprintf('equisolid f = %.2f (fit to polynomial, data range)', fE(2)), @(r) 2 * asin(r / (2 * fE(2)));
           sprintf('equisolid f = %.2f (fit to polynomial, frame range)', fE(3)), @(r) 2 * asin(r / (2 * fE(3)));
           sprintf('equisolid f = %.2f (self-calibrated, part B)', fE(4)), @(r) 2 * asin(r / (2 * fE(4)));
           'equidistant f = a0', @(r) r / a0;
           sprintf('sine k = %.4f, f = a0 (fit, frame range)', Fs1.k), @(r) asin(Fs1.k * r / a0) / Fs1.k;
           sprintf('sine k = %.4f, f = %.2f (fit, frame range)', Fs2.k, Fs2.f), @(r) asin(Fs2.k * r / Fs2.f) / Fs2.k;
           sprintf('sine k = %.4f, f = %.2f (self-calibrated)', Bs.k, Bs.f), @(r) asin(Bs.k * r / Bs.f) / Bs.k;
           sprintf('equisolid + u^5 (fit, data range): f %.2f, c5 %.5f', R.U5.data(1), R.U5.data(2) / R.U5.data(1)), @(r) inv_u5(r, R.U5.data)};
    short = {'eqs a0', 'eqs fitD', 'eqs fitF', 'eqs self', 'eqd a0', 'sin a0', 'sin free', 'sin self', 'eqs+u5'};
    nM = size(mdl, 1);
    rP = th2rho(thL, a);
    E = zeros(numel(thL), nM);
    for jm = 1:nM, E(:, jm) = rad2deg(mdl{jm, 2}(rP) - thL); end
    thIn = deg2rad((0.05:0.05:rad2deg(R.thDmax))'); rIn = th2rho(thIn, a);
    thX = linspace(R.thDmax, R.thF, 200)'; rX = th2rho(thX, a);
    mxIn = zeros(1, nM); mxX = mxIn;
    for jm = 1:nM
        mxIn(jm) = max(abs(rad2deg(mdl{jm, 2}(rIn) - thIn))); mxX(jm) = max(abs(rad2deg(mdl{jm, 2}(rX) - thX)));
    end
    fprintf('\n[A: radial] theta_model(r_poly(theta)) - theta (deg), MATLAB''s centre and stretch for all models\n');
    for jm = 1:nM, fprintf('  %-9s = %s\n', short{jm}, mdl{jm, 1}); end
    fprintf('%-22s %8s', 'theta (deg)', 'r_poly'); fprintf(' %9s', short{:}); fprintf('\n');
    for i = 1:numel(thL)
        fprintf('%-22s %8.2f', lab{i}, rP(i)); fprintf(' %9.4f', E(i, :)); fprintf('\n');
        rows(end + 1, :) = [{ds, lab{i}, rad2deg(thL(i)), rP(i)}, num2cell(E(i, :))]; %#ok<SAGROW>
    end
    fprintf('%-31s', 'max |err| 0..theta_D'); fprintf(' %9.4f', mxIn); fprintf('\n');
    fprintf('%-31s', 'max |err| theta_D..theta_F'); fprintf(' %9.4f', mxX); fprintf('\n');
    rows(end + 1, :) = [{ds, 'max abs 0..theta_D', NaN, NaN}, num2cell(mxIn)];
    rows(end + 1, :) = [{ds, 'max abs theta_D..theta_F', NaN, NaN}, num2cell(mxX)];

    % ---------- (B) pixel by pixel against MATLAB's model, and diagonal FOV
    [UU, VV] = meshgrid(10:20:W, 10:20:H);
    Pg = [UU(:) VV(:); 0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5]; nPg = size(Pg, 1); iC = nPg - 3:nPg;
    [uvML, rhoML, thML] = uv_poly(Pg, q0);
    inD = thML <= R.thDmax; near1 = abs(thML - 1) < deg2rad(0.5);
    [thBe, rayBe] = ray_model(Pg, BA.equisolid, 'equisolid');
    [thBs, rayBs] = ray_model(Pg, BA.sine, 'sine');
    th4 = 2 * asin(rhoML / (2 * fE(4))); th1 = 2 * asin(rhoML / (2 * a0)); th3 = 2 * asin(rhoML / (2 * fE(3))); th2 = 2 * asin(rhoML / (2 * fE(2)));
    th5 = inv_u5(rhoML, R.U5.data);
    VAR = {'polynomial (MATLAB model)', thML, mkray(uvML, rhoML, thML);
           'equisolid self-calibrated (own centre)', thBe, rayBe;
           'sine self-calibrated (own centre)', thBs, rayBs;
           sprintf('equisolid f = %.2f (self-cal. f), MATLAB centre', fE(4)), th4, mkray(uvML, rhoML, th4);
           'equisolid f = a0, MATLAB centre', th1, mkray(uvML, rhoML, th1);
           sprintf('equisolid f = %.2f (fit, frame), MATLAB centre', fE(3)), th3, mkray(uvML, rhoML, th3);
           sprintf('equisolid f = %.2f (fit, data), MATLAB centre', fE(2)), th2, mkray(uvML, rhoML, th2);
           'equisolid + u^5 (fit, data), MATLAB centre', th5, mkray(uvML, rhoML, th5)};
    fprintf('\n[B: per pixel] theta_variant(pixel) - theta_MATLAB(pixel), deg, over %d grid pixels + 4 frame corners; DFOV = angle between corner rays\n', nPg - 4);
    fprintf('%-50s %8s %9s %8s %8s %10s %10s\n', 'variant', 'maxIn', 'mean@1rad', 'TL', 'maxOut', 'DFOV TL-BR', 'DFOV TR-BL');
    for v = 1:size(VAR, 1)
        dd = rad2deg(VAR{v, 2} - thML); ry = VAR{v, 3};
        dTB = acosd(min(1, dot(ry(iC(1), :), ry(iC(4), :)))); dRL = acosd(min(1, dot(ry(iC(2), :), ry(iC(3), :))));
        fprintf('%-50s %8.3f %9.3f %8.3f %8.3f %10.3f %10.3f\n', VAR{v, 1}, max(abs(dd(inD))), mean(dd(near1)), dd(iC(1)), max(abs(dd(~inD))), dTB, dRL);
        pxRows(end + 1, :) = {ds, VAR{v, 1}, max(abs(dd(inD))), mean(dd(near1)), dd(iC(1)), max(abs(dd(~inD))), dTB, dRL}; %#ok<SAGROW>
    end

    % ---------- figure
    f1 = figure('Visible', 'off', 'Position', [0 0 1700 650], 'Color', 'w');
    try, theme(f1, 'light'); catch, end
    tl = tiledlayout(f1, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('Vantrue N4 Pro, %s calibration: angular error of closed-form models against the fitted polynomial', ds), 'FontWeight', 'bold');
    thG = deg2rad((0.25:0.25:66)'); rG = th2rho(thG, a);
    cc = [0.00 0.45 0.74; 0.93 0.62 0.00; 0.85 0.33 0.10; 0.49 0.18 0.56; 0.00 0.00 0.00; 0.85 0.00 0.85; 0.30 0.75 0.93; 0.30 0.65 0.15; 0.00 0.60 0.60];
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    for jm = [1:4 6:nM], plot(ax, rad2deg(thG), rad2deg(mdl{jm, 2}(rG) - thG), 'Color', cc(jm, :), 'LineWidth', 1.5, 'DisplayName', mdl{jm, 1}); end
    yline(ax, 0, 'k-', 'HandleVisibility', 'off');
    xline(ax, rad2deg(1), '-', '1 rad', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');
    xline(ax, rad2deg(R.thDmax), '-.', 'max detected corner', 'Color', [0.8 0 0], 'HandleVisibility', 'off');
    xline(ax, rad2deg(R.thF), ':', 'frame corner', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');
    xlim(ax, [0 66]); ylim(ax, [-1.2 1.2]);
    xlabel(ax, '\theta off-axis (deg)'); ylabel(ax, '\theta_{model}(r_{poly}) - \theta  (deg)');
    legend(ax, 'Location', 'southwest', 'FontSize', 8); title(ax, sprintf('Radial, MATLAB centre (equidistant f = a_0 off-scale: %.2f deg at 1 rad)', E(6, 5)));
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    scatter(ax, rad2deg(thML), rad2deg(thBe - thML), 3, [0.30 0.65 0.15], 'filled', 'DisplayName', sprintf('equisolid self-calibrated, f = %.2f (own centre)', BA.equisolid.f));
    scatter(ax, rad2deg(thML), rad2deg(thBs - thML), 3, [0.85 0 0.85], 'filled', 'DisplayName', sprintf('sine self-calibrated, k = %.4f, f = %.2f (own centre)', BA.sine.k, BA.sine.f));
    plot(ax, rad2deg(thG), rad2deg(mdl{1, 2}(rG) - thG), 'k-', 'LineWidth', 1.4, 'DisplayName', 'equisolid f = a_0 (radial, MATLAB centre)');
    plot(ax, rad2deg(thG), rad2deg(mdl{4, 2}(rG) - thG), 'k--', 'LineWidth', 1.4, 'DisplayName', 'equisolid f = self-cal. f (radial, MATLAB centre)');
    yline(ax, 0, 'k-', 'HandleVisibility', 'off');
    xline(ax, rad2deg(1), '-', '1 rad', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');
    xline(ax, rad2deg(R.thDmax), '-.', 'max detected corner', 'Color', [0.8 0 0], 'HandleVisibility', 'off');
    xlim(ax, [0 66]); ylim(ax, [-1.2 1.2]);
    xlabel(ax, '\theta_{MATLAB}(pixel) (deg)'); ylabel(ax, '\theta_{model}(pixel) - \theta_{MATLAB}(pixel)  (deg)');
    legend(ax, 'Location', 'southwest', 'FontSize', 8); title(ax, 'Per pixel: self-calibrated pure models (own centre, stretch, poses)');
    figPath = fullfile(outDir, sprintf('fig_angle_error_%s.png', tg{1}));
    exportgraphics(f1, figPath, 'Resolution', 150); close(f1);
    fprintf('figure: %s\n', figPath);
end
writetable(cell2table(rows, 'VariableNames', [{'dataset', 'theta_label', 'theta_deg', 'r_poly_px'}, strcat('err_', matlab.lang.makeValidName(short), '_deg')]), fullfile(outDir, 'angle_error.csv'));
writetable(cell2table(baRows, 'VariableNames', {'dataset', 'model', 'rms_px', 'mean_err_px', 'iterations', 'f_px', 'se_f_formal', 'se_f_clustered', ...
    'k', 'se_k_formal', 'se_k_clustered', 'cx', 'cy', 'S11', 'S12'}), fullfile(outDir, 'ba_fits.csv'));
writetable(cell2table(pxRows, 'VariableNames', {'dataset', 'variant', 'max_abs_dtheta_in_data_deg', 'mean_dtheta_near_1rad_deg', 'dtheta_TL_corner_deg', ...
    'max_abs_dtheta_beyond_data_deg', 'dfov_TL_BR_deg', 'dfov_TR_BL_deg'}), fullfile(outDir, 'pixel_angle_error.csv'));
fprintf('\nwrote angle_error.csv, ba_fits.csv, pixel_angle_error.csv; %.0f s\n', toc(t00));

%% ======================= local functions =======================
function th = rho2th(rho, a)
th = atan2(rho, a(1) + a(2) * rho .^ 2 + a(3) * rho .^ 3 + a(4) * rho .^ 4);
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

function [uv, rho, th] = uv_poly(P, q)
Sm = [q(7) q(8); q(9) 1]; uv = (Sm \ (P - q(5:6))')'; rho = vecnorm(uv, 2, 2); th = rho2th(rho, q(1:4));
end

function ray = mkray(uv, rho, th)
ray = [sin(th) .* uv(:, 1) ./ rho, sin(th) .* uv(:, 2) ./ rho, cos(th)];
end

function [th, ray] = ray_model(P, B, m)
nm = numel(B.p) - 4; c = B.p(nm + 1:nm + 2); Sm = [B.p(nm + 3) B.p(nm + 4); B.S21 1];
uv = (Sm \ (P - c)')'; rho = vecnorm(uv, 2, 2);
switch m
    case 'equisolid', th = 2 * asin(min(1, rho / (2 * B.f)));
    case 'sine', th = asin(min(1, B.k * rho / B.f)) / B.k;
end
ray = mkray(uv, rho, th);
end

function R = rotm_exp(w)
th = norm(w);
if th == 0, R = eye(3); return; end
k = w / th; K = [0 -k(3) k(2); k(3) 0 -k(1); -k(2) k(1) 0];
R = eye(3) + sin(th) * K + (1 - cos(th)) * K * K;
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

function px = proj_model(m, p, S21, R, t, Xw)
% p = [model params, cx, cy, S11, S12]; equisolid: [f]; sine: [f, s = k^2]
nm = numel(p) - 4; c = p(nm + 1:nm + 2); Sm = [p(nm + 3) p(nm + 4); S21 1];
Xc = Xw * R' + t(:)'; rxy = hypot(Xc(:, 1), Xc(:, 2)); th = atan2(rxy, Xc(:, 3));
switch m
    case 'equisolid', rho = 2 * p(1) * sin(th / 2);
    case 'sine'
        s = p(2); k = sqrt(abs(s));
        if s > 1e-14, rho = p(1) * sin(k * th) / k; elseif s < -1e-14, rho = p(1) * sinh(k * th) / k; else, rho = p(1) * th; end
end
sc = rho ./ rxy; sc(rxy == 0) = 0;
px = [sc .* Xc(:, 1), sc .* Xc(:, 2)] * Sm' + c;
end

function r = pres(m, p, S21, R, t, wp3, ipi)
r = reshape(proj_model(m, p, S21, R, t, wp3) - ipi, [], 1);
end

function r = ba_res(m, p, S21, R, t, wp3, ip)
nI = size(ip, 3); nP = size(wp3, 1); r = zeros(2 * nP * nI, 1);
for i = 1:nI, r((i - 1) * 2 * nP + (1:2 * nP)) = pres(m, p, S21, R(:, :, i), t(i, :), wp3, ip(:, :, i)); end
end

function J = ba_jac(m, p, S21, R, t, wp3, ip)
nI = size(ip, 3); nP = size(wp3, 1); np = numel(p); N = 2 * nP * nI;
rowsOf = @(i) (i - 1) * 2 * nP + (1:2 * nP)';
if strcmp(m, 'sine'), hp = [1e-3 1e-7 1e-3 1e-3 1e-7 1e-7]; else, hp = [1e-3 1e-3 1e-3 1e-7 1e-7]; end
Jp = zeros(N, np);
for k = 1:np
    dp = zeros(1, np); dp(k) = hp(k);
    for i = 1:nI
        Jp(rowsOf(i), k) = (pres(m, p + dp, S21, R(:, :, i), t(i, :), wp3, ip(:, :, i)) - pres(m, p - dp, S21, R(:, :, i), t(i, :), wp3, ip(:, :, i))) / (2 * hp(k));
    end
end
nz = 2 * nP * 6 * nI; Ii = zeros(nz, 1); Jj = Ii; Vv = Ii; ptr = 0;
for i = 1:nI
    for k = 1:6
        if k <= 3
            w = zeros(3, 1); w(k) = 1e-6; h = 1e-6;
            Rp = rotm_exp(w) * R(:, :, i); Rm = rotm_exp(-w) * R(:, :, i); tp = t(i, :); tm = tp;
        else
            d = zeros(1, 3); d(k - 3) = 1e-4; h = 1e-4;
            Rp = R(:, :, i); Rm = Rp; tp = t(i, :) + d; tm = t(i, :) - d;
        end
        col = (pres(m, p, S21, Rp, tp, wp3, ip(:, :, i)) - pres(m, p, S21, Rm, tm, wp3, ip(:, :, i))) / (2 * h);
        idx = ptr + (1:2 * nP); Ii(idx) = rowsOf(i); Jj(idx) = (i - 1) * 6 + k; Vv(idx) = col; ptr = ptr + 2 * nP;
    end
end
J = [sparse(Jp), sparse(Ii, Jj, Vv, N, 6 * nI)];
end

function [p2, R2, t2] = ba_update(p, R, t, dx, np, nI)
p2 = p + dx(1:np)'; R2 = R; t2 = t;
for i = 1:nI
    e = dx(np + (i - 1) * 6 + (1:6));
    R2(:, :, i) = rotm_exp(e(1:3)) * R(:, :, i); t2(i, :) = t(i, :) + e(4:6)';
end
end

function B = ba_fit(m, p0, S21, Rpre, T, wp3, ip, nIt)
% Levenberg-Marquardt bundle adjustment; poses updated on the manifold (left rotation increments)
nI = size(ip, 3); nP = size(wp3, 1); np = numel(p0);
p = p0(:)'; R = Rpre; t = T; lam = 1e-4; rel = NaN; it = 0;
r = ba_res(m, p, S21, R, t, wp3, ip); ssr = r' * r;
for it = 1:nIt
    Jm = ba_jac(m, p, S21, R, t, wp3, ip);
    A = Jm' * Jm; g = Jm' * r; nA = size(A, 1);
    Dg = spdiags(full(diag(A)), 0, nA, nA);
    acc = false;
    for tries = 1:12
        dx = -((A + lam * Dg) \ g);
        [p2, R2, t2] = ba_update(p, R, t, dx, np, nI);
        r2 = ba_res(m, p2, S21, R2, t2, wp3, ip); ssr2 = r2' * r2;
        if ssr2 <= ssr, acc = true; break; end
        lam = lam * 10;
    end
    if ~acc, break; end
    rel = (ssr - ssr2) / ssr;
    p = p2; R = R2; t = t2; r = r2; ssr = ssr2; lam = max(lam / 10, 1e-10);
    if rel < 1e-13, break; end
end
Jm = ba_jac(m, p, S21, R, t, wp3, ip);
N = numel(r); NP = size(Jm, 2);
A = full(Jm' * Jm); d = sqrt(diag(A)); As = A ./ (d * d'); As = (As + As') / 2; Ai = inv(As);
sig2 = ssr / (N - NP);
CovF = sig2 * Ai ./ (d * d');
cl = repelem((1:nI)', 2 * nP);
Sg = full(Jm' * sparse((1:N)', cl, r, N, nI));
cCR1 = nI / (nI - 1) * (N - 1) / (N - NP);
CovR = cCR1 * (Ai * ((Sg * Sg') ./ (d * d')) * Ai) ./ (d * d');
nm = np - 4;
e2 = reshape(r, 2 * nP, nI); errs = hypot(e2(1:nP, :), e2(nP + 1:end, :));
B = struct('p', p, 'R', R, 't', t, 'it', it, 'rel', rel, 'rms', sqrt(ssr / (N / 2)), 'meanErr', mean(errs(:)), 'f', p(1), ...
    'seF', [sqrt(CovF(1, 1)), sqrt(CovR(1, 1))], 'c', p(nm + 1:nm + 2), 'S', p(nm + 3:nm + 4), 'S21', S21, 'k', NaN, 'seK', [NaN NaN]);
if strcmp(m, 'sine')
    B.k = sqrt(p(2)); B.seK = [sqrt(CovF(2, 2)), sqrt(CovR(2, 2))] / (2 * B.k);
end
end
