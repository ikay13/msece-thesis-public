%% review_holdout.m  -- adversarial review, independent checks (reads project files, writes nothing there)
% (1) Basis check: synthetic corners from an exact equisolid lens (f = a0, MATLAB centre/stretch/poses),
%     refit with the Scaramuzza 4-coefficient form -> d(theta_D) and J(theta_D) bias of the basis itself.
% (2) Hold-out beyond a threshold: bundle-adjust Scaramuzza, pure equisolid and equisolid+u^5 on corners with
%     MATLAB-pose theta < thr only (all images, all poses free), then predict the held-out outer corners.
%     Shows whether the >1 rad conclusion is carried by the outer corners or by extrapolation from inside.
% (3) Sensitivity of the polynomial's d(theta_D), J(theta_D) and TL-corner angle to dropping the outer data.
curveMat = fullfile(fileparts(mfilename('fullpath')), '..', 'curve', 'curve_results.mat');
L = load(curveMat, 'Rall');
t00 = tic;
for tg = {'96', '68'}
    R = L.Rall.(['c' tg{1}]);
    q0 = R.q0; S21 = q0(9); a = q0(1:4); a0 = a(1);
    Rp = R.Rpre; T = R.TV; wp3 = R.wp3; ip = R.ip; nI = size(ip, 3); nP = size(ip, 1);
    thC = zeros(nP, nI);
    for i = 1:nI, Xc = wp3 * Rp(:, :, i)' + T(i, :); thC(:, i) = atan2(hypot(Xc(:, 1), Xc(:, 2)), Xc(:, 3)); end
    thD = R.thDmax;
    fprintf('\n================ %s-image | a0 %.3f | theta_D %.4f rad (%.2f deg) | corners > 1 rad: %d, > 0.9 rad: %d\n', ...
        tg{1}, a0, thD, rad2deg(thD), nnz(thC > 1), nnz(thC > 0.9));
    pfS = @(p, Ri, ti) proj_scara([p S21], Ri, ti, wp3);
    pfE = @(p, Ri, ti) proj_eq(p, S21, Ri, ti, wp3, 0);
    pf5 = @(p, Ri, ti) proj_eq(p, S21, Ri, ti, wp3, 1);
    hS = [1e-3 1e-9 1e-12 1e-15 1e-3 1e-3 1e-7 1e-7]; hE = [1e-3 1e-3 1e-3 1e-7 1e-7]; h5 = [1e-3 1e-7 1e-3 1e-3 1e-7 1e-7];
    pS0 = q0(1:8); pE0 = [2099 q0(5:8)]; p50 = [2053 0.0073 q0(5:8)];
    Wall = true(nP, nI);
    % ---------------- (0) reference: own LM reproduces MATLAB
    [pS, ~, ~, oS] = lm_ba(pfS, pS0, hS, Rp, T, ip, Wall, 40);
    fprintf('[0] own LM Scaramuzza, all corners: RMS %.4f px, %d it; a0 %.3f (MATLAB %.3f); d(thD) %.3f px; J(thD)-1 %.3f %%\n', ...
        oS.rms, oS.it, pS(1), a0, dval(pS(1:4), thD), 100 * (Jval(pS(1:4), thD) - 1));
    if strcmp(tg{1}, '96')
        % ---------------- (1) basis check with synthetic equisolid / equisolid+u^5 data
        for sy = 1:2
            ipS = zeros(size(ip));
            for i = 1:nI
                if sy == 1, ipS(:, :, i) = proj_eq([a0 q0(5:8)], S21, Rp(:, :, i), T(i, :), wp3, 0);
                else, ipS(:, :, i) = proj_eq([2053.34 0.00731 q0(5:8)], S21, Rp(:, :, i), T(i, :), wp3, 1); end
            end
            [pSy, ~, ~, oSy] = lm_ba(pfS, pS0, hS, Rp, T, ipS, Wall, 60);
            if sy == 1
                Jtrue = [1 1 1 1]; lab = 'exact equisolid f = a0';
            else
                th4 = [deg2rad([20 40]) 1 thD]; u = 2 * sin(th4 / 2); Jtrue = (1 + 0.00731 * u .^ 4) .* (1 + 5 * 0.00731 * u .^ 4); lab = 'equisolid + d5 u^5, f 2053.34, d5 0.00731';
            end
            Jf = arrayfun(@(t) Jval(pSy(1:4), t), [deg2rad([20 40]) 1 thD]);
            fprintf('[1] synthetic %-42s -> Scaramuzza refit RMS %.4f px (%d it), a0 %.3f; J-1 (%%) at 20/40/57.3/%.2f deg: fitted %s | true %s\n', ...
                lab, oSy.rms, oSy.it, pSy(1), rad2deg(thD), sprintf('%7.3f', 100 * (Jf - 1)), sprintf('%7.3f', 100 * (Jtrue - 1)));
            if sy == 1
                fprintf('    d(thD) of the fitted polynomial vs equisolid f = fitted a0: %.3f px (true 0); max |theta_fit - theta_true| over 0..thD: %.4f deg\n', ...
                    dval(pSy(1:4), thD), maxdth(pSy(1:4), @(t) 2 * a0 * sin(t / 2), thD));
            end
        end
    end
    % ---------------- (2)/(3) hold-out of outer corners
    fprintf('[2] hold-out: train on corners with MATLAB-pose theta < thr (all poses re-fitted), predict the held-out corners\n');
    fprintf('    %-6s %-12s %9s %9s %9s | %-34s | %s\n', 'thr', 'model', 'trainRMS', 'f/a0', 'd5', 'held-out: n, RMS2D, mean radial obs-model, max', 'poly only: d(thD) px, J(thD)-1 %, TL-corner theta deg');
    for thr = [Inf 1.0 0.9]
        Wt = thC < thr; H = thC > 1.0;  % evaluate always on the > 1 rad corners (and > thr when thr < 1)
        if isinf(thr), H = thC > 1.0; end
        Hx = thC >= min(thr, 1.0);
        for m = 1:3
            switch m
                case 1, [p, Rr, Tt, o] = lm_ba(pfS, pS0, hS, Rp, T, ip, Wt, 40); nm = 'Scaramuzza'; c = p(5:6); fs = p(1); d5 = NaN; pf = pfS;
                case 2, [p, Rr, Tt, o] = lm_ba(pfE, pE0, hE, Rp, T, ip, Wt, 40); nm = 'equisolid'; c = p(2:3); fs = p(1); d5 = NaN; pf = pfE;
                case 3, [p, Rr, Tt, o] = lm_ba(pf5, p50, h5, Rp, T, ip, Wt, 40); nm = 'eqs+u^5'; c = p(3:4); fs = p(1); d5 = p(2); pf = pf5;
            end
            [e2, er] = pred_err(pf, p, Rr, Tt, ip, c);
            s1 = sprintf('>1rad n=%2d %6.3f %+7.3f %6.3f', nnz(H), sqrt(mean(e2(H) .^ 2)), mean(er(H)), max(e2(H)));
            if thr < 1, s1 = [s1 sprintf(' | >=%.1f n=%3d %6.3f %+7.3f', thr, nnz(Hx), sqrt(mean(e2(Hx) .^ 2)), mean(er(Hx)))]; end %#ok<AGROW>
            s2 = '';
            if m == 1
                [~, thTL] = pix_theta(p, S21, [0.5 0.5]);
                s2 = sprintf('%7.3f %7.3f %8.3f', dval(p(1:4), thD), 100 * (Jval(p(1:4), thD) - 1), rad2deg(thTL));
            end
            fprintf('    %-6s %-12s %9.4f %9.5f %9.5f | %s | %s\n', num2str(thr), nm, o.rms, fs / a0, d5, s1, s2);
        end
    end
    fprintf('[t = %.0f s]\n', toc(t00));
end

%% ---------------- local functions
function p = proj_scara(q, Rpre, t, Xw)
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

function px = proj_eq(p, S21, R, t, Xw, withU5)
% withU5 = 0: p = [f cx cy S11 S12], r = 2 f sin(th/2); withU5 = 1: p = [f d5 cx cy S11 S12], r = f (u + d5 u^5)
Xc = Xw * R' + t(:)'; rxy = hypot(Xc(:, 1), Xc(:, 2)); th = atan2(rxy, Xc(:, 3)); u = 2 * sin(th / 2);
if withU5, rho = p(1) * (u + p(2) * u .^ 5); q = p(3:6); else, rho = p(1) * u; q = p(2:5); end
Sm = [q(3) q(4); S21 1];
sc = rho ./ rxy; sc(rxy == 0) = 0;
px = [sc .* Xc(:, 1), sc .* Xc(:, 2)] * Sm' + q(1:2);
end

function R = rotm_exp(w)
th = norm(w);
if th == 0, R = eye(3); return; end
k = w / th; K = [0 -k(3) k(2); k(3) 0 -k(1); -k(2) k(1) 0];
R = eye(3) + sin(th) * K + (1 - cos(th)) * K * K;
end

function r = allres(pf, p, Rr, Tt, ip)
nI = size(ip, 3); nP = size(ip, 1); r = zeros(2 * nP * nI, 1);
for i = 1:nI, r((i - 1) * 2 * nP + (1:2 * nP)) = reshape(pf(p, Rr(:, :, i), Tt(i, :)) - ip(:, :, i), [], 1); end
end

function J = jac(pf, p, hp, Rr, Tt, ip)
nI = size(ip, 3); nP = size(ip, 1); np = numel(p); N = 2 * nP * nI;
Jp = zeros(N, np);
for k = 1:np
    dp = zeros(1, np); dp(k) = hp(k);
    Jp(:, k) = (allres(pf, p + dp, Rr, Tt, ip) - allres(pf, p - dp, Rr, Tt, ip)) / (2 * hp(k));
end
nz = 2 * nP * 6 * nI; Ii = zeros(nz, 1); Jj = Ii; Vv = Ii; ptr = 0;
for i = 1:nI
    rows = (i - 1) * 2 * nP + (1:2 * nP)';
    for k = 1:6
        if k <= 3
            w = zeros(3, 1); w(k) = 1e-6; h = 1e-6;
            Rpl = rotm_exp(w) * Rr(:, :, i); Rmi = rotm_exp(-w) * Rr(:, :, i); tp = Tt(i, :); tm = tp;
        else
            d = zeros(1, 3); d(k - 3) = 1e-4; h = 1e-4;
            Rpl = Rr(:, :, i); Rmi = Rpl; tp = Tt(i, :) + d; tm = Tt(i, :) - d;
        end
        col = reshape(pf(p, Rpl, tp) - pf(p, Rmi, tm), [], 1) / (2 * h);
        idx = ptr + (1:2 * nP); Ii(idx) = rows; Jj(idx) = (i - 1) * 6 + k; Vv(idx) = col; ptr = ptr + 2 * nP;
    end
end
J = [sparse(Jp), sparse(Ii, Jj, Vv, N, 6 * nI)];
end

function [p, Rr, Tt, o] = lm_ba(pf, p0, hp, R0, T0, ip, W, nIt)
nI = size(ip, 3); nP = size(ip, 1); np = numel(p0);
wv = reshape([W; W], [], 1); N = numel(wv); Dm = spdiags(double(wv), 0, N, N);
p = p0(:)'; Rr = R0; Tt = T0; lam = 1e-3; it = 0; rel = NaN;
r = allres(pf, p, Rr, Tt, ip) .* wv; ssr = r' * r;
for it = 1:nIt
    J = Dm * jac(pf, p, hp, Rr, Tt, ip);
    A = full(J' * J); g = J' * r; d = sqrt(diag(A)); d(d == 0) = 1; As = A ./ (d * d'); As = (As + As') / 2;
    acc = false;
    for tries = 1:15
        dx = -((As + lam * eye(size(As))) \ (g ./ d)) ./ d;
        p2 = p + dx(1:np)'; R2 = Rr; T2 = Tt;
        for i = 1:nI
            e = dx(np + (i - 1) * 6 + (1:6)); R2(:, :, i) = rotm_exp(e(1:3)) * Rr(:, :, i); T2(i, :) = Tt(i, :) + e(4:6)';
        end
        r2 = allres(pf, p2, R2, T2, ip) .* wv; ssr2 = r2' * r2;
        if ssr2 <= ssr, acc = true; break; end
        lam = lam * 10;
    end
    if ~acc, break; end
    rel = (ssr - ssr2) / ssr; p = p2; Rr = R2; Tt = T2; r = r2; ssr = ssr2; lam = max(lam / 10, 1e-12);
    if rel < 1e-12, break; end
end
o.rms = sqrt(ssr / (nnz(W))); o.it = it; o.rel = rel;
end

function [e2, er] = pred_err(pf, p, Rr, Tt, ip, c)
nI = size(ip, 3); nP = size(ip, 1); e2 = zeros(nP, nI); er = e2;
for i = 1:nI
    e = pf(p, Rr(:, :, i), Tt(i, :)) - ip(:, :, i);
    v = ip(:, :, i) - c; dr = v ./ vecnorm(v, 2, 2);
    e2(:, i) = vecnorm(e, 2, 2); er(:, i) = -sum(e .* dr, 2);   % observed minus model, radial (px)
end
end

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

function v = dval(a, th)
v = th2rho(th, a) - 2 * a(1) * sin(th / 2);
end

function v = Jval(a, th)
r = th2rho(th, a);
P = a(1) + a(2) * r .^ 2 + a(3) * r .^ 3 + a(4) * r .^ 4;
dP = 2 * a(2) * r + 3 * a(3) * r .^ 2 + 4 * a(4) * r .^ 3;
v = r .* ((r .^ 2 + P .^ 2) ./ (P - r .* dP)) ./ (a(1) ^ 2 * sin(th));
end

function m = maxdth(a, rfun, thD)
th = linspace(1e-3, thD, 2000)'; m = max(abs(rad2deg(rho2th(rfun(th), a) - th)));
end

function [rho, th] = pix_theta(p, S21, px)
Sm = [p(7) p(8); S21 1]; uv = (Sm \ (px - p(5:6))')'; rho = vecnorm(uv, 2, 2); th = rho2th(rho, p(1:4));
end
