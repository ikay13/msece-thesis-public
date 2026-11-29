%% optics_checks.m  (verify-optics: adversarial review, optics / physical plausibility)
% Read-only on all inputs. Checks:
%  A. calibration basics: a0, centre offset, stretch, a0 standard error
%  B. focal length in mm for plausible 4K sensors (IMX678 1/1.8" 2.0 um; IMX415 1/2.8" 1.45 um)
%  C. is an advertised 155 deg (diagonal) consistent with this 3840x2160 frame?
%  D. equal-area (equisolid) property: pixel area per steradian vs field angle, f-free
%  E. independent re-fit of sine-family k and equisolid f on the polynomial curve
here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..', '..', '..');
files = {'96-image', fullfile(root, 'data', 'calibration_96.mat');
         '68-image', fullfile(root, 'data', 'calibration_68.mat')};
W = 3840; H = 2160; pcen = [(W + 1) / 2, (H + 1) / 2];
corners = [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5];   % TL TR BL BR
d2r = pi / 180;
halfDiagC = hypot(W / 2, H / 2);   % 2202.9 px, centred frame

for ic = 1:2
    S = load(files{ic, 2});
    intr = S.cameraParams.Intrinsics;
    c = intr.DistortionCenter; a = intr.MappingCoefficients; Sm = intr.StretchMatrix; a0 = a(1);
    P  = @(r) a(1) + a(2) * r.^2 + a(3) * r.^3 + a(4) * r.^4;
    dP = @(r) 2 * a(2) * r + 3 * a(3) * r.^2 + 4 * a(4) * r.^3;
    th = @(r) atan2(r, P(r));
    dth = @(r) (P(r) - r .* dP(r)) ./ (r.^2 + P(r).^2);
    fprintf('\n================ %s calibration ================\n', files{ic, 1});
    % ---------- A. basics
    fprintf('[A] a0 = %.4f px; a2..a4 = %.4e %.4e %.4e\n', a0, a(2:4));
    fprintf('    centre (%.2f, %.2f); offset from frame centre (%.2f, %.2f) px = (%.1f, %.1f) um at 2.0 um\n', ...
        c, c - pcen, 2 * (c - pcen));
    fprintf('    stretch [%.6f %.6f; %.6f %.6f]\n', Sm');
    try
        ie = S.estimationErrors.IntrinsicsErrors;
        fprintf('    SE(a0) = %.4f px; SE(centre) = (%.3f, %.3f) px\n', abs(ie.MappingCoefficientsError(1)), abs(ie.DistortionCenterError));
    catch
        fprintf('    (no estimationErrors in this file)\n');
    end
    % monotonic range of the polynomial
    rr = (0:0.25:9000)';
    dd = dth(rr); iBad = find(dd <= 0 | P(rr) < -1e9, 1);
    if isempty(iBad), rMono = rr(end); else, rMono = rr(iBad - 1); end
    fprintf('    theta(rho) increases monotonically up to rho = %.1f px (theta = %.2f deg there)\n', rMono, th(rMono) / d2r);
    rhoOf = @(t) fzero(@(r) th(r) - t, [0 rMono]);
    % corners
    uvC = (Sm \ (corners - c)')'; rhoC = vecnorm(uvC, 2, 2); thC = th(rhoC) / d2r;
    ray = @(uv) [uv, P(vecnorm(uv, 2, 2))] ./ vecnorm([uv, P(vecnorm(uv, 2, 2))], 2, 2);
    Rc = ray(uvC);
    fprintf('    frame corners rho = %.1f %.1f %.1f %.1f px; theta TL/TR/BL/BR = %.2f %.2f %.2f %.2f deg\n', rhoC, thC);
    fprintf('    DFOV (chord) TL-BR %.2f, TR-BL %.2f deg\n', acosd(dot(Rc(1, :), Rc(4, :))), acosd(dot(Rc(2, :), Rc(3, :))));
    if ic == 1
        ip = S.imagePoints; px = reshape(permute(ip, [1 3 2]), [], 2); px = px(all(isfinite(px), 2), :);
        rhoD = vecnorm((Sm \ (px - c)')', 2, 2); rhoDataMax = max(rhoD);
        fprintf('    detected corners: rho_data_max = %.1f px, theta = %.3f deg\n', rhoDataMax, th(rhoDataMax) / d2r);
    else
        rhoDataMax = NaN;
    end
    rhoFrameMax = max(rhoC);

    % ---------- E. independent fits on the polynomial curve (uniform rho)
    rangesE = {'frame', rhoFrameMax; 'data', rhoDataMax};
    kFrame = NaN;
    for j = 1:2
        rm = rangesE{j, 2}; if isnan(rm), continue; end
        rs = linspace(0, rm, 4001)'; ts = th(rs);
        sineR = @(k, f, t) (f / k) * sin(k * t);
        [kA, cA] = fminbnd(@(k) sum((sineR(k, a0, ts) - rs).^2), 0.01, 1, optimset('TolX', 1e-8));
        u = 2 * sin(ts / 2); fE = (u' * rs) / (u' * u); rmsE = sqrt(mean((fE * u - rs).^2));
        rmsE0 = sqrt(mean((a0 * u - rs).^2));
        x = fminsearch(@(x) sum((sineR(x(1), x(2), ts) - rs).^2), [0.47 a0], optimset('TolX', 1e-9, 'TolFun', 1e-9, 'MaxFunEvals', 1e4));
        fprintf('[E] %s range (0-%.1f px, 0-%.2f deg): sine k(f=a0) = %.4f RMS %.2f px | sine free k = %.4f f = %.2f RMS %.2f | equisolid f=a0 RMS %.2f, f free %.2f RMS %.2f\n', ...
            rangesE{j, 1}, rm, th(rm) / d2r, kA, sqrt(cA / numel(rs)), x(1), x(2), ...
            sqrt(mean((sineR(x(1), x(2), ts) - rs).^2)), rmsE0, fE, rmsE);
        if j == 1, kFrame = kA; fEqsFree = fE; end
    end

    % ---------- D. equal-area test (f-free: normalised by the polynomial's own paraxial a0)
    fprintf('[D] equal-area index J = (r dr/dtheta)/(a0^2 sin theta): equisolid = 1 exactly; radial/tangential scale ratio M\n');
    fprintf('    %7s %8s | %7s %7s %7s %7s %7s | %7s %7s %7s | %8s %8s\n', 'theta', 'rho', 'J_poly', 'J_eqd', 'J_ster', 'J_orth', ...
        sprintf('J_k%.2f', kFrame), 'M_poly', 'M_eqs', 'M_eqd', 'dr_eqs', 'dth_eqs');
    tList = [10 20 30 40 50 rad2deg(1) 59.466 62.46 65.40];
    for t = tList
        T = t * d2r; r = rhoOf(T);
        Jp = r * (r^2 + P(r)^2) / ((P(r) - r * dP(r)) * a0^2 * sin(T));
        Js = sin(2 * kFrame * T) / (2 * kFrame * sin(T));
        Mp = sin(T) / (r * dth(r));
        drE = r - 2 * a0 * sin(T / 2);                 % px: lens radius minus equisolid(f=a0)
        dthE = (T - 2 * asin(min(1, r / (2 * a0)))) / d2r;   % deg: angle error if pure equisolid used at this pixel
        fprintf('    %7.2f %8.1f | %7.4f %7.4f %7.4f %7.4f %7.4f | %7.4f %7.4f %7.4f | %+8.2f %+8.4f\n', t, r, Jp, T / sin(T), ...
            1 / cos(T / 2)^4, cos(T), Js, Mp, cos(T / 2)^2, sin(T) / T, drE, dthE);
    end

    % ---------- B. focal length in mm
    if ic == 1
        fprintf('[B] focal length in mm (f_mm = f_px * pitch; assumes 3840x2160 is read 1:1, no scaling/crop)\n');
        cand = {'a0 (paraxial) 96', a0; 'equisolid f-free on curve (frame, this script)', fEqsFree; ...
                'refit BA equisolid (reported)', 2099.851; 'refit BA sine (reported)', 2044.969; ...
                'refit BA equidistant (reported)', 1854.574; 'empirical BA equisolid (reported)', 2101.97};
        for j = 1:size(cand, 1)
            fprintf('    %-48s %9.2f px -> %.3f mm @2.0um (IMX678 1/1.8") | %.3f mm @1.45um (IMX415 1/2.8")\n', ...
                cand{j, 1}, cand{j, 2}, cand{j, 2} * 2.0e-3, cand{j, 2} * 1.45e-3);
        end
        fprintf('    recording window 3840x2160: %.2f x %.2f mm, diag %.2f mm @2.0um | %.2f x %.2f mm, diag %.2f mm @1.45um\n', ...
            W * 2e-3, H * 2e-3, 2 * halfDiagC * 2e-3, W * 1.45e-3, H * 1.45e-3, 2 * halfDiagC * 1.45e-3);
        fprintf('    rectilinear lens of f = a0 on this frame would give DFOV %.1f deg (HFOV %.1f)\n', ...
            2 * atand(halfDiagC / a0), 2 * atand(W / 2 / a0));
    end

    % ---------- C. advertised 155 deg diagonal
    T = 77.5 * d2r;
    fprintf('[C] 155 deg diagonal => 77.5 deg half-angle. Radius needed (px) vs centred half-diagonal %.1f px (and frame half-width 1920):\n', halfDiagC);
    mods = {'equisolid f=a0', 2 * a0 * sin(T / 2), 2 * sin(T / 2); ...
            'equidistant f=a0', a0 * T, T; ...
            sprintf('sine k=%.4f f=a0 (E fit)', kFrame), (a0 / kFrame) * sin(kFrame * T), sin(kFrame * T) / kFrame; ...
            'sine k=0.4481 f=2044.97 (refit BA)', (2044.969 / 0.4481) * sin(0.4481 * T), sin(0.4481 * T) / 0.4481};
    for j = 1:size(mods, 1)
        r = mods{j, 2};
        fprintf('    %-36s r = %7.1f px = %.2fx half-diag; image diag needed %.2f mm @2.0um; f needed for 155 on this frame %.1f px (%.3f mm) = %.1f%% of a0\n', ...
            mods{j, 1}, r, r / halfDiagC, 2 * r * 2e-3, halfDiagC / mods{j, 3}, halfDiagC / mods{j, 3} * 2e-3, 100 * halfDiagC / mods{j, 3} / a0);
    end
    if th(rMono) > T
        rp = rhoOf(T);
        fprintf('    polynomial (extrapolated far beyond data) r(77.5) = %.1f px = %.2fx half-diag\n', rp, rp / halfDiagC);
    else
        fprintf('    polynomial never reaches 77.5 deg in its monotonic range (max %.2f deg)\n', th(rMono) / d2r);
    end
    if th(rMono) >= pi / 2 - 1e-9
        fprintf('    polynomial theta = 90 deg at rho = %.1f px (equisolid f=a0: %.1f px); 180-deg image circle diameter %.2f mm @2.0um\n', ...
            rhoOf(pi / 2 - 1e-9), 2 * a0 * sin(pi / 4), 2 * rhoOf(pi / 2 - 1e-9) * 2e-3);
    else
        fprintf('    equisolid f=a0: theta = 90 deg at %.1f px (180-deg image circle diameter %.2f mm @2.0um)\n', 2 * a0 * sin(pi / 4), 4 * a0 * sin(pi / 4) * 2e-3);
    end
    fprintf('    if 155 were HFOV: equisolid f=a0 needs half-width %.1f px vs 1920 (frame %.0f px wide)\n', 2 * a0 * sin(T / 2), 4 * a0 * sin(T / 2));

    % ---------- figure (96 only)
    if ic == 1
        f = figure('Visible', 'off', 'Position', [0 0 1500 600], 'Color', 'w');
        try, theme(f, 'light'); catch, end
        tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
        tt = linspace(0.5, 66, 300) * d2r; Jpp = zeros(size(tt));
        for q = 1:numel(tt), r = rhoOf(tt(q)); Jpp(q) = r * (r^2 + P(r)^2) / ((P(r) - r * dP(r)) * a0^2 * sin(tt(q))); end
        inData = tt <= th(rhoDataMax);
        plot(ax, tt(inData) / d2r, Jpp(inData), 'k-', 'LineWidth', 2.2);
        plot(ax, tt(~inData) / d2r, Jpp(~inData), 'k--', 'LineWidth', 2.2);
        plot(ax, tt / d2r, ones(size(tt)), '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.5);
        plot(ax, tt / d2r, tt ./ sin(tt), '-', 'Color', [0 0.45 0.74], 'LineWidth', 1.5);
        plot(ax, tt / d2r, sin(2 * kFrame * tt) ./ (2 * kFrame * sin(tt)), ':', 'Color', [0.47 0.67 0.19], 'LineWidth', 1.8);
        plot(ax, tt / d2r, cos(tt), '-', 'Color', [0.49 0.18 0.56], 'LineWidth', 1.2);
        xline(ax, rad2deg(1), ':', '1 rad'); xline(ax, th(rhoDataMax) / d2r, ':', 'last detected corner');
        ylim(ax, [0.7 1.3]); xlim(ax, [0 66]);
        xlabel(ax, 'field angle \theta (deg)'); ylabel(ax, 'pixel area per steradian, relative to axis');
        legend(ax, {'lens (MATLAB polynomial), data range', 'lens, extrapolated', 'equisolid (equal-area): 1', ...
            'equidistant: \theta/sin\theta', sprintf('sine family k = %.3f', kFrame), 'orthographic: cos\theta'}, 'Location', 'northwest');
        title(ax, 'Equal-area test: an equisolid lens keeps this line flat');
        ax2 = nexttile(tl); hold(ax2, 'on'); axis(ax2, 'equal'); grid(ax2, 'on');
        rectangle(ax2, 'Position', [0.5 0.5 W H] - [c 0 0], 'EdgeColor', 'k', 'LineWidth', 2);
        ang = linspace(0, 2 * pi, 400);
        circs = {th(rhoDataMax), sprintf('%.1f%s (last detected corner)', th(rhoDataMax) / d2r, char(176)), [0.4 0.4 0.4];
                 77.5 * d2r, sprintf('77.5%s = 155%s diagonal (equisolid f=a0)', char(176), char(176)), [0.85 0.33 0.10];
                 pi / 2, sprintf('90%s = 180%s circle (equisolid f=a0)', char(176), char(176)), [0 0.45 0.74]};
        hC = gobjects(3, 1);
        for q = 1:3
            if q == 1, r = rhoDataMax; else, r = 2 * a0 * sin(circs{q, 1} / 2); end
            hC(q) = plot(ax2, r * cos(ang), r * sin(ang), '-', 'Color', circs{q, 3}, 'LineWidth', 1.6);
        end
        plot(ax2, 0, 0, 'k+', 'MarkerSize', 10);
        set(ax2, 'YDir', 'reverse');
        xlabel(ax2, 'x from distortion centre (px)'); ylabel(ax2, 'y from distortion centre (px)');
        legend(ax2, hC, circs(:, 2), 'Location', 'southoutside');
        title(ax2, '3840x2160 frame vs the radius a 155 deg diagonal would need');
        png = fullfile(here, 'optics_checks.png');
        exportgraphics(f, png, 'Resolution', 150); close(f);
        fprintf('Figure: %s\n', png);
    end
end
