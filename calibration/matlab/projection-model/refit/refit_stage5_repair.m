%% refit_stage5_repair.m
% Repair round for the reviewer issues on the refit approach. Loads the stage-1/2/3 results and refits
% only for the jackknives in (3).
%  (1) Angular error of the equisolid approximation, tied to how f is chosen. Error per pixel =
%      theta_model(pixel) - theta_MATLAB(pixel) over a 10-px grid of the frame (MATLAB = the 96- or
%      68-image fisheyeIntrinsics polynomial). Candidates: r = 2f sin(theta/2) on MATLAB's centre/stretch
%      with f = a0, f = least squares in r over the data range / frame range, f = minimax angle error
%      over the data range, and the bundle f placed on MATLAB's centre; sine-family and equisolid+d5 u^5
%      curve fits; and every self-calibrated (bundle) model with its own centre, stretch and f.
%  (2) Sine-family k under every fit definition used in the project, both datasets.
%  (3) Definition-free shape measures: equal-area index J(theta) = r r' / (f_p^2 sin theta) and radius
%      ratio R(theta) = r / (2 f_p sin(theta/2)), f_p = r'(0); both are identically 1 for equisolid.
%      Delete-one-image jackknife SEs from the bundle Scaramuzza, KB2 and equisolid+d5 u^5 fits (96).
%  (4) Board-distance check of the f trade-off; figures; CSVs.
here = fileparts(mfilename('fullpath'));
addpath(here);
t00 = tic;
fprintf('refit_stage5_repair | %s\n', char(datetime('now')));
W = 3840; H = 2160;
L = load(fullfile(here, 'refit_results.mat'), 'RES');
C = load(fullfile(here, 'refit_cv_results.mat'), 'TR');
L3 = load(fullfile(here, 'refit_stage3_results.mat'), 'OUT');
M5 = struct('id', 'equisolid5', 'name', 'equisolid+d5*u^5', 'np', 2, 'seed', [2000 0], 'mpScale', [10 0.001], 'core', false, 'pure', false);
names = {'96-image', '68-image'};
angRows = {}; kRows = {}; jRows = {}; FIG = struct(); KEEP = struct();
NG = 2001;
for d = 1:2
    R = L.RES(d); D = R.D; M = R.M; st = R.stats; fits = R.fits; ids = {M.id};
    a = D.a; a0 = a(1); c0 = D.c0; Sm0 = D.Sm0;
    assert(abs(Sm0(2, 2) - 1) < 1e-12, 'StretchMatrix(2,2) is not 1');
    b0 = [a0 / 2000, a(2) * 2000, a(3) * 2000^2, a(4) * 2000^3];        % normalised Scaramuzza coefficients
    xG0 = [c0(:); Sm0(1, 1); (Sm0(1, 2) + Sm0(2, 1)) / 2; (Sm0(1, 2) - Sm0(2, 1)) / 2];
    thr = @(rho) atan2(rho, a(1) + a(2) * rho.^2 + a(3) * rho.^3 + a(4) * rho.^4);
    thDmax = max(D.thRef); rhoDmax = max(D.rhoRef);
    nb = 2000;
    bnd = [linspace(0.5, W + 0.5, nb)', 0.5 * ones(nb, 1); (W + 0.5) * ones(nb, 1), linspace(0.5, H + 0.5, nb)';
           linspace(W + 0.5, 0.5, nb)', (H + 0.5) * ones(nb, 1); 0.5 * ones(nb, 1), linspace(H + 0.5, 0.5, nb)'];
    [thB, rhoB] = rf_ml_theta(bnd, a, c0, Sm0); [rhoF, iF] = max(rhoB); thF = thB(iF);
    [UU, VV] = meshgrid(5:10:W, 5:10:H); P = [UU(:) VV(:)];
    Pc = [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5];
    [thML, ~, rayML] = rf_ml_theta([P; Pc], a, c0, Sm0);
    nP = size(P, 1); thP = thML(1:nP); iTL = nP + 1; iBR = nP + 4;
    in = thP <= thDmax; out = thP > thDmax; near1 = abs(thP - 1) < deg2rad(0.5);
    dfovML = acosd(dot(rayML(iTL, :), rayML(iBR, :)));
    fprintf('\n######## %s | a0 %.3f px | data max theta %.4f rad (rho %.1f px) | frame max theta %.4f rad (rho %.1f px)\n', ...
        names{d}, a0, thDmax, rhoDmax, thF, rhoF);
    fprintf('grid 10 px: %d pixels, %d within the detected range, %d beyond (%.2f %%), %d in the 1 rad ring | MATLAB DFOV(TL-BR) %.3f deg\n', ...
        nP, nnz(in), nnz(out), 100 * mean(out), nnz(near1), dfovML);
    % ---- checks of the fast inverse
    jS = find(strcmp(ids, 'scaramuzza'));
    thS = rf_theta_fast([P; Pc], st{jS}.xG, 'scaramuzza');
    sub = 1:211:nP; thS2 = rf_theta_of_pixel(P(sub, :), st{jS}.xG, M(jS));
    thM2 = rf_theta_fast([P; Pc], [xG0; b0(:)], 'scaramuzza');
    fprintf('checks: fast vs fzero inverse max %.1e deg | fast inverse of MATLAB polynomial vs closed form max %.1e deg | Scaramuzza refit vs MATLAB max %.1e deg\n', ...
        max(abs(rad2deg(thS(sub) - thS2))), max(abs(rad2deg(thM2 - thML))), max(abs(rad2deg(thS - thML))));

    % ======== (1) curve fits to MATLAB's polynomial
    rhoA = linspace(0, rhoDmax, NG)'; thA = thr(rhoA);
    rhoFr = linspace(0, rhoF, NG)'; thFr = thr(rhoFr);
    uA = 2 * sin(thA / 2); uF = 2 * sin(thFr / 2);
    fLSd = (uA' * rhoA) / (uA' * uA); fLSf = (uF' * rhoFr) / (uF' * uF);
    fMM = fminbnd(@(f) max(abs(2 * asin(min(1, rhoA / (2 * f))) - thA)), 1950, 2200, optimset('TolX', 1e-8));
    p5 = [uA uA.^5] \ rhoA; f5 = p5(1); d5 = p5(2) / p5(1);
    d5a = ((uA.^5)' * (rhoA - a0 * uA)) / (a0 * ((uA.^5)' * uA.^5));
    [kSa0F, ~] = rf_sine_curvefit(thFr, rhoFr, a0); [kSfrF, fSfrF] = rf_sine_curvefit(thFr, rhoFr, []);
    jE = find(strcmp(ids, 'equisolid'));
    cand = {
        'equisolid',  sprintf('curve: f = a0 = %.2f', a0),                          [xG0; a0],                'equisolid'
        'equisolid',  sprintf('curve: f = %.2f (LS in r, data range)', fLSd),       [xG0; fLSd],              'equisolid'
        'equisolid',  sprintf('curve: f = %.2f (LS in r, frame range)', fLSf),      [xG0; fLSf],              'equisolid'
        'equisolid',  sprintf('curve: f = %.2f (minimax angle, data range)', fMM),  [xG0; fMM],               'equisolid'
        'equisolid',  sprintf('bundle f = %.2f on MATLAB centre', st{jE}.f),        [xG0; st{jE}.f],          'equisolid'
        'sine',       sprintf('curve: f = a0, k = %.4f (frame range)', kSa0F),      [xG0; a0; kSa0F^2],       'sine'
        'sine',       sprintf('curve: f = %.2f, k = %.4f (frame)', fSfrF, kSfrF),   [xG0; fSfrF; kSfrF^2],    'sine'
        'equisolid5', sprintf('curve: f = a0, d5 = %.5f (data range)', d5a),        [xG0; a0; d5a],           'equisolid5'
        'equisolid5', sprintf('curve: f = %.2f, d5 = %.5f (data)', f5, d5),         [xG0; f5; d5],            'equisolid5'};
    order = {'scaramuzza', 'kb2', 'equisolid2', 'equisolid5', 'tangent', 'sine', 'kb1', 'equisolid1', 'equisolid', 'equidistant', 'stereo1'};
    for s = order
        if strcmp(s{1}, 'equisolid5'), S = L3.OUT(d).S5; else, S = st{strcmp(ids, s{1})}; end
        cand(end + 1, :) = {s{1}, sprintf('bundle (self-calibrated), f = %.2f', S.f), S.xG, s{1}}; %#ok<SAGROW>
    end
    rho1 = rf_scara_inverse(1, b0); p1 = c0 + (Sm0 * [rho1; 0])';     % pixel at exactly 1 rad (MATLAB) on the +x axis
    fprintf('\n(1) ANGULAR ERROR theta_model(pixel) - theta_MATLAB(pixel), deg. at1 = exact value at theta_MATLAB = 1 rad on the +x axis;\n');
    fprintf('    ring = mean (min..max) over the %d pixels with |theta_MATLAB - 1 rad| < 0.5 deg; maxIn/rmsIn over pixels within the detected range;\n', nnz(near1));
    fprintf('    beyond = max |err| beyond the detected range; TL = top-left frame corner; DFOV = TL-BR angle (MATLAB %.3f deg)\n', dfovML);
    fprintf('%-11s %-44s %7s | %22s | %6s %6s | %6s %7s | %8s\n', 'model', 'how f (and k/d5) were obtained', 'at1', 'ring 1 rad', 'maxIn', 'rmsIn', 'beyond', 'TL', 'DFOV');
    edgesDeg = 0:1:66; FIG(d).edgesDeg = edgesDeg; FIG(d).cand = cand(:, 1:2);
    FIG(d).binMean = NaN(size(cand, 1), numel(edgesDeg) - 1); FIG(d).binMin = FIG(d).binMean; FIG(d).binMax = FIG(d).binMean;
    binIdx = discretize(rad2deg(thP), edgesDeg);
    for i = 1:size(cand, 1)
        [th, ray] = rf_theta_fast([P; Pc; p1], cand{i, 3}, cand{i, 4});
        e = rad2deg(th(1:nP) - thP); en = e(near1);
        eTL = rad2deg(th(iTL) - thML(iTL)); e1 = rad2deg(th(end) - 1);
        dfov = acosd(dot(ray(iTL, :), ray(iBR, :)));
        fprintf('%-11s %-44s %7.3f | %7.3f (%6.3f..%6.3f) | %6.3f %6.3f | %6.3f %7.3f | %8.3f\n', cand{i, 1}, cand{i, 2}, e1, mean(en), min(en), max(en), ...
            max(abs(e(in))), sqrt(mean(e(in).^2)), max(abs(e(out))), eTL, dfov);
        angRows(end + 1, :) = {names{d}, cand{i, 1}, cand{i, 2}, e1, mean(en), min(en), max(en), max(abs(e(in))), sqrt(mean(e(in).^2)), ...
            max(abs(e(out))), eTL, dfov, dfovML}; %#ok<SAGROW>
        ok = ~isnan(binIdx) & ~isnan(e);
        FIG(d).binMean(i, :) = accumarray(binIdx(ok), e(ok), [numel(edgesDeg) - 1 1], @mean, NaN)';
        FIG(d).binMin(i, :) = accumarray(binIdx(ok), e(ok), [numel(edgesDeg) - 1 1], @min, NaN)';
        FIG(d).binMax(i, :) = accumarray(binIdx(ok), e(ok), [numel(edgesDeg) - 1 1], @max, NaN)';
    end
    FIG(d).thDmax = thDmax; FIG(d).thF = thF;

    % ---- (4) f vs board distance (why a self-calibrated pure model has a biased f)
    ES = reshape(fits{jS}.x(5 + M(jS).np + 1:end), 6, [])'; dS = vecnorm(ES(:, 4:6), 2, 2);
    fprintf('\n(4) f / f_Scaramuzza vs board distance / distance_Scaramuzza (mean over images, min..max):\n');
    for s = {'equisolid', 'equidistant', 'sine', 'tangent', 'kb2', 'equisolid2', 'equisolid5'}
        if strcmp(s{1}, 'equisolid5'), x = L3.OUT(d).x5; nG = 7; fj = L3.OUT(d).S5.f;
        else, j = find(strcmp(ids, s{1})); x = fits{j}.x; nG = 5 + M(j).np; fj = st{j}.f; end
        E = reshape(x(nG + 1:end), 6, [])'; dr = vecnorm(E(:, 4:6), 2, 2) ./ dS;
        fprintf('  %-11s f/fS %.4f | distance ratio %.4f (%.4f..%.4f)\n', s{1}, fj / st{jS}.f, mean(dr), min(dr), max(dr));
    end

    % ======== (2) sine-family k under every definition
    [k1, ~, r1] = rf_sine_curvefit(thA, rhoA, a0);
    [k2, ~, r2] = rf_sine_curvefit(thFr, rhoFr, a0);
    [k3, f3, r3] = rf_sine_curvefit(thA, rhoA, []);
    [k4, f4, r4] = rf_sine_curvefit(thFr, rhoFr, []);
    kSec = fzero(@(k) a0 * sin(k) / k - rho1, [0.01 1.2]);
    zz = a(1) + a(2) * rho1^2 + a(3) * rho1^3 + a(4) * rho1^4; dz = 2 * a(2) * rho1 + 3 * a(3) * rho1^2 + 4 * a(4) * rho1^3;
    g1 = rho1 * (zz - rho1 * dz) / (rho1^2 + zz^2);                  % r / (dr/dtheta) at 1 rad
    kLoc = fzero(@(k) tan(k) / k - g1, [1e-3 1.2]);
    xM = [xG0; b0(:); reshape(D.ext0', [], 1)];
    [pM, thPose] = rf_project(xM, D, M(jS));
    [k7, ~, r7] = rf_sine_curvefit(thPose, D.rhoRef, a0); [k8, f8, r8] = rf_sine_curvefit(thPose, D.rhoRef, []);
    jSi = find(strcmp(ids, 'sine'));
    kd = {
        'curve fit to MATLAB polynomial, f = a0, data range',            k1, a0,          r1, 'global'
        'curve fit to MATLAB polynomial, f = a0, frame range',           k2, a0,          r2, 'global'
        'curve fit to MATLAB polynomial, f free, data range',            k3, f3,          r3, 'global'
        'curve fit to MATLAB polynomial, f free, frame range',           k4, f4,          r4, 'global'
        'detected corners, MATLAB pose theta, f = a0',                   k7, a0,          r7, 'global'
        'detected corners, MATLAB pose theta, f free',                   k8, f8,          r8, 'global'
        'bundle re-calibration (own poses), all corners',                st{jSi}.k, st{jSi}.f, st{jSi}.rms, 'global'
        'secant at 1 rad, f = a0: (a0/k) sin(k) = r(1 rad)',             kSec, a0,        NaN, 'local'
        'local slope at 1 rad: r/(dr/dtheta) = tan(k)/k',                kLoc, NaN,       NaN, 'local'};
    if d == 1
        TR = C.TR(arrayfun(@(t) ~isempty(t.id), C.TR)); TR = TR(strcmp({TR.id}, 'sine') & isfinite([TR.lim]));
        for t = 1:numel(TR)
            kd(end + 1, :) = {sprintf('bundle re-calibration, corners with theta < %.2f rad', TR(t).lim), TR(t).k, NaN, ...
                TR(t).qSErob / (2 * sqrt(abs(TR(t).q))), 'restricted'}; %#ok<SAGROW>
        end
    end
    fprintf('\n(2) SINE-FAMILY k BY DEFINITION (%s); check: MATLAB poses + polynomial reproduce RMS %.4f px\n', names{d}, sqrt(mean(sum((pM - D.ip).^2, 2))));
    fprintf('%-62s %8s %9s %10s  %s\n', 'definition', 'k', 'f (px)', 'rms/SE', 'class');
    for i = 1:size(kd, 1)
        fprintf('%-62s %8.4f %9.2f %10.4f  %s\n', kd{i, :});
        kRows(end + 1, :) = [names(d), kd(i, :)]; %#ok<SAGROW>
    end
    kg = cell2mat(kd(strcmp(kd(:, 5), 'global'), 2));
    fprintf('global definitions: k = %.4f .. %.4f (all < 0.5: %d); all definitions: %.4f .. %.4f\n', min(kg), max(kg), all(kg < 0.5), ...
        min(cell2mat(kd(:, 2))), max(cell2mat(kd(:, 2))));
    KEEP(d).kd = kd;

    % ======== (3) definition-free shape measures J and R
    thQ = [deg2rad([20 30 40 50]), 1, thDmax, thF];
    lblQ = {'20', '30', '40', '50', '57.30', sprintf('%.2f', rad2deg(thDmax)), sprintf('%.2f', rad2deg(thF))};
    mods = {'MATLAB polynomial', 'scaramuzza', b0, a0};
    for s = {'scaramuzza', 'kb2', 'equisolid2', 'equisolid5', 'tangent', 'sine', 'kb1', 'equisolid', 'equidistant'}
        if strcmp(s{1}, 'equisolid5'), S = L3.OUT(d).S5; else, S = st{strcmp(ids, s{1})}; end
        mods(end + 1, :) = {['bundle ' s{1}], s{1}, S.xG(6:end)', S.f}; %#ok<SAGROW>
    end
    mods(end + 1, :) = {sprintf('sine curve f=a0 k=%.4f', k2), 'sine', [a0 k2^2], a0};
    mods(end + 1, :) = {sprintf('sine curve f free k=%.4f', k4), 'sine', [f4 k4^2], f4};
    fprintf('\n(3) EQUAL-AREA INDEX J - 1 and RADIUS RATIO R - 1 (%%) at theta (deg) = %s (last two: data max, frame corner = extrapolated)\n', strjoin(lblQ, ' / '));
    fprintf('%-26s %s | %s\n', 'model', sprintf('%7s', lblQ{:}), sprintf('%7s', lblQ{:}));
    thG = linspace(0.02, thF, 200); FIG(d).thG = thG; FIG(d).JG = NaN(size(mods, 1), numel(thG)); FIG(d).modNames = mods(:, 1);
    for i = 1:size(mods, 1)
        [Jq, Rq] = rf_eqarea(mods{i, 2}, mods{i, 3}, mods{i, 4}, thQ);
        FIG(d).JG(i, :) = rf_eqarea(mods{i, 2}, mods{i, 3}, mods{i, 4}, thG);
        chk = (rf_radius(mods{i, 2}, 1e-4, mods{i, 3}) / 1e-4) / mods{i, 4} - 1;
        fprintf('%-26s %s | %s   (f_p check %.0e)\n', mods{i, 1}, sprintf('%7.3f', 100 * (Jq - 1)), sprintf('%7.3f', 100 * (Rq - 1)), chk);
        jRows(end + 1, :) = [names(d), mods(i, 1), {mods{i, 4}}, num2cell(100 * (Jq - 1)), num2cell(100 * (Rq - 1))]; %#ok<SAGROW>
    end
    KEEP(d).thQ = thQ; KEEP(d).lblQ = lblQ; KEEP(d).mods = mods;
end

% ======== (3b) jackknife of J and R (96-image, delete one image, full re-calibration each time)
R = L.RES(1); D = R.D; M = R.M; st = R.stats; fits = R.fits; ids = {M.id};
thQ = KEEP(1).thQ; thG = FIG(1).thG; n = D.nImg;
jkList = {'scaramuzza', 'kb2', 'equisolid5'};
JKJ = struct();
fprintf('\n(3b) DELETE-ONE-IMAGE JACKKNIFE (96 images) of J - 1 and R - 1 (%%) at theta (deg) = %s\n', strjoin(KEEP(1).lblQ, ' / '));
for kk = 1:numel(jkList)
    tj = tic;
    if strcmp(jkList{kk}, 'equisolid5'), Mj = M5; xFull = L3.OUT(1).x5; else, j = find(strcmp(ids, jkList{kk})); Mj = M(j); xFull = fits{j}.x; end
    nG = 5 + Mj.np; E = reshape(xFull(nG + 1:end), 6, []);
    Ji = NaN(n, numel(thQ)); Ri = Ji; JGi = NaN(n, numel(thG)); fpi = NaN(n, 1);
    for i = 1:n
        keep = setdiff(1:n, i); Ds = rf_subset(D, keep);
        x0 = [xFull(1:nG); reshape(E(:, keep), [], 1)]; free = true(size(x0)); free(5) = false;
        F = rf_fit(Ds, Mj, x0, free, 1500);
        mp = F.x(6:nG)'; fp = mp(1); if strcmp(Mj.id, 'scaramuzza'), fp = 2000 * mp(1); end
        [Ji(i, :), Ri(i, :)] = rf_eqarea(Mj.id, mp, fp, thQ); JGi(i, :) = rf_eqarea(Mj.id, mp, fp, thG); fpi(i) = fp;
    end
    mpF = xFull(6:nG)'; fpF = mpF(1); if strcmp(Mj.id, 'scaramuzza'), fpF = 2000 * mpF(1); end
    [J0, R0] = rf_eqarea(Mj.id, mpF, fpF, thQ);
    seJ = sqrt((n - 1) / n * sum((Ji - mean(Ji)).^2)); seR = sqrt((n - 1) / n * sum((Ri - mean(Ri)).^2));
    seJG = sqrt((n - 1) / n * sum((JGi - mean(JGi)).^2));
    JKJ(kk).id = jkList{kk}; JKJ(kk).J0 = J0; JKJ(kk).seJ = seJ; JKJ(kk).R0 = R0; JKJ(kk).seR = seR;
    JKJ(kk).JG0 = rf_eqarea(Mj.id, mpF, fpF, thG); JKJ(kk).seJG = seJG; JKJ(kk).sefp = sqrt((n - 1) / n * sum((fpi - mean(fpi)).^2));
    fprintf('%-11s J-1: %s\n            SE : %s\n            R-1: %s\n            SE : %s   | f_p %.2f (SE_jk %.2f) | %.0f s\n', jkList{kk}, ...
        sprintf('%7.3f', 100 * (J0 - 1)), sprintf('%7.3f', 100 * seJ), sprintf('%7.3f', 100 * (R0 - 1)), sprintf('%7.3f', 100 * seR), fpF, JKJ(kk).sefp, toc(tj));
end
JKJ(1).thQ = thQ;
fprintf('reference: equidistant J-1 = %s %%; equisolid J-1 = 0\n', sprintf('%7.3f', 100 * (thQ ./ sin(thQ) - 1)));

% ======== CSVs and results
writetable(cell2table(angRows, 'VariableNames', {'dataset', 'model', 'how_f_obtained', 'err_at_1rad_deg', 'ring1rad_mean_deg', 'ring1rad_min_deg', ...
    'ring1rad_max_deg', 'max_abs_in_data_range_deg', 'rms_in_data_range_deg', 'max_abs_beyond_data_deg', 'err_TL_corner_deg', 'DFOV_TL_BR_deg', ...
    'DFOV_MATLAB_deg'}), fullfile(here, 'refit_angle_error_table.csv'));
writetable(cell2table(kRows, 'VariableNames', {'dataset', 'definition', 'k', 'f_px', 'rms_px_or_robust_SE', 'class'}), fullfile(here, 'refit_k_definitions.csv'));
jt = cell2table(jRows(:, 1:3), 'VariableNames', {'dataset', 'model', 'f_p_px'});
for q = 1:7, jt.(sprintf('Jm1_pct_q%d', q)) = cell2mat(jRows(:, 3 + q)); end
for q = 1:7, jt.(sprintf('Rm1_pct_q%d', q)) = cell2mat(jRows(:, 10 + q)); end
writetable(jt, fullfile(here, 'refit_equal_area_index.csv'));
fprintf('\nCSV columns q1..q7 = theta 20/30/40/50/57.30 deg, data max, frame corner (per dataset; 96: %s)\n', strjoin(KEEP(1).lblQ, '/'));
save(fullfile(here, 'refit_stage5_results.mat'), 'angRows', 'kRows', 'jRows', 'FIG', 'KEEP', 'JKJ', '-v7');

% ======== figures (96-image)
G = FIG(1); ctr = (G.edgesDeg(1:end - 1) + G.edgesDeg(2:end)) / 2;
sel = {'curve: f = a0', 'LS in r, data range', 'LS in r, frame range', 'bundle f = 2099', ...
       'equisolid|bundle (self', 'sine|bundle (self', 'tangent|bundle (self', 'equisolid5|bundle (self', 'kb2|bundle (self', 'sine|curve: f = a0'};
lbl = {'equisolid, f = a_0 (curve)', 'equisolid, f LS data range (curve)', 'equisolid, f LS frame range (curve)', ...
       'equisolid, bundle f on MATLAB centre', 'equisolid, self-calibrated (bundle)', 'sine family, self-calibrated', 'tangent family, self-calibrated', ...
       'equisolid + d_5u^5, self-calibrated', 'KB2, self-calibrated', 'sine family, f = a_0 (curve)'};
sty = {'-', '-', '-', ':', '-', '--', '--', '-.', '-.', ':'};
cols = [0 0.45 0.74; 0.30 0.60 0.90; 0.55 0.75 0.95; 0.85 0.33 0.10; 0.85 0.10 0.10; 0.49 0.18 0.56; 0.47 0.67 0.19; 0.93 0.69 0.13; 0 0 0; 0.49 0.18 0.56];
fg = figure('Visible', 'off', 'Position', [0 0 1100 620]); try, theme(fg, 'light'); catch, end
ax = axes(fg); hold(ax, 'on'); grid(ax, 'on');
patch(ax, [rad2deg(G.thDmax) 66 66 rad2deg(G.thDmax)], [-1.3 -1.3 1.0 1.0], [0.9 0.9 0.9], 'EdgeColor', 'none', 'HandleVisibility', 'off');
for s = 1:numel(sel)
    parts = split(sel{s}, '|');
    if numel(parts) == 1, i = find(strcmp(G.cand(:, 1), 'equisolid') & contains(G.cand(:, 2), parts{1}), 1);
    else, i = find(strcmp(G.cand(:, 1), parts{1}) & contains(G.cand(:, 2), parts{2}), 1); end
    if isempty(i), continue; end
    plot(ax, ctr, G.binMean(i, :), sty{s}, 'Color', cols(s, :), 'LineWidth', 1.8, 'DisplayName', lbl{s});
    if s == 5
        patch(ax, [ctr fliplr(ctr)], [G.binMin(i, :) fliplr(G.binMax(i, :))], cols(s, :), 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
end
xline(ax, rad2deg(1), 'k:', '1 rad', 'HandleVisibility', 'off'); yline(ax, 0, 'k-', 'HandleVisibility', 'off');
text(ax, rad2deg(G.thDmax) + 0.3, 0.9, 'beyond the detected corners', 'FontSize', 8);
xlim(ax, [0 66]); ylim(ax, [-1.3 1.0]);
xlabel(ax, '\theta of the pixel in the MATLAB calibration (deg)'); ylabel(ax, '\theta_{model} - \theta_{MATLAB} (deg), mean per 1-deg bin');
title(ax, 'Angle error of each model vs the 96-image MATLAB calibration: depends on how f is chosen');
legend(ax, 'Location', 'southwest', 'FontSize', 8);
exportgraphics(fg, fullfile(here, 'refit_angle_error_vs_theta.png'), 'Resolution', 150); close(fg);

fg = figure('Visible', 'off', 'Position', [0 0 1000 600]); try, theme(fg, 'light'); catch, end
ax = axes(fg); hold(ax, 'on'); grid(ax, 'on'); thd = rad2deg(G.thG);
patch(ax, [rad2deg(G.thDmax) rad2deg(G.thF) rad2deg(G.thF) rad2deg(G.thDmax)], [-2 -2 12 12], [0.9 0.9 0.9], 'EdgeColor', 'none', 'HandleVisibility', 'off');
cJ = [0 0 0; 0 0.45 0.74; 0.93 0.69 0.13];
for kk = 1:numel(JKJ)
    m = 100 * (JKJ(kk).JG0 - 1); s = 100 * 1.96 * JKJ(kk).seJG;
    patch(ax, [thd fliplr(thd)], [m - s fliplr(m + s)], cJ(kk, :), 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax, thd, m, '-', 'Color', cJ(kk, :), 'LineWidth', 1.8, 'DisplayName', sprintf('%s, self-calibrated (95%% jackknife band)', JKJ(kk).id));
end
iP = find(strcmp(G.modNames, 'MATLAB polynomial')); plot(ax, thd, 100 * (G.JG(iP, :) - 1), 'r--', 'LineWidth', 1.6, 'DisplayName', 'MATLAB polynomial (96)');
iS = find(strcmp(G.modNames, 'bundle sine')); plot(ax, thd, 100 * (G.JG(iS, :) - 1), ':', 'Color', [0.49 0.18 0.56], 'LineWidth', 1.8, 'DisplayName', 'sine family, self-calibrated (k = 0.448)');
iC = find(startsWith(G.modNames, 'sine curve f=a0')); plot(ax, thd, 100 * (G.JG(iC, :) - 1), '-.', 'Color', [0.49 0.18 0.56], 'LineWidth', 1.4, 'DisplayName', G.modNames{iC});
plot(ax, thd, 100 * (G.thG ./ sin(G.thG) - 1), '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.4, 'DisplayName', 'equidistant (\theta / sin\theta)');
yline(ax, 0, 'k-', 'equisolid (J = 1 at every angle)', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
xline(ax, rad2deg(1), 'k:', '1 rad', 'HandleVisibility', 'off');
xlim(ax, [0 rad2deg(G.thF)]); ylim(ax, [-2 12]);
xlabel(ax, '\theta (deg); grey = beyond the detected corners (extrapolated)'); ylabel(ax, 'J(\theta) - 1 (%):  pixel area per steradian vs the axis');
title(ax, 'Equal-area index J = r r'' / (f_p^2 sin\theta), f_p = r''(0): a shape measure that needs no choice of f or k');
legend(ax, 'Location', 'northwest', 'FontSize', 8);
exportgraphics(fg, fullfile(here, 'refit_equal_area_index.png'), 'Resolution', 150); close(fg);
fprintf('figures refit_angle_error_vs_theta.png, refit_equal_area_index.png written | done %.1f s\n', toc(t00));
