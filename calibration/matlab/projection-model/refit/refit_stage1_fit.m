%% refit_stage1_fit.m
% Projection-model test for the Vantrue N4 Pro front camera (3840x2160) by full re-calibration:
% every candidate model g(theta) gets its own centre, stretch matrix, model parameters and all
% per-image extrinsics, fitted to the raw detected ChArUco corners (bundle adjustment, lsqnonlin).
%   theta = atan2(|P(1:2)|, P(3)), r = g(theta), uv = r*[cos phi; sin phi], p = Sm*uv + c
% Stage 1: validation against MATLAB worldToImage, full fits on the 96-image (canonical) and
% 68-image (robustness) data, theta-binned RMS, AIC/BIC, standard errors, model FOVs, figures.
% Stretch matrix: the antisymmetric part of [s11 s12; s21 1] is a gauge (equivalent to a camera roll
% about the optical axis plus a rescaling of r) and is held at MATLAB's value; run 1 left it free.
% Read-only on inputs; writes only into this folder.
here = fileparts(mfilename('fullpath'));
orig = fullfile(here, '..', '..', '..', 'data');
addpath(here);
t00 = tic;
fprintf('refit_stage1_fit | %s | MATLAB %s\n', char(datetime('now')), version);
M = rf_models(); nM = numel(M);
iSc = find(strcmp({M.id}, 'scaramuzza'));
W = 3840; H = 2160;

S96 = load(fullfile(orig, 'calibration_96.mat'), 'cameraParams', 'imagePoints', 'worldPoints');
S68a = load(fullfile(orig, 'calibration_68.mat'), 'cameraParams');
S68b = load(fullfile(orig, 'calibration_68.mat'), 'imagePoints', 'worldPoints', 'imagesUsed');
DS = {rf_dataset(S96.cameraParams, S96.imagePoints, S96.worldPoints, '96-image'), ...
      rf_dataset(S68a.cameraParams, S68b.imagePoints(:, :, logical(S68b.imagesUsed)), S68b.worldPoints, '68-image')};
CPs = {S96.cameraParams, S68a.cameraParams};
o1 = optimoptions('lsqnonlin', 'Display', 'off', 'FunctionTolerance', 1e-14, 'StepTolerance', 1e-14);
RES = struct();
tblRows = {};

for d = 1:2
    D = DS{d}; cp = CPs{d}; full = (d == 1);
    N = size(D.ip, 1);
    fprintf('\n################ %s: %d images, %d corners used (%d NaN dropped); MATLAB MeanReprojectionError %.4f px\n', ...
        D.name, D.nImg, N, D.nNaN, cp.MeanReprojectionError);
    % ---------------- step 2: validate own projection against MATLAB worldToImage
    a = D.a; bM = [a(1) / 2000, a(2) * 2000, a(3) * 2000^2, a(4) * 2000^3];
    symS = (D.Sm0(1, 2) + D.Sm0(2, 1)) / 2; antS = (D.Sm0(1, 2) - D.Sm0(2, 1)) / 2;   % antS = gauge, fixed at MATLAB's value
    xM = [D.c0(:); D.Sm0(1, 1); symS; antS; bM(:); reshape(D.ext0', [], 1)];
    pOwn = rf_project(xM, D, M(iSc));
    pW = zeros(size(pOwn));
    for i = 1:D.nImg
        ii = D.img == i;
        pW(ii, :) = worldToImage(D.intr, rigidtform3d(cp.RotationMatrices(:, :, i)', cp.TranslationVectors(i, :)), D.Xw(ii, :));
    end
    dW = vecnorm(pOwn - pW, 2, 2); e0 = vecnorm(pOwn - D.ip, 2, 2);
    fprintf('VALIDATION  rotvec round trip max|dR| %.2e | own Scaramuzza projection vs worldToImage: max %.2e px, RMS %.2e px\n', D.Rerr, max(dW), sqrt(mean(dW.^2)));
    fprintf('            MATLAB solution evaluated by own code: RMS %.4f px, mean %.4f px\n', sqrt(mean(e0.^2)), mean(e0));
    % ---------------- coverage
    th = D.thRef; corners = [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5];
    uvC = (D.Sm0 \ (corners - D.c0)')'; rC = hypot(uvC(:, 1), uvC(:, 2));
    thC = atan2(rC, a(1) + a(2) * rC.^2 + a(3) * rC.^3 + a(4) * rC.^4);
    [~, imx] = max(th);
    fprintf('COVERAGE    detected-corner theta (MATLAB model): max %.4f rad (%.2f deg) at px (%.0f, %.0f); 99th pct %.4f rad\n', ...
        max(th), rad2deg(max(th)), D.ip(imx, :), local_pct(th, 99));
    fprintf('            theta > 1 rad: %d of %d points (%.2f%%) in %d images; 0.9-1 rad: %d; frame-corner theta TL/TR/BL/BR = %.4f/%.4f/%.4f/%.4f rad\n', ...
        nnz(th > 1), N, 100 * mean(th > 1), numel(unique(D.img(th > 1))), nnz(th > 0.9 & th <= 1), thC);
    phi = atan2d(D.ip(th > 1, 2) - D.c0(2), D.ip(th > 1, 1) - D.c0(1));
    fprintf('            theta>1 rad points by image quadrant: TL %d, TR %d, BL %d, BR %d\n', nnz(phi < -90), nnz(phi >= -90 & phi < 0), nnz(phi >= 90), nnz(phi >= 0 & phi < 90));
    % ---------------- fit every model
    fits = cell(nM, 1); st = cell(nM, 1); mp0s = cell(nM, 1);
    for j = 1:nM
        Mj = M(j);
        if strcmp(Mj.id, 'scaramuzza')
            mp0 = bM(:);
        else   % 1-D seed: fit g(theta) to MATLAB's r(theta) at the data angles
            seed = Mj.seed(:); seed(1) = a(1);
            mp0 = lsqnonlin(@(mp) rf_radius(Mj.id, D.thRef, mp) - D.rhoRef, seed, [], [], o1);
        end
        x0 = [D.c0(:); D.Sm0(1, 1); symS; antS; mp0(:); reshape(D.ext0', [], 1)];
        free = true(size(x0)); free(5) = false;          % remove the roll/stretch gauge
        F = rf_fit(D, Mj, x0, free, 1500);
        S = rf_stats(F, D, Mj, true);
        F.J = [];
        fits{j} = F; st{j} = S; mp0s{j} = mp0;
    end
    AIC = cellfun(@(s) s.AIC, st); BIC = cellfun(@(s) s.BIC, st);
    fprintf('\nFITS (%s). RMS = sqrt(mean |residual|^2); bins by theta of the detected corner (MATLAB model).\n', D.name);
    fprintf('%-37s %2s %7s %7s %7s | %7s %7s %7s | %9s %9s | %4s %2s %5s\n', 'model', 'np', 'RMS', 'mean', 'max', 'th<0.5', '0.5-1', '>1', 'dAIC', 'dBIC', 'iter', 'ex', '1st-opt');
    fprintf('%-37s %2s %7s %7s %7s | %7d %7d %7d |  <- points per bin\n', '', '', '', '', '', st{1}.nBin);
    for j = 1:nM
        S = st{j}; F = fits{j};
        fprintf('%-37s %2d %7.4f %7.4f %7.3f | %7.4f %7.4f %7.4f | %9.1f %9.1f | %4d %2d %7.1e\n', M(j).name, M(j).np, S.rms, S.meanNorm, S.maxAbs, ...
            S.rmsBin, S.AIC - min(AIC), S.BIC - min(BIC), F.iterations, F.exitflag, F.firstorderopt);
    end
    fprintf('\nPARAMETERS (%s): estimate (formal SE | cluster-robust-by-image SE)\n', D.name);
    for j = 1:nM
        S = st{j}; se = S.seG; sr = S.seGrob;
        if full || any(strcmp(M(j).id, {'equisolid', 'equidistant', 'sine', 'tangent', 'scaramuzza'}))
            s1 = sprintf('f %.3f (%.3f|%.3f)', S.f, S.fSE, S.fSErob);
            s2 = '';
            mp = S.xG(6:end);
            if any(strcmp(M(j).id, {'sine', 'tangent'}))
                s2 = sprintf(' k %.4f (%.4f|%.4f) q=k^2 %.5f (%.5f|%.5f)', S.k, S.kSE, S.kSErob, S.q, S.qSE, S.qSErob);
            elseif strcmp(M(j).id, 'scaramuzza')
                s2 = sprintf(' a2 %.5e a3 %.5e a4 %.5e', S.a(2:4));
            elseif numel(mp) > 1
                for k = 2:numel(mp), s2 = [s2 sprintf(' p%d %.5f (%.5f|%.5f)', k, mp(k), se(5 + k), sr(5 + k))]; end %#ok<AGROW>
            end
            fprintf('%-37s %s%s | c (%.2f, %.2f) (%.2f|%.2f, %.2f|%.2f) | Sm [%.5f %.5f; %.5f 1]\n', M(j).name, s1, s2, S.c, se(1), sr(1), se(2), sr(2), S.Sm(1, 1), S.Sm(1, 2), S.Sm(2, 1));
        end
    end
    % ---------------- nested-model tests against the families
    ix = @(id) find(strcmp({M.id}, id));
    pairs = {'equisolid', 'sine'; 'equidistant', 'sine'; 'orthographic', 'sine'; 'equidistant', 'tangent'; 'stereographic', 'tangent'; ...
             'rectilinear', 'tangent'; 'equisolid', 'equisolid1'; 'equidistant', 'kb1'};
    if ~full, pairs = pairs([1 2 5], :); end
    fprintf('\nNESTED TESTS (%s): chi2 = (SSR_restricted - SSR_family)/sigma2_family (1 dof; iid assumption)\n', D.name);
    for k = 1:size(pairs, 1)
        Sr = st{ix(pairs{k, 1})}; Sf = st{ix(pairs{k, 2})};
        fprintf('  %-13s within %-10s: chi2 = %10.1f  (RMS %.4f -> %.4f px)\n', pairs{k, 1}, pairs{k, 2}, (Sr.SSR - Sf.SSR) / Sf.sigma2, Sr.rms, Sf.rms);
    end
    for fam = {'sine', 'tangent'}
        S = st{ix(fam{1})};
        if strcmp(fam{1}, 'sine'), qv = [0 0.25 1]; nm = {'equidistant', 'equisolid', 'orthographic'};
        else, qv = [0 0.25 1]; nm = {'equidistant', 'stereographic', 'rectilinear'}; end
        fprintf('  %s family q = k^2 = %.5f: z vs %s %.1f/%.1f, vs %s %.1f/%.1f, vs %s %.1f/%.1f (formal/robust)\n', fam{1}, S.q, ...
            nm{1}, (S.q - qv(1)) / S.qSE, (S.q - qv(1)) / S.qSErob, nm{2}, (S.q - qv(2)) / S.qSE, (S.q - qv(2)) / S.qSErob, nm{3}, (S.q - qv(3)) / S.qSE, (S.q - qv(3)) / S.qSErob);
    end
    % ---------------- model-implied angles at the frame edges/corners (extrapolation readout)
    fprintf('\nMODEL FOV (%s): back-projected through each fitted model; corners are beyond the data if theta > max detected\n', D.name);
    fprintf('%-37s %8s %8s %8s %8s | %8s %8s %8s\n', 'model', 'thTL', 'thTR', 'thBL', 'thBR', 'HFOV', 'VFOV', 'DFOV');
    fov = NaN(nM, 7);
    for j = 1:nM
        if ~full && ~any(strcmp(M(j).id, {'equisolid', 'equidistant', 'sine', 'tangent', 'scaramuzza', 'kb1'})), continue; end
        c = st{j}.c;
        P = [corners; 0.5 c(2); W + 0.5 c(2); c(1) 0.5; c(1) H + 0.5];
        [thP, ray] = rf_theta_of_pixel(P, st{j}.xG, M(j));
        ang = @(i1, i2) acosd(max(-1, min(1, dot(ray(i1, :), ray(i2, :)))));
        fov(j, :) = [rad2deg(thP(1:4))', ang(5, 6), ang(7, 8), ang(1, 4)];
        fprintf('%-37s %8.3f %8.3f %8.3f %8.3f | %8.3f %8.3f %8.3f\n', M(j).name, fov(j, :));
    end
    fprintf('(angles in deg; max detected corner theta %.3f deg; 1 rad = 57.296 deg)\n', rad2deg(max(th)));
    RES(d).name = D.name; RES(d).D = D; RES(d).M = M; RES(d).fits = fits; RES(d).stats = st; RES(d).mp0 = mp0s;
    RES(d).fov = fov; RES(d).thCornersMATLAB = thC; RES(d).validation = [D.Rerr, max(dW), sqrt(mean(e0.^2)), mean(e0)];
    for j = 1:nM
        S = st{j};
        tblRows(end + 1, :) = {D.name, M(j).id, M(j).name, M(j).np, M(j).core, S.rms, S.meanNorm, S.maxAbs, S.rmsBin(1), S.rmsBin(2), S.rmsBin(3), ...
            S.nBin(1), S.nBin(2), S.nBin(3), S.f, S.fSE, S.fSErob, S.k, S.kSE, S.kSErob, S.q, S.qSE, S.qSErob, S.c(1), S.c(2), ...
            S.Sm(1, 1), S.Sm(1, 2), S.Sm(2, 1), S.AIC, S.BIC, S.AIC - min(AIC), S.BIC - min(BIC), fits{j}.exitflag, fits{j}.iterations, fov(j, 7)}; %#ok<SAGROW>
    end
    fprintf('fit times %s s; cond(JtJ) range %.1e..%.1e; elapsed %.1f s\n', mat2str(round(cellfun(@(F) F.time, fits)')), ...
        min(cellfun(@(s) s.condJtJ, st)), max(cellfun(@(s) s.condJtJ, st)), toc(t00));
end
T = cell2table(tblRows, 'VariableNames', {'dataset', 'id', 'model', 'np', 'core', 'rms_px', 'mean_px', 'max_px', 'rms_lt0p5', 'rms_0p5to1', 'rms_gt1', ...
    'n_lt0p5', 'n_0p5to1', 'n_gt1', 'f_px', 'f_se', 'f_se_robust', 'k', 'k_se', 'k_se_robust', 'q', 'q_se', 'q_se_robust', 'cx', 'cy', ...
    's11', 's12', 's21', 'AIC', 'BIC', 'dAIC', 'dBIC', 'exitflag', 'iterations', 'DFOV_TLBR_deg'});
writetable(T, fullfile(here, 'refit_model_table.csv'));
save(fullfile(here, 'refit_results.mat'), 'RES', 'T', '-v7');

%% ---------------- figures (96-image, canonical)
R1 = RES(1); D = R1.D; st = R1.stats; ids = {M.id};
rmsAll = cellfun(@(s) s.rms, st);
% (1) RMS per theta bin, models sorted by overall RMS
[~, ord] = sort(rmsAll);
f = figure('Visible', 'off', 'Position', [0 0 1500 650]); try, theme(f, 'light'); catch, end
vals = cell2mat(cellfun(@(s) [s.rmsBin s.rms], st(ord), 'UniformOutput', false));
cats = categorical(ids(ord)); cats = reordercats(cats, ids(ord));
b = bar(cats, vals, 'grouped'); set(gca, 'YScale', 'log'); grid on;
nb = st{1}.nBin;
legend({sprintf('\\theta < 0.5 rad (n=%d)', nb(1)), sprintf('0.5-1 rad (n=%d)', nb(2)), sprintf('\\theta > 1 rad (n=%d)', nb(3)), 'all points'}, 'Location', 'northwest');
ylabel('RMS reprojection error (px, log scale)');
title(sprintf('Full re-calibration per projection model, 96 images, %d corners: RMS by incidence-angle bin', size(D.ip, 1)));
exportgraphics(f, fullfile(here, 'refit_rms_by_theta_bin.png'), 'Resolution', 150); close(f);

% (2) RMS in fine theta bins and mean radial residual vs theta
edges = 0:0.05:(ceil(max(D.thRef) / 0.05) * 0.05); ctr = edges(1:end - 1) + 0.025;
[~, ~, bi] = histcounts(D.thRef, edges);
show = {'equidistant', 'equisolid', 'stereographic', 'sine', 'tangent', 'kb1', 'equisolid1', 'scaramuzza', 'orthographic', 'rectilinear'};
f = figure('Visible', 'off', 'Position', [0 0 1300 900]); try, theme(f, 'light'); catch, end
tl = tiledlayout(f, 2, 1, 'TileSpacing', 'compact');
ax1 = nexttile(tl); hold(ax1, 'on'); ax2 = nexttile(tl); hold(ax2, 'on');
cols = lines(numel(show));
for k = 1:numel(show)
    j = find(strcmp(ids, show{k})); S = st{j};
    rmsb = accumarray(bi, S.e.^2, [numel(ctr) 1], @mean, NaN); rmsb = sqrt(rmsb);
    plot(ax1, ctr, rmsb, '-o', 'Color', cols(k, :), 'MarkerSize', 4, 'DisplayName', show{k});
    if ~any(strcmp(show{k}, {'orthographic', 'rectilinear'}))
        rh = (D.ip - S.c) ./ vecnorm(D.ip - S.c, 2, 2); rr = sum(S.res .* rh, 2);
        mr = accumarray(bi, rr, [numel(ctr) 1], @mean, NaN);
        plot(ax2, ctr, mr, '-o', 'Color', cols(k, :), 'MarkerSize', 4, 'DisplayName', show{k});
    end
end
cnt = accumarray(bi, 1, [numel(ctr) 1]);
set(ax1, 'YScale', 'log'); grid(ax1, 'on'); xline(ax1, 1, 'k--', '1 rad', 'HandleVisibility', 'off');
ylabel(ax1, 'RMS (px, log)'); legend(ax1, 'Location', 'eastoutside'); title(ax1, 'RMS reprojection error in 0.05-rad bins of incidence angle (96 images)');
grid(ax2, 'on'); xline(ax2, 1, 'k--', '1 rad', 'HandleVisibility', 'off'); yline(ax2, 0, 'k-', 'HandleVisibility', 'off');
ylabel(ax2, 'mean radial residual (px), + = model too far out'); xlabel(ax2, '\theta of detected corner (rad, MATLAB model)');
legend(ax2, 'Location', 'eastoutside'); title(ax2, 'Systematic radial residual vs \theta (orthographic, rectilinear omitted: off scale)');
yyaxis(ax2, 'right'); bar(ax2, ctr, cnt, 1, 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off'); ylabel(ax2, 'corners per bin');
exportgraphics(f, fullfile(here, 'refit_radial_residual_vs_theta.png'), 'Resolution', 150); close(f);

% (3) residual-vector field (cell means, magnified)
pureIdx = find([M.pure]); [~, ib] = min(rmsAll(pureIdx)); jBest = pureIdx(ib);
jEqs = find(strcmp(ids, 'equisolid'));
if jBest == jEqs
    pr = pureIdx(pureIdx ~= jEqs); [~, i2] = min(rmsAll(pr)); panels = [jEqs pr(i2) iSc];
else
    panels = [jBest jEqs iSc];
end
cs = 160; gx = floor((D.ip(:, 1) - 0.5) / cs); gy = floor((D.ip(:, 2) - 0.5) / cs);
[~, ~, ic] = unique(gx * 1000 + gy); cntc = accumarray(ic, 1);
px = accumarray(ic, D.ip(:, 1), [], @mean); py = accumarray(ic, D.ip(:, 2), [], @mean); okc = cntc >= 3;
mx = 0;
for j = panels
    mu = accumarray(ic, st{j}.res(:, 1), [], @mean); mv = accumarray(ic, st{j}.res(:, 2), [], @mean);
    mx = max(mx, max(hypot(mu(okc), mv(okc))));
end
nice = [1 2 5 10 20 50 100 200 500 1000]; mag = nice(find(nice <= 180 / mx, 1, 'last')); if isempty(mag), mag = 1; end
[UU, VV] = meshgrid(0:20:W, 0:20:H); a = D.a;
uv = (D.Sm0 \ ([UU(:) VV(:)] - D.c0)')'; rg = hypot(uv(:, 1), uv(:, 2));
TH = reshape(atan2(rg, a(1) + a(2) * rg.^2 + a(3) * rg.^3 + a(4) * rg.^4), size(UU));
f = figure('Visible', 'off', 'Position', [0 0 1100 1850]); try, theme(f, 'light'); catch, end
tl = tiledlayout(f, numel(panels), 1, 'TileSpacing', 'compact');
for j = panels
    ax = nexttile(tl); hold(ax, 'on');
    plot(ax, D.ip(:, 1), D.ip(:, 2), '.', 'Color', [0.75 0.75 0.75], 'MarkerSize', 2);
    [Cc, hc] = contour(ax, UU, VV, TH, [0.5 1.0], 'k--'); clabel(Cc, hc, 'FontSize', 8);
    mu = accumarray(ic, st{j}.res(:, 1), [], @mean); mv = accumarray(ic, st{j}.res(:, 2), [], @mean);
    quiver(ax, px(okc), py(okc), mag * mu(okc), mag * mv(okc), 0, 'r', 'LineWidth', 1, 'MaxHeadSize', 0.4);
    quiver(ax, 150, 2050, mag * 1, 0, 0, 'b', 'LineWidth', 1.5, 'MaxHeadSize', 2); text(ax, 150, 1990, '1 px', 'Color', 'b');
    rectangle(ax, 'Position', [0.5 0.5 W H]); axis(ax, 'equal'); set(ax, 'YDir', 'reverse'); xlim(ax, [0 W]); ylim(ax, [0 H]);
    title(ax, sprintf('%s: RMS %.3f px (\\theta>1 rad: %.3f px). Cell-mean residual (model - detected), x%g, %d-px cells', ...
        M(j).name, st{j}.rms, st{j}.rmsBin(3), mag, cs), 'FontSize', 9);
end
exportgraphics(f, fullfile(here, 'refit_residual_quiver.png'), 'Resolution', 150); close(f);

% (4) fitted r(theta) curves and differences to the Scaramuzza refit, with data coverage
tg = linspace(0, 1.25, 600);
rS = rf_radius('scaramuzza', tg, st{iSc}.xG(6:end));
thCornerS = max(R1.fov(iSc, 1:4)) * pi / 180;
f = figure('Visible', 'off', 'Position', [0 0 1300 1100]); try, theme(f, 'light'); catch, end
tl = tiledlayout(f, 3, 1, 'TileSpacing', 'compact');
ax1 = nexttile(tl); hold(ax1, 'on'); ax2 = nexttile(tl); hold(ax2, 'on'); ax3 = nexttile(tl); hold(ax3, 'on');
for k = 1:numel(show)
    j = find(strcmp(ids, show{k})); rj = rf_radius(M(j).id, tg, st{j}.xG(6:end));
    plot(ax1, tg, rj, 'Color', cols(k, :), 'DisplayName', show{k});
    if ~any(strcmp(show{k}, {'orthographic', 'rectilinear'}))
        plot(ax2, tg, rj - rS, 'Color', cols(k, :), 'LineWidth', 1.2, 'DisplayName', show{k});
    end
end
for ax = [ax1 ax2 ax3]
    xregion(ax, max(D.thRef), 1.25, 'FaceColor', [0.85 0.85 0.85], 'HandleVisibility', 'off');
    xline(ax, 1, 'k--', '1 rad', 'HandleVisibility', 'off');
    xline(ax, max(D.thRef), 'b-', 'max detected', 'HandleVisibility', 'off');
    xline(ax, thCornerS, 'm-', 'frame corner', 'HandleVisibility', 'off'); grid(ax, 'on'); xlim(ax, [0 1.25]);
end
ylabel(ax1, 'r (px)'); legend(ax1, 'Location', 'eastoutside'); title(ax1, 'Fitted r(\theta) of each re-calibrated model (grey = beyond detected corners: extrapolation)');
ylabel(ax2, 'r_{model} - r_{Scaramuzza refit} (px)'); legend(ax2, 'Location', 'eastoutside'); ylim(ax2, 'auto');
title(ax2, 'Difference to the Scaramuzza refit (each model with its own f, centre, stretch)');
histogram(ax3, D.thRef, 0:0.025:1.25, 'FaceColor', [0.3 0.5 0.8]); ylabel(ax3, 'detected corners'); xlabel(ax3, '\theta (rad)');
title(ax3, sprintf('Data coverage: %d of %d corners beyond 1 rad; max %.3f rad', nnz(D.thRef > 1), numel(D.thRef), max(D.thRef)));
exportgraphics(f, fullfile(here, 'refit_r_theta_curves.png'), 'Resolution', 150); close(f);
fprintf('\nfigures written; quiver panels: %s; magnification x%g. total %.1f s\n', strjoin(ids(panels), ', '), mag, toc(t00));

function v = local_pct(x, p)
xs = sort(x(:)); v = xs(max(1, ceil(p / 100 * numel(xs))));
end
