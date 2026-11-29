%% refit_figures.m
% Final figures for the projection-model refit (96-image data). Loads refit_results.mat written by
% refit_stage1_fit.m and overwrites the stage-1 draft figures with clearer styling (distinct colours,
% fixed axis ranges, 5-px reference arrow). No fitting happens here.
here = fileparts(mfilename('fullpath'));
addpath(here);
L = load(fullfile(here, 'refit_results.mat'), 'RES');
R1 = L.RES(1); D = R1.D; M = R1.M; st = R1.stats; ids = {M.id}; nM = numel(M);
iSc = find(strcmp(ids, 'scaramuzza'));
W = 3840; H = 2160;
rmsAll = cellfun(@(s) s.rms, st);
show = {'equidistant', 'equisolid', 'stereographic', 'orthographic', 'rectilinear', 'sine', 'tangent', 'kb1', 'equisolid1', 'scaramuzza'};
pal = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.55 0.55 0.55; 0.60 0.40 0.20; ...
       0.49 0.18 0.56; 0.47 0.67 0.19; 0.30 0.75 0.93; 0.64 0.08 0.18; 0.00 0.00 0.00];
sty = {'-', '-', '-', '-', '-', '--', '--', ':', ':', '-'};
lw = [1.2 2.2 1.2 1.0 1.0 1.4 1.4 1.6 1.6 2.0];

% (1) RMS per theta bin, models sorted by overall RMS
[~, ord] = sort(rmsAll);
f = figure('Visible', 'off', 'Position', [0 0 1500 650]); try, theme(f, 'light'); catch, end
vals = cell2mat(cellfun(@(s) [s.rmsBin s.rms], st(ord), 'UniformOutput', false));
cats = categorical(ids(ord)); cats = reordercats(cats, ids(ord));
bar(cats, vals, 'grouped'); set(gca, 'YScale', 'log'); grid on; ylim([0.3 20]);
nb = st{1}.nBin;
legend({sprintf('\\theta < 0.5 rad (n=%d)', nb(1)), sprintf('0.5-1 rad (n=%d)', nb(2)), sprintf('\\theta > 1 rad (n=%d)', nb(3)), 'all points'}, 'Location', 'northwest');
ylabel('RMS reprojection error (px, log scale)');
title(sprintf('Full re-calibration per projection model (own f, centre, stretch, 96 poses), %d corners: RMS by incidence-angle bin', size(D.ip, 1)));
exportgraphics(f, fullfile(here, 'refit_rms_by_theta_bin.png'), 'Resolution', 150); close(f);

% (2) RMS in fine theta bins and mean radial residual vs theta
edges = 0:0.05:(ceil(max(D.thRef) / 0.05) * 0.05); ctr = edges(1:end - 1) + 0.025;
[~, ~, bi] = histcounts(D.thRef, edges);
cnt = accumarray(bi, 1, [numel(ctr) 1]);
f = figure('Visible', 'off', 'Position', [0 0 1300 950]); try, theme(f, 'light'); catch, end
tl = tiledlayout(f, 2, 1, 'TileSpacing', 'compact');
ax1 = nexttile(tl); hold(ax1, 'on'); ax2 = nexttile(tl); hold(ax2, 'on');
for k = 1:numel(show)
    j = find(strcmp(ids, show{k})); S = st{j};
    rmsb = sqrt(accumarray(bi, S.e.^2, [numel(ctr) 1], @mean, NaN));
    plot(ax1, ctr, rmsb, sty{k}, 'Color', pal(k, :), 'LineWidth', lw(k), 'Marker', '.', 'MarkerSize', 10, 'DisplayName', show{k});
    if ~any(strcmp(show{k}, {'orthographic', 'rectilinear', 'stereographic'}))
        rh = (D.ip - S.c) ./ vecnorm(D.ip - S.c, 2, 2); rr = sum(S.res .* rh, 2);
        mr = accumarray(bi, rr, [numel(ctr) 1], @mean, NaN);
        plot(ax2, ctr, mr, sty{k}, 'Color', pal(k, :), 'LineWidth', lw(k), 'Marker', '.', 'MarkerSize', 10, 'DisplayName', show{k});
    end
end
set(ax1, 'YScale', 'log'); grid(ax1, 'on'); xline(ax1, 1, 'k--', '1 rad', 'HandleVisibility', 'off'); xlim(ax1, [0 edges(end)]);
ylabel(ax1, 'RMS (px, log)'); legend(ax1, 'Location', 'eastoutside');
title(ax1, 'RMS reprojection error in 0.05-rad bins of incidence angle (96 images; last bin holds only 15 corners)');
grid(ax2, 'on'); xline(ax2, 1, 'k--', '1 rad', 'HandleVisibility', 'off'); yline(ax2, 0, 'k-', 'HandleVisibility', 'off'); xlim(ax2, [0 edges(end)]);
ylabel(ax2, 'mean radial residual (px)  [+ = model too far out]'); xlabel(ax2, '\theta of detected corner (rad, MATLAB model)');
legend(ax2, 'Location', 'eastoutside');
title(ax2, 'Systematic radial residual vs \theta (stereographic, orthographic, rectilinear omitted: off scale). Bars: corners per bin');
yyaxis(ax2, 'right'); bar(ax2, ctr, cnt, 1, 'FaceColor', [0.6 0.6 0.6], 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
ylabel(ax2, 'corners per bin'); ax2.YAxis(2).Color = [0.4 0.4 0.4];
exportgraphics(f, fullfile(here, 'refit_radial_residual_vs_theta.png'), 'Resolution', 150); close(f);

% (3) residual-vector field (cell means, magnified): best pure model, equisolid (or runner-up), Scaramuzza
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
    plot(ax, D.ip(:, 1), D.ip(:, 2), '.', 'Color', [0.78 0.78 0.78], 'MarkerSize', 2);
    [Cc, hc] = contour(ax, UU, VV, TH, [0.5 1.0], 'k--'); clabel(Cc, hc, 'FontSize', 8);
    mu = accumarray(ic, st{j}.res(:, 1), [], @mean); mv = accumarray(ic, st{j}.res(:, 2), [], @mean);
    quiver(ax, px(okc), py(okc), mag * mu(okc), mag * mv(okc), 0, 'r', 'LineWidth', 1.1, 'MaxHeadSize', 0.4);
    quiver(ax, 120, 2080, mag * 2, 0, 0, 'b', 'LineWidth', 1.8, 'MaxHeadSize', 0.8);
    text(ax, 120 + mag * 2 + 30, 2080, '2 px', 'Color', 'b', 'FontWeight', 'bold');
    rectangle(ax, 'Position', [0.5 0.5 W H]); axis(ax, 'equal'); set(ax, 'YDir', 'reverse'); xlim(ax, [0 W]); ylim(ax, [0 H]);
    title(ax, sprintf('%s: RMS %.3f px (\\theta>1 rad: %.3f px). Cell-mean residual (model - detected) x%g, %d-px cells; dashed: \\theta = 0.5, 1 rad', ...
        M(j).name, st{j}.rms, st{j}.rmsBin(3), mag, cs), 'FontSize', 9);
end
exportgraphics(f, fullfile(here, 'refit_residual_quiver.png'), 'Resolution', 150); close(f);

% (4) fitted r(theta) curves and differences to the Scaramuzza refit, with data coverage
tg = linspace(0, 1.25, 600);
rS = rf_radius('scaramuzza', tg, st{iSc}.xG(6:end));
thCornerS = max(R1.fov(iSc, 1:4)) * pi / 180;
f = figure('Visible', 'off', 'Position', [0 0 1300 1150]); try, theme(f, 'light'); catch, end
tl = tiledlayout(f, 3, 1, 'TileSpacing', 'compact');
ax1 = nexttile(tl); hold(ax1, 'on'); ax2 = nexttile(tl); hold(ax2, 'on'); ax3 = nexttile(tl); hold(ax3, 'on');
yl = [0 0];
for k = 1:numel(show)
    j = find(strcmp(ids, show{k})); rj = rf_radius(M(j).id, tg, st{j}.xG(6:end));
    plot(ax1, tg, rj, sty{k}, 'Color', pal(k, :), 'LineWidth', lw(k), 'DisplayName', show{k});
    if ~any(strcmp(show{k}, {'orthographic', 'rectilinear', 'stereographic'}))
        plot(ax2, tg, rj - rS, sty{k}, 'Color', pal(k, :), 'LineWidth', lw(k), 'DisplayName', show{k});
        yl = [min(yl(1), min(rj - rS)) max(yl(2), max(rj - rS))];
    end
end
for ax = [ax1 ax2 ax3]
    xregion(ax, max(D.thRef), 1.25, 'FaceColor', [0.85 0.85 0.85], 'HandleVisibility', 'off');
    xline(ax, 1, 'k--', '1 rad', 'HandleVisibility', 'off');
    xline(ax, max(D.thRef), 'b-', 'max detected', 'HandleVisibility', 'off');
    xline(ax, thCornerS, 'm-', 'frame corner', 'HandleVisibility', 'off'); grid(ax, 'on'); xlim(ax, [0 1.25]);
end
ylim(ax1, [0 3500]);
ylabel(ax1, 'r (px)'); legend(ax1, 'Location', 'eastoutside'); title(ax1, 'Fitted r(\theta) of each re-calibrated model (grey = beyond the detected corners: extrapolation)');
ylabel(ax2, 'r_{model} - r_{Scaramuzza refit} (px)'); legend(ax2, 'Location', 'eastoutside'); ylim(ax2, yl + [-5 5]);
title(ax2, 'Difference to the Scaramuzza refit (each model with its own f, centre, stretch and poses)');
histogram(ax3, D.thRef, 0:0.025:1.25, 'FaceColor', [0.3 0.5 0.8]); ylabel(ax3, 'detected corners'); xlabel(ax3, '\theta (rad)');
title(ax3, sprintf('Data coverage: %d of %d corners beyond 1 rad; max %.3f rad; frame corner %.3f rad (Scaramuzza refit)', ...
    nnz(D.thRef > 1), numel(D.thRef), max(D.thRef), thCornerS));
exportgraphics(f, fullfile(here, 'refit_r_theta_curves.png'), 'Resolution', 150); close(f);
fprintf('refit_figures: quiver panels %s, magnification x%g; Scaramuzza-refit frame-corner theta %.4f rad\n', strjoin(ids(panels), ', '), mag, thCornerS);

% (5) cross-validation figure (stage 2 results) with a readable y range
if isfile(fullfile(here, 'refit_cv_results.mat'))
    Cv = load(fullfile(here, 'refit_cv_results.mat'), 'CV'); CV = Cv.CV;
    [~, ordcv] = sort([CV.heldRMS]);
    vals = [[CV(ordcv).heldRMSlt05]' [CV(ordcv).heldRMS05to1]' [CV(ordcv).heldRMSgt1]' [CV(ordcv).heldRMS]'];
    f = figure('Visible', 'off', 'Position', [0 0 1500 600]); try, theme(f, 'light'); catch, end
    cats = categorical({CV(ordcv).id}); cats = reordercats(cats, {CV(ordcv).id});
    bar(cats, vals, 'grouped'); set(gca, 'YScale', 'log'); grid on; ylim([0.3 20]);
    legend({'\theta < 0.5 rad', '0.5-1 rad', sprintf('\theta > 1 rad (n=%d)', CV(1).nGt1), 'all held-out'}, 'Location', 'northwest');
    ylabel('held-out RMS (px, log scale)');
    title('Image-wise 5-fold cross-validation (96 images): held-out reprojection RMS, poses of held-out images re-estimated');
    exportgraphics(f, fullfile(here, 'refit_cv_heldout_rms.png'), 'Resolution', 150); close(f);
    fprintf('refit_figures: CV figure redrawn\n');
end
