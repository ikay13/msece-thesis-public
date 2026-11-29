%% refit_stage3_followup.m
% Follow-ups to stages 1-2 (loads refit_results.mat and refit_cv_results.mat):
%  (a) where the departure from equisolid sits: KB2 / equisolid2 coefficients vs the equisolid Taylor
%      series (2 sin(th/2) = th - th^3/24 + th^5/1920 - ...), and a new 2-parameter model
%      equisolid + d5*u^5 (u = 2 sin(th/2)) fitted, cross-validated and jackknifed like the others;
%  (b) model-error component sqrt(RMS^2 - RMS_Scaramuzza^2) per model;
%  (c) coverage of the frame: which parts of the image lie beyond 1 rad / beyond the detected corners.
here = fileparts(mfilename('fullpath'));
addpath(here);
t00 = tic;
fprintf('refit_stage3_followup | %s\n', char(datetime('now')));
L = load(fullfile(here, 'refit_results.mat'), 'RES'); C = load(fullfile(here, 'refit_cv_results.mat'), 'fold');
W = 3840; H = 2160;
M5 = struct('id', 'equisolid5', 'name', 'equisolid+d5*u^5, u=2sin(th/2)', 'np', 2, 'seed', [2000 0], 'mpScale', [10 0.001], 'core', false, 'pure', false);
OUT = struct();
for d = 1:2
    R = L.RES(d); D = R.D; M = R.M; st = R.stats; fits = R.fits; ids = {M.id};
    jE = find(strcmp(ids, 'equisolid')); jS = find(strcmp(ids, 'scaramuzza'));
    jK2 = find(strcmp(ids, 'kb2')); jE2 = find(strcmp(ids, 'equisolid2'));
    fprintf('\n######## %s\n', R.name);
    % (a) Taylor comparison
    S = st{jK2}; z = @(v, ref, se) (v - ref) / se;
    fprintf('KB2 r = f(th + k1 th^3 + k2 th^5): k1 %.5f (rob SE %.5f) vs equisolid -1/24 = %.5f -> z %.1f; vs equidistant 0 -> z %.1f\n', ...
        S.xG(7), S.seGrob(7), -1 / 24, z(S.xG(7), -1 / 24, S.seGrob(7)), z(S.xG(7), 0, S.seGrob(7)));
    fprintf('                                    k2 %.5f (rob SE %.5f) vs equisolid 1/1920 = %.5f -> z %.1f\n', S.xG(8), S.seGrob(8), 1 / 1920, z(S.xG(8), 1 / 1920, S.seGrob(8)));
    S = st{jE2};
    fprintf('equisolid2 r = f(u + d1 u^3 + d2 u^5): d1 %.5f (rob SE %.5f) z vs 0 %.1f | d2 %.5f (rob SE %.5f) z vs 0 %.1f\n', ...
        S.xG(7), S.seGrob(7), z(S.xG(7), 0, S.seGrob(7)), S.xG(8), S.seGrob(8), z(S.xG(8), 0, S.seGrob(8)));
    % equisolid + d5 u^5, started at the equisolid optimum (d5 = 0)
    xE = fits{jE}.x; x0 = [xE(1:6); 0; xE(7:end)];
    free = true(size(x0)); free(5) = false;
    F = rf_fit(D, M5, x0, free, 1500); S5 = rf_stats(F, D, M5, true);
    AIC = [cellfun(@(s) s.AIC, st); S5.AIC]; BIC = [cellfun(@(s) s.BIC, st); S5.BIC];
    fprintf('%s: RMS %.4f, mean %.4f, max %.3f | bins %.4f %.4f %.4f | f %.3f (%.3f|%.3f) d5 %.5f (%.5f|%.5f) | dAIC %.1f dBIC %.1f | iter %d ex %d\n', ...
        M5.name, S5.rms, S5.meanNorm, S5.maxAbs, S5.rmsBin, S5.f, S5.fSE, S5.fSErob, S5.xG(7), S5.seG(7), S5.seGrob(7), ...
        S5.AIC - min(AIC), S5.BIC - min(BIC), F.iterations, F.exitflag);
    fprintf('  vs pure equisolid: chi2(1) = %.1f (RMS %.4f -> %.4f); vs equisolid2 (adds d1 u^3): chi2(1) = %.1f\n', ...
        (st{jE}.SSR - S5.SSR) / S5.sigma2, st{jE}.rms, S5.rms, (S5.SSR - st{jE2}.SSR) / st{jE2}.sigma2);
    % FOV readout for the new model
    c = S5.c; P = [0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5; 0.5 c(2); W + 0.5 c(2); c(1) 0.5; c(1) H + 0.5];
    [thP, ray] = rf_theta_of_pixel(P, S5.xG, M5);
    ang = @(i1, i2) acosd(max(-1, min(1, dot(ray(i1, :), ray(i2, :)))));
    fprintf('  frame-corner theta TL/TR/BL/BR %.3f/%.3f/%.3f/%.3f deg | HFOV %.3f VFOV %.3f DFOV(TL-BR) %.3f deg\n', rad2deg(thP(1:4)), ang(5, 6), ang(7, 8), ang(1, 4));
    OUT(d).S5 = S5; OUT(d).x5 = F.x;
    % (b) model-error component
    fprintf('model-error component sqrt(RMS^2 - RMS_Scaramuzza^2), px (all | theta>1 rad bin):\n');
    rs = st{jS}.rms; rs3 = st{jS}.rmsBin(3); line = '';
    for j = 1:numel(M)
        line = [line sprintf('  %s %.3f|%.3f', ids{j}, sqrt(max(0, st{j}.rms^2 - rs^2)), sqrt(max(0, st{j}.rmsBin(3)^2 - rs3^2)))]; %#ok<AGROW>
        if mod(j, 5) == 0, fprintf('%s\n', line); line = ''; end
    end
    fprintf('%s  equisolid5 %.3f|%.3f\n', line, sqrt(max(0, S5.rms^2 - rs^2)), sqrt(max(0, S5.rmsBin(3)^2 - rs3^2)));
    % (c) coverage of the frame (MATLAB model of this dataset)
    a = D.a; [UU, VV] = meshgrid(2:4:W, 2:4:H);
    uv = (D.Sm0 \ ([UU(:) VV(:)] - D.c0)')'; rg = hypot(uv(:, 1), uv(:, 2));
    TH = atan2(rg, a(1) + a(2) * rg.^2 + a(3) * rg.^3 + a(4) * rg.^4);
    thmax = max(D.thRef);
    fprintf('frame area with theta > 1 rad: %.2f%%; beyond max detected theta (%.4f rad): %.2f%%; > 0.9 rad: %.2f%%\n', ...
        100 * mean(TH > 1), thmax, 100 * mean(TH > thmax), 100 * mean(TH > 0.9));
    q = {'TL', D.ip(:, 1) < D.c0(1) & D.ip(:, 2) < D.c0(2); 'TR', D.ip(:, 1) >= D.c0(1) & D.ip(:, 2) < D.c0(2); ...
         'BL', D.ip(:, 1) < D.c0(1) & D.ip(:, 2) >= D.c0(2); 'BR', D.ip(:, 1) >= D.c0(1) & D.ip(:, 2) >= D.c0(2)};
    thC = R.thCornersMATLAB; line = 'per quadrant max detected theta vs frame-corner theta (rad):';
    for k = 1:4, line = [line sprintf(' %s %.4f/%.4f', q{k, 1}, max(D.thRef(q{k, 2})), thC(k))]; end %#ok<AGROW>
    fprintf('%s\n', line);
    % along the horizontal / vertical through the centre: edge theta vs detected
    [~, iL] = min(abs(VV(:) - D.c0(2)) + abs(UU(:) - 2)); [~, iR] = min(abs(VV(:) - D.c0(2)) + abs(UU(:) - (W - 2)));
    fprintf('theta at left/right frame edge on the centre row: %.4f / %.4f rad (all below 1 rad)\n', TH(iL), TH(iR));
end

% CV and jackknife of d5 on the 96-image data (same folds as stage 2)
R = L.RES(1); D = R.D; fold = C.fold; xF = OUT(1).x5; nG = 7;
eAll = []; thAll = []; d5f = NaN(5, 1);
for k = 1:5
    tr = find(fold ~= k); te = find(fold == k);
    Dtr = rf_subset(D, tr); E = reshape(xF(nG + 1:end), 6, []);
    x0 = [xF(1:nG); reshape(E(:, tr), [], 1)]; free = true(size(x0)); free(5) = false;
    Ftr = rf_fit(Dtr, M5, x0, free, 1500); d5f(k) = Ftr.x(7);
    Dte = rf_subset(D, te); xte = [Ftr.x(1:nG); reshape(Dte.ext0', [], 1)];
    Fte = rf_fit(Dte, M5, xte, [false(nG, 1); true(6 * Dte.nImg, 1)], 1500); Ste = rf_stats(Fte, Dte, M5, false);
    eAll = [eAll; Ste.e]; thAll = [thAll; Dte.thRef]; %#ok<AGROW>
end
fprintf('\nCV (96, same folds) %s: held-out RMS %.4f | th<0.5 %.4f | 0.5-1 %.4f | th>1 %.4f | per-fold d5 %s\n', M5.name, sqrt(mean(eAll.^2)), ...
    sqrt(mean(eAll(thAll < 0.5).^2)), sqrt(mean(eAll(thAll >= 0.5 & thAll <= 1).^2)), sqrt(mean(eAll(thAll > 1).^2)), mat2str(d5f', 5));
E = reshape(xF(nG + 1:end), 6, []); di = NaN(D.nImg, 1);
for i = 1:D.nImg
    keep = setdiff(1:D.nImg, i); Ds = rf_subset(D, keep);
    x0 = [xF(1:nG); reshape(E(:, keep), [], 1)]; free = true(size(x0)); free(5) = false;
    F = rf_fit(Ds, M5, x0, free, 1500); di(i) = F.x(7);
end
n = D.nImg;
fprintf('JACKKNIFE d5 = %.5f, SE_jk %.5f (formal %.5f, robust %.5f); range %.5f..%.5f\n', xF(7), sqrt((n - 1) / n * sum((di - mean(di)).^2)), ...
    OUT(1).S5.seG(7), OUT(1).S5.seGrob(7), min(di), max(di));
save(fullfile(here, 'refit_stage3_results.mat'), 'OUT', 'di', 'd5f', '-v7');
fprintf('done %.1f s\n', toc(t00));
