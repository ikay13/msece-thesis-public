%% refit_stage2_cv.m
% Stage 2 of the projection-model refit (96-image data, loads refit_results.mat from stage 1):
%  (a) image-wise 5-fold cross-validation: fit each model on 4/5 of the images (all intrinsics +
%      those images' extrinsics), then freeze the intrinsics and estimate only the 6-dof pose of
%      each held-out image; report held-out RMS overall and for theta > 1 rad corners.
%  (b) delete-one-image jackknife of the family parameter k (sine and tangent families) and of
%      the extra radial term of KB1 / equisolid+d1, as an honest (image-clustered) uncertainty.
% Training fits start from the stage-1 full-data solution (warm start; only an initial guess).
here = fileparts(mfilename('fullpath'));
addpath(here);
t00 = tic;
fprintf('refit_stage2_cv | %s\n', char(datetime('now')));
L = load(fullfile(here, 'refit_results.mat'), 'RES');
R1 = L.RES(1); D = R1.D; M = R1.M; st = R1.stats; fits = R1.fits; nM = numel(M); ids = {M.id};
rng(20261117, 'twister');
perm = randperm(D.nImg); fold = zeros(D.nImg, 1); fold(perm) = mod(0:D.nImg - 1, 5) + 1;
fprintf('5 folds of images, sizes %s\n', mat2str(accumarray(fold, 1)'));

% ---------------- (a) cross-validation
cvList = 1:nM;
CV = struct();
for j = cvList
    Mj = M(j); nG = 5 + Mj.np; xFull = fits{j}.x;
    eAll = []; thAll = []; trRMS = zeros(5, 1); teRMS = zeros(5, 1); kf = NaN(5, 1); ff = NaN(5, 1); tj = tic;
    for k = 1:5
        tr = find(fold ~= k); te = find(fold == k);
        Dtr = rf_subset(D, tr);
        E = reshape(xFull(nG + 1:end), 6, []);
        x0 = [xFull(1:nG); reshape(E(:, tr), [], 1)];
        free = true(size(x0)); free(5) = false;           % stretch/roll gauge fixed as in stage 1
        Ftr = rf_fit(Dtr, Mj, x0, free, 1500);
        Str = rf_stats(Ftr, Dtr, Mj, false);
        trRMS(k) = Str.rms; ff(k) = Str.f;
        if any(strcmp(Mj.id, {'sine', 'tangent'})), kf(k) = Ftr.x(7); end      % q = k^2
        if any(strcmp(Mj.id, {'kb1', 'equisolid1'})), kf(k) = Ftr.x(7); end
        Dte = rf_subset(D, te);
        xte = [Ftr.x(1:nG); reshape(Dte.ext0', [], 1)];
        Fte = rf_fit(Dte, Mj, xte, [false(nG, 1); true(6 * Dte.nImg, 1)], 1500);
        Ste = rf_stats(Fte, Dte, Mj, false);
        teRMS(k) = Ste.rms; eAll = [eAll; Ste.e]; thAll = [thAll; Dte.thRef]; %#ok<AGROW>
    end
    CV(j).id = Mj.id; CV(j).trRMS = trRMS; CV(j).teRMS = teRMS; CV(j).kfold = kf; CV(j).ffold = ff;
    CV(j).heldRMS = sqrt(mean(eAll.^2)); CV(j).heldMean = mean(eAll);
    CV(j).heldRMSgt1 = sqrt(mean(eAll(thAll > 1).^2)); CV(j).nGt1 = nnz(thAll > 1);
    CV(j).heldRMS05to1 = sqrt(mean(eAll(thAll >= 0.5 & thAll <= 1).^2)); CV(j).heldRMSlt05 = sqrt(mean(eAll(thAll < 0.5).^2));
    CV(j).time = toc(tj);
end
fprintf('\nCROSS-VALIDATION (image-wise 5-fold; held-out poses re-estimated with frozen intrinsics)\n');
fprintf('%-37s %8s %8s | %8s %8s %8s %8s | %8s | %s\n', 'model', 'fullRMS', 'trainRMS', 'heldRMS', 'th<0.5', '0.5-1', 'th>1', 'fold-sd', 'sec');
[~, ordcv] = sort([CV(cvList).heldRMS]);
for j = cvList(ordcv)
    fprintf('%-37s %8.4f %8.4f | %8.4f %8.4f %8.4f %8.4f | %8.4f | %.0f\n', M(j).name, st{j}.rms, mean(CV(j).trRMS), CV(j).heldRMS, ...
        CV(j).heldRMSlt05, CV(j).heldRMS05to1, CV(j).heldRMSgt1, std(CV(j).teRMS), CV(j).time);
end
fprintf('(held-out theta>1 rad corners pooled over folds: n = %d)\n', CV(cvList(1)).nGt1);
top4 = cvList(ordcv(1:4));
fprintf('top 4 by held-out RMS: %s\n', strjoin(ids(top4), ', '));
for id = {'sine', 'tangent'}
    j = find(strcmp(ids, id{1})); q = CV(j).kfold; G = 5;
    kq = sign(q) .* sqrt(abs(q));
    fprintf('%s family per-fold q = %s ; k = %s ; delete-a-fold jackknife SE: q %.5f, k %.4f\n', id{1}, mat2str(q', 5), mat2str(kq', 4), ...
        sqrt((G - 1) / G * sum((q - mean(q)).^2)), sqrt((G - 1) / G * sum((kq - mean(kq)).^2)));
end
for id = {'kb1', 'equisolid1'}
    j = find(strcmp(ids, id{1})); q = CV(j).kfold; G = 5;
    fprintf('%s per-fold extra coefficient = %s ; delete-a-fold jackknife SE %.5f\n', id{1}, mat2str(q', 5), sqrt((G - 1) / G * sum((q - mean(q)).^2)));
end
fprintf('elapsed %.1f s\n', toc(t00));

% ---------------- (b) delete-one-image jackknife
JK = struct();
jkList = {'sine', 'tangent', 'kb1', 'equisolid1'};
for kk = 1:numel(jkList)
    j = find(strcmp(ids, jkList{kk})); Mj = M(j); nG = 5 + Mj.np; xFull = fits{j}.x;
    E = reshape(xFull(nG + 1:end), 6, []);
    qi = NaN(D.nImg, 1); fi = NaN(D.nImg, 1); tj = tic;
    for i = 1:D.nImg
        keep = setdiff(1:D.nImg, i);
        Ds = rf_subset(D, keep);
        x0 = [xFull(1:nG); reshape(E(:, keep), [], 1)];
        free = true(size(x0)); free(5) = false;
        F = rf_fit(Ds, Mj, x0, free, 1500);
        qi(i) = F.x(7); fi(i) = F.x(6);
    end
    n = D.nImg; qhat = xFull(7);
    seq = sqrt((n - 1) / n * sum((qi - mean(qi)).^2)); sef = sqrt((n - 1) / n * sum((fi - mean(fi)).^2));
    JK(kk).id = jkList{kk}; JK(kk).q = qi; JK(kk).f = fi; JK(kk).seq = seq; JK(kk).sef = sef;
    if any(strcmp(jkList{kk}, {'sine', 'tangent'}))
        ki = sign(qi) .* sqrt(abs(qi)); sek = sqrt((n - 1) / n * sum((ki - mean(ki)).^2));
        JK(kk).k = ki; JK(kk).sek = sek;
        fprintf('JACKKNIFE %-8s q = %.5f, SE_jk %.5f (formal %.5f, robust %.5f) | k = %.4f, SE_jk %.4f | f SE_jk %.3f px | range k %.4f..%.4f | %.0f s\n', ...
            jkList{kk}, qhat, seq, st{j}.qSE, st{j}.qSErob, sign(qhat) * sqrt(abs(qhat)), sek, sef, min(ki), max(ki), toc(tj));
    else
        fprintf('JACKKNIFE %-10s extra coef = %.6f, SE_jk %.6f (formal %.6f, robust %.6f) | f SE_jk %.3f px | %.0f s\n', ...
            jkList{kk}, qhat, seq, st{j}.seG(7), st{j}.seGrob(7), sef, toc(tj));
    end
end
% ---------------- (c) multi-start check of the stage-1 optima (different starting extrinsics/centre)
fprintf('\nMULTI-START: refit from the sine-family and the tangent-family solutions (model params re-seeded)\n');
MS = struct(); jS = find(strcmp(ids, 'sine')); jT = find(strcmp(ids, 'tangent'));
for j = 1:nM
    Mj = M(j); nG = 5 + Mj.np; r = NaN(1, 2); src = [jS jT];
    for s = 1:2
        xs0 = fits{src(s)}.x; ns = 5 + M(src(s)).np;
        x0 = [xs0(1:5); R1.mp0{j}(:); xs0(ns + 1:end)];
        if j == src(s), x0 = fits{j}.x; end
        free = true(size(x0)); free(5) = false;
        F = rf_fit(D, Mj, x0, free, 1500); r(s) = sqrt(mean(sum(reshape(F.res, [], 2).^2, 2)));
    end
    MS(j).id = Mj.id; MS(j).rms = r;
    fprintf('  %-37s stage-1 RMS %.5f | from sine sol. %.5f | from tangent sol. %.5f\n', Mj.name, st{j}.rms, r);
end

% ---------------- (d) does the fitted family parameter depend on the theta range used?
fprintf('\nTHETA-RANGE CHECK: family fits using only corners with theta_ref < limit (images with < 8 such corners dropped)\n');
TR = struct(); lims = [0.6 0.8 0.9 0.95 Inf];
for id = {'sine', 'tangent'}
    j = find(strcmp(ids, id{1})); Mj = M(j); nG = 5 + Mj.np; xFull = fits{j}.x; E = reshape(xFull(nG + 1:end), 6, []);
    for L = 1:numel(lims)
        [Ds, kept] = rf_subset_points(D, D.thRef < lims(L), 8);
        x0 = [xFull(1:nG); reshape(E(:, kept), [], 1)];
        free = true(size(x0)); free(5) = false;
        F = rf_fit(Ds, Mj, x0, free, 1500); Sx = rf_stats(F, Ds, Mj, true);
        TR(end + 1).id = id{1}; TR(end).lim = lims(L); TR(end).q = Sx.q; TR(end).qSErob = Sx.qSErob; TR(end).k = Sx.k; %#ok<SAGROW>
        fprintf('  %-8s theta < %-5.2f: %4d corners, %2d images | k %.4f (robust SE %.4f), q %.5f | f %.2f | RMS %.4f\n', id{1}, lims(L), ...
            size(Ds.ip, 1), Ds.nImg, Sx.k, Sx.kSErob, Sx.q, Sx.f, Sx.rms);
    end
end
save(fullfile(here, 'refit_cv_results.mat'), 'CV', 'JK', 'fold', 'MS', 'TR', '-v7');

% ---------------- figure: held-out RMS
f = figure('Visible', 'off', 'Position', [0 0 1500 600]); try, theme(f, 'light'); catch, end
vals = [[CV(cvList(ordcv)).heldRMSlt05]' [CV(cvList(ordcv)).heldRMS05to1]' [CV(cvList(ordcv)).heldRMSgt1]' [CV(cvList(ordcv)).heldRMS]'];
cats = categorical(ids(cvList(ordcv))); cats = reordercats(cats, ids(cvList(ordcv)));
bar(cats, vals, 'grouped'); set(gca, 'YScale', 'log'); grid on;
legend({'\theta < 0.5 rad', '0.5-1 rad', '\theta > 1 rad', 'all held-out'}, 'Location', 'northwest');
ylabel('held-out RMS (px, log scale)'); title('Image-wise 5-fold cross-validation (96 images): held-out reprojection RMS');
exportgraphics(f, fullfile(here, 'refit_cv_heldout_rms.png'), 'Resolution', 150); close(f);
fprintf('done, total %.1f s\n', toc(t00));
