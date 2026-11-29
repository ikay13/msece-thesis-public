%% refit_stage4_tables.m
% Collects stages 1-3 into one CSV (refit_model_table_all.csv), prints the size of the u^5 departure
% from equisolid along the r(theta) curve, and plots the theta-range dependence of the family k.
here = fileparts(mfilename('fullpath'));
addpath(here);
L = load(fullfile(here, 'refit_results.mat'), 'RES', 'T');
C = load(fullfile(here, 'refit_cv_results.mat'), 'CV', 'JK', 'TR');
S3 = load(fullfile(here, 'refit_stage3_results.mat'), 'OUT', 'di', 'd5f');
T = L.T;
% held-out (CV) columns for the 96-image rows
T.cv_heldout_rms = NaN(height(T), 1); T.cv_heldout_rms_gt1 = NaN(height(T), 1); T.k_se_jackknife = NaN(height(T), 1);
for j = 1:numel(C.CV)
    r = strcmp(T.dataset, '96-image') & strcmp(T.id, C.CV(j).id);
    T.cv_heldout_rms(r) = C.CV(j).heldRMS; T.cv_heldout_rms_gt1(r) = C.CV(j).heldRMSgt1;
end
for k = 1:numel(C.JK)
    r = strcmp(T.dataset, '96-image') & strcmp(T.id, C.JK(k).id);
    if isfield(C.JK(k), 'sek') && ~isempty(C.JK(k).sek), T.k_se_jackknife(r) = C.JK(k).sek; end
end
% append equisolid + d5 u^5 rows (stage 3); CV/jackknife only for 96
names = {'96-image', '68-image'};
for d = 1:2
    S = S3.OUT(d).S5;
    row = {names{d}, 'equisolid5', 'equisolid+d5*u^5, u=2sin(th/2)', 2, false, S.rms, S.meanNorm, S.maxAbs, S.rmsBin(1), S.rmsBin(2), S.rmsBin(3), ...
        S.nBin(1), S.nBin(2), S.nBin(3), S.f, S.fSE, S.fSErob, NaN, NaN, NaN, NaN, NaN, NaN, S.c(1), S.c(2), S.Sm(1, 1), S.Sm(1, 2), S.Sm(2, 1), ...
        S.AIC, S.BIC, NaN, NaN, 3, NaN, NaN, NaN, NaN, NaN};
    T = [T; cell2table(row, 'VariableNames', T.Properties.VariableNames)]; %#ok<AGROW>
end
for d = 1:2   % recompute dAIC/dBIC within each dataset including the new model
    r = strcmp(T.dataset, names{d});
    T.dAIC(r) = T.AIC(r) - min(T.AIC(r)); T.dBIC(r) = T.BIC(r) - min(T.BIC(r));
end
writetable(T, fullfile(here, 'refit_model_table_all.csv'));
fprintf('wrote refit_model_table_all.csv (%d rows)\n', height(T));
fprintf('%-10s %-14s %8s %8s %8s %8s %8s %9s %9s\n', 'dataset', 'id', 'RMS', '<0.5', '0.5-1', '>1', 'heldout', 'dAIC', 'dBIC');
for i = 1:height(T)
    fprintf('%-10s %-14s %8.4f %8.4f %8.4f %8.4f %8.4f %9.1f %9.1f\n', T.dataset{i}, T.id{i}, T.rms_px(i), T.rms_lt0p5(i), T.rms_0p5to1(i), T.rms_gt1(i), ...
        T.cv_heldout_rms(i), T.dAIC(i), T.dBIC(i));
end

% size of the u^5 departure from equisolid along r(theta) (96-image fit)
S = S3.OUT(1).S5; f = S.f; d5 = S.xG(7);
th = [0.3 0.5 0.7 0.8 0.9 1.0 1.0379 1.1414];
u = 2 * sin(th / 2); dr = f * d5 * u.^5;
drdth = f * (cos(th / 2) + 5 * d5 * u.^4 .* cos(th / 2));     % d r / d theta of the full model
fprintf('\nequisolid+d5 u^5 (96-image): f = %.3f px, d5 = %.5f. Correction term f*d5*u^5 and the equivalent angle:\n', f, d5);
for i = 1:numel(th)
    fprintf('  theta %.4f rad (%.2f deg): f*d5*u^5 = %7.3f px  ~ %.4f deg\n', th(i), rad2deg(th(i)), dr(i), rad2deg(dr(i) / drdth(i)));
end

% figure: family k vs theta range used
TR = C.TR(arrayfun(@(t) ~isempty(t.id), C.TR));
fg = figure('Visible', 'off', 'Position', [0 0 900 500]); try, theme(fg, 'light'); catch, end
hold on; grid on;
lims = [TR.lim]; xl = lims; xl(isinf(xl)) = 1.0379;
for id = {'sine', 'tangent'}
    s = strcmp({TR.id}, id{1});
    k = [TR(s).k]; q = [TR(s).q]; seq = [TR(s).qSErob];
    sek = seq ./ (2 * sqrt(abs(q)));
    errorbar(xl(s), k, 1.96 * sek, '-o', 'LineWidth', 1.4, 'DisplayName', sprintf('%s family k (95%% CI, cluster-robust)', id{1}));
end
yline(0.5, 'r--', 'equisolid (sine k = 0.5)', 'HandleVisibility', 'off'); yline(0, 'k-', 'equidistant (k = 0)', 'HandleVisibility', 'off');
xlabel('upper limit of \theta_{ref} used in the fit (rad; rightmost = all corners, max 1.038)'); ylabel('fitted k');
title('Family parameter vs angular range of the data (96 images, full re-calibration each time)');
legend('Location', 'east'); ylim([-0.45 0.6]);
exportgraphics(fg, fullfile(here, 'refit_k_vs_theta_range.png'), 'Resolution', 150); close(fg);
fprintf('figure refit_k_vs_theta_range.png written\n');
