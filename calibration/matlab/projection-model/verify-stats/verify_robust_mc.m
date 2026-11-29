%% verify_robust_mc.m
% The curve approach's "full-covariance" Monte Carlo uses the iid (formal) covariance of the bundle.
% Here the same curve quantities are propagated with (a) the iid covariance and (b) the cluster-robust
% (by image) sandwich covariance of the Scaramuzza bundle refit stored in refit_results.mat
% (that refit reproduces MATLAB's solution: RMS 0.5817 / 0.5806 px). (a) should reproduce the curve's
% numbers; (b) is the image-clustered version. A delete-group jackknife of estimateFisheyeParameters
% was attempted in verify_stats.m but one calibration took 319 s, so it was skipped.
here = fileparts(mfilename('fullpath'));
base = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..');
refitDir = fullfile(base, 'matlab', 'projection-model', 'refit');
t00 = tic;
fprintf('verify_robust_mc | %s\n', char(datetime('now')));
W = 3840; H = 2160; NMC = 1500; thG = 10:0.5:65;
L = load(fullfile(refitDir, 'refit_results.mat'), 'RES');
out = struct();
for d = 1:2
    R = L.RES(d); ids = {R.M.id}; jS = find(strcmp(ids, 'scaramuzza')); S = R.stats{jS};
    xG = S.xG(:); free = ~isnan(diag(S.covG));
    nm = {'cx', 'cy', 's11', 'symS', 'antS', 'b0', 'b1', 'b2', 'b3'};
    rat = sqrt(diag(S.covGrob)) ./ sqrt(diag(S.covG));
    fprintf('\n######## %s: SE robust/iid per global param: %s\n', R.name, strjoin(arrayfun(@(i) sprintf('%s %.2f', nm{i}, rat(i)), find(free)', 'UniformOutput', false), ', '));
    Pdata = R.D.ip;
    Q0 = local_quant(xG, Pdata, W, H, thG);
    fprintf('point values: kFrameA0 %.4f kDataA0 %.4f kFrameFree %.4f kDataFree %.4f dDataMax %.2f d1rad %.2f dFrame %.2f thTL %.3f\n', ...
        Q0.kFrameA0, Q0.kDataA0, Q0.kFrameFree, Q0.kDataFree, Q0.dDataMax, Q0.d1rad, Q0.dFrame, Q0.thTLdeg);
    covs = {'iid (formal)', S.covG; 'cluster-robust by image', S.covGrob};
    for t = 1:2
        C = covs{t, 2}(free, free); C = (C + C') / 2;
        [V, E] = eig(C); E = max(diag(E), 0); A = V * diag(sqrt(E));
        rng(11 + t, 'twister');
        Z = randn(nnz(free), NMC);
        fn = {'kFrameA0', 'kDataA0', 'kFrameFree', 'kDataFree', 'dDataMax', 'd1rad', 'dFrame', 'thTLdeg', 'kSec20', 'kSec40', 'kSec57', 'kSec65', 'a0'};
        V1 = NaN(NMC, numel(fn)); DG = NaN(NMC, numel(thG));
        for m = 1:NMC
            x = xG; x(free) = x(free) + A * Z(:, m);
            try
                Q = local_quant(x, Pdata, W, H, thG);
                V1(m, :) = cellfun(@(f) Q.(f), fn); DG(m, :) = Q.dGrid;
            catch
            end
        end
        ok = all(isfinite(V1), 2);
        fprintf('MC %-24s %d/%d valid draws\n', covs{t, 1}, nnz(ok), NMC);
        for i = 1:numel(fn)
            v = V1(ok, i); pc = pct(v, [2.5 97.5]);
            fprintf('   %-10s mean %10.4f  sd %8.4f  95%% [%10.4f, %10.4f]\n', fn{i}, mean(v), std(v), pc);
        end
        lo = pct(DG(ok, :), 2.5); hi = pct(DG(ok, :), 97.5);
        exc = lo > 0 | hi < 0; on = NaN;
        for i = 1:numel(exc), if all(exc(i:end)), on = thG(i); break; end, end
        hw = (hi - lo) / 2; iD = find(thG <= rad2deg(Q0.thD), 1, 'last');
        fprintf('   d band half-width at 30/40/50/59 deg: %.2f %.2f %.2f %.2f px; at data max grid point %.1f deg: %.2f px; at 65 deg: %.2f px\n', ...
            hw(thG == 30), hw(thG == 40), hw(thG == 50), hw(thG == 59), thG(iD), hw(iD), hw(end));
        fprintf('   95%% band of d excludes 0 (equisolid) from %.1f deg to 65 deg; fraction of 10..data-max grid inside: %.0f %%\n', on, 100 * mean(~exc(1:iD)));
        out(d).(sprintf('V%d', t)) = V1; out(d).(sprintf('DG%d', t)) = DG;
    end
end
save(fullfile(here, 'verify_robust_mc.mat'), 'out', 'thG', 'NMC');
fprintf('done %.1f s\n', toc(t00));

function Q = local_quant(xG, Pdata, W, H, thGridDeg)
c = xG(1:2)'; Sm = [xG(3) xG(4) + xG(5); xG(4) - xG(5) 1];
a = [2000 * xG(6), xG(7) / 2000, xG(8) / 2000^2, xG(9) / 2000^3]; a0 = a(1);
zf = @(r) a(1) + a(2) * r.^2 + a(3) * r.^3 + a(4) * r.^4;
rhof = @(P) vecnorm(Sm \ (P - c)', 2, 1)';
rhoF = max(rhof([0.5 0.5; W + 0.5 0.5; 0.5 H + 0.5; W + 0.5 H + 0.5]));
rhoD = max(rhof(Pdata));
o = optimset('TolX', 1e-10);
Q.kFrameA0 = local_fitk(rhoF, false, zf, a0, o); Q.kDataA0 = local_fitk(rhoD, false, zf, a0, o);
Q.kFrameFree = local_fitk(rhoF, true, zf, a0, o); Q.kDataFree = local_fitk(rhoD, true, zf, a0, o);
Q.a0 = a0;
rg = linspace(0, rhoF * 1.03, 20001); thv = atan2(rg, zf(rg));
if any(diff(thv) <= 0), error('nonmonotonic'); end
rp = @(thr) interp1(thv, rg, thr);
thD = atan2(rhoD, zf(rhoD)); thF = atan2(rhoF, zf(rhoF));
Q.thTLdeg = rad2deg(thF); Q.thD = thD;
dfun = @(thr) rp(thr) - 2 * a0 * sin(thr / 2);
Q.dDataMax = dfun(thD); Q.d1rad = dfun(1); Q.dFrame = dfun(thF); Q.dGrid = dfun(deg2rad(thGridDeg));
sec = @(thr) local_secant(thr, rp(thr), a0);
Q.kSec20 = sec(deg2rad(20)); Q.kSec40 = sec(deg2rad(40)); Q.kSec57 = sec(1); Q.kSec65 = sec(deg2rad(65));
end

function q = pct(v, p)
% percentiles along dim 1 (linear interpolation between order statistics, MATLAB prctile convention)
v = sort(v, 1); n = size(v, 1); q = zeros(numel(p), size(v, 2));
for i = 1:numel(p)
    h = n * p(i) / 100 + 0.5; h = min(max(h, 1), n); lo = floor(h); hi = min(lo + 1, n);
    q(i, :) = v(lo, :) + (h - lo) * (v(hi, :) - v(lo, :));
end
end

function y = gsin(th, s)
if s > 1e-12, k = sqrt(s); y = sin(k * th) / k;
elseif s < -1e-12, k = sqrt(-s); y = sinh(k * th) / k;
else, y = th; end
end

function k = local_fitk(rmax, freeF, zf, a0, o)
rg = linspace(0, rmax, 4001); th = atan2(rg, zf(rg));
if freeF
    obj = @(s) local_sse_free(s, th, rg);
else
    obj = @(s) sum((a0 * gsin(th, s) - rg).^2);
end
s = fminbnd(obj, -0.5, 1, o); k = sign(s) * sqrt(abs(s));
end

function e = local_sse_free(s, th, rg)
g = gsin(th, s); f = (g * rg') / (g * g'); e = sum((f * g - rg).^2);
end

function k = local_secant(th, r, a0)
s = fzero(@(s) a0 * gsin(th, s) - r, [-0.5 1]); k = sign(s) * sqrt(abs(s));
end
