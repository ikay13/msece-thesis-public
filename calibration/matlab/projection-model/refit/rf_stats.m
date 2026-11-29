function S = rf_stats(F, D, M, withCov)
%RF_STATS Residual statistics, theta-binned RMS, AIC/BIC and (optionally) parameter standard errors.
% RMS = sqrt(mean(du^2 + dv^2)) over points (Euclidean). Bins use D.thRef (model-independent).
N = size(D.ip, 1);
du = F.res(1:N); dv = F.res(N + 1:end); e = hypot(du, dv);
S.res = [du dv]; S.e = e;
S.rms = sqrt(mean(e.^2)); S.meanNorm = mean(e); S.maxAbs = max(e);
edges = [0 0.5 1 Inf];
for b = 1:3
    in = D.thRef >= edges(b) & D.thRef < edges(b + 1);
    S.nBin(b) = nnz(in); S.rmsBin(b) = sqrt(mean(e(in).^2));
end
m = 2 * N; p = numel(F.fi); SSR = sum(F.res.^2);
S.SSR = SSR; S.m = m; S.p = p; S.sigma2 = SSR / (m - p);
S.AIC = m * log(SSR / m) + 2 * p; S.BIC = m * log(SSR / m) + p * log(m);
nG = 5 + M.np; S.xG = F.x(1:nG);
S.seG = NaN(nG, 1); S.seGrob = NaN(nG, 1); S.covG = NaN(nG); S.covGrob = NaN(nG); S.condJtJ = NaN;
if withCov
    J = F.J; JtJ = full(J' * J);
    ws = warning('off', 'MATLAB:nearlySingularMatrix'); B = JtJ \ eye(size(JtJ)); warning(ws);
    gsel = find(F.fi <= nG); gidx = F.fi(gsel);
    S.covG(gidx, gidx) = S.sigma2 * B(gsel, gsel);
    Bg = B(gsel, :); H = zeros(numel(gsel));
    for i = 1:D.nImg
        ii = find(D.img == i); rr = [ii; N + ii];
        h = Bg * (J(rr, :)' * F.res(rr)); H = H + h * h';
    end
    G = D.nImg; S.covGrob(gidx, gidx) = H * G / (G - 1);
    S.seG = sqrt(diag(S.covG)); S.seGrob = sqrt(diag(S.covGrob));
    S.condJtJ = cond(JtJ);
end
% model-specific readouts
mp = S.xG(6:end);
if strcmp(M.id, 'scaramuzza')
    S.f = 2000 * mp(1); S.fSE = 2000 * S.seG(6); S.fSErob = 2000 * S.seGrob(6);
    S.a = [2000 * mp(1), mp(2) / 2000, mp(3) / 2000^2, mp(4) / 2000^3];
else
    S.f = mp(1); S.fSE = S.seG(6); S.fSErob = S.seGrob(6); S.a = [];
end
S.q = NaN; S.qSE = NaN; S.qSErob = NaN; S.k = NaN; S.kSE = NaN; S.kSErob = NaN;
if any(strcmp(M.id, {'sine', 'tangent'}))
    S.q = mp(2); S.qSE = S.seG(7); S.qSErob = S.seGrob(7);
    S.k = sign(S.q) * sqrt(abs(S.q));
    S.kSE = S.qSE / (2 * sqrt(abs(S.q))); S.kSErob = S.qSErob / (2 * sqrt(abs(S.q)));
end
S.c = S.xG(1:2)'; S.Sm = [S.xG(3) S.xG(4) + S.xG(5); S.xG(4) - S.xG(5) 1];
end
