function [th, ray, r] = rf_theta_fast(P, xG, id)
%RF_THETA_FAST Vectorised back-projection of pixels P (n x 2) through a fitted model.
% xG = [cx cy s11 (s12+s21)/2 (s12-s21)/2 mp(:)] (same layout as rf_project); id = model id for rf_radius.
% Inverts r = g(theta) by pchip interpolation of g on a 1e-4 rad grid over its first increasing branch
% in [0, 1.45] rad; NaN where r lies beyond that branch.
xG = xG(:);
c = xG(1:2); Sm = [xG(3) xG(4) + xG(5); xG(4) - xG(5) 1]; mp = xG(6:end).';
uv = (Sm \ (P - c.')')';
r = hypot(uv(:, 1), uv(:, 2)); phi = atan2(uv(:, 2), uv(:, 1));
tg = linspace(0, 1.45, 14501)';
gt = rf_radius(id, tg, mp); gt = gt(:);
bad = find(~isfinite(gt) | [false; diff(gt) <= 0], 1);
if ~isempty(bad), tg = tg(1:bad - 1); gt = gt(1:bad - 1); end
th = interp1(gt, tg, r, 'pchip', NaN);
ray = [sin(th) .* cos(phi), sin(th) .* sin(phi), cos(th)];
end
