function [th, ray] = rf_theta_of_pixel(P, xG, M)
%RF_THETA_OF_PIXEL Back-project pixels P (n x 2) through a fitted model (global params xG) -> theta, unit ray.
% Inverts r = g(theta) numerically on its first monotone branch (theta in [0, 1.55] rad); NaN if r is
% beyond the model's reach (e.g. orthographic r > f).
c = xG(1:2); Sm = [xG(3) xG(4) + xG(5); xG(4) - xG(5) 1]; mp = xG(6:end);
uv = (Sm \ (P - c(:)')')';
r = hypot(uv(:, 1), uv(:, 2)); phi = atan2(uv(:, 2), uv(:, 1));
th = NaN(size(r));
tg = linspace(0, 1.55, 311);
gt = rf_radius(M.id, tg, mp);
for i = 1:numel(r)
    gv = gt - r(i);
    j = find(gv(1:end - 1) <= 0 & gv(2:end) > 0, 1);
    if ~isempty(j)
        th(i) = fzero(@(t) rf_radius(M.id, t, mp) - r(i), tg([j j + 1]));
    end
end
ray = [sin(th) .* cos(phi), sin(th) .* sin(phi), cos(th)];
end
