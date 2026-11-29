function [J, Rr] = rf_eqarea(id, mp, fp, th)
%RF_EQAREA Definition-free shape measures of a radial model r = g(th) with paraxial focal length fp = g'(0):
%   equal-area index J(th) = r r' / (fp^2 sin th)  (pixel area per steradian relative to the axis)
%   radius ratio     R(th) = r / (2 fp sin(th/2)) (radius relative to equisolid with the same fp)
% Both are identically 1 for an equisolid projection; equidistant gives J = th/sin(th).
h = 1e-5; th = th(:)';
r = rf_radius(id, th, mp);
rp = (rf_radius(id, th + h, mp) - rf_radius(id, th - h, mp)) / (2 * h);
J = r .* rp ./ (fp^2 * sin(th));
Rr = r ./ (2 * fp * sin(th / 2));
end
