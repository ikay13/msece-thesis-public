function [p, th, Pc] = rf_project(x, D, M)
%RF_PROJECT Project the board points of dataset D with parameter vector x for model M.
% x = [cx cy s11 s12 s21 mp(1:np) ext(6*nImg)], ext per image = [rotvec(3) t(3)], P_cam = R*X + t.
% Camera frame: x right, y down, z optical axis. theta = atan2(|P(1:2)|, P(3)), r = g(theta),
% uv = r*[cos phi; sin phi], p = Sm*uv + c with Sm = [s11 s12; s21 1] (MATLAB StretchMatrix),
% parametrised as x(3) = s11, x(4) = (s12+s21)/2, x(5) = (s12-s21)/2. x(5) (antisymmetric part) is a
% pure gauge (= camera roll about the optical axis + rescaling of r) and is held fixed in the fits.
x = x(:);
c = x(1:2); s11 = x(3); s12 = x(4) + x(5); s21 = x(4) - x(5);
mp = x(5 + (1:M.np));
E = reshape(x(6 + M.np:end), 6, []).';
R = rf_rodrigues(E(:, 1:3)); T = E(:, 4:6);
Ri = R(D.img, :); Ti = T(D.img, :);
X = D.Xw(:, 1); Y = D.Xw(:, 2); Z = D.Xw(:, 3);
Pc = [Ri(:,1).*X + Ri(:,2).*Y + Ri(:,3).*Z + Ti(:,1), ...
      Ri(:,4).*X + Ri(:,5).*Y + Ri(:,6).*Z + Ti(:,2), ...
      Ri(:,7).*X + Ri(:,8).*Y + Ri(:,9).*Z + Ti(:,3)];
rxy = hypot(Pc(:, 1), Pc(:, 2));
th = atan2(rxy, Pc(:, 3));
r = rf_radius(M.id, th, mp);
sc = r ./ rxy; sc(rxy == 0) = 0;
u = Pc(:, 1) .* sc; v = Pc(:, 2) .* sc;
p = [s11 * u + s12 * v + c(1), s21 * u + v + c(2)];
end
