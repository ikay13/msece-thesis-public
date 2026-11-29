function rho = rf_scara_inverse(th, b)
%RF_SCARA_INVERSE Radius rho (px) of the Scaramuzza model for incidence angle th (rad).
% Model: ray = [u; v; P(rho)], P(rho) = a0 + a2 rho^2 + a3 rho^3 + a4 rho^4 (MATLAB fisheyeIntrinsics)
% Solves rho*cos(th) - P(rho)*sin(th) = 0 by vectorised Newton, starting from the equidistant guess.
% b are normalised coefficients with scale s = 2000 px: b = [a0/s, a2*s, a3*s^2, a4*s^3].
s = 2000;
ct = cos(th); st = sin(th);
x = b(1) * th;
for it = 1:100
    P = b(1) + b(2) * x.^2 + b(3) * x.^3 + b(4) * x.^4;
    dP = 2 * b(2) * x + 3 * b(3) * x.^2 + 4 * b(4) * x.^3;
    dx = (x .* ct - P .* st) ./ (ct - dP .* st);
    x = x - dx;
    if max(abs(dx)) < 1e-15, break; end
end
rho = s * x;
end
