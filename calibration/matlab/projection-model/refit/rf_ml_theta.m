function [th, rho, ray] = rf_ml_theta(P, a, c, Sm)
%RF_ML_THETA Back-projection through MATLAB's fisheyeIntrinsics (Scaramuzza) model.
% P n x 2 pixels; a = [a0 a2 a3 a4]; c = DistortionCenter; Sm = StretchMatrix.
% Returns incidence angle th (rad), stretch-corrected radius rho (px) and unit ray (x right, y down, z axis).
uv = (Sm \ (P - c(:)')')';
rho = hypot(uv(:, 1), uv(:, 2));
z = a(1) + a(2) * rho.^2 + a(3) * rho.^3 + a(4) * rho.^4;
th = atan2(rho, z);
ray = [uv z]; ray = ray ./ vecnorm(ray, 2, 2);
end
