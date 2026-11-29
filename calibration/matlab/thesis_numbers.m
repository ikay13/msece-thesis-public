%% thesis_numbers.m
% Every calibration / FOV number quoted in the thesis draft (2026-11-17 update), computed from the
% 96-image final calibration so the text is traceable to code. Read-only on inputs.
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here, '..', 'data', 'calibration_96.mat'), 'cameraParams', 'estimationErrors');
cp = S.cameraParams; intr = cp.Intrinsics; ee = S.estimationErrors.IntrinsicsErrors;
c = intr.DistortionCenter; a = intr.MappingCoefficients; Sm = intr.StretchMatrix;
W = 3840; H = 2160; ctr = [W H] / 2 + 0.5;
ray = @(p) local_ray(p, c, a, Sm); offax = @(p) acosd(ray(p)' * [0; 0; 1]);
rho = @(p) norm(Sm \ (p(:) - c(:)));

fprintf('== Calibration (96 images)\n');
fprintf('patterns %d, image %dx%d, mean reprojection error %.4f px\n', cp.NumPatterns, intr.ImageSize(2), intr.ImageSize(1), cp.MeanReprojectionError);
fprintf('mapping coefficients a0 a2 a3 a4 = %.4f  %.5e  %.5e  %.5e\n', a);
fprintf('  standard errors              = %.4f  %.3e  %.3e  %.3e\n', ee.MappingCoefficientsError);
fprintf('distortion centre = (%.4f, %.4f) px, SE (%.4f, %.4f)\n', c, ee.DistortionCenterError);
fprintf('stretch matrix = [%.6f %.6f; %.6f %.6f]\n', Sm');
fprintf('  stretch SE (as stored) = %s\n', mat2str(ee.StretchMatrixError, 4));
d = c - ctr;
fprintf('centre offset from image centre (%.1f, %.1f): (%+.2f, %+.2f) px = (%+.2f, %+.2f) deg at f = a0\n', ctr, d, atand(d / a(1)));
fprintf('paraxial focal length a0 = %.2f px = %.3f mm at 2.0 um pixel pitch\n', a(1), a(1) * 2.0e-3);

fprintf('\n== FOV (rows/columns through the optical centre; diagonals corner to corner)\n');
L = [0.5 c(2)]; R = [W+0.5 c(2)]; T = [c(1) 0.5]; B = [c(1) H+0.5];
fprintf('HFOV %.2f (left %.2f, right %.2f); VFOV %.2f (up %.2f, down %.2f)\n', offax(L) + offax(R), offax(L), offax(R), offax(T) + offax(B), offax(T), offax(B));
fprintf('DFOV TL-BR %.2f, TR-BL %.2f\n', acosd(dot(ray([0.5 0.5]), ray([W+0.5 H+0.5]))), acosd(dot(ray([W+0.5 0.5]), ray([0.5 H+0.5]))));
fprintf('corner off-axis angles TL %.2f TR %.2f BL %.2f BR %.2f deg\n', offax([0.5 0.5]), offax([W+0.5 0.5]), offax([0.5 H+0.5]), offax([W+0.5 H+0.5]));
eqs = @(p) 2 * asind(rho(p) / (2 * a(1))); eqd = @(p) rad2deg(rho(p) / a(1));
fprintf('equisolid approx (f = a0): HFOV %.2f, VFOV %.2f | equidistant approx: HFOV %.2f, VFOV %.2f\n', ...
    eqs(L) + eqs(R), eqs(T) + eqs(B), eqd(L) + eqd(R), eqd(T) + eqd(B));
fprintf('edge radii rho: left %.1f right %.1f top %.1f bottom %.1f px\n', rho(L), rho(R), rho(T), rho(B));

fprintf('\n== Coverage on a square-on plane at distance Z (per metre of Z)\n');
tl = tand(offax(L)); tr = tand(offax(R)); tu = tand(offax(T)); td = tand(offax(B));
fprintf('centre row X/Z = %.4f (left %.4f + right %.4f); centre column Y/Z = %.4f (up %.4f + down %.4f)\n', tl + tr, tl, tr, tu + td, tu, td);
rT = ray([0.5 0.5]); rT2 = ray([W+0.5 0.5]);
fprintf('top edge (corner to corner) X/Z = %.4f\n', rT2(1)/rT2(3) - rT(1)/rT(3));
fprintf('at Z = 10 m: centre-row span %.2f m, centre-column span %.2f m\n', 10 * (tl + tr), 10 * (tu + td));
fprintf('a 19 m span at 10 m corresponds to HFOV %.1f deg (if symmetric)\n', 2 * atand(9.5 / 10));

fprintf('\n== On-axis pixel density and US plate size (305 x 152 mm, facing the camera, on the optical axis)\n');
widths = [3840 1920 1280 640]; Z = [2 5 8 10 12 16];
for w = widths
    fs = a(1) * w / W;
    fprintf('%4d px wide: f = %.1f px, %.2f px/deg | plate width (px) at', w, fs, fs * pi / 180);
    fprintf(' %gm %.1f', [Z; fs * 2 * atan(0.305 ./ (2 * Z))]);
    fprintf(' | height at 10 m %.1f px\n', fs * 2 * atan(0.152 / 20));
end
fprintf('max distance for p_min (on-axis, Z = w f / p_min): ');
for w = widths, fs = a(1) * w / W; fprintf('%d px: %.1f m (p_min 100), %.1f m (p_min 18); ', w, 0.305 * fs / 100, 0.305 * fs / 18); end
fprintf('\n');

function r = local_ray(p, c, a, Sm)
uv = Sm \ (p(:) - c(:)); rho = norm(uv);
r = [uv; a(1) + a(2) * rho^2 + a(3) * rho^3 + a(4) * rho^4]; r = r / norm(r);
end
