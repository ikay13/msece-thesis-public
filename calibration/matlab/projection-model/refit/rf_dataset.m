function D = rf_dataset(cp, ip, wp, name)
%RF_DATASET Stack the non-NaN detected corners and MATLAB's calibration as the starting point.
intr = cp.Intrinsics;
nImg = size(ip, 3);
D.name = name; D.intr = intr;
D.c0 = intr.DistortionCenter; D.Sm0 = intr.StretchMatrix; D.a = intr.MappingCoefficients;
ipAll = cell(nImg, 1); Xw = cell(nImg, 1); img = cell(nImg, 1);
nNaN = 0;
for i = 1:nImg
    ok = all(~isnan(ip(:, :, i)), 2); nNaN = nNaN + nnz(~ok);
    ipAll{i} = ip(ok, :, i); Xw{i} = [wp(ok, :) zeros(nnz(ok), 1)]; img{i} = i * ones(nnz(ok), 1);
end
D.ip = vertcat(ipAll{:}); D.Xw = vertcat(Xw{:}); D.img = vertcat(img{:});
D.nImg = nImg; D.imgOrig = (1:nImg)'; D.nNaN = nNaN;
D.ext0 = zeros(nImg, 6); D.Rerr = 0;
for i = 1:nImg
    Rpre = cp.RotationMatrices(:, :, i)';            % validated: P_cam = Rpre*X + t reproduces MATLAB
    w = rf_logR(Rpre);
    D.ext0(i, :) = [w, cp.TranslationVectors(i, :)];
    Rr = reshape(rf_rodrigues(w), 3, 3)';
    D.Rerr = max(D.Rerr, max(abs(Rr - Rpre), [], 'all'));
end
% model-independent reference angle of each detected corner: MATLAB's fitted model back-projection
uv = (D.Sm0 \ (D.ip - D.c0)')';
rho = hypot(uv(:, 1), uv(:, 2)); a = D.a;
D.thRef = atan2(rho, a(1) + a(2) * rho.^2 + a(3) * rho.^3 + a(4) * rho.^4);
D.rhoRef = rho;
end
