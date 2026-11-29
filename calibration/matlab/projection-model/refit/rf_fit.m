function F = rf_fit(D, M, x0, freeMask, maxIter)
%RF_FIT Bundle-adjust model M on dataset D: lsqnonlin (trust-region-reflective), sparse JacobPattern
% (each image's 6 extrinsics touch only that image's residuals), central finite differences.
x0 = x0(:); freeMask = logical(freeMask(:));
nG = 5 + M.np; N = size(D.ip, 1); nX = nG + 6 * D.nImg;
xs = rf_scales(M, D.nImg);
fi = find(freeMask); xsf = xs(fi);
fun = @(z) local_res(z, x0, fi, xsf, D, M);
rows = [(1:N)'; N + (1:N)'];
Ie = repmat(rows, 6, 1); Je = zeros(12 * N, 1);
for k = 1:6
    cols = nG + 6 * (D.img - 1) + k;
    Je((k - 1) * 2 * N + (1:2 * N)) = [cols; cols];
end
JP = sparse(Ie, Je, 1, 2 * N, nX) + sparse(repmat((1:2 * N)', nG, 1), kron((1:nG)', ones(2 * N, 1)), 1, 2 * N, nX);
JP = spones(JP(:, fi));
o = optimoptions('lsqnonlin', 'Algorithm', 'trust-region-reflective', 'JacobPattern', JP, ...
    'FiniteDifferenceType', 'central', 'SubproblemAlgorithm', 'factorization', 'Display', 'off', ...
    'MaxIterations', maxIter, 'MaxFunctionEvaluations', 1e7, 'FunctionTolerance', 1e-13, ...
    'StepTolerance', 1e-11, 'OptimalityTolerance', 1e-9);
t0 = tic;
[z, resnorm, res, exitflag, output, ~, Jz] = lsqnonlin(fun, zeros(numel(fi), 1), [], [], o);
x = x0; x(fi) = x0(fi) + z .* xsf;
F.x = x; F.resnorm = resnorm; F.res = res; F.exitflag = exitflag; F.iterations = output.iterations;
F.firstorderopt = output.firstorderopt; F.funcCount = output.funcCount; F.time = toc(t0);
F.J = Jz * spdiags(1 ./ xsf, 0, numel(fi), numel(fi));   % d res / d x (free params)
F.fi = fi;
end

function r = local_res(z, x0, fi, xsf, D, M)
x = x0; x(fi) = x0(fi) + z .* xsf;
p = rf_project(x, D, M);
r = [p(:, 1) - D.ip(:, 1); p(:, 2) - D.ip(:, 2)];
end
