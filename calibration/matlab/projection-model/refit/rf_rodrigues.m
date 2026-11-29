function R = rf_rodrigues(W)
%RF_RODRIGUES Rotation vectors (n x 3) -> rotation matrices as rows (n x 9), row-major
% [R11 R12 R13 R21 R22 R23 R31 R32 R33], R = expm(skew(w)) (premultiply: P = R*X + t).
th = sqrt(sum(W.^2, 2));
a = sin(th) ./ th;
b = 2 * (sin(th / 2) ./ th).^2;          % (1 - cos th) / th^2 without cancellation
small = th < 1e-8;
a(small) = 1 - th(small).^2 / 6;
b(small) = 0.5 - th(small).^2 / 24;
x = W(:, 1); y = W(:, 2); z = W(:, 3);
R = [1 - b .* (y.^2 + z.^2), -a .* z + b .* x .* y, a .* y + b .* x .* z, ...
     a .* z + b .* x .* y, 1 - b .* (x.^2 + z.^2), -a .* x + b .* y .* z, ...
     -a .* y + b .* x .* z, a .* x + b .* y .* z, 1 - b .* (x.^2 + y.^2)];
end
