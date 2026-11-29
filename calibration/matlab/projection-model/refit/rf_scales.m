function xs = rf_scales(M, nImg)
%RF_SCALES Internal parameter scaling for the optimiser (z = (x - x0) ./ xs).
xs = [10; 10; 1e-3; 1e-3; 1e-3; M.mpScale(:); repmat([1e-3; 1e-3; 1e-3; 1; 1; 1], nImg, 1)];
end
