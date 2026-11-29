function [k, f, rmsr] = rf_sine_curvefit(th, rho, fFix)
%RF_SINE_CURVEFIT Least squares in r of the sine family r = (f/k) sin(k th) to samples (th, rho).
% fFix = [] -> f free (linear LS for f at each k); otherwise f is held at fFix. k searched on [0.01, 1.2].
th = th(:); rho = rho(:);
o = optimset('TolX', 1e-12);
k = fminbnd(@(kk) local_rss(kk, th, rho, fFix), 0.01, 1.2, o);
[rss, f] = local_rss(k, th, rho, fFix);
rmsr = sqrt(rss / numel(th));
end

function [rss, f] = local_rss(k, th, rho, fFix)
s = sin(k * th) / k;
if isempty(fFix), f = (s' * rho) / (s' * s); else, f = fFix; end
rss = sum((f * s - rho).^2);
end
