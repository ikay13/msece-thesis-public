function s = rf_family(z, type)
%RF_FAMILY Smooth one-parameter family factor, z = q*theta^2 (q = k^2, may be negative).
%  'sin': sin(sqrt z)/sqrt z  (z<0: sinh(sqrt(-z))/sqrt(-z))  -> r = f*theta*s  = (f/k) sin(k theta)
%  'tan': tan(sqrt z)/sqrt z  (z<0: tanh(sqrt(-z))/sqrt(-z))  -> r = f*theta*s  = (f/k) tan(k theta)
s = ones(size(z));
pos = z > 1e-6; neg = z < -1e-6; sm = ~pos & ~neg;
sp = sqrt(z(pos)); sn = sqrt(-z(neg));
switch type
    case 'sin'
        s(pos) = sin(sp) ./ sp; s(neg) = sinh(sn) ./ sn;
        s(sm) = 1 - z(sm) / 6 + z(sm).^2 / 120;
    case 'tan'
        s(pos) = tan(sp) ./ sp; s(neg) = tanh(sn) ./ sn;
        s(sm) = 1 + z(sm) / 3 + 2 * z(sm).^2 / 15;
end
end
