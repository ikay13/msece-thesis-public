function r = rf_radius(id, th, mp)
%RF_RADIUS Image radius r (px, after stretch correction) for incidence angle th (rad).
switch id
    case 'equidistant',   r = mp(1) * th;
    case 'equisolid',     r = 2 * mp(1) * sin(th / 2);
    case 'stereographic', r = 2 * mp(1) * tan(th / 2);
    case 'orthographic',  r = mp(1) * sin(th);
    case 'rectilinear',   r = mp(1) * tan(th);
    case 'sine',          r = mp(1) * th .* rf_family(mp(2) * th.^2, 'sin');
    case 'tangent',       r = mp(1) * th .* rf_family(mp(2) * th.^2, 'tan');
    case 'kb1',           r = mp(1) * (th + mp(2) * th.^3);
    case 'kb2',           r = mp(1) * (th + mp(2) * th.^3 + mp(3) * th.^5);
    case 'equisolid1',    u = 2 * sin(th / 2); r = mp(1) * (u + mp(2) * u.^3);
    case 'equisolid2',    u = 2 * sin(th / 2); r = mp(1) * (u + mp(2) * u.^3 + mp(3) * u.^5);
    case 'equisolid5',    u = 2 * sin(th / 2); r = mp(1) * (u + mp(2) * u.^5);
    case 'stereo1',       u = 2 * tan(th / 2); r = mp(1) * (u + mp(2) * u.^3);
    case 'scaramuzza',    r = rf_scara_inverse(th, mp);
    otherwise, error('unknown model %s', id);
end
end
