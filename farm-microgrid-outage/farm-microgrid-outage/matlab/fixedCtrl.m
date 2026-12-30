function a = fixedCtrl(x, fc, par)
% FIXEDCTRL Pumps at fixed hours and uses a fixed battery reserve.

hr = mod(x.t - 1, 24);

a.u = double(ismember(hr, [10 11 12]));
a.ln = fc.Ln(1);

loadNow = par.Le + a.ln + a.u * par.Pp;
[a.c, a.d] = batteryPolicy( ...
    x, fc.pv(1), loadNow, par, par.reserveFixed);
end