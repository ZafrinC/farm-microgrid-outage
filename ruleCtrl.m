function a = ruleCtrl(x, fc, par)
% RULECTRL Pumps based on current solar power and tank level.

sunny = fc.pv(1) - par.Le - fc.Ln(1) > par.Pp;

a.u = double((sunny && x.V < 0.9 * par.Vmax) || ...
             x.V < 0.3 * par.Vmax);
a.ln = fc.Ln(1);

loadNow = par.Le + a.ln + a.u * par.Pp;
[a.c, a.d] = batteryPolicy( ...
    x, fc.pv(1), loadNow, par, par.reserveFixed);
end