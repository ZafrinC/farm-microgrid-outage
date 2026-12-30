function a = riskRuleCtrl(x, fc, par)
% Risk-aware rule controller (revised v2.1).
% Changes from the first version: an outage in progress counts as high risk (x.gridOn is
% observed), and during an outage the pump runs only from surplus solar, never from the battery.
warn  = max(fc.risk(1:min(6,end))) > par.riskThr;      % warning about the next 6 hours
risky = warn || ~x.gridOn;
reserve = par.reserveFixed + (par.reserveHigh - par.reserveFixed)*risky;
sunny = fc.pv(1) - par.Le - fc.Ln(1) > par.Pp;          % enough sun to run the pump
if x.gridOn
    a.u = double((sunny && x.V < 0.9*par.Vmax) || x.V < 0.3*par.Vmax || (warn && x.V < 0.95*par.Vmax));
else
    a.u = double(sunny && x.V < 0.9*par.Vmax);          % outage: surplus solar only
end
a.ln = fc.Ln(1) * ~risky;                               % shed non-essential load when risky
load = par.Le + a.ln + a.u*par.Pp;
[a.c, a.d] = batteryPolicy(x, fc.pv(1), load, par, reserve);
Eres = par.Emin + reserve*(par.Emax - par.Emin);
if warn && x.gridOn && x.E < Eres                       % top up from the grid before an outage
    a.c = max(a.c, min(par.Pbat, (Eres - x.E)/par.etac));
end
end
