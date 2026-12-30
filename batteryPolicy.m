function [c, d] = batteryPolicy(x, pv, loadNow, par, reserve)
% BATTERYPOLICY Uses solar surplus to charge the battery.
% Discharges only when battery energy is above the chosen reserve.

Eres = par.Emin + reserve * (par.Emax - par.Emin);
net = pv - loadNow;

c = max(net, 0);
d = max(-net, 0) * (x.E > Eres);
end
