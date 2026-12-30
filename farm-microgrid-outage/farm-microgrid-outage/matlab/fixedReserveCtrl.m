function a = fixedReserveCtrl(x, fc, par)
% FIXEDRESERVECTRL  Tunable non-MPC baseline for the hourly simulator.
% During an outage, pumping is disabled and available PV may restore the
% battery up to its fixed reserve. During grid availability, PV surplus is
% used first to reach the reserve and then to refill the tank to its target.
%
% Optional parameters:
%   par.reserveFrac      fraction of [Emin,Emax] to retain (default 0.4)
%   par.tankTargetFrac   fraction of Vmax to target (default 0.7)

if isfield(par, 'reserveFrac'), r = par.reserveFrac; else, r = 0.4; end
if isfield(par, 'tankTargetFrac'), vt = par.tankTargetFrac; else, vt = 0.7; end
r = min(max(r, 0), 1);
vt = min(max(vt, 0), 1);

pv = max(fc.pv(1), 0);
ln = max(fc.Ln(1), 0);              % serve the available non-essential load
pvSurplus = max(pv - par.Le - ln, 0);
reserveE = par.Emin + r * (par.Emax - par.Emin);

a.u = 0;
a.c = 0;
a.d = 0;                            % simulate() dispatches extra discharge if needed
a.ln = ln;

% No irrigation pumping while the external supply is unavailable.
% Battery charging from otherwise-unused PV remains permitted.
if x.gridOn == 0
    if x.E < reserveE
        a.c = min([pvSurplus, par.Pbat, (reserveE - x.E) / par.etac]);
    end
    return
end

% Charge the battery to the fixed reserve before refilling the tank.
if x.E < reserveE
    a.c = min([pvSurplus, par.Pbat, (reserveE - x.E) / par.etac]);
end
pvSurplus = max(pvSurplus - a.c, 0);

% Irrigation is served from the tank before this hour's pumping in simulate.m.
vAfterIrrigation = max(x.V - max(fc.dem(1), 0), 0);
targetV = vt * par.Vmax;
needM3 = max(targetV - vAfterIrrigation, 0);
pumpByWater = needM3 / par.Qp;       % pump fraction for this one-hour step
pumpByPV = pvSurplus / par.Pp;
a.u = min([1, pumpByWater, pumpByPV]);
end
