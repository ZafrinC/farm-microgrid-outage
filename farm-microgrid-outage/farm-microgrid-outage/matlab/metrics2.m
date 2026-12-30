function m = metrics2(out, sc, par, mode)
% Metrics over the evaluation window (days 2-3, mode 'eval') or the whole horizon ('all').
% Day 1 is a warm-up, so the empty-tank start does not count as a controller failure.
if nargin < 4, mode = 'eval'; end
T = numel(sc.pv);
if strcmp(mode, 'eval'), idx = sc.evalIdx(:); else, idx = (1:T)'; end
ue = out.ue(idx);  o = (sc.gridOn(idx) == 0);
m.essentialPct = 100*(1 - sum(ue(o))/(par.Le*max(sum(o), 1)));   % % of essential load served in outage hours
m.shortfall    = sum(sc.dem(idx)) - sum(out.w(idx));              % m3 not delivered
m.cost         = par.cg*sum(out.gi(idx));                         % grid-cost proxy
m.cycles       = sum(out.c(idx) + out.d(idx))/(2*(par.Emax - par.Emin));
first = find(ue(o) > 1e-6, 1);
if isempty(first), m.survivalH = sum(o); else, m.survivalH = first - 1; end
m.unservedKWh  = sum(ue);                                         % essential energy not served
m.vec = [m.essentialPct m.shortfall m.cost m.cycles m.survivalH m.unservedKWh];
end
