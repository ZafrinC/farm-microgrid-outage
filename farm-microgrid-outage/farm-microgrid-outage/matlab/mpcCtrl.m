function a = mpcCtrl(x, fc, par)
% Risk-aware MPC (revised v2.1): while the grid is down it assumes the outage continues for
% par.assumeOut hours (default 6) and re-plans every hour.
H = numel(fc.pv);
if ~par.useRisk, fc.risk(:) = 0; end                   % used for the ablation test
nOut = 6;  if isfield(par, 'assumeOut'), nOut = par.assumeOut; end
gridPlan = double(fc.risk(:) < par.riskThr);           % assume outage where risk is high
gridPlan(1) = x.gridOn;
if ~x.gridOn, gridPlan(1:min(nOut,end)) = 0; end

prob = optimproblem('ObjectiveSense','min');
pvu = optimvar('pvu',H,'LowerBound',0);  gi = optimvar('gi',H,'LowerBound',0);
c   = optimvar('c',H,'LowerBound',0,'UpperBound',par.Pbat);
d   = optimvar('d',H,'LowerBound',0,'UpperBound',par.Pbat);
ue  = optimvar('ue',H,'LowerBound',0);   ln = optimvar('ln',H,'LowerBound',0);
u   = optimvar('u',H,'LowerBound',0,'UpperBound',1);
w   = optimvar('w',H,'LowerBound',0);
E   = optimvar('E',H+1,'LowerBound',par.Emin,'UpperBound',par.Emax);
V   = optimvar('V',H+1,'LowerBound',0,'UpperBound',par.Vmax);

prob.Constraints.pv    = pvu <= fc.pv(:);
prob.Constraints.grid  = gi  <= par.Gmax*gridPlan;
prob.Constraints.shed  = ln  <= fc.Ln(:);
prob.Constraints.water = w   <= fc.dem(:);
prob.Constraints.avail = w   <= V(1:H);      % irrigation can only use water already in the tank (matches simulate.m)
prob.Constraints.bal   = pvu + gi + d + ue == par.Le + ln + u*par.Pp + c;
prob.Constraints.E0    = E(1) == x.E;
prob.Constraints.Edyn  = E(2:H+1) == E(1:H) + par.etac*c - d/par.etad;
prob.Constraints.V0    = V(1) == x.V;
prob.Constraints.Vdyn  = V(2:H+1) == V(1:H) + u*par.Qp - w;

prob.Objective = par.cg*sum(gi) + par.Cue*sum(ue) ...
    + par.Cs*(sum(fc.dem(:)) - sum(w)) ...
    + par.Cshed*(sum(fc.Ln(:)) - sum(ln)) + par.Cdeg*sum(c + d) ...
    - par.vE*E(H+1) - par.vV*V(H+1);

[sol, ~, flag] = solve(prob, 'Options', optimoptions('linprog','Display','none'));
if flag > 0
    a.u = sol.u(1); a.c = sol.c(1); a.d = sol.d(1); a.ln = sol.ln(1);
else
    a.u = 0; a.c = 0; a.d = 0; a.ln = fc.Ln(1);        % safe fallback
end
end
