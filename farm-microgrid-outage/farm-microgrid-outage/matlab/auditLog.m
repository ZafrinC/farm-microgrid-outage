function out = auditLog(simOut, sc, par, tol)
% AUDITLOG  Check hourly power, storage, and timing constraints.
% Uses the simulator's post-step E/V logs to reconstruct each step's start state.
if nargin < 4, tol = 1e-6; end
T = numel(sc.pv);
Estart = [par.E0; simOut.E(1:end-1)];
Vstart = [par.V0; simOut.V(1:end-1)];

powerResidual = (sc.pv(:) - simOut.spill(:)) + simOut.gi(:) + simOut.d(:) + simOut.ue(:) ...
    - (par.Le + simOut.ln(:) + simOut.u(:)*par.Pp + simOut.c(:));
batteryResidual = simOut.E(:) - Estart(:) ...
    - (par.etac*simOut.c(:) - simOut.d(:)/par.etad);
tankResidual = simOut.V(:) - Vstart(:) ...
    - (simOut.u(:)*par.Qp - simOut.w(:));

out.maxPowerBalanceResidual = max(abs(powerResidual));
out.maxBatteryUpdateResidual = max(abs(batteryResidual));
out.maxTankUpdateResidual = max(abs(tankResidual));
out.socViolationCount = sum(simOut.E(:) < par.Emin-tol | simOut.E(:) > par.Emax+tol);
out.tankViolationCount = sum(simOut.V(:) < -tol | simOut.V(:) > par.Vmax+tol);
out.waterUseExceedsStartTankCount = sum(simOut.w(:) > Vstart(:)+tol);
out.pumpExceedsPostIrrigationCapacityCount = sum( ...
    simOut.u(:)*par.Qp > max(par.Vmax - Vstart(:) + simOut.w(:), 0)+tol);
out.length = T;
out.PASS = out.maxPowerBalanceResidual < tol ...
    && out.maxBatteryUpdateResidual < tol ...
    && out.maxTankUpdateResidual < tol ...
    && out.socViolationCount == 0 && out.tankViolationCount == 0 ...
    && out.waterUseExceedsStartTankCount == 0 ...
    && out.pumpExceedsPostIrrigationCapacityCount == 0;
end
