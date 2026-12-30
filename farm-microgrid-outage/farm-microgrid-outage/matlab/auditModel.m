% auditModel.m - checks parameters, scenario meaning and simulator physics BEFORE any result is used.
close all; clc;
par = parameters();
fprintf('=== 1. PARAMETERS (value, unit, meaning) ===\n');
P = {'H','h','MPC look-ahead horizon'; 'days','d','simulation length (hourly steps = 24 x days)';
 'PVrated','kW','PV rating'; 'Emax','kWh','battery upper energy limit'; 'Emin','kWh','battery lower energy limit';
 'E0','kWh','initial battery energy'; 'Pbat','kW','battery charge/discharge power limit';
 'etac','-','charge efficiency'; 'etad','-','discharge efficiency'; 'Pp','kW','pump power at full speed';
 'Qp','m3/h','pumping rate at full speed'; 'Vmax','m3','tank capacity'; 'V0','m3','initial tank volume';
 'Le','kW','essential load'; 'Gmax','kW','grid import limit'; 'cg','USD/kWh (proxy)','grid price used for GridCost';
 'Cue','penalty/kWh','MPC penalty: essential energy not served'; 'Cs','penalty/m3','MPC penalty: water shortfall';
 'Cshed','penalty/kWh','MPC penalty: non-essential load shed'; 'Cdeg','penalty/kWh','MPC penalty: battery throughput';
 'vE','value/kWh','MPC value of battery energy at horizon end'; 'vV','value/m3','MPC value of tank water at horizon end';
 'reserveFixed','fraction','battery reserve (share of Emin..Emax window)'; 'reserveHigh','fraction','raised reserve when risk is high';
 'riskThr','0-1','risk threshold'; 'useRisk','flag','1 = controller uses the risk signal'};
for q = 1:size(P,1)
    if isfield(par, P{q,1}), v = sprintf('%g', par.(P{q,1})); else, v = 'MISSING'; end
    fprintf('  %-13s = %-8s %-16s %s\n', P{q,1}, v, P{q,2}, P{q,3});
end

fprintf('\n=== 2. SCENARIO MEANING (makeScenario2) ===\n');
sc0 = makeScenario2(par, 1, struct('cloudy',0));  sc1 = makeScenario2(par, 1, struct('cloudy',1));
e0 = sum(sc0.pv(1:24));  e1 = sum(sc1.pv(1:24));
fprintf('  cloudy = 0 -> PV energy %.2f kWh/day (clear sky)\n', e0);
fprintf('  cloudy = 1 -> PV energy %.2f kWh/day (%.0f %% of clear sky)\n', e1, 100*e1/e0);
fprintf('  cloudy = mod(k,2): odd k are CLOUDY, even k are CLEAR.\n');
st = zeros(100,1); du = st; dt = st;
for k = 1:100
    s = makeScenario2(par, k, struct('cloudy',mod(k,2),'pdet',0.8,'pfa',0.2));
    st(k) = s.startHr;  du(k) = s.dur;  dt(k) = s.detected;
end
fprintf('  outage start hour: %d..%d | duration: %d..%d h | warned in %d %% of 100 scenarios\n', ...
    min(st), max(st), min(du), max(du), round(100*mean(dt)));
fprintf('  essential load %.2f kW x longest outage %d h = %.1f kWh needed; battery window %.1f kWh.\n', ...
    par.Le, max(du), par.Le*max(du), par.Emax - par.Emin);
fprintf('  -> if the battery window is far larger than this, ALL controllers survive (ceiling effect).\n');

fprintf('\n=== 3. SIMULATOR PHYSICS (5 scenarios x 4 controllers) ===\n');
ctrls = {@fixedCtrl, @ruleCtrl, @riskRuleCtrl, @mpcCtrl};
names = {'Fixed','Rule-based','Risk-aware rule','Risk-aware MPC'};
tol = 1e-6;  allOK = true;
for j = 1:4
    rb = 0; rE = 0; rV = 0; bnd = true; gridOK = true;
    for k = 1:5
        sc = makeScenario2(par, k, struct('cloudy',mod(k,2),'pdet',0.8,'pfa',0.2));
        o = simulate(ctrls{j}, sc, par);
        res = (sc.pv - o.spill) + o.gi + o.d + o.ue - (par.Le + o.ln + o.u*par.Pp + o.c);
        rb = max(rb, max(abs(res)));
        Ep = [par.E0; o.E(1:end-1)];  rE = max(rE, max(abs(o.E - Ep - (par.etac*o.c - o.d/par.etad))));
        Vp = [par.V0; o.V(1:end-1)];  rV = max(rV, max(abs(o.V - Vp - (o.u*par.Qp - o.w))));
        bnd = bnd && all(o.E >= par.Emin-tol) && all(o.E <= par.Emax+tol) && all(o.V >= -tol) ...
                  && all(o.V <= par.Vmax+tol) && all(o.c >= -tol) && all(o.d >= -tol) && all(o.ue <= par.Le+tol);
        gridOK = gridOK && all(o.gi(sc.gridOn == 0) < tol) && all(o.gi <= par.Gmax+tol);
    end
    ok = rb < tol && rE < tol && rV < tol && bnd && gridOK;  allOK = allOK && ok;
    fprintf('  %-16s balance %.1e | battery %.1e | tank %.1e | bounds %d | grid %d  -> %s\n', ...
        names{j}, rb, rE, rV, bnd, gridOK, ternary(ok, 'PASS', 'FAIL'));
end
sc = makeScenario2(par, 3, struct('cloudy',1));
a = simulate(@fixedCtrl, sc, par);  b = simulate(@fixedCtrl, sc, par);
det = isequal(a.E, b.E) && isequal(a.V, b.V);
fprintf('  determinism (same seed, same result): %s\n', ternary(det, 'PASS', 'FAIL'));

fprintf('\n=== 4. WHY DOES THE FIXED CONTROLLER SHOW A WATER SHORTFALL? ===\n');
sc = makeScenario2(par, 1, struct('cloudy',0));
o = simulate(@fixedCtrl, sc, par);
sf = sc.dem - o.w;  hrs = find(sf > 1e-9)';
fprintf('  hours with shortfall (1..72): %s\n', mat2str(hrs));
fprintf('  total shortfall %.2f m3 | day-1 morning demand %.2f m3 - initial tank %.2f m3 = %.2f m3\n', ...
    sum(sf), sum(sc.dem(7:10)), par.V0, sum(sc.dem(7:10)) - par.V0);
fprintf('  If the shortfall sits in hours 7-10 of day 1, it is an initial-condition effect, not an outage effect.\n');
fprintf('\nOVERALL physics check: %s\n', ternary(allOK && det, 'PASS', 'FAIL - fix simulate.m before using any result'));

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
