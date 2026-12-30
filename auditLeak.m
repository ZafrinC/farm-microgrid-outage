% auditLeak.m - checks that the risk signal does NOT reveal an outage the warning missed.
close all; clc;
par = parameters();  bad = 0;
for k = 1:20
    sc = makeScenario2(par, k, struct('pdet',0, 'pfa',0, 'cloudy',1));   % warning always missed
    pre = max(sc.risk(1:sc.start-1));                                     % everything before the outage
    inn = max(sc.risk(sc.start:sc.start+sc.dur-1));
    if pre > 0.3 || inn > 0.3, bad = bad + 1; end
end
fprintf('Scenarios where a MISSED outage is still visible in the risk signal: %d of 20\n', bad);
fprintf('LEAK CHECK: %s\n', ternary2(bad));
sc = makeScenario2(par, 1, struct('pdet',1, 'pfa',0));
fprintf('Warned outage: risk before outage reaches %.2f (expected about 0.9); inside outage %.2f (expected low).\n', ...
    max(sc.risk(max(1,sc.start-6):sc.start-1)), max(sc.risk(sc.start:sc.start+sc.dur-1)));

function s = ternary2(bad)
if bad == 0, s = 'PASS'; else, s = 'FAIL - risk signal leaks the outage'; end
end
