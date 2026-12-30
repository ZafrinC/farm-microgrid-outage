% T7: 100 paired 96-hour NASA PV windows; outage lengths cycle through
% [4 8 12 16 20 24] h; each window is run warned and missed for three
% controllers: MPC, rule, and the T3-tuned fixed-reserve baseline.
%
% FIRST RUN: pilot=true (5 windows = 30 simulations) to check runtime/interfaces.
% AFTER pilot passes, set pilot=false and run again for the full 100 windows.

close all; clc;
pilot = false;
if pilot
    fprintf('T7 pilot mode: 5 windows, 30 paired controller runs.\n');
else
    fprintf('T7 FULL mode: 100 windows, 600 paired controller runs.\n');
end

assert(exist('ruleCtrl','file') == 2, 'ruleCtrl.m is not on the MATLAB path.');
assert(exist('mpcCtrl','file') == 2, 'mpcCtrl.m is not on the MATLAB path.');
assert(exist('simulate','file') == 2, 'simulate.m is not on the MATLAB path.');

pvFile = fullfile('results','windows_pv.csv');
metaFile = fullfile('results','windows.csv');
assert(isfile(pvFile) && isfile(metaFile), ...
    'Run prepareNASAWindows.m first; results/windows_pv.csv and windows.csv are required.');
P = readtable(pvFile);
W = readtable(metaFile);

allIDs = unique(P.WindowID);
assert(numel(allIDs) == 100, 'Expected 100 NASA windows in windows_pv.csv.');
if pilot
    runIDs = allIDs(unique(round(linspace(1, numel(allIDs), 5))));
else
    runIDs = allIDs;
end

% T3 tuning result selected on tuning seeds only.
par = parameters();
par.days = 4;
par.reserveFrac = 0.20;
par.tankTargetFrac = 0.90;
ctrls = {@mpcCtrl, @ruleCtrl, @t7FixedReserveCtrl};
ctrlNames = ["mpc", "rule", "fixed_reserve"];
durList = [4 8 12 16 20 24];

nRuns = numel(runIDs) * 2 * numel(ctrls);
records = repmat(struct('scn',0,'season',"",'window_start_LST',NaT, ...
    'outage_start_h',0,'dur_h',0,'warned',false,'controller',"", ...
    'outage_deficit_m3',0,'water_deficit_eval_m3',0,'essential_pct',0, ...
    'unserved_essential_kwh',0,'grid_cost_eval',0,'battery_cycles_eval',0, ...
    'survival_h',0), nRuns, 1);

runNo = 0;
ticT7 = tic;
for ii = 1:numel(runIDs)
    id = runIDs(ii);
    rows = find(P.WindowID == id);
    [~,ord] = sort(P.HourInWindow(rows));
    rows = rows(ord);
    assert(numel(rows) == 96, 'Window %d does not contain exactly 96 hours.', id);
    assert(isequal(P.HourInWindow(rows), (0:95)'), 'Window %d hour indices are not 0:95.', id);
    pv = P.PV_kW(rows);
    assert(all(isfinite(pv)), 'Window %d contains missing PV values.', id);

    wm = find(W.window_id == id, 1);
    assert(~isempty(wm), 'Window metadata missing for ID %d.', id);
    season = string(W.season(wm));
    startTime = W.start_LST(wm);
    if ~isdatetime(startTime)
        startTime = datetime(string(startTime), 'InputFormat','yyyy-MM-dd HH:mm');
    end

    % Outage starts between elapsed hour 24 and 48 (inclusive).
    rng(7000 + id, 'twister');
    outageStart0 = randi([24 48]);
    dur = durList(mod(ii-1, numel(durList)) + 1);

    for warned = [true false]
        sc = makeT7Scenario(pv, id, season, startTime, outageStart0, dur, warned);
        outageIdx = find(sc.gridOn == 0);
        assert(numel(outageIdx) == dur, 'Outage length mismatch for window %d.', id);
        assert(outageIdx(1)-1 >= 24 && outageIdx(1)-1 <= 48, ...
            'Outage start is outside the 24..48 h window.');

        for j = 1:numel(ctrls)
            out = simulate(ctrls{j}, sc, par);
            o = (sc.gridOn == 0);
            outageDeficit = sum(max(sc.dem(o) - out.w(o), 0));
            unserved = sum(out.ue(o));
            essPct = 100 * (1 - unserved / (par.Le * max(sum(o),1)));
            evalIdx = 25:96;
            waterDefEval = sum(max(sc.dem(evalIdx) - out.w(evalIdx),0));
            gridCostEval = par.cg * sum(out.gi(evalIdx));
            cyclesEval = sum(out.c(evalIdx) + out.d(evalIdx)) / (2*(par.Emax-par.Emin));
            firstUnserved = find(out.ue(o) > 1e-6, 1);
            if isempty(firstUnserved), survival = dur; else, survival = firstUnserved-1; end

            runNo = runNo + 1;
            records(runNo) = struct('scn',id,'season',season, ...
                'window_start_LST',startTime,'outage_start_h',outageStart0, ...
                'dur_h',dur,'warned',warned,'controller',ctrlNames(j), ...
                'outage_deficit_m3',outageDeficit, ...
                'water_deficit_eval_m3',waterDefEval, ...
                'essential_pct',essPct,'unserved_essential_kwh',unserved, ...
                'grid_cost_eval',gridCostEval,'battery_cycles_eval',cyclesEval, ...
                'survival_h',survival);
        end
    end
    fprintf('Window %d (%d/%d) complete.\n', id, ii, numel(runIDs));
end
elapsed_s = toc(ticT7);
Raw = struct2table(records);
assert(height(Raw) == nRuns, 'Unexpected number of T7 runs.');
assert(all(isfinite(Raw.outage_deficit_m3)), 'NaN/Inf found in outage deficits.');

% Each (scenario, warning state) must contain exactly the three controllers.
for id = runIDs(:)'
    for warned = [true false]
        q = Raw.scn == id & Raw.warned == warned;
        assert(sum(q) == 3, 'Scenario %d / warned=%d does not have 3 controllers.', id, warned);
    end
end

Paired = makeT7PairedReport(Raw, runIDs);
outDir = fullfile('results','exp1');
if ~isfolder(outDir), mkdir(outDir); end
if pilot
    writetable(Raw, fullfile(outDir,'T7_pilot_raw.csv'));
    writetable(Paired, fullfile(outDir,'T7_pilot_paired.csv'));
    save(fullfile(outDir,'T7_pilot.mat'), 'Raw','Paired','par','runIDs','elapsed_s','pilot');
else
    writetable(Raw, fullfile(outDir,'exp1_raw.csv'));
    writetable(Paired, fullfile(outDir,'exp1_paired.csv'));
    save(fullfile(outDir,'exp1_NASA.mat'), 'Raw','Paired','par','runIDs','elapsed_s','pilot');
end
fprintf('\nT7 run count: %d | elapsed: %.1f seconds\n', height(Raw), elapsed_s);
disp(Paired);

function sc = makeT7Scenario(pv, id, season, startTime, start0, dur, warned)
T = 96;
s = start0 + 1;
e = s + dur - 1;
assert(e <= T, 'Outage exceeds 96-hour horizon.');

% Same irrigation and non-essential demand profile used by the current model.
hourOfDay = mod((0:T-1)',24);
dem = (15/8) * ((hourOfDay >= 6 & hourOfDay <= 9) | ...
    (hourOfDay >= 16 & hourOfDay <= 19));
Ln = 0.5 * (hourOfDay >= 8 & hourOfDay <= 17);

% Generate a reproducible base signal and false alarms; warned/missed pair
% shares exactly the same noise, false alarms, outage, demand, and PV window.
rng(90000 + id, 'twister');
risk = min(max(0.10 + 0.05*randn(T,1),0),1);
lead_h = 6; faProbPerDay = 0.3; faLen = 3;
for day = 1:(T/24)
    if rand < faProbPerDay
        f0 = (day-1)*24 + randi([0 24-faLen]);
        % Avoid the outage warning interval and outage itself.
        if (f0 + faLen - 1 < start0-lead_h-faLen) || (f0 > start0+dur-1)
            rr = (f0+1):(f0+faLen);
            risk(rr) = max(risk(rr),0.7);
        end
    end
end
if warned
    a = max(s-lead_h,1);
    if a < s
        risk(a:s-1) = max(risk(a:s-1),linspace(0.1,0.9,s-a)');
    end
end

sc.pv = pv(:);
sc.dem = dem(:);
sc.Ln = Ln(:);
sc.gridOn = ones(T,1);
sc.gridOn(s:e) = 0;
sc.risk = min(max(risk,0),1);
sc.start = s;
sc.dur = dur;
sc.startHr = start0;
sc.cloudy = NaN;               % observed PV series is not labeled clear/cloudy
sc.detected = warned;
sc.seed = id;
sc.evalIdx = (25:T)';
sc.meta = struct('season',season,'window_start_LST',startTime, ...
    'outage_start_h',start0,'dur_h',dur,'warned',warned,'lead_h',lead_h);
end

function report = makeT7PairedReport(Raw, scenarioIDs)
A = ["mpc","mpc","fixed_reserve"];
B = ["fixed_reserve","rule","rule"];
labels = ["mpc - fixed_reserve","mpc - rule","fixed_reserve - rule"];
warnVals = [true false];
Bboot = 10000;
rows = repmat(struct('warned',false,'controller_a',"",'controller_b',"", ...
    'n',0,'mean_diff_a_minus_b',0,'ci95_low',0,'ci95_high',0, ...
    'wins_a_lower_deficit',0,'losses_a',0,'ties',0,'p_sign',1, ...
    'rel_change_pct_vs_b',NaN,'p_holm',1),numel(warnVals)*numel(A),1);
r = 0;
for w = warnVals
    for c = 1:numel(A)
        da = zeros(numel(scenarioIDs),1);
        db = da;
        for k = 1:numel(scenarioIDs)
            id = scenarioIDs(k);
            ra = Raw.scn == id & Raw.warned == w & Raw.controller == A(c);
            rb = Raw.scn == id & Raw.warned == w & Raw.controller == B(c);
            assert(sum(ra)==1 && sum(rb)==1, 'Missing paired controller value.');
            da(k) = Raw.outage_deficit_m3(ra);
            db(k) = Raw.outage_deficit_m3(rb);
        end
        d = da-db;
        r = r+1;
        wins = sum(d < 0); losses = sum(d > 0); ties = sum(d == 0);
        rng(91000 + 100*double(w) + c,'twister');
        boot = zeros(Bboot,1);
        for b = 1:Bboot
            boot(b) = mean(d(randi(numel(d),numel(d),1)));
        end
        boot = sort(boot);
        ilo = max(1,ceil(0.025*Bboot)); ihi = min(Bboot,ceil(0.975*Bboot));
        nSign = wins+losses;
        if nSign == 0
            pSign = 1;
        else
            k0 = min(wins,losses);
            tail = 0;
            for q = 0:k0, tail = tail + nchoosek(nSign,q); end
            pSign = min(1,2*tail/(2^nSign));
        end
        refMean = mean(db);
        if abs(refMean) > eps, rel = 100*mean(d)/refMean; else, rel = NaN; end
        rows(r) = struct('warned',w,'controller_a',A(c),'controller_b',B(c), ...
            'n',numel(d),'mean_diff_a_minus_b',mean(d), ...
            'ci95_low',boot(ilo),'ci95_high',boot(ihi), ...
            'wins_a_lower_deficit',wins,'losses_a',losses,'ties',ties, ...
            'p_sign',pSign,'rel_change_pct_vs_b',rel,'p_holm',1);
    end
end
% Holm correction across all six comparisons (three contrasts x two warning states).
pvals = [rows.p_sign]';
[ps,ord] = sort(pvals);
m = numel(ps);
adj = min(1,cummax((m-(1:m)'+1).*ps));
for c = 1:m, rows(ord(c)).p_holm = adj(c); end
report = struct2table(rows);
end

function a = t7FixedReserveCtrl(x, fc, par)
% Embedded T3-tuned fixed-reserve baseline; avoids a separate file dependency.
r = min(max(par.reserveFrac,0),1);
vt = min(max(par.tankTargetFrac,0),1);
pv = max(fc.pv(1),0);
ln = max(fc.Ln(1),0);
surplus = max(pv-par.Le-ln,0);
reserveE = par.Emin + r*(par.Emax-par.Emin);
a.u = 0; a.c = 0; a.d = 0; a.ln = ln;
if x.gridOn == 0
    if x.E < reserveE
        a.c = min([surplus,par.Pbat,(reserveE-x.E)/par.etac]);
    end
    return
end
if x.E < reserveE
    a.c = min([surplus,par.Pbat,(reserveE-x.E)/par.etac]);
end
surplus = max(surplus-a.c,0);
vAfterIrrigation = max(x.V-max(fc.dem(1),0),0);
needM3 = max(vt*par.Vmax-vAfterIrrigation,0);
a.u = min([1,needM3/par.Qp,surplus/par.Pp]);
end
