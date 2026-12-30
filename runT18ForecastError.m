%% T18: Forecast-error robustness for the MPC controller
% Uses the same 30 NASA windows, outage timing, and warning construction as T10.
% Actual PV, irrigation demand, and non-essential load remain unchanged in
% simulateForecastError; only the information given to MPC is perturbed.
% Forecast-error levels are illustrative assumptions (not measured forecast data).
% Error levels are relative standard deviations, increasing with forecast lead.

close all; clc;
Nfull = 30;
seasonNames = ["winter","premonsoon","monsoon","postmonsoon"];
seasonN = [8,7,8,7];
dur_h = 12;
lead_h = 6;
errorLevels = [0 0.10 0.20 0.30];
warningLevels = [true false];

assert(exist('mpcCtrl','file')==2, 'mpcCtrl.m is not on the MATLAB path.');
assert(exist('parameters','file')==2, 'parameters.m is not on the MATLAB path.');
pvFile=fullfile('results','windows_pv.csv');
metaFile=fullfile('results','windows.csv');
assert(isfile(pvFile)&&isfile(metaFile), 'NASA windows missing; run prepareNASAWindows.m first.');
P=readtable(pvFile); W=readtable(metaFile);
assert(numel(unique(P.WindowID))==100, 'Expected 100 NASA windows.');

% Reproduce the season-stratified 30-window sample used by T10.
rng(8100,'twister'); selectedIDs=zeros(Nfull,1); z=0;
for s=1:numel(seasonNames)
    cand=W.window_id(string(W.season)==seasonNames(s));
    assert(numel(cand)>=seasonN(s),'Not enough windows for season %s.',seasonNames(s));
    pick=randperm(numel(cand),seasonN(s));
    selectedIDs(z+(1:seasonN(s)))=cand(pick); z=z+seasonN(s);
end

Nrun=numel(selectedIDs)*numel(warningLevels)*numel(errorLevels);
fprintf('T18: %d windows x %d warning states x %d forecast levels = %d runs.\n', ...
    numel(selectedIDs),numel(warningLevels),numel(errorLevels),Nrun);

par=parameters(); par.days=4; par.H=24; par.riskThr=0.5;
par.reserveFrac=0.20; par.tankTargetFrac=0.90; par.useRisk=true;
records=repmat(struct('window_id',0,'season',"",'forecast_error',0, ...
    'warned',false,'outage_deficit_m3',0,'water_deficit_eval_m3',0, ...
    'essential_pct',0,'unserved_essential_kwh',0,'grid_cost_eval',0, ...
    'battery_cycles_eval',0,'survival_h',0),Nrun,1);

runNo=0; t0=tic;
for ii=1:numel(selectedIDs)
    id=selectedIDs(ii);
    rr=find(P.WindowID==id); [~,ord]=sort(P.HourInWindow(rr)); rr=rr(ord);
    assert(numel(rr)==96&&isequal(P.HourInWindow(rr),(0:95)'), ...
        'Window %d must have ordered hours 0:95.',id);
    pv=P.PV_kW(rr); assert(all(isfinite(pv)),'Invalid PV values in window %d.',id);
    wm=find(W.window_id==id,1); assert(~isempty(wm),'Metadata missing for window %d.',id);
    season=string(W.season(wm)); startTime=W.start_LST(wm);
    if ~isdatetime(startTime), startTime=datetime(string(startTime),'InputFormat','yyyy-MM-dd HH:mm'); end
    rng(70000+id,'twister'); outageStart0=randi([24 48]);

    for warned=warningLevels
        sc=makeT10Scenario(pv,id,season,startTime,outageStart0,dur_h,warned,lead_h);
        outageMask=(sc.gridOn==0);
        assert(sum(outageMask)==dur_h,'Outage duration mismatch.');

        for ei=1:numel(errorLevels)
            err=errorLevels(ei);
            % Same error realization for a given window/warning/error level.
            rng(600000 + id*100 + ei*2 + double(warned),'twister');
            out=simulateForecastError(sc,par,err);

            outageDef=sum(max(sc.dem(outageMask)-out.w(outageMask),0));
            unserved=sum(out.ue(outageMask));
            essentialPct=100*(1-unserved/(par.Le*dur_h));
            evalIdx=25:96;
            waterEval=sum(max(sc.dem(evalIdx)-out.w(evalIdx),0));
            gridCost=par.cg*sum(out.gi(evalIdx));
            cycles=sum(out.c(evalIdx)+out.d(evalIdx))/(2*(par.Emax-par.Emin));
            firstUnserved=find(out.ue(outageMask)>1e-6,1);
            if isempty(firstUnserved), survival=dur_h; else, survival=firstUnserved-1; end

            runNo=runNo+1;
            records(runNo)=struct('window_id',id,'season',season,'forecast_error',err, ...
                'warned',warned,'outage_deficit_m3',outageDef, ...
                'water_deficit_eval_m3',waterEval,'essential_pct',essentialPct, ...
                'unserved_essential_kwh',unserved,'grid_cost_eval',gridCost, ...
                'battery_cycles_eval',cycles,'survival_h',survival);
        end
    end
    fprintf('Window %d (%d/%d) complete.\n',id,ii,numel(selectedIDs));
end

Raw=struct2table(records);
assert(height(Raw)==Nrun,'Unexpected T18 row count.');
assert(all(isfinite(Raw.outage_deficit_m3))&&all(isfinite(Raw.grid_cost_eval)), ...
    'Non-finite T18 metric.');
Summary=groupsummary(Raw,{'forecast_error','warned'},'mean', ...
    {'outage_deficit_m3','water_deficit_eval_m3','essential_pct', ...
     'grid_cost_eval','battery_cycles_eval','survival_h'});

outDir=fullfile('results','exp7','T18_forecast_error');
if ~isfolder(outDir), mkdir(outDir); end
writetable(Raw,fullfile(outDir,'T18_raw.csv'));
writetable(Summary,fullfile(outDir,'T18_summary.csv'));
save(fullfile(outDir,'T18_forecast_error.mat'),'Raw','Summary','par', ...
    'selectedIDs','errorLevels','dur_h','lead_h');

% Paired difference from perfect forecast, matched by window and warning state.
Effects=table('Size',[numel(errorLevels)-1 7], ...
    'VariableTypes',{'double','logical','double','double','double','double','double'}, ...
    'VariableNames',{'forecast_error','warned','n','mean_deficit_change_m3', ...
    'ci95_low','ci95_high','ties'});
k=0;
for ei=2:numel(errorLevels)
    for warned=warningLevels
        k=k+1; d=zeros(numel(selectedIDs),1);
        for j=1:numel(selectedIDs)
            id=selectedIDs(j);
            a=Raw.outage_deficit_m3(Raw.window_id==id & Raw.warned==warned & Raw.forecast_error==errorLevels(ei));
            b=Raw.outage_deficit_m3(Raw.window_id==id & Raw.warned==warned & Raw.forecast_error==0);
            assert(numel(a)==1&&numel(b)==1,'Pairing error for window %d.',id);
            d(j)=a-b;
        end
        hw=1.96*std(d)/sqrt(numel(d));
        Effects(k,:)={errorLevels(ei),warned,numel(d),mean(d),mean(d)-hw,mean(d)+hw,sum(abs(d)<1e-9)};
    end
end
writetable(Effects,fullfile(outDir,'T18_paired_effects.csv'));
save(fullfile(outDir,'T18_forecast_error.mat'),'Effects','-append');
fprintf('T18 complete: %d runs in %.1f seconds. Outputs: %s\n',Nrun,toc(t0),outDir);
disp(Summary); disp(Effects);

function out=simulateForecastError(sc,par,err)
% Apply noise to forecasts only. Plant dynamics always use the true signals.
T=numel(sc.pv); E=par.E0; V=par.V0;
fields={'E','V','gi','ue','w','c','d','u','ln','spill'};
for k=1:numel(fields), out.(fields{k})=zeros(T,1); end
for t=1:T
    idx=t:min(t+par.H-1,T); Hn=numel(idx); lead=(0:Hn-1)';
    scale=err*sqrt(lead/max(par.H-1,1));
    % Current-hour forecast is exact; uncertainty grows with lead time.
    ep=scale.*randn(Hn,1); ed=scale.*randn(Hn,1); el=scale.*randn(Hn,1);
    fc.pv=max(0,sc.pv(idx).*(1+ep));
    fc.dem=max(0,sc.dem(idx).*(1+ed));
    fc.Ln=max(0,sc.Ln(idx).*(1+el));
    fc.risk=sc.risk(idx);
    x.E=E; x.V=V; x.t=t; x.gridOn=sc.gridOn(t);
    a=mpcCtrl(x,fc,par);

    % Realized system uses actual PV/load/demand, never the noisy forecast.
    w=min(sc.dem(t),V); V=V-w;
    u=min(max(a.u,0),1); pumped=min(u*par.Qp,par.Vmax-V); u=pumped/par.Qp;
    c=min([max(a.c,0),par.Pbat,(par.Emax-E)/par.etac]);
    d=min([max(a.d,0),par.Pbat,(E-par.Emin)*par.etad]);
    ln=min(max(a.ln,0),sc.Ln(t));
    need=par.Le+ln+u*par.Pp+c; res=need-sc.pv(t)-d;
    gi=min(max(res,0),par.Gmax*sc.gridOn(t)); short=max(res,0)-gi;
    extra=min([short,par.Pbat-d,max(0,(E-par.Emin)*par.etad-d)]);
    d=d+extra; short=short-extra;
    cut=min(c,short); c=c-cut; short=short-cut;
    cutp=min(u*par.Pp,short); u=(u*par.Pp-cutp)/par.Pp; short=short-cutp;
    cutl=min(ln,short); ln=ln-cutl; short=short-cutl;
    E=E+par.etac*c-d/par.etad; V=V+u*par.Qp;
    out.E(t)=E; out.V(t)=V; out.gi(t)=gi; out.ue(t)=short;
    out.w(t)=w; out.c(t)=c; out.d(t)=d; out.u(t)=u; out.ln(t)=ln;
    out.spill(t)=max(-res,0);
end
end

function sc=makeT10Scenario(pv,id,season,startTime,start0,dur,warned,lead)
T=96; s=start0+1; e=s+dur-1; assert(e<=T,'Outage exceeds window.');
h=mod((0:T-1)',24); dem=(15/8)*((h>=6 & h<=9)|(h>=16 & h<=19)); Ln=0.5*(h>=8 & h<=17);
rng(90000+id,'twister'); risk=min(max(0.10+0.05*randn(T,1),0),1);
faProb=0.3; faLen=3;
for day=1:4
    if rand<faProb
        f0=(day-1)*24+randi([0 24-faLen]);
        if (f0+faLen-1<start0-lead-faLen)||(f0>start0+dur-1)
            idx=(f0+1):(f0+faLen); risk(idx)=max(risk(idx),0.7);
        end
    end
end
if warned
    a=max(s-lead,1); if a<s, risk(a:s-1)=max(risk(a:s-1),linspace(0.1,0.9,s-a)'); end
end
sc.pv=pv(:); sc.dem=dem(:); sc.Ln=Ln(:); sc.gridOn=ones(T,1); sc.gridOn(s:e)=0;
sc.risk=min(max(risk,0),1); sc.start=s; sc.dur=dur; sc.startHr=start0;
sc.cloudy=NaN; sc.detected=warned; sc.seed=id; sc.evalIdx=(25:T)';
sc.meta=struct('season',season,'window_start_LST',startTime,'outage_start_h',start0, ...
    'dur_h',dur,'warned',warned,'lead_h',lead);
end
