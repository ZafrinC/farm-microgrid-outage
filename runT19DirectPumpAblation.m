%% T19: Tank ablation with a direct pump-to-field route available
% This is a new structural model experiment. The single pump's capacity is
% shared between filling the tank and delivering water directly to the field.
% Compare tank ON/OFF with the same T10 NASA windows and warning conditions.

close all; clc;
Nfull=30;
seasonNames=["winter","premonsoon","monsoon","postmonsoon"];
seasonN=[8,7,8,7]; dur_h=12; lead_h=6;
riskLevels=[true false]; tankLevels=[true false]; warningLevels=[true false];

assert(exist('mpcCtrlDirectPump','file')==2,'mpcCtrlDirectPump.m is not on the path.');
assert(exist('simulateDirectPump','file')==2,'simulateDirectPump.m is not on the path.');
pvFile=fullfile('results','windows_pv.csv'); metaFile=fullfile('results','windows.csv');
assert(isfile(pvFile)&&isfile(metaFile),'NASA windows missing; run prepareNASAWindows.m first.');
P=readtable(pvFile); W=readtable(metaFile);
assert(numel(unique(P.WindowID))==100,'Expected 100 NASA windows.');

% Match the T10 season-stratified window IDs exactly.
rng(8100,'twister'); selectedIDs=zeros(Nfull,1); z=0;
for s=1:numel(seasonNames)
    cand=W.window_id(string(W.season)==seasonNames(s));
    assert(numel(cand)>=seasonN(s),'Not enough windows for season %s.',seasonNames(s));
    pick=randperm(numel(cand),seasonN(s));
    selectedIDs(z+(1:seasonN(s)))=cand(pick); z=z+seasonN(s);
end
Nrun=numel(selectedIDs)*numel(riskLevels)*numel(tankLevels)*numel(warningLevels);
fprintf('T19: %d windows x risk/tank 2x2 x 2 warning states = %d runs.\n',numel(selectedIDs),Nrun);

par0=parameters(); par0.days=4; par0.H=24; par0.riskThr=0.5;
par0.reserveFrac=0.20; par0.tankTargetFrac=0.90;
records=repmat(struct('window_id',0,'season',"",'outage_start_h',0,'warned',false, ...
    'risk_signal',"",'tank',"",'outage_deficit_m3',0,'water_deficit_eval_m3',0, ...
    'essential_pct',0,'unserved_essential_kwh',0,'grid_cost_eval',0, ...
    'battery_cycles_eval',0,'survival_h',0,'direct_water_m3',0),Nrun,1);
runNo=0; t0=tic;

for ii=1:numel(selectedIDs)
    id=selectedIDs(ii); rr=find(P.WindowID==id); [~,ord]=sort(P.HourInWindow(rr)); rr=rr(ord);
    assert(numel(rr)==96&&isequal(P.HourInWindow(rr),(0:95)'), ...
        'Window %d must have ordered hours 0:95.',id);
    pv=P.PV_kW(rr); assert(all(isfinite(pv)),'Invalid PV values in window %d.',id);
    wm=find(W.window_id==id,1); assert(~isempty(wm),'Metadata missing for window %d.',id);
    season=string(W.season(wm)); startTime=W.start_LST(wm);
    if ~isdatetime(startTime), startTime=datetime(string(startTime),'InputFormat','yyyy-MM-dd HH:mm'); end
    rng(70000+id,'twister'); outageStart0=randi([24 48]);

    for warned=warningLevels
        sc=makeT19Scenario(pv,id,season,startTime,outageStart0,dur_h,warned,lead_h);
        outageMask=(sc.gridOn==0); assert(sum(outageMask)==dur_h,'Outage duration mismatch.');
        for riskOn=riskLevels
            for tankOn=tankLevels
                par=par0; par.useRisk=riskOn;
                if ~tankOn, par.Vmax=0; par.V0=0; par.vV=0; end
                out=simulateDirectPump(@mpcCtrlDirectPump,sc,par);
                outageDef=sum(max(sc.dem(outageMask)-out.w(outageMask),0));
                unserved=sum(out.ue(outageMask)); essentialPct=100*(1-unserved/(par.Le*dur_h));
                evalIdx=25:96;
                waterEval=sum(max(sc.dem(evalIdx)-out.w(evalIdx),0));
                gridCost=par.cg*sum(out.gi(evalIdx));
                cycles=sum(out.c(evalIdx)+out.d(evalIdx))/(2*(par.Emax-par.Emin));
                firstUnserved=find(out.ue(outageMask)>1e-6,1);
                if isempty(firstUnserved), survival=dur_h; else, survival=firstUnserved-1; end
                runNo=runNo+1;
                if riskOn, rLabel="on"; else, rLabel="off"; end
                if tankOn, tLabel="on"; else, tLabel="off"; end
                records(runNo)=struct('window_id',id,'season',season,'outage_start_h',outageStart0, ...
                    'warned',warned,'risk_signal',rLabel,'tank',tLabel, ...
                    'outage_deficit_m3',outageDef,'water_deficit_eval_m3',waterEval, ...
                    'essential_pct',essentialPct,'unserved_essential_kwh',unserved, ...
                    'grid_cost_eval',gridCost,'battery_cycles_eval',cycles,'survival_h',survival, ...
                    'direct_water_m3',sum(out.wDirect(evalIdx)));
            end
        end
    end
    fprintf('Window %d (%d/%d) complete.\n',id,ii,numel(selectedIDs));
end

Raw=struct2table(records); assert(height(Raw)==Nrun,'Unexpected T19 row count.');
assert(all(isfinite(Raw.outage_deficit_m3))&&all(isfinite(Raw.grid_cost_eval)), ...
    'Non-finite T19 metric.');
Summary=groupsummary(Raw,{'risk_signal','tank','warned'},'mean', ...
    {'outage_deficit_m3','water_deficit_eval_m3','essential_pct', ...
     'grid_cost_eval','battery_cycles_eval','survival_h','direct_water_m3'});

% Paired tank-removal effect (positive means more deficit without the tank).
Effects=table('Size',[4 8], ...
    'VariableTypes',{'string','logical','double','double','double','double','double','double'}, ...
    'VariableNames',{'risk_signal','warned','n','mean_tank_removal_effect_m3', ...
    'ci95_low','ci95_high','positive_pairs','ties'});
k=0;
for riskOn=riskLevels
    for warned=warningLevels
        k=k+1; d=zeros(numel(selectedIDs),1);
        for j=1:numel(selectedIDs)
            id=selectedIDs(j);
            off=Raw.outage_deficit_m3(Raw.window_id==id & Raw.warned==warned & ...
                Raw.risk_signal==stringOnOff(riskOn) & Raw.tank=="off");
            on=Raw.outage_deficit_m3(Raw.window_id==id & Raw.warned==warned & ...
                Raw.risk_signal==stringOnOff(riskOn) & Raw.tank=="on");
            assert(numel(off)==1&&numel(on)==1,'Pairing error for window %d.',id);
            d(j)=off-on;
        end
        hw=1.96*std(d)/sqrt(numel(d));
        Effects(k,:)={stringOnOff(riskOn),warned,numel(d),mean(d), ...
            mean(d)-hw,mean(d)+hw,sum(d>1e-9),sum(abs(d)<=1e-9)};
    end
end

outDir=fullfile('results','exp8','T19_direct_pump');
if ~isfolder(outDir), mkdir(outDir); end
writetable(Raw,fullfile(outDir,'T19_raw.csv'));
writetable(Summary,fullfile(outDir,'T19_summary.csv'));
writetable(Effects,fullfile(outDir,'T19_paired_tank_effects.csv'));
save(fullfile(outDir,'T19_direct_pump.mat'),'Raw','Summary','Effects','par0', ...
    'selectedIDs','dur_h','lead_h');
fprintf('T19 complete: %d runs in %.1f seconds. Outputs: %s\n',Nrun,toc(t0),outDir);
disp(Summary); disp(Effects);

function sc=makeT19Scenario(pv,id,season,startTime,start0,dur,warned,lead)
T=96; s=start0+1; e=s+dur-1; assert(e<=T,'Outage exceeds window.');
h=mod((0:T-1)',24); dem=(15/8)*((h>=6 & h<=9)|(h>=16 & h<=19));
Ln=0.5*(h>=8 & h<=17);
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
function s=stringOnOff(v)
if v, s="on"; else, s="off"; end
end
