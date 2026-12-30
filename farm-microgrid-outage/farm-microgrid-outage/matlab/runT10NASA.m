% T10 NASA ablation study.
% Ablation without the risk signal and without the tank.
% This script uses the same 30 season-stratified NASA windows as T8, 12 h outages,
% paired warned/missed scenarios, and a 2x2 MPC ablation:
%   1) risk ON, tank ON (full MPC)
%   2) risk OFF, tank ON
%   3) risk ON, tank OFF
%   4) risk OFF, tank OFF
% Set pilot=true for 2 windows first. After checking the pilot, set false for 30.
%
% Required files on the MATLAB path: parameters.m, simulate.m, mpcCtrl.m,
% prepareNASAWindows.m outputs results/windows.csv and results/windows_pv.csv.

close all; clc;
pilot = false;
Nfull = 30;
seasonNames = ["winter","premonsoon","monsoon","postmonsoon"];
seasonN = [8,7,8,7];
dur_h = 12;
lead_h = 6;

assert(exist('mpcCtrl','file')==2, 'mpcCtrl.m is not on the MATLAB path.');
assert(exist('simulate','file')==2, 'simulate.m is not on the MATLAB path.');
assert(exist('parameters','file')==2, 'parameters.m is not on the MATLAB path.');
pvFile=fullfile('results','windows_pv.csv'); metaFile=fullfile('results','windows.csv');
assert(isfile(pvFile)&&isfile(metaFile), 'NASA windows missing; run prepareNASAWindows.m first.');
P=readtable(pvFile); W=readtable(metaFile);
assert(numel(unique(P.WindowID))==100, 'Expected 100 NASA windows.');

% Reproduce the T8 season-stratified 30-window sample.
rng(8100,'twister'); selectedIDs=zeros(Nfull,1); z=0;
for s=1:numel(seasonNames)
    cand=W.window_id(string(W.season)==seasonNames(s));
    assert(numel(cand)>=seasonN(s),'Not enough windows for season %s.',seasonNames(s));
    pick=randperm(numel(cand),seasonN(s));
    selectedIDs(z+(1:seasonN(s)))=cand(pick); z=z+seasonN(s);
end
if pilot
    runIDs=selectedIDs([1 9]);
else
    runIDs=selectedIDs;
end
riskLevels=[true false]; tankLevels=[true false]; warningLevels=[true false];
Nrun=numel(runIDs)*numel(riskLevels)*numel(tankLevels)*numel(warningLevels);
if pilot
    fprintf('T10 pilot: %d windows x risk/tank 2x2 x 2 warning states = %d runs.\n',numel(runIDs),Nrun);
else
    fprintf('T10 FULL: %d windows x risk/tank 2x2 x 2 warning states = %d runs.\n',numel(runIDs),Nrun);
end

par0=parameters(); par0.days=4; par0.H=24; par0.riskThr=0.5;
par0.reserveFrac=0.20; par0.tankTargetFrac=0.90;
records=repmat(struct('window_id',0,'season',"",'window_start_LST',NaT, ...
    'outage_start_h',0,'dur_h',dur_h,'warned',false,'risk_signal',"",'tank',"", ...
    'outage_deficit_m3',0,'water_deficit_eval_m3',0,'essential_pct',0, ...
    'unserved_essential_kwh',0,'grid_cost_eval',0,'battery_cycles_eval',0,'survival_h',0),Nrun,1);
runNo=0; t0=tic;

for ii=1:numel(runIDs)
    id=runIDs(ii); rr=find(P.WindowID==id); [~,ord]=sort(P.HourInWindow(rr)); rr=rr(ord);
    assert(numel(rr)==96&&isequal(P.HourInWindow(rr),(0:95)'), 'Window %d must have ordered hours 0:95.',id);
    pv=P.PV_kW(rr); assert(all(isfinite(pv)),'Invalid PV values in window %d.',id);
    wm=find(W.window_id==id,1); assert(~isempty(wm),'Metadata missing for window %d.',id);
    season=string(W.season(wm)); startTime=W.start_LST(wm);
    if ~isdatetime(startTime), startTime=datetime(string(startTime),'InputFormat','yyyy-MM-dd HH:mm'); end
    rng(70000+id,'twister'); outageStart0=randi([24 48]);

    for warned=warningLevels
        sc=makeT10Scenario(pv,id,season,startTime,outageStart0,dur_h,warned,lead_h);
        outageMask=(sc.gridOn==0); assert(sum(outageMask)==dur_h,'Outage duration mismatch.');
        for riskOn=riskLevels
            for tankOn=tankLevels
                par=par0; par.useRisk=riskOn;
                if ~tankOn
                    par.Vmax=0; par.V0=0; par.vV=0;
                end
                out=simulate(@mpcCtrl,sc,par);
                outageDef=sum(max(sc.dem(outageMask)-out.w(outageMask),0));
                unserved=sum(out.ue(outageMask)); essentialPct=100*(1-unserved/(par.Le*dur_h));
                evalIdx=25:96; waterEval=sum(max(sc.dem(evalIdx)-out.w(evalIdx),0));
                gridCost=par.cg*sum(out.gi(evalIdx));
                cycles=sum(out.c(evalIdx)+out.d(evalIdx))/(2*(par.Emax-par.Emin));
                firstUnserved=find(out.ue(outageMask)>1e-6,1);
                if isempty(firstUnserved), survival=dur_h; else, survival=firstUnserved-1; end
                runNo=runNo+1;
                if riskOn, rLabel="on"; else, rLabel="off"; end
                if tankOn, tLabel="on"; else, tLabel="off"; end
                records(runNo)=struct('window_id',id,'season',season,'window_start_LST',startTime, ...
                    'outage_start_h',outageStart0,'dur_h',dur_h,'warned',warned,'risk_signal',rLabel,'tank',tLabel, ...
                    'outage_deficit_m3',outageDef,'water_deficit_eval_m3',waterEval, ...
                    'essential_pct',essentialPct,'unserved_essential_kwh',unserved, ...
                    'grid_cost_eval',gridCost,'battery_cycles_eval',cycles,'survival_h',survival);
            end
        end
    end
    fprintf('Window %d (%d/%d) complete.\n',id,ii,numel(runIDs));
end

elapsed_s=toc(t0); Raw=struct2table(records);
assert(height(Raw)==Nrun,'Unexpected T10 row count.');
assert(all(isfinite(Raw.outage_deficit_m3))&&all(isfinite(Raw.grid_cost_eval)), 'Non-finite T10 metric.');
% Each paired window/warning state must have all four ablation configurations.
for id=runIDs(:)'
 for warned=warningLevels
  q=Raw.window_id==id & Raw.warned==warned;
  assert(sum(q)==4,'Missing one or more ablation rows for window %d, warned=%d.',id,warned);
 end
end
% Turning the risk input off must make warned/missed cases identical for each window/tank state.
for id=runIDs(:)'
 for tankOn=tankLevels
  a=Raw(Raw.window_id==id & Raw.warned & Raw.risk_signal=="off" & Raw.tank==stringOnOff(tankOn),:);
  b=Raw(Raw.window_id==id & ~Raw.warned & Raw.risk_signal=="off" & Raw.tank==stringOnOff(tankOn),:);
  assert(height(a)==1&&height(b)==1&&abs(a.outage_deficit_m3-b.outage_deficit_m3)<1e-8, ...
      'Risk-off warned/missed mismatch; inspect paired scenario construction.');
 end
end
Summary=makeT10Summary(Raw);
Effects=makeT10Effects(Raw,runIDs);
if pilot, outDir=fullfile('results','exp4','T10_pilot'); else, outDir=fullfile('results','exp4'); end
if ~isfolder(outDir), mkdir(outDir); end
writetable(Raw,fullfile(outDir,'T10_raw.csv'));
writetable(Summary,fullfile(outDir,'T10_summary.csv'));
writetable(Effects,fullfile(outDir,'T10_paired_effects.csv'));
save(fullfile(outDir,'T10_NASA.mat'),'Raw','Summary','Effects','par0','runIDs','dur_h','lead_h','elapsed_s','pilot');

% Figure: outage water deficit by risk state, split by tank availability and warning.
fig=figure('Color','w'); tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for p=1:2
    if p==1, tankName="on"; titleText='Tank available'; else, tankName="off"; titleText='Tank removed'; end
    ax=nexttile; hold(ax,'on');
    for warned=warningLevels
      vals=zeros(1,2); errs=zeros(1,2);
      for q=1:2
        if q==1, riskName="on"; else, riskName="off"; end
        row=Summary(Summary.tank==tankName & Summary.risk_signal==riskName & Summary.warned==warned,:);
        vals(q)=row.mean_deficit_m3; errs(q)=row.ci95_halfwidth_m3;
      end
      if warned, ls='-o'; lab='Warning received'; else, ls='--s'; lab='Warning missed'; end
      errorbar(ax,1:2,vals,errs,ls,'LineWidth',1.2,'MarkerSize',6,'DisplayName',lab);
    end
    xlim(ax,[0.8 2.2]); xticks(ax,[1 2]); xticklabels(ax,{'Risk on','Risk off'});
    ylabel(ax,'Outage water deficit (m^3)'); title(ax,titleText); grid(ax,'on'); legend(ax,'Location','best','Box','off');
end
figDir='figs'; if ~isfolder(figDir), mkdir(figDir); end
stem='T10_pilot'; if ~pilot, stem='T10_ablation'; end
exportgraphics(fig,fullfile(figDir,[stem '.png']),'Resolution',300);
exportgraphics(fig,fullfile(figDir,[stem '.pdf']),'ContentType','vector');
fprintf('\nT10 run count: %d | elapsed: %.1f seconds | pilot=%d\n',height(Raw),elapsed_s,pilot);
disp(Summary); disp(Effects);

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
sc.meta=struct('season',season,'window_start_LST',startTime,'outage_start_h',start0,'dur_h',dur, ...
 'warned',warned,'lead_h',lead);
end

function S=makeT10Summary(R)
keys=unique(R(:,{'risk_signal','tank','warned'}),'rows','stable');
rows=repmat(struct('risk_signal',"",'tank',"",'warned',false,'n',0,'mean_deficit_m3',0, ...
 'sd_deficit_m3',0,'ci95_halfwidth_m3',0,'mean_essential_pct',0,'mean_grid_cost',0,'mean_battery_cycles',0),height(keys),1);
for k=1:height(keys)
 q=R.risk_signal==keys.risk_signal(k)&R.tank==keys.tank(k)&R.warned==keys.warned(k);
 x=R.outage_deficit_m3(q); n=numel(x);
 rows(k)=struct('risk_signal',keys.risk_signal(k),'tank',keys.tank(k),'warned',keys.warned(k), ...
  'n',n,'mean_deficit_m3',mean(x),'sd_deficit_m3',std(x),'ci95_halfwidth_m3',1.96*std(x)/sqrt(n), ...
  'mean_essential_pct',mean(R.essential_pct(q)),'mean_grid_cost',mean(R.grid_cost_eval(q)), ...
  'mean_battery_cycles',mean(R.battery_cycles_eval(q)));
end
S=struct2table(rows);
end

function E=makeT10Effects(R,ids)
% Paired per-window contrasts; positive means the first named condition has more deficit.
rows=repmat(struct('contrast',"",'tank',"",'warned',false,'n',numel(ids),'mean_diff_m3',0, ...
 'ci95_low',0,'ci95_high',0,'wins_positive',0,'wins_negative',0,'ties',0),6,1); k=0;
for tank=["on","off"]
 for warned=[true false]
  d=zeros(numel(ids),1);
  for i=1:numel(ids)
   id=ids(i);
   on=R.outage_deficit_m3(R.window_id==id&R.warned==warned&R.risk_signal=="on"&R.tank==tank);
   off=R.outage_deficit_m3(R.window_id==id&R.warned==warned&R.risk_signal=="off"&R.tank==tank);
   assert(numel(on)==1&&numel(off)==1); d(i)=off-on; % risk OFF minus ON
  end
  k=k+1; rows(k)=contrastRow("risk_off_minus_on",tank,warned,d);
 end
end
for warned=[true false]
 d=zeros(numel(ids),1);
 for i=1:numel(ids)
  id=ids(i); no=R.outage_deficit_m3(R.window_id==id&R.warned==warned&R.risk_signal=="on"&R.tank=="off");
  yes=R.outage_deficit_m3(R.window_id==id&R.warned==warned&R.risk_signal=="on"&R.tank=="on");
  assert(numel(no)==1&&numel(yes)==1); d(i)=no-yes; % tank OFF minus ON
 end
 k=k+1; rows(k)=contrastRow("tank_off_minus_on","both",warned,d);
end
E=struct2table(rows);
end
function r=contrastRow(label,tank,warned,d)
n=numel(d); hw=1.96*std(d)/sqrt(n);
r=struct('contrast',label,'tank',tank,'warned',warned,'n',n,'mean_diff_m3',mean(d), ...
 'ci95_low',mean(d)-hw,'ci95_high',mean(d)+hw,'wins_positive',sum(d>1e-9), ...
 'wins_negative',sum(d<-1e-9),'ties',sum(abs(d)<=1e-9));
end
function s=stringOnOff(v)
if v, s="on"; else, s="off"; end
end
