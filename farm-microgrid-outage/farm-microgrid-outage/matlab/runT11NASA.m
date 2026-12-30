% T11 RQ3 heatmap: when is added tank capacity more useful than added battery capacity?
% The parameter grid is a study choice. This script
% makes that choice explicit: battery multipliers 0.5:0.5:2.0 and tank capacities
% 0:5:20 m^3, 12 h missed-warning outage, 30 season-stratified NASA windows.
% Primary metric: water deficit during outage. Risk input is held to the same
% low-no-warning signal for every paired resource configuration.
% Pilot=true runs 2 windows (40 runs); inspect it, then set false for 30 (600 runs).

close all; clc;
pilot=false; Nfull=30;
seasonNames=["winter","premonsoon","monsoon","postmonsoon"];
seasonN=[8,7,8,7];
bMultList=[0.5 1.0 1.5 2.0]; tankCapList=[0 5 10 15 20];
dur_h=12; riskThr=0.5;

assert(exist('mpcCtrl','file')==2,'mpcCtrl.m is not on the MATLAB path.');
assert(exist('simulate','file')==2,'simulate.m is not on the MATLAB path.');
assert(exist('parameters','file')==2,'parameters.m is not on the MATLAB path.');
pvFile=fullfile('results','windows_pv.csv'); metaFile=fullfile('results','windows.csv');
assert(isfile(pvFile)&&isfile(metaFile),'NASA windows missing; run prepareNASAWindows.m first.');
P=readtable(pvFile); W=readtable(metaFile);
assert(numel(unique(P.WindowID))==100,'Expected 100 NASA windows.');

% Reproduce the same 30-window season-stratified sample used by T8/T10.
rng(8100,'twister'); selectedIDs=zeros(Nfull,1); z=0;
for s=1:numel(seasonNames)
    cand=W.window_id(string(W.season)==seasonNames(s));
    assert(numel(cand)>=seasonN(s),'Not enough windows for season %s.',seasonNames(s));
    pick=randperm(numel(cand),seasonN(s));
    selectedIDs(z+(1:seasonN(s)))=cand(pick); z=z+seasonN(s);
end
if pilot, runIDs=selectedIDs([1 9]); else, runIDs=selectedIDs; end
Nrun=numel(runIDs)*numel(bMultList)*numel(tankCapList);
if pilot
    fprintf('T11 pilot: %d windows x %d battery levels x %d tank levels = %d runs.\n', ...
        numel(runIDs),numel(bMultList),numel(tankCapList),Nrun);
else
    fprintf('T11 FULL: %d windows x %d battery levels x %d tank levels = %d runs.\n', ...
        numel(runIDs),numel(bMultList),numel(tankCapList),Nrun);
end

par0=parameters(); par0.days=4; par0.H=24; par0.riskThr=riskThr; par0.useRisk=true;
records=repmat(struct('window_id',0,'season',"",'window_start_LST',NaT, ...
 'outage_start_h',0,'dur_h',dur_h,'warned',false,'b_mult',0,'Emax_kWh',0, ...
 'E0_kWh',0,'tank_capacity_m3',0,'tank_initial_m3',0,'outage_deficit_m3',0, ...
 'water_deficit_eval_m3',0,'essential_pct',0,'unserved_essential_kwh',0, ...
 'grid_cost_eval',0,'battery_cycles_eval',0,'survival_h',0),Nrun,1);
runNo=0; t0=tic;
for ii=1:numel(runIDs)
    id=runIDs(ii); rr=find(P.WindowID==id); [~,ord]=sort(P.HourInWindow(rr)); rr=rr(ord);
    assert(numel(rr)==96&&isequal(P.HourInWindow(rr),(0:95)'), ...
        'Window %d must have ordered hours 0:95.',id);
    pv=P.PV_kW(rr); assert(all(isfinite(pv)),'Invalid PV in window %d.',id);
    wm=find(W.window_id==id,1); assert(~isempty(wm),'Metadata missing for window %d.',id);
    season=string(W.season(wm)); startTime=W.start_LST(wm);
    if ~isdatetime(startTime), startTime=datetime(string(startTime),'InputFormat','yyyy-MM-dd HH:mm'); end
    rng(70000+id,'twister'); outageStart0=randi([24 48]);
    sc=makeT11Scenario(pv,id,season,startTime,outageStart0,dur_h);
    outageMask=(sc.gridOn==0); assert(sum(outageMask)==dur_h,'Outage duration mismatch.');
    for bi=1:numel(bMultList)
      bmult=bMultList(bi);
      for vi=1:numel(tankCapList)
        tankCap=tankCapList(vi); par=par0;
        % Scale usable battery energy window; retain midpoint initial SOC.
        par.Emax=par0.Emin+bmult*(par0.Emax-par0.Emin);
        par.E0=0.5*(par.Emin+par.Emax);
        % Scale initial stored water at the baseline 10% fill fraction.
        par.Vmax=tankCap; par.V0=0.10*tankCap;
        out=simulate(@mpcCtrl,sc,par);
        outageDef=sum(max(sc.dem(outageMask)-out.w(outageMask),0));
        unserved=sum(out.ue(outageMask)); essentialPct=100*(1-unserved/(par.Le*dur_h));
        evalIdx=25:96; waterEval=sum(max(sc.dem(evalIdx)-out.w(evalIdx),0));
        gridCost=par.cg*sum(out.gi(evalIdx));
        cycles=sum(out.c(evalIdx)+out.d(evalIdx))/(2*(par.Emax-par.Emin));
        firstUnserved=find(out.ue(outageMask)>1e-6,1);
        if isempty(firstUnserved), survival=dur_h; else, survival=firstUnserved-1; end
        runNo=runNo+1;
        records(runNo)=struct('window_id',id,'season',season,'window_start_LST',startTime, ...
          'outage_start_h',outageStart0,'dur_h',dur_h,'warned',false,'b_mult',bmult, ...
          'Emax_kWh',par.Emax,'E0_kWh',par.E0,'tank_capacity_m3',tankCap, ...
          'tank_initial_m3',par.V0,'outage_deficit_m3',outageDef, ...
          'water_deficit_eval_m3',waterEval,'essential_pct',essentialPct, ...
          'unserved_essential_kwh',unserved,'grid_cost_eval',gridCost, ...
          'battery_cycles_eval',cycles,'survival_h',survival);
      end
    end
    fprintf('Window %d (%d/%d) complete.\n',id,ii,numel(runIDs));
end
elapsed_s=toc(t0); Raw=struct2table(records);
assert(height(Raw)==Nrun,'Unexpected T11 row count.');
assert(all(isfinite(Raw.outage_deficit_m3))&&all(isfinite(Raw.grid_cost_eval)), ...
    'Non-finite T11 metric found.');
for id=runIDs(:)'
    assert(sum(Raw.window_id==id)==numel(bMultList)*numel(tankCapList), ...
        'Incomplete resource grid for window %d.',id);
end
Summary=makeT11Summary(Raw,bMultList,tankCapList);
Marginal=makeT11Marginal(Raw,runIDs,bMultList,tankCapList);
if pilot, outDir=fullfile('results','exp5','T11_pilot'); else, outDir=fullfile('results','exp5'); end
if ~isfolder(outDir), mkdir(outDir); end
writetable(Raw,fullfile(outDir,'T11_raw.csv'));
writetable(Summary,fullfile(outDir,'T11_summary.csv'));
writetable(Marginal,fullfile(outDir,'T11_marginal_comparison.csv'));
save(fullfile(outDir,'T11_NASA.mat'),'Raw','Summary','Marginal','par0','runIDs', ...
    'bMultList','tankCapList','dur_h','riskThr','elapsed_s','pilot');

% Heatmap 1: mean deficit over the full resource grid.
Dmap=nan(numel(bMultList),numel(tankCapList));
for bi=1:numel(bMultList)
 for vi=1:numel(tankCapList)
  q=Summary.b_mult==bMultList(bi)&Summary.tank_capacity_m3==tankCapList(vi);
  Dmap(bi,vi)=Summary.mean_deficit_m3(q);
 end
end
% Heatmap 2: compare one practical increment of each resource.
% Positive means +5 m^3 of tank capacity reduces deficit more than +0.5 battery multiplier.
Mmap=nan(numel(bMultList)-1,numel(tankCapList)-1);
for bi=1:numel(bMultList)-1
 for vi=1:numel(tankCapList)-1
  q=Marginal.b_mult==bMultList(bi)&Marginal.tank_capacity_m3==tankCapList(vi);
  Mmap(bi,vi)=Marginal.mean_tank_gain_minus_battery_gain_m3(q);
 end
end
fig=figure('Color','w'); tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
ax=nexttile; imagesc(ax,tankCapList,bMultList,Dmap); set(ax,'YDir','normal');
xticks(ax,tankCapList); yticks(ax,bMultList); xlabel(ax,'Tank capacity (m^3)');
ylabel(ax,'Battery multiplier'); title(ax,'Mean outage water deficit (m^3)'); colorbar(ax); grid(ax,'on');
for bi=1:numel(bMultList)
 for vi=1:numel(tankCapList)
  text(ax,tankCapList(vi),bMultList(bi),sprintf('%.2f',Dmap(bi,vi)), ...
      'HorizontalAlignment','center','Color','k','FontSize',8);
 end
end
ax=nexttile; imagesc(ax,tankCapList(1:end-1),bMultList(1:end-1),Mmap); set(ax,'YDir','normal');
xticks(ax,tankCapList(1:end-1)); yticks(ax,bMultList(1:end-1));
xlabel(ax,'Starting tank capacity (m^3)'); ylabel(ax,'Starting battery multiplier');
title(ax,'Tank gain minus battery gain (m^3)'); colorbar(ax); grid(ax,'on');
lim=max(abs(Mmap(:))); if isfinite(lim)&&lim>0, clim(ax,[-lim lim]); end
for bi=1:size(Mmap,1)
 for vi=1:size(Mmap,2)
  text(ax,tankCapList(vi),bMultList(bi),sprintf('%.2f',Mmap(bi,vi)), ...
      'HorizontalAlignment','center','Color','k','FontSize',8);
 end
end
figDir='figs'; if ~isfolder(figDir), mkdir(figDir); end
if pilot, stem='T11_pilot'; else, stem='T11_RQ3_heatmaps'; end
exportgraphics(fig,fullfile(figDir,[stem '.png']),'Resolution',300);
exportgraphics(fig,fullfile(figDir,[stem '.pdf']),'ContentType','vector');
fprintf('\nT11 run count: %d | elapsed: %.1f seconds | pilot=%d\n',height(Raw),elapsed_s,pilot);
disp(Summary); disp(Marginal);

function sc=makeT11Scenario(pv,id,season,startTime,start0,dur)
T=96; s=start0+1; e=s+dur-1; assert(e<=T,'Outage exceeds window.');
h=mod((0:T-1)',24); dem=(15/8)*((h>=6 & h<=9)|(h>=16 & h<=19)); Ln=0.5*(h>=8 & h<=17);
% Missed-warning case: low baseline risk only, identical for every capacity setting.
rng(90000+id,'twister'); risk=min(max(0.10+0.05*randn(T,1),0),1);
sc.pv=pv(:); sc.dem=dem(:); sc.Ln=Ln(:); sc.gridOn=ones(T,1); sc.gridOn(s:e)=0;
sc.risk=risk; sc.start=s; sc.dur=dur; sc.startHr=start0; sc.cloudy=NaN;
sc.detected=false; sc.seed=id; sc.evalIdx=(25:T)';
sc.meta=struct('season',season,'window_start_LST',startTime,'outage_start_h',start0, ...
 'dur_h',dur,'warned',false);
end

function S=makeT11Summary(R,bList,vList)
rows=repmat(struct('b_mult',0,'tank_capacity_m3',0,'n',0,'mean_deficit_m3',0, ...
 'sd_deficit_m3',0,'ci95_halfwidth_m3',0,'mean_essential_pct',0,'mean_grid_cost',0, ...
 'mean_battery_cycles',0),numel(bList)*numel(vList),1); k=0;
for bi=1:numel(bList)
 for vi=1:numel(vList)
  x=R.outage_deficit_m3(R.b_mult==bList(bi)&R.tank_capacity_m3==vList(vi)); n=numel(x); k=k+1;
  rows(k)=struct('b_mult',bList(bi),'tank_capacity_m3',vList(vi),'n',n, ...
   'mean_deficit_m3',mean(x),'sd_deficit_m3',std(x),'ci95_halfwidth_m3',1.96*std(x)/sqrt(n), ...
   'mean_essential_pct',mean(R.essential_pct(R.b_mult==bList(bi)&R.tank_capacity_m3==vList(vi))), ...
   'mean_grid_cost',mean(R.grid_cost_eval(R.b_mult==bList(bi)&R.tank_capacity_m3==vList(vi))), ...
   'mean_battery_cycles',mean(R.battery_cycles_eval(R.b_mult==bList(bi)&R.tank_capacity_m3==vList(vi))));
 end
end
S=struct2table(rows);
end

function M=makeT11Marginal(R,ids,bList,vList)
rows=repmat(struct('b_mult',0,'tank_capacity_m3',0,'n',numel(ids), ...
 'mean_tank_gain_m3',0,'mean_battery_gain_m3',0,'mean_tank_gain_minus_battery_gain_m3',0, ...
 'ci95_low',0,'ci95_high',0,'tank_wins',0,'battery_wins',0,'ties',0), ...
 (numel(bList)-1)*(numel(vList)-1),1); k=0;
for bi=1:numel(bList)-1
 for vi=1:numel(vList)-1
  delta=zeros(numel(ids),1); tankGain=zeros(numel(ids),1); batteryGain=zeros(numel(ids),1);
  for i=1:numel(ids)
   id=ids(i);
   d00=getD(R,id,bList(bi),vList(vi));
   d01=getD(R,id,bList(bi),vList(vi+1));
   d10=getD(R,id,bList(bi+1),vList(vi));
   tankGain(i)=d00-d01; batteryGain(i)=d00-d10;
   delta(i)=tankGain(i)-batteryGain(i);
  end
  n=numel(delta); hw=1.96*std(delta)/sqrt(n); k=k+1;
  rows(k)=struct('b_mult',bList(bi),'tank_capacity_m3',vList(vi),'n',n, ...
   'mean_tank_gain_m3',mean(tankGain),'mean_battery_gain_m3',mean(batteryGain), ...
   'mean_tank_gain_minus_battery_gain_m3',mean(delta),'ci95_low',mean(delta)-hw, ...
   'ci95_high',mean(delta)+hw,'tank_wins',sum(delta>1e-9), ...
   'battery_wins',sum(delta<-1e-9),'ties',sum(abs(delta)<=1e-9));
 end
end
M=struct2table(rows);
end
function x=getD(R,id,b,v)
x=R.outage_deficit_m3(R.window_id==id&R.b_mult==b&R.tank_capacity_m3==v);
assert(numel(x)==1,'Missing/duplicate paired observation.');
end
