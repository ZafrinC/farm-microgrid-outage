% T13 robustness: randomization seed, solar year, farm load, and battery capacity.
% Levels tested:
%   seed replicates = 1,2,3 (same PV windows; different outage-start/risk-noise seeds)
%   NASA year = each available year (4 windows/year, selected from windows.csv)
%   load multiplier = 0.8,1.0,1.2 (scales irrigation demand, essential and non-essential load)
%   battery multiplier = 0.5,1.0,1.5 (scales usable energy range; power limit unchanged)
% All factors use 12 h outage, missed-warning setup, paired MPC/fixed-reserve controllers.
% Location sensitivity is not included because only Rajshahi NASA data are available.
% Pilot=true runs a small subset; inspect it before setting pilot=false.

close all; clc;
pilot=false;
seasonNames=["winter","premonsoon","monsoon","postmonsoon"];
seasonN=[5 5 5 5];
seedRepList=[1 2 3]; loadMultList=[0.8 1.0 1.2]; batteryMultList=[0.5 1.0 1.5];
dur_h=12; riskThr=0.5;

assert(exist('mpcCtrl','file')==2,'mpcCtrl.m is not on the MATLAB path.');
assert(exist('fixedReserveCtrl','file')==2,'fixedReserveCtrl.m is not on the MATLAB path.');
assert(exist('simulate','file')==2,'simulate.m is not on the MATLAB path.');
assert(exist('parameters','file')==2,'parameters.m is not on the MATLAB path.');
pvFile=fullfile('results','windows_pv.csv'); metaFile=fullfile('results','windows.csv');
assert(isfile(pvFile)&&isfile(metaFile),'NASA windows missing; run prepareNASAWindows.m first.');
P=readtable(pvFile); W=readtable(metaFile);
assert(numel(unique(P.WindowID))==100,'Expected 100 windows in results/windows_pv.csv.');
assert(ismember('year',W.Properties.VariableNames),'windows.csv must contain the year column.');

% Base 20 windows: five from each season, deterministic.
rng(13100,'twister'); baseIDs=zeros(sum(seasonN),1); z=0;
for s=1:numel(seasonNames)
    cand=W.window_id(string(W.season)==seasonNames(s));
    assert(numel(cand)>=seasonN(s),'Not enough windows for season %s.',seasonNames(s));
    ix=randperm(numel(cand),seasonN(s));
    baseIDs(z+(1:seasonN(s)))=cand(ix); z=z+seasonN(s);
end

% Year sample: four NASA windows per year (20 total), or the same smaller count
% for every year if the 100-window library has fewer than four in any year.
yearList=unique(W.year(:))'; yearCounts=zeros(size(yearList));
for y=1:numel(yearList), yearCounts(y)=sum(W.year==yearList(y)); end
nPerYear=min(4,min(yearCounts));
assert(nPerYear>=1,'At least one sampled NASA window is required for every year.');
yearIDs=[];
for y=yearList
    cand=W.window_id(W.year==y);
    rng(13200+y,'twister'); ix=randperm(numel(cand),nPerYear);
    yearIDs=[yearIDs; cand(ix)]; %#ok<AGROW>
end
if pilot
    seedIDs=baseIDs([1 6]); loadIDs=seedIDs; battIDs=seedIDs;
    % Keep one window from each year for the pilot.
    pilotYearIDs=[];
    for y=yearList, pilotYearIDs(end+1,1)=W.window_id(find(W.year==y,1)); end %#ok<AGROW>
    yearIDs=pilotYearIDs;
else
    seedIDs=baseIDs; loadIDs=baseIDs; battIDs=baseIDs;
end

% Count paired controller runs for the four one-factor-at-a-time blocks.
Nseed=numel(seedIDs)*numel(seedRepList)*2;
Nyear=numel(yearIDs)*2;
Nload=numel(loadIDs)*numel(loadMultList)*2;
Nbatt=numel(battIDs)*numel(batteryMultList)*2;
Nrun=Nseed+Nyear+Nload+Nbatt;
if pilot
    fprintf('T13 pilot: seed=%d, year=%d, load=%d, battery=%d; total=%d runs.\n',Nseed,Nyear,Nload,Nbatt,Nrun);
else
    fprintf('T13 FULL: seed=%d, year=%d, load=%d, battery=%d; total=%d runs.\n',Nseed,Nyear,Nload,Nbatt,Nrun);
end

par0=parameters(); par0.days=4; par0.H=24; par0.riskThr=riskThr; par0.useRisk=true;
par0.reserveFrac=0.20; par0.tankTargetFrac=0.90;
ctrls={@mpcCtrl,@fixedReserveCtrl}; ctrlNames=["mpc","fixed_reserve"];
records=repmat(struct('factor',"",'level',0,'window_id',0,'year',0,'season',"", ...
 'replicate',0,'outage_start_h',0,'dur_h',dur_h,'warned',false,'controller',"", ...
 'load_multiplier',1,'battery_multiplier',1,'outage_deficit_m3',0, ...
 'essential_pct',0,'unserved_essential_kwh',0,'grid_cost_eval',0, ...
 'battery_cycles_eval',0,'survival_h',0),Nrun,1);
runNo=0; t0=tic;

% A. Seed robustness: identical PV windows, varied random seed for outage timing/risk noise.
for i=1:numel(seedIDs)
  id=seedIDs(i); [pv,season,startTime,yr]=getWindow(P,W,id);
  for rep=seedRepList
    sc=makeT13Scenario(pv,id,season,startTime,yr,dur_h,rep,1);
    par=par0;
    for c=1:numel(ctrls)
      runNo=runNo+1; records(runNo)=runOne(ctrls{c},ctrlNames(c),sc,par, ...
        "seed",rep,id,yr,season,rep,1,1,dur_h);
      showProgress(runNo,Nrun);
    end
  end
end
fprintf('T13 seed block complete.\n');

% B. Year robustness: matched 96-hour windows sampled within each calendar year.
for i=1:numel(yearIDs)
  id=yearIDs(i); [pv,season,startTime,yr]=getWindow(P,W,id);
  sc=makeT13Scenario(pv,id,season,startTime,yr,dur_h,0,1); par=par0;
  for c=1:numel(ctrls)
    runNo=runNo+1; records(runNo)=runOne(ctrls{c},ctrlNames(c),sc,par, ...
      "year",yr,id,yr,season,0,1,1,dur_h);
    showProgress(runNo,Nrun);
  end
end
fprintf('T13 year block complete (%d windows/year).\n',nPerYear);

% C. Farm-load robustness: scale irrigation demand and electrical loads together.
for i=1:numel(loadIDs)
  id=loadIDs(i); [pv,season,startTime,yr]=getWindow(P,W,id);
  for lm=loadMultList
    sc=makeT13Scenario(pv,id,season,startTime,yr,dur_h,0,lm);
    par=par0; par.Le=par0.Le*lm;
    for c=1:numel(ctrls)
      runNo=runNo+1; records(runNo)=runOne(ctrls{c},ctrlNames(c),sc,par, ...
        "load",lm,id,yr,season,0,lm,1,dur_h);
      showProgress(runNo,Nrun);
    end
  end
end
fprintf('T13 load block complete.\n');

% D. Battery-energy robustness: scale usable capacity; retain midpoint initial SOC.
for i=1:numel(battIDs)
  id=battIDs(i); [pv,season,startTime,yr]=getWindow(P,W,id);
  sc=makeT13Scenario(pv,id,season,startTime,yr,dur_h,0,1);
  for bm=batteryMultList
    par=par0; par.Emax=par0.Emin+bm*(par0.Emax-par0.Emin);
    par.E0=0.5*(par.Emin+par.Emax);
    for c=1:numel(ctrls)
      runNo=runNo+1; records(runNo)=runOne(ctrls{c},ctrlNames(c),sc,par, ...
        "battery",bm,id,yr,season,0,1,bm,dur_h);
      showProgress(runNo,Nrun);
    end
  end
end
fprintf('T13 battery block complete.\n');

elapsed_s=toc(t0); Raw=struct2table(records(1:runNo));
assert(height(Raw)==Nrun,'Unexpected T13 run count.');
assert(all(isfinite(Raw.outage_deficit_m3))&&all(isfinite(Raw.grid_cost_eval)), ...
    'Non-finite T13 result found.');
Summary=makeT13Summary(Raw);
Paired=makeT13Paired(Raw);
if pilot, outDir=fullfile('results','exp6','T13_pilot'); else, outDir=fullfile('results','exp6'); end
if ~isfolder(outDir), mkdir(outDir); end
writetable(Raw,fullfile(outDir,'T13_raw.csv'));
writetable(Summary,fullfile(outDir,'T13_summary.csv'));
writetable(Paired,fullfile(outDir,'T13_paired.csv'));
save(fullfile(outDir,'T13_NASA.mat'),'Raw','Summary','Paired','par0','baseIDs','yearIDs', ...
 'seedRepList','loadMultList','batteryMultList','dur_h','riskThr','elapsed_s','pilot');
makeT13Figure(Summary,pilot);
fprintf('\nT13 run count: %d | elapsed: %.1f seconds | pilot=%d\n',height(Raw),elapsed_s,pilot);
disp(Summary); disp(Paired);

function [pv,season,startTime,yr]=getWindow(P,W,id)
rr=find(P.WindowID==id); [~,ord]=sort(P.HourInWindow(rr)); rr=rr(ord);
assert(numel(rr)==96&&isequal(P.HourInWindow(rr),(0:95)'), 'Window %d must contain hours 0:95.',id);
pv=P.PV_kW(rr); assert(all(isfinite(pv)),'Window %d contains invalid PV.',id);
k=find(W.window_id==id,1); assert(~isempty(k),'Missing metadata for window %d.',id);
season=string(W.season(k)); startTime=W.start_LST(k);
if ~isdatetime(startTime), startTime=datetime(string(startTime),'InputFormat','yyyy-MM-dd HH:mm'); end
yr=W.year(k);
end

function sc=makeT13Scenario(pv,id,season,startTime,yr,dur,seedTag,loadMult)
T=96; h=mod((0:T-1)',24);
rng(70000+id+10000*seedTag,'twister'); s0=randi([24 48]); s=s0+1; e=s+dur-1;
dem0=(15/8)*((h>=6 & h<=9)|(h>=16 & h<=19)); Ln0=0.5*(h>=8 & h<=17);
rng(90000+id+10000*seedTag,'twister'); risk=min(max(0.10+0.05*randn(T,1),0),1);
sc.pv=pv(:); sc.dem=loadMult*dem0; sc.Ln=loadMult*Ln0; sc.gridOn=ones(T,1); sc.gridOn(s:e)=0;
sc.risk=risk; sc.start=s; sc.dur=dur; sc.startHr=s0; sc.cloudy=NaN;
sc.detected=false; sc.seed=id+10000*seedTag; sc.evalIdx=(25:T)';
sc.meta=struct('year',yr,'season',season,'window_start_LST',startTime, ...
 'outage_start_h',s0,'dur_h',dur,'warned',false,'seed_replicate',seedTag,'load_multiplier',loadMult);
end

function r=runOne(ctrl,ctrlName,sc,par,factor,level,id,yr,season,rep,lm,bm,dur)
out=simulate(ctrl,sc,par); o=(sc.gridOn==0); outageDef=sum(max(sc.dem(o)-out.w(o),0));
unserved=sum(out.ue(o)); essentialPct=100*(1-unserved/(par.Le*dur)); evalIdx=25:96;
gridCost=par.cg*sum(out.gi(evalIdx)); cycles=sum(out.c(evalIdx)+out.d(evalIdx))/(2*(par.Emax-par.Emin));
first=find(out.ue(o)>1e-6,1); if isempty(first), survival=dur; else, survival=first-1; end
r=struct('factor',factor,'level',level,'window_id',id,'year',yr,'season',season, ...
 'replicate',rep,'outage_start_h',sc.startHr,'dur_h',dur,'warned',false,'controller',ctrlName, ...
 'load_multiplier',lm,'battery_multiplier',bm,'outage_deficit_m3',outageDef, ...
 'essential_pct',essentialPct,'unserved_essential_kwh',unserved,'grid_cost_eval',gridCost, ...
 'battery_cycles_eval',cycles,'survival_h',survival);
end

function S=makeT13Summary(R)
keys=unique(R(:,{'factor','level','controller'}),'rows','stable');
rows=repmat(struct('factor',"",'level',0,'controller',"",'n',0,'mean_deficit_m3',0, ...
 'sd_deficit_m3',0,'ci95_low_boot',0,'ci95_high_boot',0,'mean_essential_pct',0, ...
 'mean_grid_cost',0,'mean_battery_cycles',0),height(keys),1);
B=4000;
for k=1:height(keys)
 q=R.factor==keys.factor(k)&R.level==keys.level(k)&R.controller==keys.controller(k);
 x=R.outage_deficit_m3(q); n=numel(x); rng(14000+k,'twister'); bs=zeros(B,1);
 for b=1:B, bs(b)=mean(x(randi(n,n,1))); end
 bs=sort(bs); lo=bs(max(1,ceil(.025*B))); hi=bs(min(B,ceil(.975*B)));
 rows(k)=struct('factor',keys.factor(k),'level',keys.level(k),'controller',keys.controller(k), ...
  'n',n,'mean_deficit_m3',mean(x),'sd_deficit_m3',std(x),'ci95_low_boot',lo,'ci95_high_boot',hi, ...
  'mean_essential_pct',mean(R.essential_pct(q)),'mean_grid_cost',mean(R.grid_cost_eval(q)), ...
  'mean_battery_cycles',mean(R.battery_cycles_eval(q)));
end
S=struct2table(rows);
end

function P=makeT13Paired(R)
keys=unique(R(:,{'factor','level'}),'rows','stable');
rows=repmat(struct('factor',"",'level',0,'n',0,'mean_mpc_minus_fixed_m3',0, ...
 'ci95_low',0,'ci95_high',0,'mpc_wins',0,'fixed_wins',0,'ties',0),height(keys),1);
for k=1:height(keys)
 q=R.factor==keys.factor(k)&R.level==keys.level(k);
 ids=unique(R.window_id(q)); d=zeros(numel(ids),1);
 for i=1:numel(ids)
  reps=unique(R.replicate(q&R.window_id==ids(i)));
  assert(numel(reps)==1,'Expected one replicate per paired scenario at each factor level.');
  qq=q&R.window_id==ids(i)&R.replicate==reps;
  a=R.outage_deficit_m3(qq&R.controller=="mpc");
  b=R.outage_deficit_m3(qq&R.controller=="fixed_reserve");
  assert(numel(a)==1&&numel(b)==1,'Missing paired controller result.'); d(i)=a-b;
 end
 n=numel(d); hw=1.96*std(d)/sqrt(n);
 rows(k)=struct('factor',keys.factor(k),'level',keys.level(k),'n',n, ...
  'mean_mpc_minus_fixed_m3',mean(d),'ci95_low',mean(d)-hw,'ci95_high',mean(d)+hw, ...
  'mpc_wins',sum(d<-1e-9),'fixed_wins',sum(d>1e-9),'ties',sum(abs(d)<=1e-9));
end
P=struct2table(rows);
end

function makeT13Figure(S,pilot)
factors=["seed","year","load","battery"];
fig=figure('Color','w'); tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for i=1:numel(factors)
 ax=nexttile; hold(ax,'on'); factor=factors(i);
 for ctrl=["mpc","fixed_reserve"]
  q=S.factor==factor&S.controller==ctrl; x=S.level(q); [x,ix]=sort(x); t=S(q,:); t=t(ix,:);
  lo=max(t.mean_deficit_m3-t.ci95_low_boot,0); hi=max(t.ci95_high_boot-t.mean_deficit_m3,0);
  if ctrl=="mpc", ls='-o'; else, ls='--s'; end
  errorbar(ax,x,t.mean_deficit_m3,lo,hi,ls,'LineWidth',1.2,'DisplayName',char(ctrl));
 end
 xlabel(ax,char(factor)); ylabel(ax,'Outage water deficit (m^3)'); title(ax,char(factor)); grid(ax,'on');
 if i==1, legend(ax,'Location','best','Box','off'); end
end

figDir='figs'; if ~isfolder(figDir), mkdir(figDir); end
if pilot, stem='T13_pilot'; else, stem='T13_robustness'; end
exportgraphics(fig,fullfile(figDir,[stem '.png']),'Resolution',300);
exportgraphics(fig,fullfile(figDir,[stem '.pdf']),'ContentType','vector');
end

function showProgress(runNo,total)
if mod(runNo,20)==0 || runNo==total
    fprintf('T13 progress: %d/%d runs.\n',runNo,total);
end
end
