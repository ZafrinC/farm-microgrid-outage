% T8: NASA-based outage-duration x warning experiment.
% Design: durations [2 4 6 8 12 16 20 24] h, warned/missed pairs,
% three controllers, 30 season-stratified 96-hour PV windows.
% Start with pilot=true (2 windows); after the pilot passes, set false.

close all; clc;
pilot = false;
Nfull = 30;
seasonNames = ["winter","premonsoon","monsoon","postmonsoon"];
seasonN = [8,7,8,7];
durList = [2 4 6 8 12 16 20 24];
ctrls = {@mpcCtrl,@ruleCtrl,@t8FixedReserveCtrl};
ctrlNames = ["mpc","rule","fixed_reserve"];

assert(exist('mpcCtrl','file')==2, 'mpcCtrl.m is not on the MATLAB path.');
assert(exist('ruleCtrl','file')==2, 'ruleCtrl.m is not on the MATLAB path.');
assert(exist('simulate','file')==2, 'simulate.m is not on the MATLAB path.');
assert(exist('parameters','file')==2, 'parameters.m is not on the MATLAB path.');
pvFile = fullfile('results','windows_pv.csv');
metaFile = fullfile('results','windows.csv');
assert(isfile(pvFile) && isfile(metaFile), ...
    'Run prepareNASAWindows.m first; results/windows_pv.csv and windows.csv are required.');
P = readtable(pvFile);
W = readtable(metaFile);
assert(numel(unique(P.WindowID))==100, 'Expected 100 windows in windows_pv.csv.');

% Stratified, reproducible sample: 8/7/8/7 windows from the four seasons.
rng(8100,'twister');
selectedIDs = zeros(Nfull,1); z=0;
for s=1:numel(seasonNames)
    cand = W.window_id(string(W.season)==seasonNames(s));
    assert(numel(cand)>=seasonN(s), 'Not enough windows for season %s.',seasonNames(s));
    pick = randperm(numel(cand),seasonN(s));
    selectedIDs(z+(1:seasonN(s))) = cand(pick); z=z+seasonN(s);
end
if pilot
    runIDs = selectedIDs([1 9]); % one winter and one premonsoon sample
    fprintf('T8 pilot: %d windows x 8 durations x 2 warning states x 3 controllers = %d runs.\n', ...
        numel(runIDs),numel(runIDs)*numel(durList)*2*numel(ctrls));
else
    runIDs = selectedIDs;
    fprintf('T8 FULL: %d windows x 8 durations x 2 warning states x 3 controllers = %d runs.\n', ...
        numel(runIDs),numel(runIDs)*numel(durList)*2*numel(ctrls));
end

par=parameters(); par.days=4; par.reserveFrac=0.20; par.tankTargetFrac=0.90;
Nrun=numel(runIDs)*numel(durList)*2*numel(ctrls);
records=repmat(struct('scn',0,'season',"",'window_start_LST',NaT, ...
    'outage_start_h',0,'dur_h',0,'warned',false,'controller',"", ...
    'outage_deficit_m3',0,'water_deficit_eval_m3',0,'essential_pct',0, ...
    'unserved_essential_kwh',0,'grid_cost_eval',0,'battery_cycles_eval',0, ...
    'survival_h',0),Nrun,1);
runNo=0; t0=tic;

for ii=1:numel(runIDs)
    id=runIDs(ii);
    rr=find(P.WindowID==id); [~,ord]=sort(P.HourInWindow(rr)); rr=rr(ord);
    assert(numel(rr)==96 && isequal(P.HourInWindow(rr),(0:95)'), ...
        'Window %d must have ordered hour indices 0:95.',id);
    pv=P.PV_kW(rr); assert(all(isfinite(pv)),'Window %d has invalid PV.',id);
    wm=find(W.window_id==id,1); assert(~isempty(wm),'Metadata missing for window %d.',id);
    season=string(W.season(wm)); startTime=W.start_LST(wm);
    if ~isdatetime(startTime), startTime=datetime(string(startTime),'InputFormat','yyyy-MM-dd HH:mm'); end
    rng(70000+id,'twister'); outageStart0=randi([24 48]); % elapsed hour, inclusive

    for di=1:numel(durList)
        dur=durList(di);
        for warned=[true false]
            sc=makeT8Scenario(pv,id,season,startTime,outageStart0,dur,warned);
            o=sc.gridOn==0; assert(sum(o)==dur,'Outage duration mismatch.');
            for j=1:numel(ctrls)
                out=simulate(ctrls{j},sc,par);
                outageDef=sum(max(sc.dem(o)-out.w(o),0));
                unserved=sum(out.ue(o));
                essentialPct=100*(1-unserved/(par.Le*dur));
                evalIdx=25:96;
                waterEval=sum(max(sc.dem(evalIdx)-out.w(evalIdx),0));
                gridCost=par.cg*sum(out.gi(evalIdx));
                cycles=sum(out.c(evalIdx)+out.d(evalIdx))/(2*(par.Emax-par.Emin));
                firstUnserved=find(out.ue(o)>1e-6,1);
                if isempty(firstUnserved), survival=dur; else, survival=firstUnserved-1; end
                runNo=runNo+1;
                records(runNo)=struct('scn',id,'season',season,'window_start_LST',startTime, ...
                    'outage_start_h',outageStart0,'dur_h',dur,'warned',warned, ...
                    'controller',ctrlNames(j),'outage_deficit_m3',outageDef, ...
                    'water_deficit_eval_m3',waterEval,'essential_pct',essentialPct, ...
                    'unserved_essential_kwh',unserved,'grid_cost_eval',gridCost, ...
                    'battery_cycles_eval',cycles,'survival_h',survival);
            end
        end
    end
    fprintf('Window %d (%d/%d) complete.\n',id,ii,numel(runIDs));
end
elapsed_s=toc(t0); Raw=struct2table(records);
assert(height(Raw)==Nrun,'Unexpected T8 row count.');
assert(all(isfinite(Raw.outage_deficit_m3)),'Invalid outage deficit found.');
assert(all(isfinite(Raw.grid_cost_eval)),'Invalid grid-cost value found.');

% Every scenario-duration-warning cell must have all three controllers.
for id=runIDs(:)'
  for dur=durList
    for warned=[true false]
      q=Raw.scn==id & Raw.dur_h==dur & Raw.warned==warned;
      assert(sum(q)==3,'Missing controller row: scenario %d, duration %d, warned %d.',id,dur,warned);
    end
  end
end
Summary=makeT8Summary(Raw,ctrlNames,durList);
VoW=makeT8VoW(Raw,runIDs,ctrlNames,durList);

% Signal-independent fixed-reserve controller must have identical water deficit
% in warned and missed versions of each paired case.
for id=runIDs(:)'
  for dur=durList
    a=Raw(Raw.scn==id & Raw.dur_h==dur & Raw.warned==true & Raw.controller=="fixed_reserve",:);
    b=Raw(Raw.scn==id & Raw.dur_h==dur & Raw.warned==false & Raw.controller=="fixed_reserve",:);
    assert(height(a)==1 && height(b)==1 && abs(a.outage_deficit_m3-b.outage_deficit_m3)<1e-9, ...
      'Fixed-reserve warned/missed mismatch: possible scenario leak.');
  end
end

if pilot, outDir=fullfile('results','exp2','T8_pilot'); else, outDir=fullfile('results','exp2'); end
if ~isfolder(outDir), mkdir(outDir); end
writetable(Raw,fullfile(outDir,'exp2_raw.csv'));
writetable(Summary,fullfile(outDir,'exp2_summary.csv'));
writetable(VoW,fullfile(outDir,'exp2_vow.csv'));
save(fullfile(outDir,'exp2_NASA.mat'),'Raw','Summary','VoW','par','runIDs','durList','elapsed_s','pilot');

% Paper figure: one panel for each warning state; mean with 95% bootstrap CI.
fig=figure('Color','w'); tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for k=1:2
  warned=(k==1); ax=nexttile; hold(ax,'on');
  for j=1:numel(ctrlNames)
    q=Summary.controller==ctrlNames(j) & Summary.warned==warned;
    s=Summary(q,:); [~,ix]=sort(s.dur_h); s=s(ix,:);
    errorbar(ax,s.dur_h,s.mean_deficit_m3, ...
      s.mean_deficit_m3-s.ci95_low,s.ci95_high-s.mean_deficit_m3,'-o','LineWidth',1.2);
  end
  xlabel(ax,'Outage duration (h)'); ylabel(ax,'Outage water deficit (m^3)');
  if warned, title(ax,'Warning received'); else, title(ax,'Warning missed'); end
  grid(ax,'on'); legend(ax,cellstr(ctrlNames),'Location','northwest','Box','off');
end
figDir='figs'; if ~isfolder(figDir), mkdir(figDir); end
if pilot, stem='T8_pilot'; else, stem='exp2_main'; end
exportgraphics(fig,fullfile(figDir,[stem '.png']),'Resolution',300);
exportgraphics(fig,fullfile(figDir,[stem '.pdf']),'ContentType','vector');

fprintf('\nT8 run count: %d | elapsed: %.1f seconds | pilot=%d\n',height(Raw),elapsed_s,pilot);
disp(Summary); disp(VoW);
q=Summary.controller=="mpc";
sm=Summary(q & Summary.warned,:); sn=Summary(q & ~Summary.warned,:);
for k=1:numel(durList)
  if sm.mean_deficit_m3(k)>sn.mean_deficit_m3(k)+1e-9
    warning('MPC warned mean deficit exceeds missed at %g h; inspect this duration.',durList(k));
  end
end

function sc=makeT8Scenario(pv,id,season,startTime,start0,dur,warned)
T=96; s=start0+1; e=s+dur-1; assert(e<=T,'Outage exceeds window.');
h=mod((0:T-1)',24);
dem=(15/8)*((h>=6 & h<=9)|(h>=16 & h<=19));
Ln=0.5*(h>=8 & h<=17);
rng(90000+id,'twister'); risk=min(max(0.10+0.05*randn(T,1),0),1);
lead=6; faProb=0.3; faLen=3;
for day=1:4
  if rand<faProb
    f0=(day-1)*24+randi([0 24-faLen]);
    if (f0+faLen-1<start0-lead-faLen)||(f0>start0+dur-1)
      idx=(f0+1):(f0+faLen); risk(idx)=max(risk(idx),0.7);
    end
  end
end
if warned
  a=max(s-lead,1);
  if a<s, risk(a:s-1)=max(risk(a:s-1),linspace(0.1,0.9,s-a)'); end
end
sc.pv=pv(:); sc.dem=dem(:); sc.Ln=Ln(:); sc.gridOn=ones(T,1); sc.gridOn(s:e)=0;
sc.risk=min(max(risk,0),1); sc.start=s; sc.dur=dur; sc.startHr=start0;
sc.cloudy=NaN; sc.detected=warned; sc.seed=id; sc.evalIdx=(25:T)';
sc.meta=struct('season',season,'window_start_LST',startTime,'outage_start_h',start0, ...
  'dur_h',dur,'warned',warned,'lead_h',lead);
end

function S=makeT8Summary(Raw,ctrlNames,durList)
B=5000; rows=repmat(struct('controller',"",'dur_h',0,'warned',false,'n',0, ...
  'mean_deficit_m3',0,'ci95_low',0,'ci95_high',0),numel(ctrlNames)*numel(durList)*2,1); r=0;
for j=1:numel(ctrlNames)
 for d=durList
  for w=[true false]
   x=Raw.outage_deficit_m3(Raw.controller==ctrlNames(j)&Raw.dur_h==d&Raw.warned==w);
   r=r+1; rng(92000+j*100+d*2+double(w),'twister'); bs=zeros(B,1);
   for b=1:B, bs(b)=mean(x(randi(numel(x),numel(x),1))); end
   bs=sort(bs); lo=max(1,ceil(.025*B)); hi=min(B,ceil(.975*B));
   rows(r)=struct('controller',ctrlNames(j),'dur_h',d,'warned',w,'n',numel(x), ...
     'mean_deficit_m3',mean(x),'ci95_low',bs(lo),'ci95_high',bs(hi));
  end
 end
end
S=struct2table(rows);
end

function V=makeT8VoW(Raw,runIDs,ctrlNames,durList)
B=10000; rows=repmat(struct('controller',"",'dur_h',0,'n',0,'vow_mean_m3',0, ...
  'ci95_low',0,'ci95_high',0,'wins_warning',0,'losses_warning',0,'ties',0), ...
  numel(ctrlNames)*numel(durList),1); r=0;
for j=1:numel(ctrlNames)
 for d=durList
  dvec=zeros(numel(runIDs),1);
  for k=1:numel(runIDs)
   id=runIDs(k);
   a=Raw.outage_deficit_m3(Raw.scn==id&Raw.dur_h==d&Raw.warned==false&Raw.controller==ctrlNames(j));
   b=Raw.outage_deficit_m3(Raw.scn==id&Raw.dur_h==d&Raw.warned==true&Raw.controller==ctrlNames(j));
   assert(numel(a)==1&&numel(b)==1,'Missing paired warning outcome.');
   dvec(k)=a-b; % positive means warning reduced deficit
  end
  r=r+1; rng(93000+j*100+d,'twister'); bs=zeros(B,1);
  for b=1:B, bs(b)=mean(dvec(randi(numel(dvec),numel(dvec),1))); end
  bs=sort(bs); lo=max(1,ceil(.025*B)); hi=min(B,ceil(.975*B));
  rows(r)=struct('controller',ctrlNames(j),'dur_h',d,'n',numel(dvec), ...
   'vow_mean_m3',mean(dvec),'ci95_low',bs(lo),'ci95_high',bs(hi), ...
   'wins_warning',sum(dvec>0),'losses_warning',sum(dvec<0),'ties',sum(dvec==0));
 end
end
V=struct2table(rows);
end

function a=t8FixedReserveCtrl(x,fc,par)
r=min(max(par.reserveFrac,0),1); vt=min(max(par.tankTargetFrac,0),1);
pv=max(fc.pv(1),0); ln=max(fc.Ln(1),0); surplus=max(pv-par.Le-ln,0);
reserveE=par.Emin+r*(par.Emax-par.Emin);
a.u=0; a.c=0; a.d=0; a.ln=ln;
if x.gridOn==0
 if x.E<reserveE, a.c=min([surplus,par.Pbat,(reserveE-x.E)/par.etac]); end
 return
end
if x.E<reserveE, a.c=min([surplus,par.Pbat,(reserveE-x.E)/par.etac]); end
surplus=max(surplus-a.c,0); vAfter=max(x.V-max(fc.dem(1),0),0);
need=max(vt*par.Vmax-vAfter,0); a.u=min([1,need/par.Qp,surplus/par.Pp]);
end
