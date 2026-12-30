% T9: NASA-window sensitivity analysis, 12-hour outage, N=30.
% Grid A: battery multiplier x risk threshold; MPC + fixed-reserve.
% Grid B: warning detection probability; MPC + fixed-reserve.
% Grid C: warning lead time; MPC only.
% Pilot first (2 windows = 60 runs); set pilot=false only after pilot checks.

close all; clc;
pilot=false; Nfull=30;
seasonNames=["winter","premonsoon","monsoon","postmonsoon"];
seasonN=[8 7 8 7];
B_MULT=[0.5 1 1.5 2]; THETA=[0.3 0.5 0.7];
PD=[0 0.25 0.5 0.75 1]; LEAD=[0 3 6 12]; DUR=12;
ctrls={@mpcCtrl,@t9FixedReserveCtrl}; ctrlNames=["mpc","fixed_reserve"];
assert(exist('mpcCtrl','file')==2 && exist('simulate','file')==2 && ...
       exist('parameters','file')==2, 'Required MATLAB functions are not on the path.');
pvFile=fullfile('results','windows_pv.csv'); metaFile=fullfile('results','windows.csv');
assert(isfile(pvFile)&&isfile(metaFile),'NASA window CSV files are missing.');
P=readtable(pvFile); W=readtable(metaFile);
assert(numel(unique(P.WindowID))==100,'Expected 100 NASA windows.');

% Reproducible season-stratified sample, 8/7/8/7.
rng(9200,'twister'); selected=zeros(Nfull,1); z=0;
for s=1:numel(seasonNames)
 c=W.window_id(string(W.season)==seasonNames(s));
 assert(numel(c)>=seasonN(s),'Insufficient %s windows.',seasonNames(s));
 p=randperm(numel(c),seasonN(s)); selected(z+(1:seasonN(s)))=c(p); z=z+seasonN(s);
end
if pilot, runIDs=selected([1 9]); else, runIDs=selected; end
% Expected full jobs: 30*(12+4+5*2+4)=900; pilot: 60.
jobCount=numel(runIDs)*(numel(B_MULT)*numel(THETA)+numel(B_MULT)+ ...
    numel(PD)*2+numel(LEAD));
if pilot, fprintf('T9 pilot: %d windows, %d runs.\n',numel(runIDs),jobCount);
else, fprintf('T9 FULL: %d windows, %d runs.\n',numel(runIDs),jobCount); end

par0=parameters(); par0.days=4; par0.reserveFrac=0.20; par0.tankTargetFrac=0.90;
proto=struct('grid',"",'scn',0,'season',"",'window_start_LST',NaT, ...
 'outage_start_h',0,'dur_h',DUR,'warned',false,'lead_h',NaN,'p_detect',NaN, ...
 'b_mult',NaN,'riskThr',NaN,'controller',"",'outage_deficit_m3',0, ...
 'grid_cost_eval',0,'battery_cycles_eval',0,'unserved_essential_kwh',0);
R=repmat(proto,jobCount,1); nr=0; timer=tic;

for ii=1:numel(runIDs)
 id=runIDs(ii); [pv,season,startTime]=t9GetWindow(P,W,id);
 rng(70000+id,'twister'); start0=randi([24 48]);
 % One warning-detection draw per scenario ensures nested p_d cases.
 rng(10000+id,'twister'); detectDraw=rand;

 % Grid A: 12 MPC combinations and 4 fixed-reserve battery-only baselines.
 sc=makeT9Scenario(pv,id,season,startTime,start0,DUR,true,6);
 for b=B_MULT
   par=setBattery(par0,b);
   for th=THETA
     parM=par; parM.riskThr=th;
     nr=nr+1; R(nr)=t9Run('A',id,season,startTime,start0,true,6,NaN,b,th, ...
       'mpc',@mpcCtrl,sc,parM);
   end
   nr=nr+1; R(nr)=t9Run('A',id,season,startTime,start0,true,6,NaN,b,NaN, ...
       'fixed_reserve',@t9FixedReserveCtrl,sc,par);
 end

 % Grid B: same warning draw across p_d and paired controller outcomes.
 for pd=PD
   warned=(detectDraw<pd);
   sc=makeT9Scenario(pv,id,season,startTime,start0,DUR,warned,6);
   for j=1:2
     nr=nr+1; R(nr)=t9Run('B',id,season,startTime,start0,warned,6,pd,NaN,NaN, ...
       ctrlNames(j),ctrls{j},sc,par0);
   end
 end

 % Grid C: warning always detected; vary how early it arrives.
 for lead=LEAD
   sc=makeT9Scenario(pv,id,season,startTime,start0,DUR,true,lead);
   nr=nr+1; R(nr)=t9Run('C',id,season,startTime,start0,true,lead,NaN,NaN,NaN, ...
     'mpc',@mpcCtrl,sc,par0);
 end
 fprintf('Window %d (%d/%d) complete.\n',id,ii,numel(runIDs));
end
elapsed_s=toc(timer); Raw=struct2table(R);
assert(height(Raw)==jobCount && nr==jobCount,'Unexpected T9 run count.');
assert(all(isfinite(Raw.outage_deficit_m3)),'Non-finite primary metric found.');
Grouped=makeT9Grouped(Raw,B_MULT,THETA,PD,LEAD);
A_MPC=makeT9APivot(Raw,B_MULT,THETA);

if pilot, outDir=fullfile('results','exp3','T9_pilot'); else, outDir=fullfile('results','exp3'); end
if ~isfolder(outDir), mkdir(outDir); end
writetable(Raw,fullfile(outDir,'T9_raw.csv'));
writetable(Grouped,fullfile(outDir,'T9_grouped.csv'));
writetable(A_MPC,fullfile(outDir,'T9_A_MPC_pivot.csv'));
save(fullfile(outDir,'T9_NASA.mat'),'Raw','Grouped','A_MPC','par0','runIDs', ...
 'B_MULT','THETA','PD','LEAD','DUR','elapsed_s','pilot');
fprintf('\nT9 run count: %d | elapsed: %.1f seconds | pilot=%d\n',height(Raw),elapsed_s,pilot);
disp(Grouped); disp(A_MPC);

function [pv,season,startTime]=t9GetWindow(P,W,id)
rr=find(P.WindowID==id); [~,ix]=sort(P.HourInWindow(rr)); rr=rr(ix);
assert(numel(rr)==96 && isequal(P.HourInWindow(rr),(0:95)'), 'Window %d is not 96 ordered hours.',id);
pv=P.PV_kW(rr); assert(all(isfinite(pv)),'Invalid PV in window %d.',id);
wm=find(W.window_id==id,1); assert(~isempty(wm),'Metadata absent for %d.',id);
season=string(W.season(wm)); startTime=W.start_LST(wm);
if ~isdatetime(startTime), startTime=datetime(string(startTime),'InputFormat','yyyy-MM-dd HH:mm'); end
end

function p=setBattery(p0,mult)
p=p0; socFrac=(p0.E0-p0.Emin)/(p0.Emax-p0.Emin);
p.Emax=p0.Emin+mult*(p0.Emax-p0.Emin);
p.E0=p0.Emin+socFrac*(p.Emax-p0.Emin);
end

function row=t9Run(grid,id,season,startTime,start0,warned,lead,pd,b,th,ctrlName,ctrl,sc,par)
out=simulate(ctrl,sc,par); o=sc.gridOn==0;
row=struct('grid',string(grid),'scn',id,'season',season,'window_start_LST',startTime, ...
 'outage_start_h',start0,'dur_h',sum(o),'warned',warned,'lead_h',lead,'p_detect',pd, ...
 'b_mult',b,'riskThr',th,'controller',string(ctrlName), ...
 'outage_deficit_m3',sum(max(sc.dem(o)-out.w(o),0)), ...
 'grid_cost_eval',par.cg*sum(out.gi(25:96)), ...
 'battery_cycles_eval',sum(out.c(25:96)+out.d(25:96))/(2*(par.Emax-par.Emin)), ...
 'unserved_essential_kwh',sum(out.ue(o)));
end

function sc=makeT9Scenario(pv,id,season,startTime,start0,dur,warned,lead)
T=96; s=start0+1; e=s+dur-1; assert(e<=T,'Outage exceeds window.');
h=mod((0:T-1)',24); dem=(15/8)*((h>=6&h<=9)|(h>=16&h<=19)); Ln=0.5*(h>=8&h<=17);
rng(90000+id,'twister'); risk=min(max(.10+.05*randn(T,1),0),1);
faProb=.3; faLen=3;
for day=1:4
 if rand<faProb
  f0=(day-1)*24+randi([0 24-faLen]);
  if (f0+faLen-1<start0-lead-faLen)||(f0>start0+dur-1)
   idx=(f0+1):(f0+faLen); risk(idx)=max(risk(idx),.7);
  end
 end
end
if warned && lead>0
 a=max(s-lead,1); if a<s, risk(a:s-1)=max(risk(a:s-1),linspace(.1,.9,s-a)'); end
end
sc=struct('pv',pv(:),'dem',dem(:),'Ln',Ln(:),'gridOn',ones(T,1),'risk',min(max(risk,0),1), ...
 'start',s,'dur',dur,'startHr',start0,'cloudy',NaN,'detected',warned,'seed',id, ...
 'evalIdx',(25:T)','meta',struct('season',season,'window_start_LST',startTime, ...
 'outage_start_h',start0,'dur_h',dur,'warned',warned,'lead_h',lead));
sc.gridOn(s:e)=0;
end

function G=makeT9Grouped(Raw,B_MULT,THETA,PD,LEAD)
rows=struct('grid',{},'controller',{},'b_mult',{},'riskThr',{},'p_detect',{},'lead_h',{}, ...
 'n',{},'mean_deficit_m3',{},'sd_deficit_m3',{});
for b=B_MULT
 for th=THETA
  q=Raw.grid=="A" & Raw.controller=="mpc" & Raw.b_mult==b & Raw.riskThr==th;
  rows(end+1)=t9Agg(Raw(q,:),'A','mpc',b,th,NaN,NaN); %#ok<AGROW>
 end
 q=Raw.grid=="A" & Raw.controller=="fixed_reserve" & Raw.b_mult==b;
 rows(end+1)=t9Agg(Raw(q,:),'A','fixed_reserve',b,NaN,NaN,NaN); %#ok<AGROW>
end
for pd=PD
 for c=["mpc","fixed_reserve"]
  q=Raw.grid=="B" & Raw.p_detect==pd & Raw.controller==c;
  rows(end+1)=t9Agg(Raw(q,:),"B",c,NaN,NaN,pd,NaN); %#ok<AGROW>
 end
end
for lead=LEAD
 q=Raw.grid=="C" & Raw.lead_h==lead;
 rows(end+1)=t9Agg(Raw(q,:),'C','mpc',NaN,NaN,NaN,lead); %#ok<AGROW>
end
G=struct2table(rows);
end

function a=t9Agg(X,grid,c,b,th,pd,lead)
a=struct('grid',string(grid),'controller',string(c),'b_mult',b,'riskThr',th, ...
 'p_detect',pd,'lead_h',lead,'n',height(X),'mean_deficit_m3',mean(X.outage_deficit_m3), ...
 'sd_deficit_m3',std(X.outage_deficit_m3));
end

function A=makeT9APivot(Raw,B_MULT,THETA)
M=zeros(numel(B_MULT),numel(THETA));
for i=1:numel(B_MULT)
 for j=1:numel(THETA)
  q=Raw.grid=="A" & Raw.controller=="mpc" & Raw.b_mult==B_MULT(i) & Raw.riskThr==THETA(j);
  assert(any(q),'Missing Grid A cell.'); M(i,j)=mean(Raw.outage_deficit_m3(q));
 end
end
A=array2table(M,'VariableNames',{'theta_0_3','theta_0_5','theta_0_7'});
A=addvars(A,B_MULT(:),'Before',1,'NewVariableNames','battery_multiplier');
end

function a=t9FixedReserveCtrl(x,fc,par)
r=min(max(par.reserveFrac,0),1); vt=min(max(par.tankTargetFrac,0),1);
pv=max(fc.pv(1),0); ln=max(fc.Ln(1),0); surplus=max(pv-par.Le-ln,0);
reserveE=par.Emin+r*(par.Emax-par.Emin); a.u=0; a.c=0; a.d=0; a.ln=ln;
if x.gridOn==0
 if x.E<reserveE, a.c=min([surplus,par.Pbat,(reserveE-x.E)/par.etac]); end
 return
end
if x.E<reserveE, a.c=min([surplus,par.Pbat,(reserveE-x.E)/par.etac]); end
surplus=max(surplus-a.c,0); vAfter=max(x.V-max(fc.dem(1),0),0);
need=max(vt*par.Vmax-vAfter,0); a.u=min([1,need/par.Qp,surplus/par.Pp]);
end
