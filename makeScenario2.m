function sc = makeScenario2(par, seed, opts)
% Scenario generator v2: documented, controllable and reproducible.
% opts (all optional):
%   cloudy   0 = clear day, 1 = cloudy (PV = 40 % of the clear-sky profile)    default 0
%   pdet     probability that the outage is warned in advance                   default 0.8
%   pfa      probability of one false-alarm window per day                      default 0.2
%   startHr  hour of day (0-23) when the outage starts on day 2; [] = random 12..20
%   dur      outage duration in hours; [] = random in durRange
%   durRange [min max] hours used when dur is empty                              default [3 8]
%   riskDuringOutage  DEBUG ONLY. true writes the outage into the risk signal BEFORE it starts,
%                     which lets controllers see every outage in advance (a leak). default false
% Day 1 is a warm-up; metrics2 evaluates days 2-3 only (sc.evalIdx).
if nargin < 3 || isempty(opts), opts = struct(); end
o.cloudy = 0;  o.pdet = 0.8;  o.pfa = 0.2;  o.startHr = [];  o.dur = [];
o.durRange = [3 8];  o.riskDuringOutage = false;
fn = fieldnames(opts);
for q = 1:numel(fn), o.(fn{q}) = opts.(fn{q}); end

rng(seed);
T  = 24*par.days;  t = (1:T)';  hr = mod(t-1, 24);
clearsky = max(0, sin(pi*(hr-6)/12)) .* (hr >= 6 & hr <= 18);
sc.pv  = par.PVrated * clearsky * (1 - 0.6*o.cloudy);                 % kW
sc.dem = (15/8) * ((hr >= 6 & hr <= 9) | (hr >= 16 & hr <= 19));     % m3/h  (15 m3/day)
sc.Ln  = 0.5 * (hr >= 8 & hr <= 17);                                  % kW non-essential

r1 = rand;  r2 = rand;                         % always drawn so seeds stay comparable
startHr = o.startHr;  if isempty(startHr), startHr = 12 + floor(r1*9); end
dur = o.dur;
if isempty(dur), dur = o.durRange(1) + floor(r2*(o.durRange(2) - o.durRange(1) + 1)); end
s = 24 + startHr + 1;  e = min(s + dur - 1, T);                       % outage on day 2
sc.gridOn = ones(T,1);  sc.gridOn(s:e) = 0;

% graded risk signal (0-1): baseline noise, ramp before a detected outage, random false alarms
risk = 0.05 + 0.03*abs(randn(T,1));
detected = rand < o.pdet;
if detected
    w = (max(1, s-6):s-1)';
    risk(w) = max(risk(w), linspace(0.4, 0.9, numel(w))');
end
for day = 1:par.days
    if rand < o.pfa
        f = (day-1)*24 + 10 + floor(rand*11);                          % hour 10..20 of that day
        idx = (f:min(f+5, T))';
        risk(idx) = max(risk(idx), 0.35 + 0.4*rand);
    end
end
if o.riskDuringOutage, risk(s:e) = max(risk(s:e), 0.9); end           % leak - keep false
% An outage in progress is OBSERVED by the controllers through x.gridOn, not through this signal.
sc.risk = min(risk, 1);

sc.start = s;  sc.dur = e - s + 1;  sc.startHr = startHr;  sc.cloudy = o.cloudy;
sc.detected = detected;  sc.seed = seed;  sc.evalIdx = (25:T)';
end
