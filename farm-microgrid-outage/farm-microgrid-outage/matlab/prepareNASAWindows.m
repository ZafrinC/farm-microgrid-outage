% T5: Convert NASA POWER hourly irradiance/temperature to PV power,
% run annual irradiance sanity checks, and select 25 x 96-hour windows
% from each season. Run from the FarmMicrogrid folder.

close all; clc;
inputFile = 'NASA_POWER_Rajshahi_2021_2025_hourly.csv';
assert(isfile(inputFile), 'NASA POWER CSV not found in the Current Folder.');
T = readtable(inputFile);

% Parse local-solar-time timestamps robustly.
ts = T.timestamp_LST;
if ~isdatetime(ts)
    ts = datetime(string(ts), 'InputFormat', 'yyyy-MM-dd HH:mm');
end
ts.Format = 'yyyy-MM-dd HH:mm';

% NASA reports hourly ALLSKY_SFC_SW_DWN in Wh/m^2 per hourly record.
% For a 1-hour interval, its numeric value is the hourly-average W/m^2.
ghi = T.ALLSKY_SFC_SW_DWN;
tAmb = T.T2M;
valid = ~isnat(ts) & isfinite(ghi) & isfinite(tAmb);
ts = ts(valid); ghi = ghi(valid); tAmb = tAmb(valid);
[ts, order] = sort(ts); ghi = ghi(order); tAmb = tAmb(order);
assert(numel(ts) >= 2*365*24, 'Need at least two full years of hourly data.');
assert(all(diff(ts) == hours(1)), 'Time series has missing or duplicate hourly timestamps.');

% PV model defaults. NOCT, gamma and derate are
% assumptions until replaced by the selected module datasheet/site evidence.
par = parameters();
Pstc_kWp = par.PVrated;
NOCT_C = 45.0;
gamma_per_C = -0.004;
derate = 0.85;
tCell_C = tAmb + ((NOCT_C - 20.0) / 800.0) .* ghi;
pv_kW = Pstc_kWp .* (ghi ./ 1000.0) .* ...
    (1 + gamma_per_C .* (tCell_C - 25.0)) .* derate;
pv_kW = max(pv_kW, 0);

% Annual irradiation and maximum hourly irradiance checks.
years = unique(year(ts));
AnnualGHI_kWh_m2 = zeros(numel(years),1);
MaxDailyHourlyGHI_W_m2 = zeros(numel(years),1);
DateOfMax = NaT(numel(years),1);
for q = 1:numel(years)
    iy = year(ts) == years(q);
    AnnualGHI_kWh_m2(q) = sum(ghi(iy), 'omitnan') / 1000.0;
    dayStamp = dateshift(ts(iy), 'start', 'day');
    dayList = unique(dayStamp);
    dayPeak = zeros(numel(dayList),1);
    for d = 1:numel(dayList)
        dayPeak(d) = max(ghi(iy & dateshift(ts, 'start', 'day') == dayList(d)));
    end
    [MaxDailyHourlyGHI_W_m2(q), imax] = max(dayPeak);
    DateOfMax(q) = dayList(imax);
end
annualTable = table(years, AnnualGHI_kWh_m2, MaxDailyHourlyGHI_W_m2, DateOfMax);

disp('Annual NASA POWER irradiance sanity check:');
disp(annualTable);
fprintf('Overall maximum hourly GHI: %.2f W/m^2\n', max(ghi));
fprintf('PV output range: %.3f to %.3f kW\n', min(pv_kW), max(pv_kW));
fprintf('Hourly rows used: %d | missing values removed: %d\n', numel(ts), height(T)-numel(ts));

% Candidate 96-hour windows must start at local midnight and be complete.
Ttotal = 96;
startCandidates = find(hour(ts) == 0);
validStart = false(size(startCandidates));
for q = 1:numel(startCandidates)
    i = startCandidates(q);
    if i + Ttotal - 1 <= numel(ts)
        r = i:(i + Ttotal - 1);
        validStart(q) = all(diff(ts(r)) == hours(1)) && ...
            all(isfinite(pv_kW(r))) && all(isfinite(ghi(r))) && all(isfinite(tAmb(r)));
    end
end
startCandidates = startCandidates(validStart);
startMonth = month(ts(startCandidates));
seasonNames = ["winter"; "premonsoon"; "monsoon"; "postmonsoon"];
seasonMonths = {[12 1 2], [3 4 5], [6 7 8 9], [10 11]};

rng(0, 'twister');
selected = zeros(100,1);
selectedSeason = strings(100,1);
row = 0;
for s = 1:4
    c = startCandidates(ismember(startMonth, seasonMonths{s}));
    assert(numel(c) >= 25, 'Fewer than 25 valid windows in season %s.', seasonNames(s));
    pick = randperm(numel(c), 25);
    for j = 1:25
        row = row + 1;
        selected(row) = c(pick(j));
        selectedSeason(row) = seasonNames(s);
    end
end

windowID = (1:100)';
StartLST = ts(selected);
EndLST = ts(selected + Ttotal - 1);
WindowYear = year(StartLST);
WindowMonth = month(StartLST);
windowsTable = table(windowID, selectedSeason, StartLST, EndLST, WindowYear, WindowMonth, ...
    'VariableNames', {'window_id','season','start_LST','end_LST','year','month'});

% Long-form hourly input for T7: 100 windows x 96 hours.
Nwin = numel(selected);
WindowID = repelem((1:Nwin)', Ttotal);
HourInWindow = repmat((0:Ttotal-1)', Nwin, 1);
TimestampLST = NaT(Nwin*Ttotal,1);
GHI_Wm2 = zeros(Nwin*Ttotal,1);
TAmb_C = zeros(Nwin*Ttotal,1);
PV_kW = zeros(Nwin*Ttotal,1);
for j = 1:Nwin
    rr = selected(j):(selected(j)+Ttotal-1);
    out = (j-1)*Ttotal + (1:Ttotal);
    TimestampLST(out) = ts(rr);
    GHI_Wm2(out) = ghi(rr);
    TAmb_C(out) = tAmb(rr);
    PV_kW(out) = pv_kW(rr);
end
windowPVTable = table(WindowID, HourInWindow, TimestampLST, GHI_Wm2, TAmb_C, PV_kW);

% Save reproducible outputs and the assumptions used for PV conversion.
outDir = 'results';
if ~isfolder(outDir), mkdir(outDir); end
writetable(annualTable, fullfile(outDir, 'NASA_Rajshahi_annual_sanity.csv'));
writetable(windowsTable, fullfile(outDir, 'windows.csv'));
writetable(windowPVTable, fullfile(outDir, 'windows_pv.csv'));
paramName = ["P_stc_kWp"; "NOCT_C"; "gamma_per_C"; "derate"];
paramValue = [Pstc_kWp; NOCT_C; gamma_per_C; derate];
paramStatus = ["Existing model parameter parameters.m: PVrated"; ...
    "Methodology starting assumption; replace with module datasheet if known"; ...
    "Methodology starting assumption; replace with module datasheet if known"; ...
    "Methodology starting assumption; replace with system-specific loss estimate if known"];
pvParamTable = table(paramName, paramValue, paramStatus);
writetable(pvParamTable, fullfile(outDir, 'T5_PV_assumptions.csv'));

fprintf('\nT5 files saved: %s, %s, %s, %s\n', ...
    fullfile(outDir,'NASA_Rajshahi_annual_sanity.csv'), ...
    fullfile(outDir,'windows.csv'), ...
    fullfile(outDir,'windows_pv.csv'), ...
    fullfile(outDir,'T5_PV_assumptions.csv'));
fprintf('Window count by season: winter 25, premonsoon 25, monsoon 25, postmonsoon 25.\n');
