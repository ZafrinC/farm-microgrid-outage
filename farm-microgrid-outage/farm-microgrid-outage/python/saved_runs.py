"""Loads the weather windows, outage start hours and saved MATLAB results from ../data."""
import os
import numpy as np, pandas as pd
import fmg
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
n = pd.read_csv(os.path.join(D, 'NASA_POWER_Rajshahi_2021_2025_hourly.csv'))
ghi, tamb = n.ALLSKY_SFC_SW_DWN.values, n.T2M.values
PV = np.maximum(5 * (ghi / 1000) * (1 - .004 * (tamb + 25 / 800 * ghi - 25)) * .85, 0)      # paper, eqs. (4)-(5)
W = {int(r.window): dict(i0=int(r.first_hour), set=r.set, season=r.season, pre=r.pre_outage_pv_kwh,
                         pv=PV[int(r.first_hour):int(r.first_hour) + 96])
     for r in pd.read_csv(os.path.join(D, 'windows.csv')).itertuples()}
START = {(r.setting, int(r.window), int(r.seed)): int(r.outage_start_hour)
         for r in pd.read_csv(os.path.join(D, 'outage_starts.csv')).itertuples()}
RUNS = pd.read_csv(os.path.join(D, 'matlab_runs.csv')).set_index(['setting', 'window', 'seed', 'ctrl']).sort_index()
SET = dict(S0=(12, .5), S1=(24, 1.), S2=(24, 1.), S3=(36, 1.5))                    # outage hours, essential load (kW)
MT = dict(S0=(12, .5), S1=(24, 1.), S2=(12, 1.), S3=(24, 1.))                      # tuned MPC: assumed hours, reserve
FT = dict(S0=(.6, 1.), S1=(1., 1.), S2=(1., .7), S3=(.8, .7))                      # tuned fixed reserve: battery, tank
COLS = ['outage_deficit_m3', 'unserved_essential_kwh', 'water_deficit_eval_m3', 'grid_cost_eval', 'battery_cycles_eval']
KEYS = ['W_out', 'U_out', 'W', 'C', 'cyc']

def grid(s, h):
    g = np.ones(96); g[h:h + SET[s][0]] = 0; return g

def prev(w):                                                                        # PV of the day before the window
    i = W[w]['i0']; return PV[i - 24:i] if i >= 24 else PV[:24]

def diff(a):
    """Python result minus saved MATLAB result for one run."""
    ctrl, s, w, k, saved, kw = a
    p = fmg.par(Le=SET[s][1], **dict(kw)); g = grid(s, START[s, w, k])
    m = fmg.metrics(fmg.simulate(ctrl, W[w]['pv'], g, np.full(96, .1), p, prev(w)), g, p)
    return np.array([m[q] for q in KEYS]) - RUNS.loc[(s, w, k, saved), COLS].values.astype(float)
