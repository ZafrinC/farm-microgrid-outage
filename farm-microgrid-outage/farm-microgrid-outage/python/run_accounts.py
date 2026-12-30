"""Full-window cost accounts at three tariffs. Usage: python run_accounts.py [--quick]
tariff_match (only with --match): the saved price runs do not store their tuned MPC values, so every tuning candidate is run on 25 windows.
tariff_accounts: MPC(E) with the matched values and both always-boost rules, with whole-window cycles, stored energy and load served."""
import os, sys
import numpy as np, pandas as pd
import run_all as R, fmg, saved_runs as Q
from run_extra import CAND
def one(a):
    s, w, k, c, cg, D, rho, wt = a; g = Q.grid(s, Q.START[s, w, k]); x = np.full(96, .1); L = Q.SET[s][1]
    if c == 'mpc': n, p = 'mpc', fmg.par(Le=L, cg=cg, Cdeg=wt, piE=.02, piV=.02, assumeOut=D, rho=rho)
    else: n, p = 'boost', fmg.par(Le=L, cg=cg, bShed=c == 'boost_shed')
    o = fmg.simulate(n, Q.W[w]['pv'], g, x, p, Q.prev(w)); m = fmg.metrics(o, g, p); m['cyc96'] = (o['c'] + o['d']).sum() / 18; return m
if __name__ == '__main__':
    quick = '--quick' in sys.argv; here = os.path.dirname(os.path.abspath(__file__))
    R.OUT = os.path.join(here, '..', 'output_quick' if quick else 'output'); os.makedirs(R.OUT, exist_ok=True)
    WN = {s: sorted({k[1] for k in Q.START if k[0] == s}) for s in Q.SET}; T = [('S1', .5), ('S3', .5), ('S1', 1.), ('S3', 1.)]
    sv = {cg: pd.read_csv(os.path.join(here, '..', 'results_matlab', 'price_sensitivity', f)).set_index(['setting', 'controller']) for cg, f in ((.5, 'cg0.5_Cue10_stress_means.csv'), (1., 'cg1_Cue10_stress_means.csv'))}
    if '--match' in sys.argv:
        d = R.run('tariff_match', one, ['setting', 'window', 'seed', 'controller', 'price', 'assumed_h', 'reserve', 'throughput_weight'],
            [(s, w, 1, 'mpc', cg, D, rho, .02) for s, cg in T for D, rho in CAND for w in WN[s][::4]])
        print(d.groupby(['setting', 'price', 'assumed_h', 'reserve'])[['U', 'C', 'cyc']].mean().round(3).to_string())
    # (24 h, 1) at 0.50 and 1.00 USD/kWh is the candidate that reproduces the saved means; printed below
    pick = {('S0', .1): (12, .5), ('S1', .1): (24, 1.), ('S2', .1): (12, 1.), ('S3', .1): (24, 1.), **{k: (24, 1.) for k in T}}
    d = R.run('tariff_accounts', one, ['setting', 'window', 'seed', 'controller', 'price', 'assumed_h', 'reserve', 'throughput_weight'],
        [(s, w, k, c, cg, int(D), rho, wt) for (s, cg), (D, rho) in pick.items() for c in ('boost', 'boost_shed', 'mpc') for w in WN[s][:4 if quick else None] for k in ((1, 2, 3) if cg < .2 else (1, 2))
         for wt in ((.02, .5625 / 18, 1.2 / 18) if (s, c) == ('S0', 'mpc') else (.02,))])
    m = d[d.controller == 'mpc'].groupby(['price', 'setting'])[['U', 'C', 'cyc']].mean()
    for s, cg in T: print(s, cg, 'python', m.loc[(cg, s)].round(3).tolist(), 'saved MATLAB', sv[cg].loc[(s, 'mpc_E_norisk'), ['unserved_kwh', 'grid_cost_eval', 'battery_cycles_eval']].astype(float).round(3).tolist())
