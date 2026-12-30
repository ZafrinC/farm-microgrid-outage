"""Effect of charging and discharging in the same hour. Usage: python run_netting.py
Always-boost can do both when load, pumping and charging together exceed the grid limit. This script nets the two flows
and prints the net saving of MPC(E) at 0.10 USD/kWh for S0 to S3 and S4, as run and netted (low, mid and high wear)."""
import inspect, os
import numpy as np, pandas as pd
import fmg, saved_runs as Q
here = os.path.dirname(os.path.abspath(__file__))
s = inspect.getsource(fmg.simulate).replace('def simulate(', 'def simulate_net(')
s = s.replace('        E+=p.ec*c-d/p.ed;', '        m=min(c,d); c-=m; d-=m\n        E+=p.ec*c-d/p.ed;'); assert 'm=min(c,d)' in s
exec(s, fmg.__dict__)
def saving(b, m, cyc, scale):
    x = b.C96 - m.C96 - .1 * (.95 * (b.Eend - m.Eend) + .3 * (b.Vend - m.Vend)) - .05 * (b.L96 - m.L96)
    return [round(float(100 * (x - w * scale * (m[cyc] - b[cyc])) / b.C96), 1) for w in (.225, .5625, 1.2)]
def boost(f, w, h, L, scale=1., **k):
    g = np.ones(96); g[h:h + L] = 0; p = fmg.par(**k); o = f('boost', Q.W[w]['pv'] * scale, g, np.full(96, .1), p, Q.prev(w) * scale)
    return dict(fmg.metrics(o, g, p), cyc96=(o['c'] + o['d']).sum() / 18, both=np.minimum(o['c'], o['d']).sum())
if __name__ == '__main__':
    T = pd.read_csv(os.path.join(here, 'tariff_accounts.csv')); S = pd.read_csv(os.path.join(here, 's4_tuned.csv')); S = S[S.outage_start > 0]
    for name, f in (('as run', fmg.simulate), ('netted', fmg.simulate_net)):
        for st in Q.SET:
            b = pd.DataFrame([boost(f, w, Q.START[s, w, k], int((Q.grid(s, Q.START[s, w, k]) == 0).sum()), Le=Q.SET[s][1]) for s, w, k in sorted(Q.START) if s == st]).mean()
            m = T[(T.setting == st) & (T.price == .1) & (T.controller == 'mpc') & (T.throughput_weight == .02)].mean(numeric_only=True)
            print(name, st, 'unserved %.3f kWh, both flows %.2f kWh, saving low/mid/high wear' % (b.U, b.both), saving(b, m, 'cyc96', 1), '%')
        b = pd.DataFrame([boost(f, r.window, int(r.outage_start), 36, 2., Le=1.5, Emax=37, E0=17) for r in S[S.controller == 'boost'].itertuples()]).mean()
        print(name, 'S4', 'unserved %.3f kWh, both flows %.2f kWh, saving low/mid/high wear' % (b.U, b.both), saving(b, S[(S.controller == 'mpc') & S.exact].mean(numeric_only=True), 'cyc', 4), '%')
