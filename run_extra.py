"""Second group of added experiments. Usage: python run_extra.py [--quick]
several_outages: 24 h of outage split into one, two or three cuts, plus two 24 h cuts, over days 2 to 4 (1.0 kW load).
wear_aware: MPC(E) whose throughput weight equals the battery wear cost used in the accounting.
s4_tuning, s4_tuned: MPC tuned for the sized system S4 (10 kWp, 36 kWh), then evaluated; also without an outage."""
import os, sys
import numpy as np
import run_all as R, fmg, saved_runs as Q
CAND = [(6, 0.), (12, 0.), (12, .5), (12, .8), (12, .9), (12, 1.), (24, .8), (24, .9), (24, 1.)]      # frozen plan
def outages(pat, w, k):
    """Grid state and risk value. Each cut is warned with probability 0.9 by a 6 h ramp; one 3 h false alarm with probability 0.1."""
    r = np.random.default_rng([w, k, 31]); g = np.ones(96); n, L = pat; slot = 72 // n
    st = [24 + slot * j + int(r.integers(0, slot - L + 1 - (6 if n > 1 else 0))) for j in range(n)] if n else []
    x = np.clip(.1 + .05 * r.normal(size=96), 0, .45)
    if r.random() < .1: a = int(r.integers(24, 90)); x[a:a + 3] = .7
    for h in st:
        if r.random() < .9: x[h - 6:h] = np.linspace(.1, .9, 6)
    for h in st: g[h:h + L] = 0
    return g, x
def several(a): n, L, w, k, c = a; g, x = outages((n, L) if n else (0, 0), w, k) if n else (np.ones(96), outages((1, 24), w, k)[1] * 0 + .1); return R.go(c, 'S1', w, g, x)
def wear(a): s, w, k, cdeg = a; g, x = R.scen(s, w, k, 'W'); return R.go('mpc_tuned', s, w, g, x, Cdeg=cdeg, persist=False)
def s4(a):
    w, h, c, D, rho, exact = a; g = np.ones(96); x = np.full(96, .1); us = 36
    if h: g[h:h + 36] = 0; x[h - 6:h] = np.linspace(.1, .9, 6)
    kw = dict(Emax=1 + us, E0=1 + us * 4 / 9)
    if c == 'mpc': kw.update(assumeOut=D, rho=rho, persist=not exact); c = 'mpc_tuned'
    return R.go(c, 'S3', w, g, x, 2., **kw)
if __name__ == '__main__':
    quick = '--quick' in sys.argv; here = os.path.dirname(os.path.abspath(__file__))
    R.OUT = os.path.join(here, '..', 'output_quick' if quick else 'output'); os.makedirs(R.OUT, exist_ok=True)
    WN = {s: sorted({k[1] for k in Q.START if k[0] == s})[:4 if quick else None] for s in Q.SET}
    tune = sorted((w for w in Q.W if Q.W[w]['set'] == 'tune'), key=lambda w: Q.W[w]['pre'])[:4 if quick else 40]
    ALL = ('simple', 'boost', 'boost_shed', 'warn', 'mpc_tuned')
    R.run('several_outages', several, ['outages', 'hours_each', 'window', 'seed', 'controller'],
        [(n, L, w, k, c) for n, L in ((0, 0), (1, 24), (2, 12), (3, 8), (2, 24)) for c in ALL for w in WN['S1'] for k in ((1,) if n == 0 else (1, 2, 3))])
    d = R.run('s4_tuning', s4, ['window', 'outage_start', 'controller', 'assumed_h', 'reserve', 'exact'],
        [(w, 40 + i % 4, 'mpc', D, rho, False) for D, rho in CAND for i, w in enumerate(tune)])
    J = (2 * d.W + 10 * d.U + d.C).groupby([d.assumed_h, d.reserve]).mean(); D, rho = J.idxmin(); print(J.round(3).to_string()); print('selected', D, rho, flush=True)
    R.run('s4_tuned', s4, ['window', 'outage_start', 'controller', 'assumed_h', 'reserve', 'exact'],
        [(w, Q.START['S3', w, k] if o else 0, c, D, rho, e) for c, e in (('simple', False), ('boost', False), ('boost_shed', False), ('mpc', False), ('mpc', True)) for w in WN['S3'] for o in (1, 0) for k in ((1, 2, 3) if o else (1,))])
    R.run('wear_aware', wear, ['setting', 'window', 'seed', 'throughput_weight'],
        [(s, w, k, c) for c in (.02, .5625 / 18, 1.2 / 18) for s in Q.SET for w in WN[s] for k in (1, 2, 3)])
