"""Experiments added for the revision. Usage: python run_all.py [--quick]
Controllers: simple, boost (always-boost), boost_shed (also sheds non-essential load in outages), warn (warning-only rule),
mpc_tuned, mpc_nores (no standing reserve). Cases: Q no outage, F false alarm, W warned outage, M outage without warning."""
import os, sys, time
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import numpy as np,fmg,saved_runs as Q
def ctl(name,s):
    D,rho=Q.MT[s]; m=dict(piE=.02,piV=.02,persist=True,causal=True,assumeOut=D)
    return {'simple':('rule',{}),'boost':('boost',{}),'boost_shed':('boost',dict(bShed=True)),'warn':('warn',dict(bShed=True)),
      'mpc_tuned':('mpc',dict(m,rho=rho)),'mpc_nores':('mpc',dict(m,rho=0.))}[name]
def scen(s,w,k,st):
    h=Q.START[s,w,k]; g=np.ones(96) if st in 'QF' else Q.grid(s,h); r=np.random.default_rng([w,k,99]); x=np.clip(.1+.05*r.normal(size=96),0,.45)
    if st=='F': a=int(r.integers(24,90)); x[a:a+3]=.7
    if st=='W': x[h-6:h]=np.linspace(.1,.9,6)
    return g,x
def go(c,s,w,g,x,scale=1.,**extra):
    k,kw=ctl(c,s); kw=dict(kw); kw.update({a:b for a,b in extra.items() if k=='mpc' or a not in('causal','useRisk','assumeOut')}); p=fmg.par(**dict(dict(Le=Q.SET[s][1]),**kw)); return fmg.metrics(fmg.simulate(k,Q.W[w]['pv']*scale,g,x,p,Q.prev(w)*scale),g,p)
def freq(a): s,w,k,st,c=a; g,x=scen(s,w,k,st); return go(c,s,w,g,x)
def vis(a):
    s,w,k,m=a; g,x=scen(s,w,k,'W')
    if m=='full': x=np.where(g==0,.95,x)
    return go('mpc_tuned',s,w,g,x,causal=m!='full',useRisk=m!='none')
def size(a):
    w,h,c,kwp,us=a; g=np.ones(96); g[h:h+36]=0; x=np.full(96,.1); x[h-6:h]=np.linspace(.1,.9,6); return go(c,'S3',w,g,x,kwp/5,Emax=1+us,E0=1+us*4/9)
def pump(a): s,w,k,c,e=a; g,x=scen(s,w,k,'W'); return go(c,s,w,g,x,Pp=5*e)
def daily(a):
    Le,w,c=a; r=np.random.default_rng([w,5]); g=np.ones(96)
    for d in range(4): h=int(r.integers(8,20)); g[24*d+h:24*d+h+5]=0
    return go(c,'S1',w,g,np.full(96,.1),Le=Le,assumeOut=6)

def run(name, f, cols, A):
    t = time.time()
    with ProcessPoolExecutor() as e: r = list(e.map(f, A, chunksize=4))
    d = pd.concat([pd.DataFrame(A, columns=cols), pd.DataFrame(r)], axis=1); d.to_csv(os.path.join(OUT, name + '.csv'), index=False)
    print(name, len(d), 'runs', round(time.time() - t), 's', flush=True); return d

if __name__ == '__main__':
    quick = '--quick' in sys.argv
    OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'output_quick' if quick else 'output'); os.makedirs(OUT, exist_ok=True)
    WN = {s: sorted({k[1] for k in Q.START if k[0] == s})[:4 if quick else None] for s in Q.SET}
    tune = sorted((w for w in Q.W if Q.W[w]['set'] == 'tune'), key=lambda w: Q.W[w]['pre'])[:40]
    ALL = ('simple', 'boost', 'boost_shed', 'warn', 'mpc_tuned', 'mpc_nores')
    run('s4_sizing', size, ['window', 'outage_start', 'controller', 'pv_kwp', 'usable_kwh'],
        [(w, 40 + i % 4, 'boost', k, u) for k in (5, 7.5, 10, 15) for u in (9, 18, 27, 36, 45) for i, w in enumerate(tune)])
    run('s4_results', size, ['window', 'outage_start', 'controller', 'pv_kwp', 'usable_kwh'],
        [(w, Q.START['S3', w, k], c, 10, 36) for c in ('simple', 'boost', 'boost_shed', 'mpc_tuned') for w in WN['S3'] for k in (1, 2, 3)])
    run('warning_visibility', vis, ['setting', 'window', 'seed', 'signal'],
        [(s, w, 1, m) for s in Q.SET for m in ('full', 'now', 'none') for w in WN[s][::2]])
    run('pump_energy', pump, ['setting', 'window', 'seed', 'controller', 'kwh_per_m3'],
        [(s, w, 1, c, e) for s in ('S1', 'S3') for e in (.15, .30, .45) for c in ('simple', 'boost', 'mpc_tuned') for w in WN[s][::2]])
    run('daily_cuts', daily, ['essential_load_kw', 'window', 'controller'],
        [(Le, w, c) for Le in (.5, 1.) for c in ('simple', 'boost', 'warn', 'mpc_tuned', 'mpc_nores') for w in WN['S1']])
    d = run('outage_frequency', freq, ['setting', 'window', 'seed', 'case', 'controller'],
        [(s, w, k, st, c) for s in Q.SET for c in ALL for st in 'QFWM' for w in WN[s] for k in ((1,) if st in 'QF' else (1, 2, 3))])
    d.groupby(['setting', 'case', 'controller'])[['U', 'W_out', 'C', 'C96', 'cyc', 'Lserv']].mean().round(4).to_csv(os.path.join(OUT, 'outage_frequency_means.csv'))
