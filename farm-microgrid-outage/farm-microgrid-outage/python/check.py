"""Compares the Python port with the saved MATLAB runs. MPC uses every 12th run (about 2 minutes)."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import saved_runs as Q

if __name__ == '__main__':
    K = sorted(Q.START)
    mpc = lambda s, **kw: dict(assumeOut=Q.MT[s][0], rho=Q.MT[s][1], piE=.02, piV=.02, useRisk=False, **kw)
    jobs = {
        'simple rule': [('rule',) + k + ('rule', ()) for k in K],
        'always-boost': [('boost',) + k + ('rulef_full', ()) for k in K],
        'fixed reserve': [('fixed',) + k + ('fixed_T', tuple(dict(reserveFrac=Q.FT[k[0]][0], tankTargetFrac=Q.FT[k[0]][1]).items())) for k in K],
        'MPC, no risk signal': [('mpc',) + k + ('mpc_E_norisk', tuple(mpc(k[0]).items())) for k in K[::12]],
        'MPC, persistence': [('mpc',) + k + ('mpc_P', tuple(mpc(k[0], persist=True).items())) for k in K[::12]]}
    with ProcessPoolExecutor() as e:
        for name, A in jobs.items():
            d = np.array(list(e.map(Q.diff, A, chunksize=4)))
            print(f'{name:22s} {len(d):5d} runs | largest difference: unserved {abs(d[:, 1]).max():.1e} kWh, water {abs(d[:, 2]).max():.1e} m3 '
                  f'| mean difference: grid cost {d[:, 3].mean():+.4f} USD')
