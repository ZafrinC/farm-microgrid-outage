"""Line-by-line Python port of the original MATLAB code (parameters, simulate, batteryPolicy, ruleCtrl,
fixedReserveCtrl, mpcCtrl), plus the reserve/assumed-outage options described in the paper."""
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
class P:
    """Parameters (paper, Table I). Energies in kWh, powers in kW, water in m3. rho, piE, piV, assumeOut: MPC reserve
    fraction, reserve weights and assumed outage hours. persist: persistence PV forecast. causal: MPC sees only the
    current risk value."""
    H=24;PV=5.;Emax=10.;Emin=1.;E0=5.;Pbat=3.;ec=.95;ed=.95;Pp=1.5;Qp=5.;Vmax=20.;V0=2.;Le=.5;Gmax=5.
    cg=.10;Cue=10.;Cs=2.;Cshed=.05;Cdeg=.02;vE=.08;vV=.04;reserveFixed=.3;riskThr=.5;useRisk=True
    reserveFrac=.2;tankTargetFrac=.9;assumeOut=6;rho=0.;piE=0.;piV=0.;persist=False;causal=False
def par(**k):
    p=P()
    for a,b in k.items(): setattr(p,a,b)
    return p
def profile(T=96):
    h=np.arange(T)%24
    return (15/8)*(((h>=6)&(h<=9))|((h>=16)&(h<=19))), .5*((h>=8)&(h<=17))
def batt(E,pv,load,p,res):
    Er=p.Emin+res*(p.Emax-p.Emin); net=pv-load; return max(net,0.),max(-net,0.)*(E>Er)
def rule(t,E,V,on,pv,fpv,dem,Ln,risk,p):
    sunny=pv[t]-p.Le-Ln[t]>p.Pp; u=float((sunny and V<.9*p.Vmax) or V<.3*p.Vmax)
    c,d=batt(E,pv[t],p.Le+Ln[t]+u*p.Pp,p,p.reserveFixed); return u,c,d,Ln[t]
def fixed(t,E,V,on,pv,fpv,dem,Ln,risk,p):
    s=max(pv[t]-p.Le-Ln[t],0.); Er=p.Emin+p.reserveFrac*(p.Emax-p.Emin); c=0.
    if E<Er: c=min(s,p.Pbat,(Er-E)/p.ec)
    if not on: return 0.,c,0.,Ln[t]
    s=max(s-c,0.); need=max(p.tankTargetFrac*p.Vmax-max(V-dem[t],0.),0.); return min(1.,need/p.Qp,s/p.Pp),c,0.,Ln[t]
_A={}
def _mats(H,p):                      # vars: pvu gi c d ue ln u w sE sV (H each), E(1..H), V(1..H)
    k=(H,p.ec,p.ed,p.Pp,p.Qp)
    if k in _A: return _A[k]
    I=sp.identity(H,format='csr'); Z=sp.csr_matrix((H,H)); L=sp.diags([np.ones(H-1)],[-1],shape=(H,H),format='csr')
    bal=sp.hstack([I,I,-I,I,I,-I,-p.Pp*I,Z,Z,Z,Z,Z]); Ed=sp.hstack([Z,Z,-p.ec*I,I/p.ed,Z,Z,Z,Z,Z,Z,I-L,Z]); Vd=sp.hstack([Z]*6+[-p.Qp*I,I,Z,Z,Z,I-L])
    av=sp.hstack([Z]*7+[I,Z,Z,Z,-L]); rE=sp.hstack([Z]*8+[-I,Z,-I,Z]); rV=sp.hstack([Z]*9+[-I,Z,-I])
    _A[k]=(sp.vstack([bal,Ed,Vd]).tocsr(),sp.vstack([av,rE,rV]).tocsr()); return _A[k]
def mpc(t,E,V,on,pv,fpv,dem,Ln,risk,p):
    T=len(pv); idx=np.arange(t,min(t+p.H,T)); H=len(idx); f=fpv[idx].copy(); f[0]=pv[t]
    r=risk[idx].copy() if p.useRisk else np.zeros(H)
    if p.causal and on:              # controller sees only the risk value of the current hour
        hi=r[0]>=p.riskThr; r[:]=0.
        if hi: r[1:1+int(p.assumeOut)]=1.
    if p.causal and not on: r[:]=0.
    g=(r<p.riskThr).astype(float); g[0]=on
    if not on: g[:min(int(p.assumeOut),H)]=0
    Aeq,Aub=_mats(H,p); z=np.zeros(H); o=np.ones(H)
    beq=np.r_[p.Le*o,z,z]; beq[H]=E; beq[2*H]=V
    TE=p.Emin+p.rho*(p.Emax-p.Emin); TV=p.rho*p.Vmax; bub=np.r_[z,-TE*o,-TV*o]; bub[0]=V
    c=np.r_[z,p.cg*o,p.Cdeg*o,p.Cdeg*o,p.Cue*o,-p.Cshed*o,z,-p.Cs*o,p.piE*o,p.piV*o,z,z]; c[11*H-1]-=p.vE; c[12*H-1]-=p.vV
    inf=np.inf*o; ub=np.r_[f,p.Gmax*g,p.Pbat*o,p.Pbat*o,inf,Ln[idx],o,dem[idx],inf,inf,p.Emax*o,p.Vmax*o]; lb=np.zeros(12*H); lb[10*H:11*H]=p.Emin
    s=linprog(c,Aub,bub,Aeq,beq,bounds=np.c_[lb,ub],method='highs-ds')
    if s.status!=0: return 0.,0.,0.,Ln[t]
    x=s.x; return x[6*H],x[2*H],x[3*H],x[5*H]
def boost(t,E,V,on,pv,fpv,dem,Ln,risk,p):
    """Always-boost (rulef_full in the MATLAB results). Reconstructed; equals all 1200 saved MATLAB runs.
    bShed=True also sheds non-essential load during an outage."""
    q=pv[t]-p.Le; a=max(V-dem[t],0.); room=(p.Vmax-a)/p.Qp
    ln=Ln[t]*(q>=Ln[t])*(1. if on or not getattr(p,'bShed',False) else 0.)
    if on: u=min(1.,room)
    else: u=min(1.,max(q-ln-min(p.Pbat,(p.Emax-E)/p.ec),0.)/p.Pp,room)      # only solar left after charging
    c,d=batt(E,pv[t],p.Le+ln+u*p.Pp,p,1.)
    if on and E<p.Emax: c=max(c,min(p.Pbat,(p.Emax-E)/p.ec))
    return u,c,d,ln
def warnrule(t,E,V,on,pv,fpv,dem,Ln,risk,p):    # simple rule, but fills storage while the current risk value is high
    return boost(t,E,V,on,pv,fpv,dem,Ln,risk,p) if (risk[t]>=p.riskThr or not on) else rule(t,E,V,on,pv,fpv,dem,Ln,risk,p)
C=dict(warn=warnrule,rule=rule,fixed=fixed,mpc=mpc,boost=boost)
def simulate(name,pv,grid,risk,p,prev=None):
    T=len(pv); dem,Ln=profile(T); E,V=p.E0,p.V0; ctrl=C[name]
    fpv=pv if not p.persist else np.r_[pv[:24] if prev is None else prev,pv[:-24]]
    o={k:np.zeros(T) for k in('E','V','gi','ue','w','c','d','u','ln')}
    for t in range(T):
        u,c,d,ln=ctrl(t,E,V,grid[t]>0,pv,fpv,dem,Ln,risk,p)
        w=min(dem[t],V); V-=w; u=min(min(max(u,0.),1.)*p.Qp,p.Vmax-V)/p.Qp
        c=min(max(c,0.),p.Pbat,(p.Emax-E)/p.ec); d=min(max(d,0.),p.Pbat,(E-p.Emin)*p.ed); ln=min(max(ln,0.),Ln[t])
        res=p.Le+ln+u*p.Pp+c-pv[t]-d; gi=min(max(res,0.),p.Gmax*grid[t]); s=max(res,0.)-gi
        x=min(s,p.Pbat-d,max(0.,(E-p.Emin)*p.ed-d)); d+=x; s-=x
        x=min(c,s); c-=x; s-=x; x=min(u*p.Pp,s); u=(u*p.Pp-x)/p.Pp; s-=x; x=min(ln,s); ln-=x; s-=x
        E+=p.ec*c-d/p.ed; V+=u*p.Qp
        for k,v in zip(o,(E,V,gi,s,w,c,d,u,ln)): o[k][t]=v
    return o
def metrics(o,grid,p,dem=None):
    dem=profile(len(grid))[0]; q=grid==0; e=slice(24,None); cyc=2*(p.Emax-p.Emin)
    return dict(U=o['ue'].sum(),U_out=o['ue'][q].sum(),W_out=np.maximum(dem[q]-o['w'][q],0).sum(),W=np.maximum(dem[e]-o['w'][e],0).sum(),
      C=p.cg*o['gi'][e].sum(),C96=p.cg*o['gi'].sum(),cyc=(o['c'][e]+o['d'][e]).sum()/cyc,Lserv=o['ln'][e].sum(),L96=o['ln'].sum(),Eend=o['E'][-1],Vend=o['V'][-1])
