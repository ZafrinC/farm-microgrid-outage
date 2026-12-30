function out = simulateDirectPump(ctrl, sc, par)
% SIMULATEDIRECTPUMP Runs the plant with tank and direct-to-field water paths.
% The same pump is shared between filling the tank and direct irrigation.
T=numel(sc.pv); E=par.E0; V=par.V0;
fields={'E','V','gi','ue','w','wTank','wDirect','c','d','u','v','ln','spill'};
for k=1:numel(fields), out.(fields{k})=zeros(T,1); end
for t=1:T
    idx=t:min(t+par.H-1,T);
    fc.pv=sc.pv(idx); fc.dem=sc.dem(idx); fc.Ln=sc.Ln(idx); fc.risk=sc.risk(idx);
    x.E=E; x.V=V; x.t=t; x.gridOn=sc.gridOn(t);
    a=ctrl(x,fc,par);

    % Existing tank water serves irrigation first.
    wTank=min(sc.dem(t),V); V=V-wTank;
    remaining=max(sc.dem(t)-wTank,0);
    u=min(max(a.u,0),1); v=min(max(a.v,0),1);
    % Enforce shared pump capacity and current tank headroom.
    u=min(u,(par.Vmax-V)/par.Qp);
    u=max(u,0); v=min(v,max(0,1-u));
    % Direct pump flow cannot exceed remaining field demand.
    v=min(v,remaining/par.Qp);
    ln=min(max(a.ln,0),sc.Ln(t));
    c=min([max(a.c,0),par.Pbat,(par.Emax-E)/par.etac]);
    d=min([max(a.d,0),par.Pbat,(E-par.Emin)*par.etad]);

    need=par.Le+ln+par.Pp*(u+v)+c;
    res=need-sc.pv(t)-d;
    gi=min(max(res,0),par.Gmax*sc.gridOn(t));
    short=max(res,0)-gi;
    extra=min([short,par.Pbat-d,max(0,(E-par.Emin)*par.etad-d)]);
    d=d+extra; short=short-extra;
    cut=min(c,short); c=c-cut; short=short-cut;
    % Preserve field delivery before discretionary tank filling.
    cutTank=min(u,short/par.Pp); u=u-cutTank; short=short-cutTank*par.Pp;
    cutDirect=min(v,short/par.Pp); v=v-cutDirect; short=short-cutDirect*par.Pp;
    cutLoad=min(ln,short); ln=ln-cutLoad; short=short-cutLoad;

    wDirect=min(remaining,v*par.Qp);
    E=E+par.etac*c-d/par.etad;
    V=V+u*par.Qp;
    out.E(t)=E; out.V(t)=V; out.gi(t)=gi; out.ue(t)=short;
    out.wTank(t)=wTank; out.wDirect(t)=wDirect; out.w(t)=wTank+wDirect;
    out.c(t)=c; out.d(t)=d; out.u(t)=u; out.v(t)=v; out.ln(t)=ln;
    out.spill(t)=max(-res,0);
end
end
