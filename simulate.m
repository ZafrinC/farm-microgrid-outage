function out = simulate(ctrl, sc, par)
% SIMULATE Runs the farm microgrid one hour at a time.
% ctrl is a controller function that chooses pump, battery, and load actions.

T = numel(sc.pv);
E = par.E0;
V = par.V0;

% Create one output column for each value we want to track
fields = {'E','V','gi','ue','w','c','d','u','ln','spill'};
for k = 1:numel(fields)
    out.(fields{k}) = zeros(T,1);
end

for t = 1:T
    % Give the controller forecasts up to the end of its horizon
    idx = t:min(t + par.H - 1, T);
    fc.pv = sc.pv(idx);
    fc.dem = sc.dem(idx);
    fc.Ln = sc.Ln(idx);
    fc.risk = sc.risk(idx);

    % Give the controller the current system state
    x.E = E;
    x.V = V;
    x.t = t;
    x.gridOn = sc.gridOn(t);

    % Ask the selected controller what to do this hour
    a = ctrl(x, fc, par);

    % Use available tank water to meet irrigation demand
    w = min(sc.dem(t), V);
    V = V - w;

    % Limit pump operation by tank space
    u = min(max(a.u, 0), 1);
    pumped = min(u * par.Qp, par.Vmax - V);
    u = pumped / par.Qp;

    % Limit battery charging and discharging
    c = min([max(a.c, 0), par.Pbat, ...
             (par.Emax - E) / par.etac]);

    d = min([max(a.d, 0), par.Pbat, ...
             (E - par.Emin) * par.etad]);

    % Limit non-essential load service
    ln = min(max(a.ln, 0), sc.Ln(t));

    % Calculate power shortage after solar and battery support
    need = par.Le + ln + u * par.Pp + c;
    res = need - sc.pv(t) - d;

    % Import from the grid if it is available
    gi = min(max(res, 0), par.Gmax * sc.gridOn(t));
    short = max(res, 0) - gi;

    % If needed, use remaining battery power to reduce the shortage
    extra = min([short, par.Pbat - d, ...
                 max(0, (E - par.Emin) * par.etad - d)]);
    d = d + extra;
    short = short - extra;

    % Protect essential load by cutting charging, then pumping,
    % then non-essential load
    cut = min(c, short);
    c = c - cut;
    short = short - cut;

    cutp = min(u * par.Pp, short);
    u = (u * par.Pp - cutp) / par.Pp;
    short = short - cutp;

    cutl = min(ln, short);
    ln = ln - cutl;
    short = short - cutl;

    % Update stored battery energy and tank water
    E = E + par.etac * c - d / par.etad;
    V = V + u * par.Qp;

    % Save this hour's results
    out.E(t) = E;
    out.V(t) = V;
    out.gi(t) = gi;
    out.ue(t) = short;
    out.w(t) = w;
    out.c(t) = c;
    out.d(t) = d;
    out.u(t) = u;
    out.ln(t) = ln;
    out.spill(t) = max(-res, 0);
end
end