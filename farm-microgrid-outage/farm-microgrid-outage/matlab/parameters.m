function par = parameters()
% PARAMETERS  Illustrative starting parameters for the farm microgrid model.
% Replace these values with documented project assumptions or measured data.

par.H = 24;          % MPC prediction horizon (hours)
par.days = 3;        % Simulation length (days)

% Solar PV
par.PVrated = 5;     % Rated PV power (kW)

% Battery
par.Emax = 10;       % Maximum stored energy (kWh)
par.Emin = 1;        % Minimum stored energy (kWh)
par.E0 = 5;          % Initial stored energy (kWh)
par.Pbat = 3;        % Maximum charge/discharge power (kW)
par.etac = 0.95;     % Charging efficiency
par.etad = 0.95;     % Discharging efficiency

% Irrigation pump and water tank
par.Pp = 1.5;        % Pump power at full speed (kW)
par.Qp = 5;          % Pump flow at full speed (m^3/hour)
par.Vmax = 20;       % Tank capacity (m^3)
par.V0 = 2;          % Initial tank volume (m^3)

% Loads and grid
par.Le = 0.5;        % Essential electrical load (kW)
par.Gmax = 5;        % Maximum grid import (kW)

% Objective penalties and prices (illustrative; set before experiments)
par.cg = 0.10;       % Grid energy cost weight
par.Cue = 10;        % Essential-load interruption penalty
par.Cs = 2;          % Irrigation shortfall penalty
par.Cshed = 0.05;    % Non-essential load shedding penalty
par.Cdeg = 0.02;     % Battery throughput/degradation penalty
par.vE = 0.08;       % Value of final battery energy
par.vV = 0.04;       % Value of final stored water

% Reserve and risk-signal settings
par.reserveFixed = 0.3;
par.reserveHigh = 0.8;
par.riskThr = 0.5;
par.useRisk = true;
end
