function c = tank_case(varargin)
%TANK_CASE  Case settings. Defaults = the team's Fluent conditions.
%   c = tank_case('Q',10,'nx',96,...) overrides any field.
c.Q      = 5;            % flow rate [L/min]
c.V      = 0.150;        % tank volume [m^3]
c.H      = 0.870;        % tank height [m]
c.Tin    = 15 + 273.15;  % inlet water [K]
c.Thot   = 60 + 273.15;  % initial tank water, uniform [K]
c.d      = 0.0273;       % port inner diameter [m]
c.zIn    = 0.12;         % inlet axis height above the tank bottom [m]
c.zOut   = 0.78;         % outlet axis height [m] (estimated from the CAD image)
c.outlet = 'side';       % 'side' (Fluent model) or 'top' (experiment, o1)
c.xHole  = [];           % diffuser: hole distances from the inlet wall [m]; empty = open pipe
c.dHole  = 0.008;        % diffuser hole diameter [m]
c.Uwall  = 0;            % side heat-loss coefficient [W/m2K]; 0 = adiabatic
c.Tamb   = 20 + 273.15;
c.Cm     = 0.5;          % share of pipe-jet momentum; calibrated on the 15 L/min test
c.Cs     = 0.17;         % Smagorinsky constant
c.nx     = 64;  c.ny = 120;
c.cfl    = 0.4;
c.tstar  = 1;            % simulated tank volumes
c.tSnap  = [];           % exact output times [s]; empty = every 0.05 volumes
c.T0     = [];           % optional initial profile on the ny cell centres
c.verbose = false;
for i = 1:2:numel(varargin), c.(varargin{i}) = varargin{i+1}; end
c.D = sqrt(4*c.V/(pi*c.H));
if isempty(c.T0), c.T0 = c.Thot*ones(c.ny,1); end
end
