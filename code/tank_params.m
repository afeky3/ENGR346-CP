function p = tank_params()
%TANK_PARAMS Geometry, water properties and operating temperatures.

% Geometry (nominal 150 L tank, height from Abdelhak et al. 2015)
p.V = 0.150;                        % water volume [m^3]
p.H = 0.870;                        % height [m]
p.A = p.V/p.H;                      % cross-section [m^2]
p.D = sqrt(4*p.A/pi);               % equivalent diameter [m]

% Water, constant properties at about 40 C (assumption)
p.rho = 992;                        % [kg/m^3]
p.cp  = 4179;                       % [J/(kg K)]
p.k   = 0.63;                       % [W/(m K)]

% Temperatures
p.Tcold = 288;                      % [K]
p.Thot  = 338;                      % [K]
p.Tamb  = 293;                      % [K]  (assumption)

% Overall heat-loss coefficient of insulated wall (assumption)
p.Uside = 0.8;                      % [W/(m^2 K)]
p.Uend  = 0.8;                      % [W/(m^2 K)]
end
