function out = simulate_stage(p, T0, mode, Q, duration, hm, epsm, dtStandby, zin)
%SIMULATE_STAGE 1-D multi-node model of one operating stage.
%
%   T0       initial node temperatures, bottom -> top [K] (column)
%   mode     'charge' | 'discharge' | 'standby'
%   Q        flow rate [L/min] (ignored in standby)
%   duration stage duration [s]
%   hm       inlet mixed-zone height as a fraction of H
%   epsm     effective-conductivity multiplier while water is flowing
%   dtStandby time step in standby [s] (optional, default 60)
%   zin      height of the inlet opening above the end of the tank, as a
%            fraction of H (optional, default 0). Water below it is not
%            swept by the through-flow (dead zone).
%
%   Each time step is split into:
%     1) advection   : one node volume enters (Courant number = 1,
%                      so there is no numerical diffusion)
%     2) inlet mixing: the nodes within hm of the inlet are mixed
%     3) conduction + wall losses, implicit (backward Euler)
%     4) buoyancy    : unstable layers are mixed

if nargin < 8 || isempty(dtStandby), dtStandby = 60; end
if nargin < 9, zin = 0; end

T  = T0(:);
N  = numel(T);
dz = p.H/N;
m  = p.rho*p.A*dz;                          % mass per node [kg]
flowing = ~strcmp(mode,'standby');

if flowing
    dt = (p.V/N)/(Q/60000);                 % Courant = 1
else
    dt = dtStandby;
    epsm = 1;
end
nSteps = round(duration/dt);

% Conductance between nodes and to ambient
G    = epsm*p.k*p.A/dz;                     % [W/K]
UA   = p.Uside*pi*p.D*dz*ones(N,1);
UA(1)   = UA(1)   + p.Uend*p.A;
UA(end) = UA(end) + p.Uend*p.A;

% Backward-Euler matrix (zero-flux ends)
main = 2*ones(N,1); main([1 N]) = 1;
L = spdiags([-ones(N,1) main -ones(N,1)], -1:1, N, N)*G;
M = speye(N)*(m*p.cp/dt) + L + spdiags(UA,0,N,N);

nMix = max(1, round(hm*N));                 % nodes in inlet mixed zone
kin  = min(N-nMix, round(zin*N)) + 1;       % first node swept by the flow

out.t    = (0:nSteps)'*dt;
out.T    = zeros(N, nSteps+1);  out.T(:,1) = T;
out.Tout = nan(nSteps+1,1);
out.Ein  = 0;  out.Eout = 0;  out.Eloss = 0;   % energy accounting [J]

for n = 1:nSteps
    % 1) advection (and 2) inlet mixing. The charge case is the mirror image
    %    of the discharge case, so it is computed on the flipped column.
    if strcmp(mode,'charge'),    T = flipud(T);  Tin = p.Thot;
    elseif strcmp(mode,'discharge'), Tin = p.Tcold;  end
    if flowing
        Tleave = T(N);
        T(kin:N) = [Tin; T(kin:N-1)];
        T(kin:kin+nMix-1) = mean(T(kin:kin+nMix-1));
        if strcmp(mode,'charge'), T = flipud(T); end
    end
    if flowing
        out.Tout(n+1) = Tleave;
        out.Ein  = out.Ein  + m*p.cp*Tin;
        out.Eout = out.Eout + m*p.cp*Tleave;
    end

    % 3) conduction and wall losses
    T = M \ (m*p.cp/dt*T + UA*p.Tamb);
    out.Eloss = out.Eloss + dt*sum(UA.*(T - p.Tamb));

    % 4) buoyancy: temperature must not decrease with height
    T = mix_unstable(T);
    out.T(:,n+1) = T;
end

% Energy-balance residual: stored change - (in - out - loss)
dE = m*p.cp*sum(T - T0(:));
out.residual = dE - (out.Ein - out.Eout - out.Eloss);
out.z = ((1:N)' - 0.5)*dz;
end

function T = mix_unstable(T)
% Pool-adjacent-violators: merge inverted neighbouring layers (equal masses).
if all(diff(T) >= -1e-10), return, end
N = numel(T);
val = zeros(N,1); len = zeros(N,1); nb = 0;
for i = 1:N
    nb = nb + 1; val(nb) = T(i); len(nb) = 1;
    while nb > 1 && val(nb-1) > val(nb)
        val(nb-1) = (val(nb-1)*len(nb-1) + val(nb)*len(nb))/(len(nb-1)+len(nb));
        len(nb-1) = len(nb-1) + len(nb);
        nb = nb - 1;
    end
end
T = repelem(val(1:nb), len(1:nb));
end
