function out = solve_tank_2d(c)
%SOLVE_TANK_2D  2-D (x,z) transient flow + energy in a tank during discharge.
%
%   Vertical mid-plane of the tank, through both ports. Solves
%     continuity : du/dx + dv/dz = 0
%     momentum   : Navier-Stokes, Boussinesq buoyancy with the real rho(T)
%     energy     : dT/dt + u.grad(T) = div( (alpha + nu_t/Pr_t) grad T )
%   Staggered grid, projection method (pressure solved exactly by cosine
%   transform), Adams-Bashforth 2 for momentum, van Leer TVD for temperature,
%   Smagorinsky-Lilly eddy viscosity, damped by stable stratification.
%
%   The cylinder (diameter D) is represented by a slab of width D and depth
%   b = V/(H*D), so tank volume and mean rise velocity Q/A are the real ones.
%   A slot of height d and depth b carries the flow much more slowly than the
%   round pipe, so the missing jet momentum rho*Q*(Upipe - Uslot) is added as a
%   body force just after the inlet, multiplied by c.Cm.
%
%   Diffuser (c.xHole not empty): the pipe runs into the tank and its water leaves
%   downward through holes. It enters as a volume source in the cells just below
%   the pipe, with the hole-jet momentum rho*Q*Vhole*Cm as a downward force. The
%   pipe body itself is not modelled as an obstacle.
%
%   Fields of c: see tank_case.m

%% grid
nx = c.nx;  ny = c.ny;  dx = c.D/nx;  dy = c.H/ny;
b  = c.V/(c.H*c.D);                      % equivalent slab depth [m]
q  = c.Q/60000/b;                        % flow per unit depth [m^2/s]
xf = (0:nx)'*dx;  yf = (0:ny)*dy;  xc = xf(1:nx)+dx/2;  yc = yf(1:ny)+dy/2;
cover = @(f,lo,hi) max(0, min(f(2:end),hi) - max(f(1:end-1),lo));

%% ports: inlet on the right wall (bottom); outlet on the right wall or the top
wi  = cover(yf, c.zIn-c.d/2, c.zIn+c.d/2)/dy;      % inlet share of each face
uWall = -(q/c.d)*wi;                                % velocity at x = D, inlet
vTop  = zeros(nx,1);
if strcmp(c.outlet,'side')
    wo = cover(yf, c.zOut-c.d/2, c.zOut+c.d/2)/dy;
    uWall = uWall + (q/c.d)*wo;
else
    vTop = (q/c.d)*cover(xf, c.D/2-c.d/2, c.D/2+c.d/2)/dx;
end

%% jet momentum source
Upipe = c.Q/60000/(pi*c.d^2/4);  Lf = 0.05;
wx = zeros(nx+1,1);  wx(xf > c.D-Lf & xf < c.D-dx/2) = 1;
Fj = -c.Cm*q*(Upipe - q/c.d)/(sum(wx)*dx*sum(wi)*dy) * (wx*wi);

%% diffuser: volume source below the pipe + downward hole-jet force
S = zeros(nx,ny);  Fd = zeros(nx,ny+1);
if ~isempty(c.xHole)
    uWall = uWall + (q/c.d)*wi;  uWall(wi>0) = 0;  Fj(:) = 0;     % wall inlet closed
    sx = zeros(nx,1);
    for xh = c.xHole, sx = sx + cover(xf, c.D-xh-c.dHole/2, c.D-xh+c.dHole/2); end
    zh = c.zIn - c.d/2;  js = floor(zh/dy + 1e-9);                % cell row under the pipe
    S(:,js) = q*sx/sum(sx)/(dx*dy);
    Vhole = c.Q/60000/(numel(c.xHole)*pi*c.dHole^2/4);
    wz = double(yf > zh-Lf & yf <= js*dy + 1e-9);
    Fd = -c.Cm*q*Vhole/(sum(sx)*sum(wz)*dx*dy) * (sx*wz);
    out.Vhole = Vhole;
end

%% pressure solver (Neumann walls)
[Vx,lx] = cosbasis(nx,dx);  [Vy,ly] = cosbasis(ny,dy);
lam = lx + ly';  lam(1,1) = -Inf;

%% properties
g = 9.81;  al = 1.55e-7;  Prt = 0.85;  Cs = c.Cs;
rho = @(T) 1000*(1 - (T+15.7914)./(508929.2*(T-205.0204)).*(T-277.1363).^2); % T in K
rho0 = rho((c.Tin + max(c.T0))/2);
nu = @(T) 1e-6*exp(0.127952 - 0.0250688*(T-288.15) + 1.27165e-4*(T-288.15).^2); % 15-60 C
del2 = Cs^2*dx*dy;
rhocp = 992*4179;

%% initial state
T = repmat(c.T0(:)', nx, 1);              % T0 given on yc
u = zeros(nx+1,ny);  v = zeros(nx,ny+1);
u(nx+1,:) = uWall;  v(:,ny+1) = vTop;
if any(S(:))                              % start from a field that satisfies continuity
    ph = Vx*((Vx'*(diff(u,1,1)/dx + diff(v,1,2)/dy - S)*Vy)./lam)*Vy';
    u(2:nx,:) = u(2:nx,:) - diff(ph,1,1)/dx;  v(:,2:ny) = v(:,2:ny) - diff(ph,1,2)/dy;
end
Fu0 = [];  dt0 = 0.01;  t = 0;  n = 0;  tr = c.V/(c.Q/60000);
E0 = sum(T(:) - c.Tin);  Eout = 0;  Eloss = 0;
tSnap = (0:round(c.tstar/0.05))*0.05*tr;  % default: every 0.05 tank volumes
if ~isempty(c.tSnap), tSnap = [0; c.tSnap(:)]'; end   % or exact times [s]
nS = numel(tSnap) - 1;  kS = 0;  out.ts = tSnap/tr;  out.T = zeros(nx,ny,nS+1,'single');
out.uc = out.T;  out.vc = out.T;  out.T(:,:,1) = T;
tl = zeros(1e5,1);  To = tl;  Tb = tl;
ho = c.Uwall*4/c.D/rhocp;                 % side loss, true cylinder area/volume
Tmin = inf; Tmax = -inf;

while kS < nS
    %% time step
    umax = max(abs(u(:)))/dx + max(abs(v(:)))/dy;
    r = rho(T);
    N2 = -(g/rho0)*diff(r,1,2)/dy;
    dt = min([c.cfl/max(umax,1e-9), 0.3/sqrt(max(max(N2(:)),1e-9)), 1.3*dt0, 0.2]);
    dt = min(dt, max(tSnap(kS+2) - t, 1e-6));

    %% eddy viscosity
    dudx = diff(u,1,1)/dx;  dvdy = diff(v,1,2)/dy;
    ug = [-u(:,1) u -u(:,ny)];  dudy = diff(ug,1,2)/dy;          % no slip
    vg = [-v(1,:); v; -v(nx,:)];  dvdx = diff(vg,1,1)/dx;
    sxy = dudy + dvdx;
    s2c = (sxy(1:nx,1:ny).^2 + sxy(2:end,1:ny).^2 + sxy(1:nx,2:end).^2 + sxy(2:end,2:end).^2)/4;
    S2 = 2*dudx.^2 + 2*dvdy.^2 + s2c;
    N2c = ([N2(:,1) N2] + [N2 N2(:,end)])/2;
    nut = del2*sqrt(max(0, S2 - N2c/Prt));
    nuc = nu(T) + nut;
    np  = nuc([1 1:nx nx], [1 1:ny ny]);
    nuk = (np(1:end-1,1:end-1)+np(2:end,1:end-1)+np(1:end-1,2:end)+np(2:end,2:end))/4;

    %% momentum right-hand sides
    ucc = (u(1:nx,:)+u(2:end,:))/2;  vcc = (v(:,1:ny)+v(:,2:end))/2;
    uk = (ug(:,1:end-1)+ug(:,2:end))/2;  vk = (vg(1:end-1,:)+vg(2:end,:))/2;
    fx = 2*nuc.*dudx - ucc.^2;   fy = 2*nuc.*dvdy - vcc.^2;
    fk = nuk.*sxy - uk.*vk;
    Fu = diff(fx,1,1)/dx + diff(fk(2:nx,:),1,2)/dy + Fj(2:nx,:);
    Fv = diff(fy,1,2)/dy + diff(fk(:,2:ny),1,1)/dx ...
         - g*((r(:,1:ny-1)+r(:,2:ny))/2 - rho0)/rho0 + Fd(:,2:ny);
    if isempty(Fu0), Fu0 = Fu; Fv0 = Fv; end

    %% temperature with the current (divergence-free) velocity
    kap = al + nut/Prt;
    [T,To_n] = heat(T,u,v,kap,dt,dx,dy,c.Tin,uWall,vTop,q);
    T = T + dt*S*c.Tin;
    if ho > 0
        dT = ho*dt*(T - c.Tamb);  T = T - dT;  Eloss = Eloss + sum(dT(:));
    end
    Eout = Eout + (To_n - c.Tin)*q*dt/(dx*dy);

    %% advance velocity and project
    a = dt/dt0/2;
    u(2:nx,:) = u(2:nx,:) + dt*((1+a)*Fu - a*Fu0);
    v(:,2:ny) = v(:,2:ny) + dt*((1+a)*Fv - a*Fv0);
    div = diff(u,1,1)/dx + diff(v,1,2)/dy - S;
    ph  = Vx*((Vx'*div*Vy)./lam)*Vy';
    u(2:nx,:) = u(2:nx,:) - diff(ph,1,1)/dx;
    v(:,2:ny) = v(:,2:ny) - diff(ph,1,2)/dy;
    Fu0 = Fu;  Fv0 = Fv;  dt0 = dt;  t = t + dt;  n = n + 1;

    %% records
    if n > numel(tl), tl(2*n)=0; To(2*n)=0; Tb(2*n)=0; end
    tl(n) = t;  To(n) = To_n;  Tb(n) = mean(T(:));
    if t >= tSnap(kS+2) - 1e-5
        kS = kS + 1;
        Tmin = min(Tmin,min(T(:)));  Tmax = max(Tmax,max(T(:)));
        out.T(:,:,kS+1)  = T;
        out.uc(:,:,kS+1) = (u(1:nx,:)+u(2:end,:))/2;
        out.vc(:,:,kS+1) = (v(:,1:ny)+v(:,2:end))/2;
        if ~isfinite(Tb(n)), error('solution diverged'), end
        if c.verbose, fprintf('t*=%.2f  steps=%d  Tout=%.2f C\n', t/tr, n, To_n-273.15), end
    end
end

%% output and conservation checks
out.t = tl(1:n);  out.Tout = To(1:n);  out.Tmean = Tb(1:n);  out.tr = tr;
out.x = xc;  out.z = yc';  out.c = c;  out.steps = n;
div = diff(u,1,1)/dx + diff(v,1,2)/dy - S;
out.maxdiv  = max(abs(div(:)))/(max(abs(u(:)))/dx);
out.energyResidual = (sum(T(:)-c.Tin) - E0 + Eout + Eloss)/E0;
out.range = [Tmin Tmax];
out.Upipe = Upipe;
out.eta = trapz([0; out.t],[out.Tout(1); out.Tout]-c.Tin)/((mean(c.T0)-c.Tin)*tr);
end

%% ------------------------------------------------------------------ helpers
function [T,Tout] = heat(T,u,v,kap,dt,dx,dy,Tin,uWall,vTop,q)
[nx,ny] = size(T);
ui = u(2:nx,:);  vi = v(:,2:ny);
fx = zeros(nx+1,ny);  fy = zeros(nx,ny+1);
fx(2:nx,:) = tvd(T,ui,dt/dx) - (kap(1:nx-1,:)+kap(2:nx,:))/2.*diff(T,1,1)/dx;
fy(:,2:ny) = tvd(T',vi',dt/dy)' - (kap(:,1:ny-1)+kap(:,2:ny))/2.*diff(T,1,2)/dy;
in = uWall < 0;
fx(nx+1,in)  = uWall(in)*Tin;
fx(nx+1,~in) = uWall(~in).*T(nx,~in);
fy(:,ny+1)   = vTop.*T(:,ny);
Tout = (sum(fx(nx+1,~in))*dy + sum(fy(:,ny+1))*dx)/q;
T = T - dt*(diff(fx,1,1)/dx + diff(fy,1,2)/dy);
end

function f = tvd(T,w,lamb)
% advective flux through interior faces along dim 1, van Leer limiter
d  = diff(T,1,1);
dm = [zeros(1,size(T,2)); d(1:end-1,:)];      % upstream difference, w > 0
dp = [d(2:end,:); zeros(1,size(T,2))];        % upstream difference, w < 0
pos = w > 0;
du = dp;  du(pos) = dm(pos);
s  = d.*du;  lim = zeros(size(d));  k = s > 0;
lim(k) = 2*s(k)./(d(k)+du(k));                % = phi(r)*d, van Leer
Tu = T(2:end,:);  T1 = T(1:end-1,:);  Tu(pos) = T1(pos);
f  = w.*Tu + 0.5*abs(w).*(1-abs(w)*lamb).*lim;
end

function [V,l] = cosbasis(n,h)
k = 0:n-1;  j = (0:n-1)' + 0.5;
V = cos(pi*j*k/n)*sqrt(2/n);  V(:,1) = V(:,1)/sqrt(2);
l = -(2/h*sin(pi*k'/(2*n))).^2;
end
