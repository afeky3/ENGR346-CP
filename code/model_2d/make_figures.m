%% MAKE_FIGURES  Tables and figures from the saved 2-D cases + matching 1-D run
clear; close all; clc
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));
R = @(n) load(fullfile(here,'results',[n '.mat']));
Qs = [5 10 15];  col = [0.07 0.21 0.36; 0.88 0.48 0.10; 0.55 0.10 0.15];

%% 1-D model at the same (Fluent) conditions, adiabatic wall
p = tank_params();  p.Tcold = 288.15;  p.Thot = 333.15;  p.Uside = 0;  p.Uend = 0;
gp = 9.81*3.8e-4*45;  N = 100;
for i = 1:3
    Q = Qs(i);  U = Q/60000/(pi*0.0273^2/4);
    hm = min(0.6, 0.0015*(U/sqrt(gp*0.0273))^2.04);  ep = (Q/5)^2.89;
    s1{i} = simulate_stage(p, p.Thot*ones(N,1), 'discharge', Q, p.V/(Q/60000), hm, ep, [], tank_case().zIn/p.H); %#ok<SAGROW>
end

%% metrics
fprintf('Uniform 60 C start, 15 C inlet, 27.3 mm ports, adiabatic wall\n')
fprintf('  Q    model  eta_50   eta_100  t*(Tout<55.5C)  Tout(t*=1)\n')
for i = 1:3
    f = R(sprintf('f%d',Qs(i)));  F{i} = f; %#ok<SAGROW>
    prn(Qs(i),'2D', f.t/f.tr, smooth1(f), f.eta)
    s = s1{i};  ts = s.t(2:end)/s.t(end);  To = s.Tout(2:end);
    prn(Qs(i),'1D', ts, To, mean(To-288.15)/45)
end
fprintf('\nChecks and sensitivity (2-D)\n  case        grid      eta    Tout(t*=1) C  RMS dT profile vs reference [K]\n')
L = {'f15_48','f15';'f15','f15_96';'f15_cfl','f15_48';'f15_z90','f15_48';'f15_z150','f15_48'; ...
     'f5_48','f5';'f5_loss','f5_48';'f10_48','f10';'f15_96','f15_96';'f15_d2','f15'};
for k = 1:size(L,1)
    a = R(L{k,1});  b = R(L{k,2});
    pa = squeeze(mean(double(a.T),1));  pb = squeeze(mean(double(b.T),1));
    e = interp1(a.z,pa,b.z,'linear','extrap') - pb;  so = smooth1(a);
    fprintf('  %-10s %3dx%-3d  %.3f   %5.1f        %.2f  (vs %s)\n', L{k,1}, a.c.nx, a.c.ny, a.eta, so(end)-273.15, rms(e(:)), L{k,2});
end

%% Fig 1: temperature fields
for i = 1:3
    f = F{i};  fig = figure('Position',[50 50 1300 560],'Color','w','Visible','off');
    tl = tiledlayout(1,6,'TileSpacing','compact','Padding','compact');
    ks = [2 5 9 13 17 21];
    for k = ks
        nexttile;  imagesc(f.x*1000, f.z*1000, double(f.T(:,:,k))'-273.15);  axis xy equal tight;  hold on
        sk = 5;  [X,Z] = meshgrid(f.x(3:sk:end)*1000, f.z(3:sk:end)*1000);
        U = double(f.uc(3:sk:end,3:sk:end,k))';  W = double(f.vc(3:sk:end,3:sk:end,k))';
        quiver(X,Z,U,W,1.5,'k','Clipping','on');  xlim([0 f.c.D]*1000);  ylim([0 f.c.H]*1000);  clim([15 60]);  colormap(turbo)
        title(sprintf('t* = %.2f (%.0f s)', f.ts(k), f.ts(k)*f.tr));  xlabel('x [mm]')
        if k==ks(1), ylabel('z [mm]'), else, yticklabels([]), end
    end
    cb = colorbar;  cb.Label.String = 'Temperature [°C]';
    title(tl, {sprintf('2-D MATLAB model, discharge at %d L/min (ports on the right wall)', Qs(i)),' '})
    savefig_png(fig, sprintf('fields_%d.png',Qs(i)))
end

%% Fig 2: thermocline evolution, 2-D vs 1-D
fig = figure('Position',[50 50 1300 480],'Color','w','Visible','off');  c5 = turbo(7);
for i = 1:3
    subplot(1,3,i);  hold on;  box on;  grid on;  f = F{i};
    for j = 1:5
        plot(mean(double(f.T(:,:,4*j+1)),1)-273.15, f.z*1000,'-','Color',c5(j+1,:),'LineWidth',1.8)
        plot(s1{i}.T(:,20*j+1)-273.15, s1{i}.z*1000,'--','Color',c5(j+1,:),'HandleVisibility','off')
    end
    xlim([14 62]);  ylim([0 870]);  xlabel('Temperature [°C]');  ylabel('z [mm]');  title(sprintf('%d L/min',Qs(i)))
    if i==1, legend(compose('t* = %.1f',0.2:0.2:1),'Location','southeast'), end
end
sgtitle('Thermocline evolution: 2-D (solid, width-averaged) and 1-D (dashed)')
savefig_png(fig,'thermocline_2d_1d.png')

%% Fig 3: outlet temperature
fig = figure('Position',[50 50 800 480],'Color','w','Visible','off');  hold on;  box on;  grid on
for i = 1:3
    f = F{i};  plot(f.t/f.tr, smooth1(f)-273.15,'-','Color',col(i,:),'LineWidth',1.8,'DisplayName',sprintf('2-D, %d L/min',Qs(i)))
    plot(s1{i}.t/s1{i}.t(end), s1{i}.Tout-273.15,'--','Color',col(i,:),'DisplayName',sprintf('1-D, %d L/min',Qs(i)))
end
xlabel('Tank volumes discharged, t*');  ylabel('Outlet temperature [°C]');  ylim([14 62]);  legend('Location','southwest')
title('Outlet temperature during full discharge');  savefig_png(fig,'outlet_temperature.png')

%% Fig 4: validation against experiment i1-o1
e = exp_i1o1();  v = {R('e5_cm0.5'),R('e10_cm0.5'),R('e15_cm0.5')};
fig = figure('Position',[50 50 1300 480],'Color','w','Visible','off');
th = {e.theta5,[],e.theta15};  n = {'5 L/min (predicted)','','15 L/min (Cm fitted here)'};
for q = [1 3]
    subplot(1,3,(q+1)/2);  hold on;  box on;  grid on;  o = v{q};
    for j = 2:6
        plot((mean(double(o.T(:,:,4*j-3)),1)-o.c.Tin)/(o.c.Thot-o.c.Tin), o.z/o.c.H,'-','Color',c5(j,:),'LineWidth',1.6)
        plot(th{q}(:,j), e.z,'o','Color',c5(j,:),'HandleVisibility','off')
    end
    xlabel('\theta');  ylabel('z/H');  title(n{q});  xlim([0 1.05])
    if q==1, legend(compose('t* = %.1f',0.2:0.2:1),'Location','southeast'), end
end
subplot(1,3,3);  hold on;  box on;  grid on
plot(e.Q,e.eta,'ks-','MarkerFaceColor','k');  plot(e.Q,cellfun(@(o)o.eta,v),'o--','Color',col(2,:),'LineWidth',1.6)
ylim([0.8 1]);  xlabel('Flow rate [L/min]');  ylabel('Discharge efficiency');  legend('Experiment i1-o1','2-D model','Location','southwest')
sgtitle('Validation of the 2-D model (lines) against Fernández-Seara et al. 2007 (circles)')
savefig_png(fig,'validation_2d.png')
fprintf('\nValidation eta  exp: %s   2D: %s\n', mat2str(e.eta), mat2str(round(cellfun(@(o)o.eta,v),3)));

% stored energy fraction: the measured profiles do not drop by t* as they should
fprintf('Mean theta drop from t*=0 (energy balance requires about t*, before breakthrough)\n')
w = @(A) trapz([0;e.z;1],[A(1,:);A;A(end,:)]);
for q = [1 3], m = w(th{q});  fprintf('  exp %2d L/min, t*=0.2 0.4 0.6: %s\n', e.Q(q), mat2str(round(m(1)-m(2:4),2))), end

%% ------------------------------------------------------------------ helpers
function y = smooth1(f)          % 10 s moving mean on the variable time grid
y = movmean(f.Tout, 10, 'SamplePoints', f.t);
end
function prn(Q,m,ts,To,eta)
th = (To-288.15)/45;  h = ts<=0.5;
e50 = trapz([0;ts(h)],[1;th(h)])/0.5;
k = find(th<0.9,1);  if isempty(k), k = numel(ts); end
fprintf(' %3d    %s    %.3f    %.3f       %.2f          %5.1f\n', Q,m,e50,eta,ts(k),To(end)-273.15)
end
function savefig_png(fig,name)
drawnow;  pause(1)
exportgraphics(fig, fullfile(fileparts(mfilename('fullpath')),'results',name),'Resolution',180)
end
