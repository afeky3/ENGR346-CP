%% EXPORT_TIMES  Figures and tables at exactly 60, 150, 300, 600 s (and 1800 s at 5 L/min)
%  Needs results/times_5.mat, times_10.mat, times_15.mat (from run_times.m).
%  Same conditions as Fluent: 60 C uniform start, 15 C inlet, 27.3 mm ports.
clear; close all; clc
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));
out = fullfile(here,'results','exact_times');  if ~exist(out,'dir'), mkdir(out); end
Qs = [5 10 15];  col = [0.10 0.35 0.75; 0.10 0.60 0.45; 0.90 0.50 0.10; 0.65 0.10 0.15; 0.35 0.20 0.55];
K = 273.15;  S = table();  P = table();

for Q = Qs
    f = load(fullfile(here,'results',sprintf('times_%d.mat',Q)));
    T = double(f.T(:,:,2:end)) - K;  times = round(f.ts(2:end)*f.tr, 6);  nT = numel(times);
    nx = numel(f.x);  z = f.z;  mid = nx/2 + [0 1];

    %% temperature fields
    fig = figure('Position',[50 50 275*nT 620],'Color','w','Visible','off');
    tl = tiledlayout(1,nT,'TileSpacing','compact','Padding','compact');
    for j = 1:nT
        nexttile;  imagesc(f.x*1000, z*1000, T(:,:,j)');  axis xy equal;  hold on
        sk = 5;  [X,Z] = meshgrid(f.x(3:sk:end)*1000, z(3:sk:end)*1000);
        quiver(X, Z, double(f.uc(3:sk:end,3:sk:end,j+1))', double(f.vc(3:sk:end,3:sk:end,j+1))', 1.5, 'k')
        xlim([0 f.c.D]*1000);  ylim([0 f.c.H]*1000);  clim([15 60]);  colormap(turbo);  box on
        title({sprintf('t = %d s',times(j)), sprintf('%g L out (%.1f%% of tank)', Q*times(j)/60, 100*times(j)/f.tr)})
        xlabel('x [mm]');  if j==1, ylabel('z [mm]'), else, yticklabels([]), end
    end
    cb = colorbar;  cb.Label.String = 'Temperature [°C]';
    title(tl, {sprintf('2-D MATLAB model, %d L/min', Q),' '})
    save_png(fig, out, sprintf('fields_exact_%dLmin.png',Q))

    %% vertical profiles
    fig = figure('Position',[50 50 900 520],'Color','w','Visible','off');
    tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    for k = 1:2
        nexttile;  hold on;  box on;  grid on
        for j = 1:nT
            if k==1, y = mean(T(mid,:,j),1); else, y = mean(T(:,:,j),1); end
            plot(y, z*1000, 'Color', col(j,:), 'LineWidth', 1.8, 'DisplayName', sprintf('%d s',times(j)))
        end
        xlim([14 62]);  ylim([0 870]);  xlabel('Temperature [°C]');  ylabel('z [mm]')
        if k==1, title('Vertical centerline'), lg = legend('Orientation','horizontal');  lg.Layout.Tile = 'south'; else, title('Width average'), end
    end
    title(tl, sprintf('2-D MATLAB model, %d L/min', Q))
    save_png(fig, out, sprintf('profiles_exact_%dLmin.png',Q))

    %% tables
    for j = 1:nT
        Tj = T(:,:,j);  cl = mean(Tj(mid,:),1)';  Vout = Q*times(j)/60;
        To = interp1(f.t, movmean(f.Tout,10,'SamplePoints',f.t), times(j), 'linear','extrap') - K;
        E  = trapz([0; f.t(f.t<=times(j)+1e-6)], [f.Tout(1); f.Tout(f.t<=times(j)+1e-6)] - f.c.Tin)*992*4179*Q/60000/3.6e6;
        bal = 60 - Vout/150*45;  if To < 59.9, bal = NaN; end   % only valid while the outlet is still at 60 C
        S = [S; table(Q, times(j), times(j)/f.tr, Vout, mean(Tj(:)), bal, min(Tj(:)), max(Tj(:)), To, ...
            interp1(z,cl,0.01,'linear','extrap'), interp1(z,cl,0.2), 150*mean(Tj(:)>=55.5), E, ...
            'VariableNames', {'Flow_Lmin','Time_s','t_star','Discharged_L','Tmean_C','Tmean_energy_balance_C', ...
            'Tmin_C','Tmax_C','Toutlet_C','Tcenterline_z10mm_C','Tcenterline_z200mm_C','Water_above_55p5C_L','Energy_delivered_kWh'})]; %#ok<AGROW>
        P = [P; table(repmat(Q,numel(z),1), repmat(times(j),numel(z),1), z, cl, cl+K, mean(Tj,1)', mean(Tj,1)'+K, ...
            'VariableNames', {'Flow_Lmin','Time_s','z_m','Tcenterline_C','Tcenterline_K','Twidth_avg_C','Twidth_avg_K'})]; %#ok<AGROW>
        if Q == 5                            % full field for a point-by-point match with Fluent
            [ZZ,XX] = meshgrid(z, f.x);  u = double(f.uc(:,:,j+1));  w = double(f.vc(:,:,j+1));
            writetable(table(XX(:), ZZ(:), Tj(:)+K, u(:), w(:), 'VariableNames',{'x_m','z_m','T_K','u_x_ms','u_z_ms'}), ...
                fullfile(out, sprintf('field_5Lmin_%ds.csv',times(j))))
        end
    end
end
v = varfun(@isnumeric, S, 'OutputFormat','uniform');  S{:,v} = round(S{:,v},3);  P{:,4:7} = round(P{:,4:7},3);
writetable(S, fullfile(out,'summary_exact_times.csv'));  writetable(P, fullfile(out,'profiles_exact_times.csv'));
disp(S(:,1:9));  disp(S(:,[1 2 10:13]))

function save_png(fig, folder, name)
drawnow;  pause(1);  exportgraphics(fig, fullfile(folder,name), 'Resolution',180)
end
