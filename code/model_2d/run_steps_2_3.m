%% RUN_STEPS_2_3  Step 2: open pipe up to 45 L/min.  Step 3: diffuser inlet.
%  Diffuser: 20 downward holes of 15 mm, one every 20 mm (20 to 400 mm from the wall).
%  The model shares the flow equally between the holes and does not include the
%  pipe body as an obstacle. Only flows up to 15 L/min with the open pipe were
%  compared with experiments. Cases already saved in results/ are not run again.
clear; close all; clc
here = fileparts(mfilename('fullpath'));  res = fullfile(here,'results');
s2 = fullfile(res,'step2_flow_up_to_45');  s3 = fullfile(res,'step3_diffuser_20x15mm');
if ~exist(s2,'dir'), mkdir(s2); end,  if ~exist(s3,'dir'), mkdir(s3); end
Qs = [5 10 15 30 45];  xh = 0.02:0.02:0.40;  S = table();
for i = 1:5
    a = sprintf('f%d',Qs(i));  b = sprintf('dif_%d',Qs(i));
    if ~isfile(fullfile(res,[a '.mat'])), run_case(a,'fluent','Q',Qs(i)), end
    if ~isfile(fullfile(res,[b '.mat'])), run_case(b,'fluent','Q',Qs(i),'xHole',xh,'dHole',0.015), end
    F{i,1} = load(fullfile(res,[a '.mat']));  F{i,2} = load(fullfile(res,[b '.mat'])); %#ok<SAGROW>
end
lab = {'Open pipe','Diffuser 20 x 15 mm'};
for k = 1:2
    for i = 1:5
        f = F{i,k};  To = smooth1(f);  j = find(To<55.5,1);  v = f.Upipe;  if k==2, v = f.Vhole; end
        S = [S; table(Qs(i), string(lab{k}), f.tr, round(v,3), round(f.eta,3), round(f.t(j)), round(f.t(j)/f.tr,2), ...
            'VariableNames',{'Flow_Lmin','Inlet','Time_one_volume_s','Inlet_speed_ms','Efficiency','Time_Tout_below_55p5C_s','t_star_Tout_below_55p5C'})]; %#ok<AGROW>
    end
end
disp(S);  writetable(S(1:5,:),fullfile(s2,'summary_step2.csv'));  writetable(S,fullfile(s3,'summary_step3.csv'))

%% fields
for i = 1:5
    if Qs(i) > 15, fields(F{i,1}, sprintf('Open pipe, %d L/min',Qs(i)), fullfile(s2,sprintf('fields_%d.png',Qs(i)))), end
    fields(F{i,2}, sprintf('Diffuser (20 holes of 15 mm), %d L/min',Qs(i)), fullfile(s3,sprintf('fields_diffuser_%d.png',Qs(i))))
end

%% efficiency and outlet temperature
E = reshape(S.Efficiency,5,2);  c5 = [0.10 0.35 0.75; 0.10 0.60 0.45; 0.90 0.50 0.10; 0.65 0.10 0.15; 0.35 0.20 0.55];
for k = 1:2
    fig = figure('Position',[50 50 1200 480],'Color','w','Visible','off');
    tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile;  hold on;  box on;  grid on
    plot(Qs,E(:,1),'o-','Color',[0.07 0.21 0.36],'LineWidth',1.8,'MarkerFaceColor',[0.07 0.21 0.36],'DisplayName',lab{1})
    if k==2, plot(Qs,E(:,2),'s-','Color',[0.88 0.48 0.10],'LineWidth',1.8,'MarkerFaceColor',[0.88 0.48 0.10],'DisplayName',lab{2}), end
    yline(1-exp(-1),'k--','DisplayName','Fully mixed tank (0.632)')
    ylim([0.6 1]);  xlim([0 50]);  xlabel('Flow rate [L/min]');  ylabel('Discharge efficiency');  legend('Location','northeast')
    nexttile;  hold on;  box on;  grid on
    for i = 1:5
        plot(F{i,1}.t/F{i,1}.tr, smooth1(F{i,1}),'-','Color',c5(i,:),'LineWidth',1.6,'DisplayName',sprintf('%d L/min',Qs(i)))
        if k==2, plot(F{i,2}.t/F{i,2}.tr, smooth1(F{i,2}),'--','Color',c5(i,:),'LineWidth',1.6,'HandleVisibility','off'), end
    end
    ylim([14 62]);  xlabel('Tank volumes discharged, t*');  ylabel('Outlet temperature [°C]');  legend('Location','southwest')
    if k==1, title(tl,'Step 2: open pipe, effect of flow rate'),  p = fullfile(s2,'efficiency_and_outlet.png');
    else,    title(tl,'Step 3: open pipe (solid) and diffuser (dashed)'),  p = fullfile(s3,'open_pipe_vs_diffuser.png'); end
    drawnow;  exportgraphics(fig,p,'Resolution',180)
end

%% ------------------------------------------------------------------ helpers
function y = smooth1(f)          % 10 s moving mean on the variable time grid [C]
y = movmean(f.Tout, 10, 'SamplePoints', f.t) - 273.15;
end
function fields(f, name, file)
fig = figure('Position',[50 50 1300 560],'Color','w','Visible','off');
tl = tiledlayout(1,6,'TileSpacing','compact','Padding','compact');  ks = [2 5 9 13 17 21];
for k = ks
    nexttile;  imagesc(f.x*1000, f.z*1000, double(f.T(:,:,k))'-273.15);  axis xy equal tight;  hold on
    sk = 5;  [X,Z] = meshgrid(f.x(3:sk:end)*1000, f.z(3:sk:end)*1000);
    quiver(X,Z,double(f.uc(3:sk:end,3:sk:end,k))',double(f.vc(3:sk:end,3:sk:end,k))',1.5,'k')
    xh = [];  if isfield(f.c,'xHole'), xh = f.c.xHole; end
    if ~isempty(xh)
        w = max(xh) + 0.01;  zb = f.c.zIn - f.c.d/2;
        rectangle('Position',[f.c.D-w, zb, w, f.c.d]*1000,'FaceColor',[.75 .75 .75],'EdgeColor','k')
        plot((f.c.D-xh)*1000, zb*1000*ones(size(xh)),'wv','MarkerSize',3,'MarkerFaceColor','w')
    end
    xlim([0 f.c.D]*1000);  ylim([0 f.c.H]*1000);  clim([15 60]);  colormap(turbo)
    title(sprintf('t* = %.2f (%.0f s)', f.ts(k), f.ts(k)*f.tr));  xlabel('x [mm]')
    if k==ks(1), ylabel('z [mm]'), else, yticklabels([]), end
end
cb = colorbar;  cb.Label.String = 'Temperature [°C]';  title(tl, {['2-D MATLAB model: ' name],' '})
drawnow;  exportgraphics(fig, file, 'Resolution',180)
end
