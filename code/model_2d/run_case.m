function run_case(name, kind, varargin)
%RUN_CASE  Solve one case and save it in results/<name>.mat
%   kind 'fluent' : team conditions (60/15 C, uniform start, side outlet)
%   kind 'exp'    : Fernandez-Seara i1-o1 (measured start, top outlet, 65/15 C)
c = tank_case(varargin{:});
if strcmp(kind,'exp')
    e = exp_i1o1();
    c.outlet = 'top';  c.zIn = e.zIn;  c.Thot = 65+273.15;
    th0 = e.theta5(:,1);  if c.Q > 10, th0 = e.theta15(:,1); end
    z = ((1:c.ny)'-0.5)/c.ny;
    c.T0 = c.Tin + min(1,interp1(e.z,th0,z,'linear','extrap'))*(c.Thot-c.Tin);
end
tic;  o = solve_tank_2d(c);  o.wall = toc;
save(fullfile(fileparts(mfilename('fullpath')),'results',[name '.mat']),'-struct','o');
fprintf('%-14s eta=%.3f  resid=%.1e  div=%.1e  range=%.2f..%.2f C  steps=%d  %.0fs\n', ...
    name, o.eta, o.energyResidual, o.maxdiv, o.range-273.15, o.steps, o.wall);
if strcmp(kind,'exp') && c.Q ~= 10
    th = squeeze(mean(o.T(:,:,1:4:21),1)); th = (double(th)-c.Tin)/(c.Thot-c.Tin);
    m = interp1(o.z/c.H, th, e.z);  ref = e.theta5; to = e.out5;
    if c.Q>10, ref = e.theta15; to = e.out15; end
    tm = interp1(o.t/o.tr,(movmean(o.Tout,[200 200])-c.Tin)/(c.Thot-c.Tin), e.tout-1e-6);
    fprintf('   RMSE profiles t*=.2...1: %s | all %.3f | outlet %.3f\n', ...
        mat2str(round(sqrt(mean((m(:,2:6)-ref(:,2:6)).^2)),3)), rms(m(:,2:6)-ref(:,2:6),'all'), rms(tm-to));
end
end
