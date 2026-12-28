function run_times(Q, times)
%RUN_TIMES  2-D run at Fluent conditions, saved at exact times [s].
%   run_times(5)  ->  results/times_5.mat at 60, 150, 300, 600 and 1800 s
%   10 and 15 L/min stop at 600 s: one tank volume has left at 900 and 600 s
if nargin < 2, times = [60 150 300 600];  if Q <= 5, times(end+1) = 1800; end, end
tic;  o = solve_tank_2d(tank_case('Q',Q,'tSnap',times));
save(fullfile(fileparts(mfilename('fullpath')),'results',sprintf('times_%d.mat',Q)),'-struct','o');
fprintf('Q=%d  saved at %s s  end t=%.6f  resid=%.1e  %.0f s\n', Q, mat2str(o.ts*o.tr,6), o.t(end), o.energyResidual, toc);
end
