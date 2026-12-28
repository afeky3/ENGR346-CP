%% RUN_ALL_2D  Recompute every saved 2-D case, then tables and figures (about 20 min)
%% Calibration of Cm (15 L/min) and hold-out tests (5, 10 L/min)
run_case('e15_cm0','exp','Q',15,'Cm',0,'nx',48,'ny',90)
run_case('e15_cm0.25','exp','Q',15,'Cm',0.25,'nx',48,'ny',90)
run_case('e15_cm0.4','exp','Q',15,'Cm',0.4,'nx',48,'ny',90)
run_case('e15_cm0.5','exp','Q',15,'Cm',0.5,'nx',48,'ny',90)
run_case('e15_cm0.65','exp','Q',15,'Cm',0.65,'nx',48,'ny',90)
run_case('e15_cm1','exp','Q',15,'Cm',1,'nx',48,'ny',90)
run_case('e5_cm0.5','exp','Q',5,'Cm',0.5,'nx',48,'ny',90)
run_case('e10_cm0.5','exp','Q',10,'Cm',0.5,'nx',48,'ny',90)

%% Fluent conditions, grid / time-step checks, sensitivity
run_case('f15_96','fluent','Q',15,'nx',96,'ny',180)
run_case('f5','fluent','Q',5)
run_case('f10','fluent','Q',10)
run_case('f15','fluent','Q',15)
run_case('f15_48','fluent','Q',15,'nx',48,'ny',90)
run_case('f15_cfl','fluent','Q',15,'nx',48,'ny',90,'cfl',0.2)
run_case('f15_z90','fluent','Q',15,'nx',48,'ny',90,'zIn',0.09)
run_case('f15_z150','fluent','Q',15,'nx',48,'ny',90,'zIn',0.15)
run_case('f5_loss','fluent','Q',5,'nx',48,'ny',90,'Uwall',5)
run_case('f5_48','fluent','Q',5,'nx',48,'ny',90)
run_case('f10_48','fluent','Q',10,'nx',48,'ny',90)
run_case('f15_d2','fluent','Q',15,'d',0.0546)

make_figures

%% Exact output times: 60, 150, 300, 600 s (and 1800 s at 5 L/min)
run_steps_2_3
run_times(5);  run_times(10);  run_times(15)
export_times
