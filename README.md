# Thermal stratification in a 150 L hot-water tank

ENGR 346 Heat Transfer course project, Zewail City, Fall 2026.

A 2D MATLAB model of a hot-water tank during discharge. Cold water (15 °C) enters near the bottom of a tank that starts at 60 °C, and hot water leaves near the top. The model shows how flow rate and inlet design change the stratification.

## Results

| Flow (L/min) | Efficiency, open pipe | Efficiency, diffuser |
|---|---|---|
| 5 | 0.893 | 0.889 |
| 10 | 0.872 | 0.886 |
| 15 | 0.843 | 0.886 |
| 30 | 0.770 | 0.888 |
| 45 | 0.720 | 0.890 |

Efficiency is the energy delivered during one tank volume divided by the energy stored at the start, both above 15 °C. A fully mixed tank gives 0.632.

| Step | What was run | Folder |
|---|---|---|
| 1 | Open inlet pipe at 5, 10 and 15 L/min | [0.12/step1_flow_5_10_15](0.12/step1_flow_5_10_15) |
| 2 | Open inlet pipe up to 45 L/min | [0.12/step2_flow_up_to_45](0.12/step2_flow_up_to_45) |
| 3 | Diffuser with 20 downward holes of 15 mm, 5 to 45 L/min | [0.12/step3_diffuser_20x15mm](0.12/step3_diffuser_20x15mm) |

![Open pipe and diffuser](0.12/step3_diffuser_20x15mm/open_pipe_vs_diffuser.png)

Step 1 also holds the comparison with experiments (`validation_2d.png`) and the fields at exact times of 60, 150, 300, 600 and 1800 s (`exact_times/`).

## Model

- Vertical plane through both ports, 64 × 120 staggered grid (7,680 cells)
- Navier–Stokes and energy equations, with buoyancy from the real density of water
- Projection method, Adams–Bashforth in time, van Leer limiter for temperature
- Smagorinsky–Lilly eddy viscosity, reduced by stable stratification
- Tank height 870 mm, diameter 469 mm, ports 27.3 mm, inlet axis at 120 mm, outlet axis at 780 mm, adiabatic walls

## Map of the repository

```text
ENGR346-CP/
├── README.md
├── 0.12/                              final results (inlet axis at 0.12 m)
│   ├── step1_flow_5_10_15/            open pipe, 5, 10 and 15 L/min
│   │   └── exact_times/               the same flows at 60, 150, 300, 600 and 1800 s
│   ├── step2_flow_up_to_45/           open pipe, 30 and 45 L/min added
│   └── step3_diffuser_20x15mm/        diffuser, 5 to 45 L/min
└── code/
    ├── tank_params.m                  1D model: settings
    ├── simulate_stage.m               1D model: solver
    └── model_2d/
        ├── tank_case.m                2D model: settings
        ├── solve_tank_2d.m            2D model: solver
        ├── exp_i1o1.m                 experimental data
        ├── run_case.m                 solve and save one case
        ├── run_times.m                solve and save one flow at exact times
        ├── run_all_2d.m               solve everything again
        ├── make_figures.m             step 1 figures and validation
        ├── export_times.m             step 1 exact_times figures and tables
        ├── run_steps_2_3.m            step 2 and step 3 figures and tables
        └── results/                   solved cases (.mat)
```

## Which code made which result

```text
tank_case.m (settings) ──► solve_tank_2d.m (solver)
                                 │
        ┌────────────────────────┴───────────────┐
        ▼                                        ▼
   run_case.m  ◄── exp_i1o1.m (experiment)   run_times.m
        │                                        │
        ▼                                        ▼
   f*, e*, dif_*  (.mat)                     times_*  (.mat)
        │                                        │
        ├──► make_figures.m   ──► step1          └──► export_times.m ──► step1/exact_times
        └──► run_steps_2_3.m  ──► step2, step3
```

| Results in `0.12` | Script | Solved cases it reads |
|---|---|---|
| `step1_flow_5_10_15/` | [make_figures.m](code/model_2d/make_figures.m) | `f5`, `f10`, `f15`, `e5_cm0.5`, `e10_cm0.5`, `e15_cm0.5` and the check cases |
| `step1_flow_5_10_15/exact_times/` | [export_times.m](code/model_2d/export_times.m) | `times_5`, `times_10`, `times_15` |
| `step2_flow_up_to_45/` | [run_steps_2_3.m](code/model_2d/run_steps_2_3.m) | `f5`, `f10`, `f15`, `f30`, `f45` |
| `step3_diffuser_20x15mm/` | [run_steps_2_3.m](code/model_2d/run_steps_2_3.m) | the five cases above and `dif_5` to `dif_45` |

The scripts write new output inside `code/model_2d/results`. The final set was copied from there to `0.12`.

## Code files

### 2D model (`code/model_2d`)

| File | What it does |
|---|---|
| [tank_case.m](code/model_2d/tank_case.m) | Holds every setting: flow, tank size, port size and heights, temperatures, grid, time-step limit, diffuser holes. Any setting can be changed by name, for example `tank_case('Q',10)`. |
| [solve_tank_2d.m](code/model_2d/solve_tank_2d.m) | Solves the flow and temperature for one case and returns the fields, outlet temperature, efficiency and energy balance error. |
| [run_case.m](code/model_2d/run_case.m) | Solves one case and saves it. `'fluent'` uses the project tank. `'exp'` uses the conditions of the experiment (measured starting profile, outlet at the top, 65 °C) and prints the error against the measurements. |
| [run_times.m](code/model_2d/run_times.m) | Solves one flow rate and saves the fields at exact times in seconds. |
| [exp_i1o1.m](code/model_2d/exp_i1o1.m) | Measured temperature profiles, outlet temperatures and efficiencies from the paper listed below. |
| [make_figures.m](code/model_2d/make_figures.m) | Step 1 figures, the validation figure, and the grid, time-step and sensitivity tables. Also runs the 1D model for comparison. |
| [export_times.m](code/model_2d/export_times.m) | Fields, vertical profiles and tables at 60, 150, 300, 600 and 1800 s, for comparison with Ansys Fluent. |
| [run_steps_2_3.m](code/model_2d/run_steps_2_3.m) | Figures and tables for steps 2 and 3. Solves a case only if its `.mat` file is missing. |
| [run_all_2d.m](code/model_2d/run_all_2d.m) | Solves the step 1, validation, check and exact-time cases again, then makes all the figures. |

### 1D model (`code`)

| File | What it does |
|---|---|
| [tank_params.m](code/tank_params.m) | Tank size, water properties and temperatures. `make_figures.m` replaces the temperatures and sets the heat loss to zero to match the 2D cases. |
| [simulate_stage.m](code/simulate_stage.m) | Divides the tank into horizontal layers. Each step moves the water up by one layer, mixes the layers near the inlet, adds conduction and wall loss, then mixes any layer that is colder than the one below it. It is drawn as dashed lines in two step 1 figures. |

### Inside the solver

| Part of `solve_tank_2d.m` | Lines |
|---|---|
| Grid and ports | [23–41](code/model_2d/solve_tank_2d.m#L23-L41) |
| Inlet jet momentum | [43–46](code/model_2d/solve_tank_2d.m#L43-L46) |
| Diffuser | [48–60](code/model_2d/solve_tank_2d.m#L48-L60) |
| Water density and viscosity | [66–72](code/model_2d/solve_tank_2d.m#L66-L72) |
| Time step | [93–98](code/model_2d/solve_tank_2d.m#L93-L98) |
| Eddy viscosity | [100–111](code/model_2d/solve_tank_2d.m#L100-L111) |
| Momentum and buoyancy | [113–121](code/model_2d/solve_tank_2d.m#L113-L121) |
| Temperature | [123–130](code/model_2d/solve_tank_2d.m#L123-L130), [168–193](code/model_2d/solve_tank_2d.m#L168-L193) |
| Pressure projection | [132–140](code/model_2d/solve_tank_2d.m#L132-L140) |
| Energy balance check and efficiency | [161–164](code/model_2d/solve_tank_2d.m#L161-L164) |

## Solved cases (`code/model_2d/results`)

The number after the first letters is the flow rate in L/min. The grid is 64 × 120 unless stated.

| Files | Case |
|---|---|
| `f5`, `f10`, `f15`, `f30`, `f45` | Main cases, open pipe |
| `dif_5`, `dif_10`, `dif_15`, `dif_30`, `dif_45` | Main cases, diffuser |
| `times_5`, `times_10`, `times_15` | Open pipe, saved at exact times |
| `e15_cm0`, `e15_cm0.25`, `e15_cm0.4`, `e15_cm0.5`, `e15_cm0.65`, `e15_cm1` | Fitting of `Cm` to the 15 L/min experiment, 48 × 90 |
| `e5_cm0.5`, `e10_cm0.5` | Test of the fitted `Cm` against the 5 and 10 L/min experiments, 48 × 90 |
| `f5_48`, `f10_48`, `f15_48` | Coarse grid, 48 × 90 |
| `f15_96` | Fine grid, 96 × 180 |
| `f15_cfl` | Half the time-step limit, 48 × 90 |
| `f15_z90`, `f15_z150` | Inlet axis at 90 and 150 mm, 48 × 90 |
| `f5_loss` | Side wall with heat loss, 5 W/m²K, 48 × 90 |
| `f15_d2` | Port diameter doubled to 54.6 mm |

Main variables in each file: `T` (temperature in K; x, z, time), `uc` and `vc` (horizontal and vertical velocity, m/s), `x` and `z` (m), `ts` (saved times in tank volumes), `t` (s), `Tout` (outlet temperature, K), `eta` (efficiency), `tr` (time to discharge one tank volume, s), `energyResidual` (energy balance error) and `c` (settings).

## Result files (`0.12`)

### Step 1: `step1_flow_5_10_15`

| File | Content |
|---|---|
| `fields_5.png`, `fields_10.png`, `fields_15.png` | Temperature and velocity at six times |
| `outlet_temperature.png` | Outlet temperature during discharge, 2D and 1D |
| `thermocline_2d_1d.png` | Vertical temperature profiles, 2D and 1D |
| `validation_2d.png` | 2D model against the experiment |
| `results_2d.txt` | Efficiencies, grid and time-step checks, sensitivity and validation numbers |
| `exact_times/fields_exact_5Lmin.png`, `fields_exact_10Lmin.png`, `fields_exact_15Lmin.png` | Temperature and velocity at the exact times |
| `exact_times/profiles_exact_5Lmin.png`, `profiles_exact_10Lmin.png`, `profiles_exact_15Lmin.png` | Temperature against height, on the centerline and averaged over the width |
| `exact_times/profiles_exact_times.csv` | The same profiles as numbers |
| `exact_times/summary_exact_times.csv` | Mean, minimum, maximum and outlet temperature, hot water left and energy delivered |
| `exact_times/field_5Lmin_60s.csv`, `field_5Lmin_150s.csv`, `field_5Lmin_300s.csv`, `field_5Lmin_600s.csv`, `field_5Lmin_1800s.csv` | Temperature and velocity in all 7,680 cells at 5 L/min |

The 1800 s results are for 5 L/min only. At 10 and 15 L/min one tank volume has left after 900 s and 600 s.

### Step 2: `step2_flow_up_to_45`

| File | Content |
|---|---|
| `fields_30.png`, `fields_45.png` | Temperature and velocity at 30 and 45 L/min |
| `efficiency_and_outlet.png` | Efficiency against flow rate, and outlet temperature for the five flows |
| `summary_step2.csv` | Inlet speed, efficiency and the time when the outlet falls below 55.5 °C |

### Step 3: `step3_diffuser_20x15mm`

| File | Content |
|---|---|
| `fields_diffuser_5.png`, `fields_diffuser_10.png`, `fields_diffuser_15.png`, `fields_diffuser_30.png`, `fields_diffuser_45.png` | Temperature and velocity with the diffuser |
| `open_pipe_vs_diffuser.png` | Efficiency and outlet temperature, open pipe and diffuser |
| `summary_step3.csv` | The step 2 table with the diffuser cases added |

## Running the code

Open `code/model_2d` in MATLAB (made with R2025b). The solved cases are included, so the figures can be made without solving again.

```matlab
make_figures     % step 1 and validation
export_times     % step 1, exact times
run_steps_2_3    % steps 2 and 3
run_all_2d       % solve again (about 20 min)
```

`run_all_2d` does not solve `f30`, `f45` and the `dif_*` cases again while their files exist. Delete those files first to solve them too.

To solve one new case:

```matlab
out = solve_tank_2d(tank_case('Q', 20));   % 20 L/min, open pipe
out.eta                                    % discharge efficiency
```

## Limits

- Experiments cover 5 to 15 L/min with an open pipe. Results at 30 and 45 L/min and with the diffuser are predictions.
- One parameter (`Cm = 0.5`, the inlet jet momentum) was fitted to the 15 L/min experiment.
- The diffuser is ideal: the flow is shared equally between the holes, and the pipe body is not modelled.
- The outlet height was estimated from an image of the CAD model.

## Source of the experimental data

J. Fernández-Seara, F. J. Uhía and J. Sieres, "Experimental analysis of a domestic electric hot water storage tank. Part II: Dynamic mode of operation," Applied Thermal Engineering 27(1), 137–144, 2007. The points were read from the figures by eye.

## Use of AI

Claude (Anthropic) was used to write and run the MATLAB code and to prepare the figures.
