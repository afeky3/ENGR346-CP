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

## Running the code

Open `code/model_2d` in MATLAB (made with R2025b). The solved cases are saved in `code/model_2d/results`, so the figures can be made without solving again.

```matlab
run_steps_2_3    % tables and figures for steps 2 and 3
make_figures     % tables and figures for step 1, and validation
export_times     % fields and tables at the exact times
run_all_2d       % solve every case again (about 20 min)
```

To solve one new case:

```matlab
out = solve_tank_2d(tank_case('Q', 20));   % 20 L/min, open pipe
out.eta                                    % discharge efficiency
```

New figures are written to `code/model_2d/results`. The folder `0.12` at the top holds the final set. It is named after the inlet height, 0.12 m.

| File | Purpose |
|---|---|
| `tank_case.m` | All settings |
| `solve_tank_2d.m` | The solver |
| `run_case.m`, `run_times.m` | Run and save one case |
| `exp_i1o1.m` | Experimental data used for validation |
| `../simulate_stage.m`, `../tank_params.m` | Simple 1D model, drawn as dashed lines in two step 1 figures |

## Limits

- Experiments cover 5 to 15 L/min with an open pipe. Results at 30 and 45 L/min and with the diffuser are predictions.
- One parameter (`Cm = 0.5`, the inlet jet momentum) was fitted to the 15 L/min experiment.
- The diffuser is ideal: the flow is shared equally between the holes, and the pipe body is not modelled.
- The outlet height was estimated from an image of the CAD model.

## Source of the experimental data

J. Fernández-Seara, F. J. Uhía and J. Sieres, "Experimental analysis of a domestic electric hot water storage tank. Part II: Dynamic mode of operation," Applied Thermal Engineering 27(1), 137–144, 2007. The points were read from the figures by eye.

## Use of AI

Claude (Anthropic) was used to write and run the MATLAB code and to prepare the figures.
