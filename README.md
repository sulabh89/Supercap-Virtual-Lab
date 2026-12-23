# Supercap Virtual Lab

**Version 1.4.3** includes the processed laboratory records from USN and Kelda Kraft as well as synthetic examples. The code targets base MATLAB R2021a or later. Reference scores were independently recalculated. See the Actions tab for native MATLAB test status.

## First run with real data

1. Download the repository ZIP and extract it to a new folder, or clone this repository.
2. Start MATLAB and open the extracted folder containing START_HERE.m.
3. Double-click **START_HERE.m** and click **Run**. Select **Change Folder** if prompted. Wait for both stages to finish.

The first stage reads experiment A and B, runs the laboratory comparison and checks its input traces. The second stage runs a separate synthetic benchmark. START_HERE stops if the two laboratory files are unavailable. Use DEMO_ONLY.m for a separate synthetic CSV demo.

### Evidence of a real replay

Look inside **generated/physical/** after running START_HERE.

- **REAL_DATA_USED.txt** is created after the laboratory comparisons, input arrays, scoring masks and recomputed errors agree. It records the source paths and raw identifiers from the metadata. The script does not rehash the original raw telemetry unless you explicitly run Export_Real_Data.
- **run_log.txt** contains the MATLAB version, progress and any errors during the laboratory stage.
- **experiment_A_3RC_traces.csv** and **experiment_B_3RC_traces.csv** show input current, voltage, grid power, model outputs and flags for each time bin. Filter on scored = 1 for test observations. The voltage column includes interpolated gap values where observed = 0.
- **comparison.csv** compares open loop, corrected replay, KF prior and persistence. Each row is a different model order.
- **results/** contains archived numerical targets. Files generated on your computer appear separately under **generated/**.

The package uses 0.2 s processed observations from the two 25 September 2026 recordings. Current direction was reconstructed from a controller flag. State of energy is model-derived. To rerun only the measured stage, enter `report = Run_Real_Experiments();`.

## Choose a task

Run one command at a time in the MATLAB Command Window.

| Command | What it does | Output under generated/ |
| --- | --- | --- |
| `START_HERE` | Real A/B, then synthetic | physical/ and synthetic/ |
| `DEMO_ONLY` | Quick CSV demo using a known 0-RC circuit | demo/ |
| `Run_Custom_Experiment` | Opens a file picker for your measurements | custom/ |
| `r = Run_Supercap_Lab('synthetic');` | Simulates slow power changes and fast pulses, fits 0–3 RC and runs KF trials | synthetic/ |
| `r = Run_Supercap_Lab;` | Paper examples with required laboratory inputs | synthetic/ and physical/ |
| `r = Run_Order_Study;` | Selects corrections separately for each order and removes each fitted branch in turn | order_study/ |
| `r = Run_Supercap_Lab('all');` | Runs extended regression tests and laboratory checks | baseline/, pulse/ and other test folders |

The full suite performs many nonlinear fits and may take time. Repeating a command replaces files in its output folder. Copy previous results elsewhere if needed.

## Analyse your own CSV

Use **data/custom_demo.csv** as the template. Keep the column names exactly as shown. These first three rows illustrate the format.

```csv
time_s,current_A,voltage_V
0,0,310
0.2,12.41987653089,309.61498382754
0.4,12.839012508451,309.46085565166
```

- Supply elapsed seconds, signed terminal current in amperes and terminal voltage in volts. Discharge is positive and charge is negative.
- Use synchronized, evenly spaced samples with increasing time, no missing entries and a varying training current. Use at least seven training samples and one later test sample. Useful identification usually requires much longer records with several current changes.
- The custom reader expects a prepared CSV. It does not infer current direction, resample irregular data or fill missing values.

For a repeatable run without a file picker, replace the file path and output folder in this example.

```matlab
file = fullfile('data','custom_demo.csv');
r = Run_Custom_Experiment(file,0.60,fullfile('generated','trial_01'));
disp(r.metrics)
disp(r.training_BIC_order)
```

The first 60% of time intervals calibrate the circuit and tune the KF. The remaining observations test the frozen fit. Change 0.60 to a fraction between 0 and 1. The custom workflow uses the three fixed time constants below. It does not apply the paper-specific nonlinear correction.

### Read the results

| File | Contents |
| --- | --- |
| metrics.csv | One row per order. Lower test RMSE means smaller voltage errors. The smallest training BIC determines the plotted model. |
| traces.csv | Current, voltage, test flag, persistence, open-loop and KF voltage plus model-derived state of energy for each order. |
| comparison.png | Current, predicted and measured voltage, and voltage error for the training-selected model. |
| fit.mat | Full report with coefficients and model-selection details. |

**Open loop** uses the initial voltage and the recorded current. **KF prior** also uses earlier measured voltages and present current. **Persistence** repeats the previous observed voltage. These scores answer different questions. A bound flag indicates that coefficient constraints were needed. Inspect the parameters before interpreting individual branches physically.

## Reproduce the laboratory comparison

The four processed CSVs and their matching JSON files are included under **data/**. The paper examples use experiment_A_200ms.csv and experiment_B_200ms.csv. Keep the 100 ms and 500 ms files for the additional checks.

```matlab
r = Run_Supercap_Lab;
assert(isfield(r,'physical'),'Laboratory files were not loaded.');
disp(r.physical.comparison)
s = Run_Order_Study;
disp(s.metrics)
disp(s.removal)
```

The paper workflow fits A and transfers the frozen model to B. The first measured voltage initializes B. The importer reconstructs current direction from a flag updated about once per second. A contains 1,624 calibration and 1,077 held-out observations. B has 6,071 scored observations. Model-derived state of energy lacks an independent experimental energy reference.

### Two correction protocols

The paper workflow reproduces the v1.3.0 manuscript. It chooses a correction family on 3-RC and applies it to all orders. The extra v1.4.0 study selects the correction and pole subset independently for each order. Keep these outputs separate when reporting results.

| Order | Paper correction on B, RMSE (V) | Independent selection on B, RMSE (V) |
| --- | ---: | ---: |
| 0-RC | 9.71 | 9.71 |
| 1-RC | 9.89 | 9.63 |
| 2-RC | 9.27 | 9.27 |
| 3-RC | 8.08 | 8.08 |

These are independent numerical reference calculations. For the additional study, the first 40% of A fits each candidate, the next 20% selects it and the first 60% refits the selection. The last 40% of A and all scored B samples are reserved for comparison. The study reads B after fitting all orders.

**order_study/tuning_candidates.csv** lists 46 candidates. Option codes 1–6 mean constant capacitance, bias only, initial polarization only, voltage-dependent capacitance, bias plus voltage-dependent capacitance, and all three corrections. Zero branches exclude the two options involving initial polarization. **study.mat** contains full-precision parameters. **branch_removal.csv** drops one branch at a time without refitting. Removing the weakest fitted branch changed B voltage by at most approximately 7.3 µV in the reference calculation. The 3-RC result alone cannot establish three identifiable physical branches.

## Reference circuit

The synthetic reference starts at 320 V with zero polarization. The following values are simulator assumptions. Time constants are computed from the unrounded products of branch resistance and capacitance.

| Element | Resistance (Ω) | Capacitance (F) | Time constant (s) |
| --- | ---: | ---: | ---: |
| Main capacitor | — | 17.6 | — |
| Series resistor | 0.031 | — | — |
| RC-1 | 0.0197 | 0.141 | 0.00278 |
| RC-2 | 0.905 | 266.6 | 241 |
| RC-3 | 0.000578 | 99,996 | 57.8 |

For a user-defined power command, run the following from the project root. Positive power requests discharge. The simulator limits infeasible commands and records unmet power.

```matlab
addpath('src')
dt = 0.2;
t = (0:dt:60)';
P = 5000*(t>=10 & t<20) - 5000*(t>=35 & t<45);
p = [17.6 .031 .0197 .0197*.141 .905 .905*266.6 .000578 .000578*99996];
s = power_to_current_profile_3RC(P,dt,p,320);
figure
subplot(2,1,1), stairs(t,s.power/1000), ylabel('Power (kW)')
subplot(2,1,2), stairs(t,s.i), ylabel('Current (A)'), xlabel('Time (s)')
```

## Code map

| Location | Purpose |
| --- | --- |
| src/Experiment_Main.m | Synthetic power profiles and identification |
| src/ground_truth_3RC_voltage.m | Exact piecewise-constant current propagation |
| src/identify_RC_models_from_3RC_data.m | Bounded RLS, pole subsets and information criteria |
| src/kalman_filter_RC.m | Prior and posterior state estimation |
| src/Paper_Validation.m and src/Drift_Validation.m | Paper replay and correction comparisons |
| src/fit_correction.m | Shared bounded nonlinear fit |
| src/matlab_helpers/ | Numerical utilities and regression tests |
| Export_Real_Data.m | Optional import of the exact original logger exports with SHA-256 checks using MATLAB's JVM |
| [Data guide](data/README.md) | Schemas, scoring masks and source fingerprints |
| [Methods](docs/technical_validation.md) | Extended manuscript protocols and interpretation |
| [Reference tables](results/) | Archived numerical comparison targets |

## Troubleshooting and verification

- **Undefined function** — set Current Folder to the extracted project root. Do not run functions inside src/ individually without their arguments.
- **Missing laboratory records** — restore the four CSV/JSON pairs from this repository into data/. Avoid nesting data/data/.
- **Nonuniform time grid** — check duplicates, timestamp units and synchronization before resampling. Keep a copy of the original measurements.
- **Assertion failed** — record the first MATLAB error, release, operating system and exact command. Check file versions and input masks before changing any tolerances.

To verify a release, run `Run_Supercap_Lab('all')` from a clean checkout. GitHub Actions checks the laboratory files, runs the demo and tests both the synthetic and laboratory workflows. For support, open an issue with a minimal example and the MATLAB error message.

## License and citation

The [MIT license](LICENSE.txt) covers the source code. USN and Kelda Kraft authorized publication of the processed measurements. No separate open data license is specified. See [CITATION.cff](CITATION.cff) for software citation metadata.

## Scope relative to existing modelling tools

| Workflow | Scope | Intended use |
|---|---|---|
| Simscape (MathWorks) | General component/network simulation and equivalent-circuit implementations | Model integration and system-level simulation |
| PyBOP | Battery model inference, optimization and model synthesis | Battery parameterization and design |
| This simulator | Base-MATLAB, supercapacitor-specific feasible DC-power excitation, exact current replay, fixed-pole RLS with order selection, KF state estimation and condition diagnostics | Controlled estimator benchmarks, reproducible parameter sensitivity, and calibration/held-out comparison |

This is a functional scope comparison, not a runtime or accuracy benchmark against another product. The contribution is the integrated, inspectable workflow, not invention of RLS or a claim that other software cannot reproduce these tasks.

## Reference results

These tables contain numerical reference values. Results from a local MATLAB run go into generated/. The archived tables are not evidence that MATLAB CI passed.

- synthetic_metrics.csv and synthetic_rls_parameters.csv cover the two-rate known-truth study.
- kf_* and synthetic_stress_metrics.csv cover noise trials, covariance choices and scenario tests.
- verified_fixed_pole_metrics.csv and independent_numeric_check.json document the independent recalculation of the baseline.
- drift_order_targets.csv and drift_results.json use the manuscript correction chosen on 3-RC and shared across orders.
- per_order_reference.csv uses the additional v1.4.0 protocol that selects separately for each order. Near ties can change the selected correction if optimization tolerances change. Compare the held-out error as well as the option number.
- cross_record_* describes the separate pole search. experimental_* describes single-record evaluations. pulse_* covers synthetic pulse tests.
- The experimental results here are summaries. The corresponding processed inputs are included under data/.
