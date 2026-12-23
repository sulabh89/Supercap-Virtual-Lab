# Technical validation notes — Supercap Virtual Lab v1.3.0

This file accompanies the shorter SoftwareX Original Software Publication manuscript. It preserves the detailed methods and numerical results from the authors' supplied extended draft, including synthetic stress tests, pulse/relaxation identification, pole and covariance selection, same-record tests, experimental A→B transfer, nonlinear drift corrections and terminal-energy comparisons. The retained section, table, equation and figure numbers refer to the extended validation notes, not the shortened paper. Numerical values retain additional precision where useful for replication. These are existing reported results, not newly run MATLAB benchmarks.

## Scope, assumptions and provenance

The nominal three-branch parameter set is **chosen as a simulator assumption**. It is not a manufacturer's datasheet, an independent laboratory identification, or a physical module rating. The third branch's unusually large effective polarization capacitance is paired with a very small resistance; their product is its assumed relaxation time, not the main stored-energy capacitance. The model order supported by one data set does not necessarily apply to another. The fitted correction coefficients are effective parameters, not proof of a particular sensor error or a new physical circuit.

The raw laboratory records A and B are distinct recordings from the same system and day. A has the SHA-256 prefix `2733248efb8a` and B `ecf34a8421b4`; the release's data manifest should be used to verify the complete hashes and authorized source files. The current magnitude and 1 s controller direction flag are not an independently measured signed-current reference. The repository includes processed A/B CSVs under data/, with observation masks, raw-file fingerprints and rate-specific A files for sensitivity tests. The original large raw CSVs are not bundled; the processed records are published with permission from USN and Kelda Kraft. The author must provide the module ratings and topology, converter, sensor calibration/accuracy, acquisition hardware/software and synchronization details before submission.

From the extracted release root:

```matlab
Run_Supercap_Lab('all');
```

The entry point runs the MATLAB release candidate. It uses base MATLAB, without additional toolboxes. Native MATLAB execution and a public immutable release tag still need author verification. The independent numerical check re-fitted the baseline and selected nonlinear correction from the reattached original data; native MATLAB execution remains pending. The MATLAB repository should retain all numerical tests and scripts, including `Independent_Bidirectional_Validation.m`, `Drift_Validation.m`, `Pulse_Relaxation_Validation.m` and the energy reference / sweep audit helpers.

## Extended numerical methods and validation results



### 2.3 Quadratic power-to-current mapping

Positive current means discharge. Let V₀ = Vc − ΣVp,j. From Vt = V₀ − RsI and P = VtI, current follows the quadratic below.

R<sub>s</sub> I<sup>2</sup> - V<sub>0</sub> I + P = 0  (1)

I = [V<sub>0</sub> - √(V<sub>0</sub><sup>2</sup> - 4R<sub>s</sub>P)] / (2R<sub>s</sub>)  (2)

Positive power means discharge; negative power means charge. Use the low-current solution in Eq. (7) and the limits in Section 2.6. Grid power is not assumed equal to DC-terminal power.

### 2.4 3-RC reference model

The circuit has a main capacitor C, a series resistance Rs and m parallel-RC polarization branches connected in series. Its state contains Vc and the branch voltages Vp,j. The equations are:

dV<sub>c</sub> / dt = -I / C  (3)

dV<sub>p,j</sub> / dt = -V<sub>p,j</sub> / τ<sub>j</sub> + (R<sub>p,j</sub> / τ<sub>j</sub>) I,  j = 1, ..., m  (4)

V<sub>t</sub> = V<sub>c</sub> - Σ<sup>m</sup><sub>j</sub><sub>=1</sub> V<sub>p,j</sub> - R<sub>s</sub> I  (5)

Each branch has τj = Rp,jCp,j. Current is held constant within one time step. Main-capacitor energy is CVc²/2 for constant C; branch energy, leakage and temperature are not included.

### 2.5 Parameter estimation and model selection

For each order m = 0, 1, 2 and 3, parameter estimation minimizes the original sum of squared terminal-voltage prediction errors, retaining the objective in Eq. (6).

J(θ) = Σ<sup>N</sup><sub>k=1</sub> [V<sub>t,meas</sub>(k) - V<sub>t,model</sub>(k; θ)]<sup>2</sup>  (6)

Baseline RLS [18] estimates 1/C, Rs and Rp,j for the three given poles. Branch capacitance is τj/Rp,j. Each pole subset is tested. The synthetic prior is C = 20 F, Rs = 0.05 Ω and Rp,j = 0.05 Ω. Physical fitting starts from Table 3. Each synthetic record has its own initial state.

BIC = N ln(max(SSE/N, 10⁻²⁴ V²)) + k ln(N), where N is the number of calibration samples and k = 2 + m. AIC uses 2k instead of k ln(N). These scores compare fixed-pole candidates; correlated residuals limit their physical meaning.

### 2.6 Exact discrete propagation, virtual limits and state of energy

For numerical stability, Eq. (2) is calculated as follows:

I<sub>req</sub> = 2P / (V<sub>0</sub> + (V<sub>0</sub><sup>2</sup> − 4R<sub>s</sub>P)<sup>1/2</sup>)  (7)

If the discriminant is negative, use the maximum-power current V0/(2Rs). The virtual current and main-capacitor voltage limits define:

I<sub>lo</sub> = max(−I<sub>max</sub>, C(V<sub>c</sub> − V<sub>max</sub>)/Δt)  (8)

I<sub>hi</sub> = min(I<sub>max</sub>, C(V<sub>c</sub> − V<sub>min</sub>)/Δt, V<sub>0</sub>/(2R<sub>s</sub>))  (9)

The requested current is clipped to this interval. The code reports delivered and unmet power. The states are then updated exactly:

V<sub>c,k+1</sub> = V<sub>c,k</sub> − Δt I<sub>k</sub>/C  (10)

V<sub>p,j,k+1</sub> = a<sub>j</sub> V<sub>p,j,k</sub> + R<sub>p,j</sub>(1 − a<sub>j</sub>) I<sub>k</sub>,    a<sub>j</sub> = exp(−Δt/τ<sub>j</sub>)  (11)

For constant C, the state of energy (SoE) uses 20–390 V as the virtual main-capacitor voltage range:

SoE = 100 (V<sub>c</sub><sup>2</sup> − V<sub>min</sub><sup>2</sup>) / (V<sub>max</sub><sup>2</sup> − V<sub>min</sub><sup>2</sup>)  (12)

These virtual limits are not certified hardware limits.

### 2.7 Recursive least-squares implementation

The first measured Vt gives Vc(0) = Vt(0) + RsI(0), with zero initial polarization. The cumulative charge Q and filtered current zj start at zero. The regression is:

Q<sub>k+1</sub> = Q<sub>k</sub> + Δt I<sub>k</sub>,    z<sub>j,k+1</sub> = a<sub>j</sub>z<sub>j,k</sub> + (1 − a<sub>j</sub>)I<sub>k</sub>  (13)

y<sub>k</sub> = V<sub>t,meas</sub>(0) − V<sub>t,meas</sub>(k) = φ<sub>k</sub><sup>T</sup>θ  (14)

The columns of φk are Qk, I(k) − I(0) and the filtered currents. θ contains 1/C, Rs and Rp,j. Scale xk = 0.05φk and θ = 0.05β:

K<sub>k</sub> = P<sub>k−1</sub>x<sub>k</sub>/(λ + x<sub>k</sub><sup>T</sup>P<sub>k−1</sub>x<sub>k</sub>)  (15)

β<sub>k</sub> = β<sub>k−1</sub> + K<sub>k</sub>(y<sub>k</sub> − x<sub>k</sub><sup>T</sup>β<sub>k−1</sub>)  (16)

P<sub>k</sub> = (P<sub>k−1</sub> − K<sub>k</sub>x<sub>k</sub><sup>T</sup>P<sub>k−1</sub>)/λ  (17)

Use λ = 1 and P0 = 10⁶I. The information-form update checks the RLS result. Project the final estimate onto positive bounds: C = 3–100 F, Rs = 10⁻⁵–0.5 Ω, Rp,j = 10⁻⁶–1 Ω. Fixed coefficients are used for validation.

### 2.8 Kalman-filter state estimation

With fixed RLS coefficients, use linear KF [19] with x = [Vc, Vp,1, …, Vp,m]ᵀ, A = diag(1,a₁,…,aₘ), B = [−Δt/C,Rp,1(1−a₁),…,Rp,m(1−aₘ)]ᵀ and H = [1,−1,…,−1]. Superscripts −/+ denote prior/posterior. P is the KF covariance:

x<sub>k</sub><sup>−</sup> = A x<sub>k−1</sub><sup>+</sup> + B I<sub>k−1</sub>,    P<sub>k</sub><sup>−</sup> = A P<sub>k−1</sub><sup>+</sup> A<sup>T</sup> + Q<sub>KF</sub>  (18)

V̂<sub>t,k</sub><sup>−</sup> = H x<sub>k</sub><sup>−</sup> − R<sub>s</sub> I<sub>k</sub>,    e<sub>k</sub> = V<sub>t,meas,k</sub> − V̂<sub>t,k</sub><sup>−</sup>  (19)

L<sub>k</sub> = P<sub>k</sub><sup>−</sup> H<sup>T</sup> / (H P<sub>k</sub><sup>−</sup> H<sup>T</sup> + R<sub>KF</sub>)  (20)

x<sub>k</sub><sup>+</sup> = x<sub>k</sub><sup>−</sup> + L<sub>k</sub> e<sub>k</sub>  (21)

P<sub>k</sub><sup>+</sup> = (J − L<sub>k</sub>H) P<sub>k</sub><sup>−</sup> (J − L<sub>k</sub>H)<sup>T</sup> + L<sub>k</sub>R<sub>KF</sub>L<sub>k</sub><sup>T</sup>  (22)

J is the identity matrix. The Joseph update keeps covariance symmetric. Set P0 = diag[1,(σpRp,j)²], QKF = Δt q e₁e₁ᵀ + σI²BBᵀ and RKF = σV². Synthetic σI, σp are 0.05 and 0.1 A; physical values are 1 and 5 A. Synthetic σV is 0.1 or 0.5 V; physical σV is 1 V. Select q from {0,10⁻⁴,10⁻³,0.01,0.1,1,10,100} V²/s by calibration prior RMSE. These are design values, not measured sensor variances. Skip measurement updates when data are missing.

Open-loop prediction uses only the first measured voltage. KF prior prediction uses previous valid voltage readings and the current bin; the posterior also uses the current voltage reading. Offline current interpolation is not a demonstrated real-time method.

### 2.9 Nested pole selection and covariance tuning

The pole search uses the ordered dictionary {0.0027777,0.2,0.6,2,6,20,57.797688,60,200,241.273} s. All 176 subsets of orders 0–3 are tested. Fit on the first 40% of A, select poles on the next 20% by open-loop RMSE, then refit on 60%. The last 40% and experiment B are not used for fitting. Branch resistance priors are log-linearly interpolated from Table 3.

The inner fit minimizes ||Xθ−y||² + ε||θ−θ₀||², where ε = 1/(10⁶×0.05²). Ties within 10⁻⁹ V retain the first candidate. This search tests effective poles; it does not prove physical branch values.

The KF covariance search uses the inner-fit model and the next 20% of A. With innovation variance Sₖ, minimize mean[log(Sₖ)+eₖ²/Sₖ]/2. Test the eight q values above, σV = {0.05,0.1,0.25,0.5,1} V and σI = {0.05,0.25,1,2} A (160 cases per order). Keep σp = 5 A. Freeze the selected covariance and refitted RLS parameters for both test records.

## 3. Illustrative examples

### 3.1 Synthetic test configuration

**Table 3. Nominal simulator parameters and excitation conditions.**

| Parameter | Value |
| --- | --- |
| Cmain (F) | 17.6 |
| Rs (Ω) | 0.031 |
| RC-1: R (Ω); C (F); τ (s) | 0.0197; 0.141; 0.0027777 |
| RC-2: R (Ω); C (F); τ (s) | 0.905; 266.6; 241.273 |
| RC-3: R (Ω); C (F); τ (s) | 0.000578; 99996; 57.797688 |
| Initial capacitor voltage / polarization | 320 V / zero |
| Virtual Vc limits; Imax | 20–390 V; 120 A |
| Slow synthetic record | 1,835 s; Δt = 0.2 s; ±20 kW |
| Fast synthetic record | 0.240 s; Δt = 0.0005 s; ±18 kW |

The 0.2 s slow sampling interval is approximately 72 times the fastest nominal pole. The 0.5 ms synthetic pulse better resolves it. Independent test excitations use changed amplitudes and signs. Seven stress cases include matched, 0.1/0.5 V noise, C/R variation, pole mismatch, combined mismatch and noise, and slow-only fitting. Each uses its own training record. Noise vectors are fixed; repeated independent KF trials are reported separately.

### 3.2 Candidate model structures

**Table 4. Candidate models and number of RLS-estimated coefficients.**

| Model | Estimated coefficients | Count |
| --- | --- | --- |
| 0-RC | 1/C, Rs | 2 |
| 1-RC | 1/C, Rs, one Rp | 3 |
| 2-RC | 1/C, Rs, two Rp | 4 |
| 3-RC | 1/C, Rs, three Rp | 5 |

All baseline synthetic models use the same nominal pole dictionary. Physical records are fitted separately. The new free-pole benchmark uses known but deliberately changed reference poles (Section 4.8).


*Figure 2. Two-rate synthetic benchmark: (a) DC power command and delivered power, (b) generated current, (c) slow terminal-voltage comparison after RLS fitting, (d) fast-pulse voltage comparison, (e) reference and RLS-identified 3-RC SoE.*

### 3.3 Synthetic prediction and parameter recovery

**Table 5. Joint RLS calibration and independent clean synthetic test results.**

| Order | Joint RMSE | Slow test RMSE | Fast test RMSE | BIC |
| --- | --- | --- | --- | --- |
| 0-RC | 5.963e-01 | 8.607e-01 | 2.636e-01 | -9963.9 |
| 1-RC | 5.607e-02 | 2.448e-02 | 1.714e-01 | -55608.7 |
| 2-RC | 6.354e-04 | 7.947e-04 | 5.096e-04 | -142108.4 |
| 3-RC | 1.025e-07 | 1.626e-07 | 5.193e-08 | -310710.6 |

BIC selects 3-RC in the matched, clean test. Table 6 shows near-exact recovery with known poles. Slow-reference SoE ranges from 49.00 to 67.24%; calibration SoE RMSE is 3.12 × 10⁻⁸ percentage points (pp). This checks numerical consistency.

**Table 6. Nominal and RLS 3-RC parameters; triplets give R (Ω), inferred C (F), fixed τ (s).**

| Quantity | Supplied / computed | RLS identified |
| --- | --- | --- |
| Cmain (F) | 17.6 | 17.5999999 |
| Rs (Ω) | 0.031 | 0.0309999998 |
| RC-1 | 0.0197; 0.141; 0.0027777 | 0.019699998; 0.141; 0.0027777 |
| RC-2 | 0.905; 266.6; 241.273 | 0.90499971; 266.6001; 241.273 |
| RC-3 | 0.000578; 99996; 57.797688 | 0.00057807909; 99982.32; 57.797688 |

### 3.4 Synthetic robustness

The seven 3-RC stress-case balanced RMSE values are 1.21×10⁻⁷, 0.00358, 0.01792, 9.84×10⁻⁸, 0.06616, 0.05540 and 1.52×10⁻⁷ V (Fig. 5a). BIC selects 3-RC for clean, C/R variation and slow-only cases, and 2-RC otherwise. Slow sampling cannot identify the fast pole. Synthetic main-energy RMSE rises from 9.22×10⁻⁷ Wh in the matched case to 0.70 Wh under combined stress.

## 4. Extended physical validation and sensitivity studies

### 4.1 Physical supercapacitor and bidirectional experimental datasets

*Figure 3 shows the grid-connected laboratory system. Two separate bidirectional records are used. A includes low voltage and high current; B has higher voltage and lower current. Sections 4.2–4.6 use A; Section 4.7 tests transfer to B. Hardware-specific ratings and sensor specifications are pending author confirmation.*


*Figure 3. Laboratory setup of the physical supercapacitor energy-storage system connected to the electrical grid.*

**Table 7. Experiment A: record and evaluation conditions.**

| Quantity | Experimental value |
| --- | --- |
| Raw telemetry rows | 638,525 |
| Raw duration (s) | 545.58 |
| Evaluated duration (s) | 544.4 |
| Scored voltage pairs | 2701 |
| Calibration / validation scored pairs | 1624 / 1077 |
| Calibration cutoff (s) | 326.6 |
| Missing current / voltage bins | 5 / 16 |
| Direction/reference agreement | 97.60% |
| Binned grid power (kW) | −21.77 to 19.97 |
| Reconstructed current (A) | −194.10 to 192.88 |
| Measured terminal voltage (V) | 2.84 to 349.57 |

### 4.2 Chronological RLS calibration and held-out measured-current replay

The raw current is a magnitude. Its sign uses the latest controller direction flag (0 charge, 1 discharge). The reference agreement is shown in Tables 7 and 13, but true signed current is unverified. Voltage and current are median-binned at 0.2 s; command is held forward. Interpolate missing bins only for offline propagation. Exclude missing joint observations and the first sample from scoring.

Fit RLS on the first 60% of A (1,624 valid pairs, cutoff 326.6 s). Freeze all coefficients for the last 1,077 pairs. Use the initial measured voltage and zero branch polarization. Do not clip actual current or reset states.

The voltage-derived main-capacitor estimate is calculated from measured Vt and the fitted model:

V̂<sub>c,obs</sub> = V<sub>t,meas</sub> + R<sub>s</sub>I + Σ<sub>j=1</sub><sup>m</sup>V<sub>p,j</sub>  (23)

Apply Eq. (12) to obtain the voltage-derived SoE. It is a model-dependent estimate, not an independent energy measurement.


*Figure 4. Physical bidirectional experiment A: (a) grid power and controller reference, (b) reconstructed measured current, (c) measured terminal voltage and nominal and RLS-calibrated 3-RC predictions, (d) terminal-voltage errors, (e) propagated and voltage-derived RLS 3-RC SoE.*

### 4.3 Experimental terminal-voltage prediction

**Table 8. Nominal and RLS-calibrated models: calibration and held-out voltage errors (V). Positive bias denotes overprediction.**

| Model | Cal. RMSE | Val. RMSE | Val. MAE | Val. bias | Val. max. abs. |
| --- | --- | --- | --- | --- | --- |
| Nominal 3-RC | 8.1245 | 22.5876 | 20.8842 | 20.8842 | 36.5616 |
| 0-RC RLS | 1.2659 | 5.8831 | 4.7070 | 4.4711 | 12.0723 |
| 1-RC RLS | 1.2588 | 5.9007 | 4.7109 | 4.4860 | 12.1498 |
| 2-RC RLS | 1.2588 | 5.9007 | 4.7109 | 4.4860 | 12.1498 |
| 3-RC RLS | 1.2588 | 5.9007 | 4.7109 | 4.4861 | 12.1498 |

RLS reduces A held-out 3-RC RMSE from 22.5876 to 5.9007 V (73.9%). MAE falls from 20.8842 to 4.7109 V. Full-record RMSE (15.59 to 3.85 V) includes both calibration and test samples; see Fig. 4.

BIC selects 1-RC. The 0-RC error is 0.0177 V lower than 3-RC. Two slow 3-RC resistances reach the lower bound (Table 9); their physical values remain uncertain.

**Table 9. Physical RLS 3-RC parameters and exploratory 2.5–97.5% block-wild perturbation ranges (fixed poles, original branch labels).**

| Quantity | Nominal | Calibrated | Range |
| --- | --- | --- | --- |
| Cmain (F) | 17.6 | 15.6118 | 15.582–16.313 |
| Rs (Ω) | 0.031 | 0.0301605 | 0.01543–0.04461 |
| RC-1 R (Ω) | 0.0197 | 0.0156234 | 10⁻⁶–0.02686 |
| RC-2 R (Ω) | 0.905 | 10⁻⁶ (bound) | 10⁻⁶–0.91072 |
| RC-3 R (Ω) | 0.000578 | 10⁻⁶ (bound) | 10⁻⁶–0.03904 |

Raw median logger intervals are 10.10 ms (current), 10.59 ms (voltage) and 1 s (direction). Neither raw timing nor 0.2 s bins resolve the 2.78 ms pole. In A, 157 validation samples exceed virtual current limits; all valid samples are scored.

### 4.4 State-of-energy comparison

**Table 10. Held-out SoE diagnostic results for the nominal and RLS-calibrated 3-RC models.**

| Model | RMSE (pp) | MAE (pp) | Final derived (%) | Final simulated (%) |
| --- | --- | --- | --- | --- |
| Nominal 3-RC | 3.7497 | 3.6102 | 4.47 | 8.12 |
| 3-RC RLS | 0.6800 | 0.5858 | 3.84 | 4.42 |

The voltage-derived SoE error decreases from 3.75 to 0.68 pp. This comparison depends on the RC model and is not independently measured stored energy.

### 4.5 Identifiability and sensitivity

The normalized regression condition number is 7.43 for the synthetic case and 130.90 for A. Table 9 shows 200 block-wild refits (50 samples per block). The slow branch resistances often meet their bounds; the ranges are exploratory, not confidence intervals.

Across five calibration prefixes (40–80%), 3-RC held-out RMSE ranges from 5.90 to 7.76 V, compared with 20.02–28.61 V nominal (Fig. 5b). Rebinning at 0.1/0.5 s gives 4.73/5.69 V; using reference sign gives 6.65 V. Charge/nonnegative-current error improves from 21.17/22.84 to 4.22/6.16 V. These are same-record sensitivity tests.


*Figure 5. (a) Seven synthetic stress scenarios, balanced clean-test RMSE (log scale); (b) same-record held-out voltage RMSE across chronological calibration prefixes.*

### 4.6 Combined RLS–KF evaluation

Freeze clean synthetic RLS coefficients. Tune q on separate Gaussian calibration noise. Use 12 independent test-noise vectors per rate, scaled to each noise level, with noisy initial voltage. Compare with clean voltage and known stored energy.

**Table 11. Synthetic 3-RC pooled RMSE against clean reference. Voltage (V); SoE (pp).**

| Rate; noise | Open-loop V | KF prior V | Open-loop SoE | KF SoE |
| --- | --- | --- | --- | --- |
| Slow; 0.1 V | 0.12104 | 0.00628 | 0.05619 | 0.00438 |
| Slow; 0.5 V | 0.60522 | 0.01943 | 0.28079 | 0.00911 |
| Fast; 0.1 V | 0.09983 | 0.01185 | 0.04211 | 0.00461 |
| Fast; 0.5 V | 0.49916 | 0.05673 | 0.21068 | 0.02184 |

KF reduces 3-RC SoE error by 89–97% and improves all 12 trials at each noise/rate condition. The 3-RC has the lowest pooled SoE RMSE; 2-RC is close.

On A, tune q on the calibration prefix. Table 12 separates open-loop, prior and posterior voltage errors. The KF prior 3-RC error is 0.235 V; persistence is 1.037 V. The 0-RC KF is better with larger q.

**Table 12. Experiment A fixed-pole held-out voltage RMSE (V), same 1,077 pairs and fixed RLS coefficients as Table 8.**

| Order | q (V²/s) | Open loop | KF prior | KF posterior |
| --- | --- | --- | --- | --- |
| 0-RC | 10.0 | 5.8831 | 0.1509 | 0.0404 |
| 1-RC | 1.0 | 5.9007 | 0.2347 | 0.1504 |
| 2-RC | 1.0 | 5.9007 | 0.2347 | 0.1504 |
| 3-RC | 1.0 | 5.9007 | 0.2347 | 0.1504 |

The 3-RC KF beats persistence at all five A prefixes (0.467, 0.293, 0.235, 0.261 and 0.348 V). Its primary mean normalized innovation squared (NIS) is 0.0353; lag-one innovation correlation is 0.176. The covariance is poorly calibrated.


*Figure 6. RLS–KF validation: (a) synthetic 3-RC SoE RMSE across 12 independent noise realizations at 0.5 V; (b) measured and one-step-predicted physical terminal voltage; (c) prediction residuals; (d) model-dependent SoE. Shading indicates the held-out interval.*

Voltage feedback reduces drift, but good KF voltage fit cannot independently validate stored energy.

### 4.7 Independent bidirectional recharge validation and pole selection

B is a non-overlapping record from the same system and day (12:05:56–12:26:17 UTC). A ended at 12:02:29 UTC. B uses the same importer and is not used to fit or tune transferred models. Only its first voltage initializes the state.

**Table 13. Summary of the two bidirectional physical records (0.2 s bins).**

| Quantity | Experiment A | Experiment B |
| --- | --- | --- |
| Raw telemetry rows | 638,525 | 1,411,244 |
| Evaluated duration (s) | 544.4 | 1,220.0 |
| Scored pairs | 2,701 | 6,071 |
| Charge / nonnegative current | 363 / 2,338 | 1,576 / 4,495 |
| Signed current range (A) | −194.10 to 192.88 | −107.60 to 111.43 |
| Measured Vt range (V) | 2.84–349.57 | 189.32–349.82 |
| Missing current / voltage bins | 5 / 16 | 0 / 29 |
| Direction/reference agreement | 97.60% | 99.97% |
| SHA-256 (first 12 hex chars) | 2733248efb8a | ecf34a8421b4 |

A contains 1,081 inner-fit, 543 tuning and 1,077 held-out observations; B has 6,071 held-out points. In the selected-pole 3-RC, poles are 60, 200 and 241.273 s, but all branch resistances reach 10⁻⁶ Ω. The condition number is 4.32×10³: the fitted model nearly becomes 0-RC.

**Table 14. Frozen-model held-out voltage RMSE (V): A suffix and independent B. OL = open loop; KF = measurement-prior one-step forecast.**

| Order | A selected OL | A selected KF | B fixed OL / KF | B selected OL / KF | B selected NIS |
| --- | --- | --- | --- | --- | --- |
| 0-RC | 5.8831 | 0.1762 | 29.8230 / 0.1106 | 29.8230 / 0.1148 | 0.790 |
| 1-RC | 5.8831 | 0.1762 | 29.9781 / 0.1350 | 29.8230 / 0.1148 | 0.790 |
| 2-RC | 5.8831 | 0.1762 | 29.9781 / 0.1350 | 29.8230 / 0.1148 | 0.790 |
| 3-RC | 5.8831 | 0.1762 | 29.9781 / 0.1350 | 29.8230 / 0.1148 | 0.790 |

For all selected-pole orders, q = 0.01 V²/s, σV = 0.1 V and σI = 2 A. The 3-RC KF prior RMSE improves from 0.2347 to 0.1762 V on A and from 0.1350 to 0.1148 V on B (68.9% below persistence). B NIS improves to 0.790, but A NIS is 1.862. All orders are nearly tied.


*Figure 7. Independent experiment B using parameters learned exclusively on A: (a) measured grid power, (b) reconstructed current, (c) terminal-voltage replay and one-step KF prediction, (d) fixed- and selected-pole KF residuals, (e) model-dependent SoE diagnostic.*

B open-loop RMSE is 21.9550 V nominal, 29.9781 V with fixed-pole RLS and 29.8230 V with selected-pole fitting. KF tracking is good, but this open-loop drift motivates Section 4.9.

As a separate local test, fit B on its first 60% (3,642 pairs, 732 s) and score 2,429 later pairs. Use the nominal pole dictionary and original q search; this is not external validation.

**Table 15. Secondary B-local calibration: chronological suffix RMSE (V) using fixed nominal poles.**

| Order | Calibration OL | Suffix OL | Suffix KF prior | BIC (calibration) |
| --- | --- | --- | --- | --- |
| 0-RC | 7.7934 | 26.3416 | 0.1381 | 14972.5 |
| 1-RC | 5.7718 | 23.9279 | 0.1332 | 12793.4 |
| 2-RC | 4.8045 | 22.1604 | 0.1234 | 11465.4 |
| 3-RC | 4.8045 | 22.1604 | 0.1234 | 11473.6 |

Local B calibration reduces 3-RC suffix RMSE from 30.8038 to 22.1604 V (28.1%). The KF prior RMSE is 0.1234 V. BIC selects 2-RC. The fastest and slowest resistances reach lower and upper bounds, respectively.

### 4.8 Fast pulse and relaxation test for parameter identification

The slow physical logs cannot identify the 2.78 ms branch. We therefore add a synthetic test with known truth. Fast current pulses are sampled at 0.5 ms; long pulses and rest periods use 0.2 s. The training records last 0.6 s and 1,940 s; separate test records last 0.6 s and 1,840 s. The initial voltage is 320 V and initial polarization is zero. Pulse amplitudes and durations differ between training and test records.

The true C and R values are those in Table 3. To test unknown time constants, multiply sorted nominal poles by 1.13, 0.87 and 1.18 (true poles 3.139 ms, 50.284 s and 284.702 s). A bounded damped least-squares fit estimates all eight parameters. It uses three starting points, finite-difference gradients, positive resistance bounds 10⁻⁶–1 Ω, C = 10–30 F, Rs = 10⁻⁵–0.2 Ω and each pole within 0.5–2 times its nominal value. Each sample has equal weight. Voltage noise is fixed at 0, 2 or 20 mV in training; clean test voltage is kept separate.

**Table 16. Synthetic unknown-pole recovery and independent test voltage RMSE.**

| Noise (V) | Training | Fast RMSE (V) | Slow RMSE (V) | Largest pole error (%) |
| --- | --- | --- | --- | --- |
| 0 | fast + slow | 1.46e-09 | 1.09e-08 | 0.00118 |
| 0 | slow only | 0.021 | 1.3e-07 | 11.5 |
| 0.002 | fast + slow | 6.75e-05 | 5.77e-05 | 3.42 |
| 0.002 | slow only | 0.0208 | 6.01e-05 | 11.5 |
| 0.02 | fast + slow | 0.000682 | 0.000559 | 34.6 |
| 0.02 | slow only | 0.0195 | 0.000597 | 20.9 |

At 2 mV noise, adding fast pulses cuts fast test RMSE from 0.02083 to 0.0000675 V. The fitted poles are 3.140 ms, 52.005 s and 284.693 s. The largest pole and resistance errors are 3.42% and 2.45%. At 20 mV, the weak middle branch has 34.56% pole error: good voltage fit does not guarantee exact parameters.


*Figure 8. Synthetic high-frequency pulse and long-relaxation test. (a,c) Independent test currents; (b,d) voltage residuals from slow-only and combined fast/slow identification (2 mV training noise).*

The additional experimental data has 100,165 rows, but the median time between observed current and voltage changes is 25.09 and 31.65 ms, respectively. Current is nonnegative and no stored-energy column exists. It is not a new fast pulse or energy record. The current and voltage change intervals are observed update intervals, not a direct measurement of the recorder clock; the available data do not establish synchronized sampling at 0.5 ms or faster.

### 4.9 Reducing open-loop voltage drift

Three effects are tested separately and together: a small effective signed-current bias b, voltage-dependent capacitance, and initial polarization. A zero power command does not imply zero DC current. The model uses Ieff = I + b, Vp,j(0) = ηRp,jIeff(0), and differential capacitance The voltage-dependent capacitance is related to the physical modeling idea proposed by Zubieta and Bonert [1]; the specific network and fitted parameterization here are different.

C(Vc) = C₀[1 + α(Vc − 200)/200].                                               (24)

Let z = Vc − 200 and Q = Σ Ieff Δt. The exact charge relation is u = z₀ + αz₀²/400 − Q/C₀. The capacitor voltage is then

Vc = 200 + 2u/[1 + √(1 + αu/100)].                                             (25)

The RC polarization update uses Ieff and the given pole values. Set Vc(0) = Vt(0) + RsIeff(0) + ΣVp,j(0). No later voltage is used for open-loop prediction. The model uses bounded nonlinear least squares, separate from baseline linear RLS–KF. Bounds are C₀ = 5–40 F, Rs = 10⁻⁵–0.3 Ω, Rp,j = 10⁻⁶–1 Ω, b = −3 to 3 A, α = −0.55 to 0.55 and η = 0–1. Three deterministic starting points are tried. Fit on the first 40% of A, choose by error on the next 20%, then refit on 60%. B is not used to choose the correction. These terms may represent combined sensor and model mismatch, not proven physical effects.

**Table 17. Correction tests for the 3-RC model. Voltage RMSE (V). Lower is better.**

| Correction | A selection block | A held-out | B full record |
| --- | --- | --- | --- |
| constant C | 3.7711 | 5.9007 | 29.9781 |
| offset only | 7.6536 | 5.3055 | 24.6204 |
| initial polarization only | 3.7711 | 5.9007 | 29.9781 |
| voltage-dependent C | 15.9629 | 5.5456 | 29.6535 |
| offset + voltage-dependent C | 1.7545 | 1.3696 | 8.0769 |
| all three corrections | 1.9319 | 1.2118 | 4.7994 |

The A selection block chooses bias plus variable capacitance. Its parameters are C₀ = 16.0261 F, Rs = 0.044917 Ω, sorted Rp = [0.004504, 0.029934, 0.000001] Ω, b = 0.407705 A and α = 0.108057. Two branches are now above the lower bound; one remains at the bound. Initial polarization alone has little effect. All three corrections give 4.7994 V on B, but are not selected on A and are shown only as a sensitivity check.

**Table 18. Same A-selected correction for all RC orders; pole subsets selected only on A. Open-loop RMSE (V).**

| Order | A selection block | A held-out | B full record |
| --- | --- | --- | --- |
| 0-RC | 1.8608 | 1.5050 | 9.7084 |
| 1-RC | 1.7825 | 1.5026 | 9.8894 |
| 2-RC | 1.7538 | 1.5444 | 9.2740 |
| 3-RC | 1.7545 | 1.3696 | 8.0769 |

The corrected 3-RC gives the lowest held-out error in both recorded tests among the four corrected orders. Its A error falls by 76.8% and B error by 73.1% relative to the constant-capacitance 3-RC fit (Table 17). This improves independent open-loop prediction, but does not prove unique physical identification or dominance on other devices.


*Figure 9. Frozen-model open-loop replay of independent experiment B: (a) measured and predicted voltage, (b) voltage errors, and (c) fitted differential capacitance. All-three-correction results are a sensitivity test, not the chosen model.*

### 4.10 Terminal-energy comparison and independent SoE requirement

For variable capacitance, main-capacitor stored energy is the integral of V C(V) dV:

E(Vc) = C₀[(1 − α)Vc²/2 + αVc³/600]                                      (26)

Energy is in joules; divide by 3,600 for Wh. Normalize SoE using E(20) and E(390). For the constant-C synthetic pulse test, known stored energy is available: at 2 mV training noise the combined fast/slow fit gives slow-test energy RMSE 0.000183 Wh. No independently measured stored energy is present in A, B or the sweep file.

A practical extra check compares measured and simulated terminal energy in B. Integrate VtI with the trapezoidal rule on 6,042 adjacent valid intervals; positive power is discharge. The same recorded current is used in the first two rows to isolate voltage error. The last row uses corrected current and shows sensitivity to the assumed bias.

**Table 19. Experiment B terminal-energy comparison (Wh), not independently measured stored energy.**

| Voltage / current | Net Wh | Discharge Wh | Charge Wh |
| --- | --- | --- | --- |
| Measured / recorded | -66.09 | 797.21 | 863.30 |
| Simulated / recorded | -64.82 | 816.58 | 881.41 |
| Simulated / corrected | -24.89 | 845.51 | 870.40 |

The recorded-current net terminal energy is −66.09 Wh; the simulated-voltage result is −64.82 Wh. Charge and discharge totals differ by about 2.1% and 2.4%. Using corrected current gives −24.89 Wh, showing that the estimated bias needs independent sensor calibration. Terminal energy includes losses and cannot serve as a stored-energy reference. The optional MATLAB helper accepts actual independently measured main-capacitor energy in time_s and energy_wh columns.

## References from the extended validation study

[1] L. Zubieta and R. Bonert, “Characterization of double-layer capacitors for power electronics applications,” IEEE Transactions on Industry Applications, vol. 36, no. 1, pp. 199-205, 2000, doi: 10.1109/28.821816.

[2] H. Miniguano, A. Barrado, C. Fernández, P. Zumel, and A. Lázaro, “A general parameter identification procedure used for the comparative study of supercapacitors models,” Energies, vol. 12, no. 9, Art. no. 1776, 2019, doi: 10.3390/en12091776.

[3] Y. Zhao, W. Xie, Z. Fang, and S. Liu, “A parameters identification method of the equivalent circuit model of the supercapacitor cell module based on segmentation optimization,” IEEE Access, vol. 8, pp. 92895-92906, 2020, doi: 10.1109/ACCESS.2020.2993285.

[4] M. E. Şahin, F. Blaabjerg, and A. Sangwongwanich, “Modelling of supercapacitors based on simplified equivalent circuit,” CPSS Transactions on Power Electronics and Applications, vol. 6, no. 1, pp. 31-39, 2021, doi: 10.24295/CPSSTPEA.2021.00003.

[5] G. De Carne, A. Morandi, and S. Karrari, “Supercapacitor modeling for real-time simulation applications,” IEEE Journal of Emerging and Selected Topics in Industrial Electronics, vol. 3, no. 3, pp. 509-518, 2022, doi: 10.1109/JESTIE.2022.3165985.

[6] N. I. Jannif, R. R. Kumar, A. Mohammadi, G. Cirrincione, and M. Cirrincione, “Constrained least-squares parameter estimation for a double layer capacitor,” Energies, vol. 16, no. 10, Art. no. 4160, 2023, doi: 10.3390/en16104160.

[7] D. Slaifstein, F. M. Ibanez, and K. Siwek, “Supercapacitor modeling: A system identification approach,” IEEE Transactions on Energy Conversion, vol. 38, pp. 192-202, 2023, doi: 10.1109/TEC.2022.3212617.

[8] S. Marín-Coca, A. Ostadrahimi, S. Bifaretti, E. Roibás-Millán, and S. Pindado, “New parameter identification method for supercapacitor model,” IEEE Access, vol. 11, pp. 21771-21782, 2023, doi: 10.1109/ACCESS.2023.3250965.

[9] M. Zucca, M. Hassanzadeh, O. Conti, and U. Pogliano, “Accurate parameters identification of a supercapacitor three-branch model,” IEEE Access, vol. 11, pp. 122387-122398, 2023, doi: 10.1109/ACCESS.2023.3328803.

[10] A. Yasin, R. Dhaouadi, and S. Mukhopadhyay, “A novel supercapacitor model parameters identification method using metaheuristic gradient-based optimization algorithms,” Energies, vol. 17, no. 6, Art. no. 1500, 2024, doi: 10.3390/en17061500.

[11] J. F. Pedrayes, E. E. Zaldivar, M. F. Quintana, G. A. Orcajo, M. F. Cabanas, and J. C. Viera, “Parameter identification method of a double-layer supercapacitor by using a real voltage source,” Applied Sciences, vol. 14, no. 21, Art. no. 9939, 2024, doi: 10.3390/app14219939.

[12] G. M. Lozito, M. Intravaia, F. Corti, G. Patrizi, M. Laschi, L. Ciani, D. Vangi, and A. Reatti, “Equivalent circuit modelling of hybrid supercapacitors through experimental spectroscopic measurements,” IEEE Access, vol. 12, pp. 78449-78462, 2024, doi: 10.1109/ACCESS.2024.3408286.

[13] M. Zucca, M. Hassanzadeh, D. Signorino, and U. Pogliano, “Uncertainty evaluation of a supercapacitor equivalent circuit parameters,” IEEE Transactions on Instrumentation and Measurement, vol. 74, Art. no. 1502509, 2025, doi: 10.1109/TIM.2025.3544362.

[14] A. Rasoolzadeh, S. A. Hashemi, and M. Pahlevani, “Online identification of differential order in supercapacitor fractional-order models: Advancing practical implementation,” Energies, vol. 18, no. 8, Art. no. 1876, 2025, doi: 10.3390/en18081876.

[15] M. Zucca, M. Hassanzadeh, O. Conti, V. Giusio, and U. Pogliano, “Extensive validation of the three-branch model in simulating the static and the dynamic behavior of EDLC supercapacitors,” Energies, vol. 19, no. 5, Art. no. 1221, 2026, doi: 10.3390/en19051221.

[16] MathWorks. Simscape Battery release notes: Supercapacitor Equivalent Circuit block. https://www.mathworks.com/help/simscape-battery/release-notes-R2026b.html (accessed 18 December 2026).

[17] PyBOP Team. PyBOP: a parameterisation and optimisation package for battery models. https://github.com/pybop-team/PyBOP (accessed 18 December 2026).

[18] Ljung L. System Identification: Theory for the User. 2nd ed. Upper Saddle River, NJ: Prentice Hall; 1999.

[19] Kalman RE. A new approach to linear filtering and prediction problems. J Basic Eng 1960;82(1):35–45. https://doi.org/10.1115/1.3662552.
