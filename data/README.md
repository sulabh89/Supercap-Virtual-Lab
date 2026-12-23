# Data: actual laboratory records and synthetic fixtures

## Included laboratory measurements

The four compact CSVs in this directory are derived from the **author-supplied experimental A and B telemetry** using the same direction reconstruction and temporal binning as the manuscript. They preserve every time bin after trimming (including bins used for offline propagation only). The accompanying JSON files carry raw-record provenance, timing, missing-bin counts and direction/reference agreement.

| File | Data rate | Rows (time bins) | Scored pairs |
|---|---:|---:|---:|
| experiment_A_200ms.csv | 0.2 s | 2,723 | 2,701 |
| experiment_B_200ms.csv | 0.2 s | 6,101 | 6,071 |
| experiment_A_100ms.csv | 0.1 s | 5,446 | 5,304 |
| experiment_A_500ms.csv | 0.5 s | 1,090 | 1,089 |

A: first 60% of chronological record for RLS (1,624 valid pairs), last 40% held out (1,077 pairs). For nested corrections, first 40% fits and next 20% selects before the 60% refit. B is an independent, non-overlapping record from the same system/day (6,071 valid pairs). B never trains the transferred model. Its first observation initializes the state.

### CSV schema (SI units)

| Column | Meaning |
|---|---|
| time_s | Elapsed bin time (s), starting at zero |
| current_A | Median reconstructed signed DC current (A): positive discharge |
| voltage_V | Median terminal voltage (V), interpolated only for missing bins |
| grid_power_W | Median grid power (W); not assumed equal to DC-terminal power |
| reference_pu | Last controller power reference per bin, held forward |
| current_magnitude_A | Median measured nonnegative DC-current magnitude |
| reference_signed_current_A | Reference-sign reconstruction for sensitivity only |
| joint_observed | 1 = valid joint observation, 0 = not jointly observed |
| score_valid | 1 = included in error scoring; 0 = interpolation/initialization only |

The direction flag updates at roughly 1 s; it supplies the sign but does not independently measure signed current. Missing joint observations are excluded from metrics, and the first bin initializes the model. Interpolation is offline, not proof of real-time performance. Measured voltage and current are aggregated observations; the compact file is not a high-frequency pulse record.

### Optional raw telemetry reproduction

Original long-format CSV columns are ts,topic,value. Use exact records:

* A: 638,525 raw rows; 25 September 2026 11:53:24–12:02:29 UTC; SHA-256 2733248efb8ac41b1946c66e0974094d5bf53a8760ed9cf3a0eb1eb036441756.
* B: 1,411,244 raw rows; 25 September 2026 12:05:56–12:26:17 UTC; SHA-256 ecf34a8421b43f8e4f9a91d23a53666bf820bb7e120aeebafabda322d2cf1deb.

The original CSVs are not bundled because of their size; the four compact files have been independently checked against the originals' counts and numerical targets. To regenerate, save the originals as data/experiment_A.csv and data/experiment_B.csv and run Export_Real_Data from the root folder. You can also pass the original paths as its two arguments. Keep each compact CSV with its matching JSON. The reader uses the rate-specific A file for the 100/500 ms sensitivity tests; it never re-bins processed data pretending these are raw samples.

USN and Kelda Kraft authorized publication of these processed files. The software MIT license does not establish a license for the experimental datasets.

## Synthetic data

Files beginning synthetic_*, kf_* and pulse_noise_* are deterministic simulated telemetry or noise fixtures, not measurements. They support the public reference and uncertainty tests.

## Independent energy and fast pulse measurements

No independent stored-energy measurement or synchronized fast experimental pulse is included. Voltage-derived SoE is model-dependent and terminal power integration is not stored energy. For a genuine separate stored-energy reference, provide time_s,energy_wh in CSV and use validate_independent_energy. See docs/EXPERIMENTAL_PROTOCOL.md. The optional 4 September sweep audit is not part of the A/B calibration and is not bundled.

## Custom input example

custom_demo.csv contains a synthetic 0-RC example with 1,201 synchronized samples at 0.2 s spacing. The main capacitor starts at 310 V, with 17.6 F capacitance and 0.031 ohm series resistance. Run_Custom_Experiment accepts this simple three-column format. The experimental replay uses separate compact files and masks.
