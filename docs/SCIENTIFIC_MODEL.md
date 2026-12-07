# Scientific model and numerical architecture

For the extensive, source-linked reference, see [English](COMPREHENSIVE_MANUAL_EN.md) or [Español](COMPREHENSIVE_MANUAL_ES.md), and the [37-control registry](../registries/parameter_reference_bilingual.csv).

The cellular recordings are calculated in real time by numerically integrating differential equations from published biophysical models. Experimental interventions change parameters in those equations; the resulting changes in voltage, calcium, automaticity, conduction and repolarization are computed rather than selected from predefined waveforms. The simplified ECG is derived from the simulated electrical activity. These are model predictions, not experimental measurements or guaranteed physiological outcomes.


## 1. Scope

Five model families, 27 cells: one SAN, one atrial, five AVN, eight Purkinje and twelve ventricular. The preparation uses a hybrid network with event-triggered inter-region relays and continuous electrical coupling within specific chains. It is not a uniform human tissue simulation.

## 2. Cellular models

| Region | Local model | Numerical method / properties |
|---|---|---|
| SAN | SAN-INTEGRATED-0.3 | RK4, max 20 µs; provisional ICaL signalling shift gain 0.5; short Myokit comparison |
| Atrium | ATRIAL-AUTONOMIC-FILTER-0.1 | 42 states, RK4 max 5 µs, analytic singularity regularization; fixed Ki and Cli; provisional autonomic kinetics |
| AVN | AN–N1–N2–N3–NH, Inada rabbit model | 145 states, 2 nS edges, RK4 max 10 µs, retry by step halving for inadmissible stages; fixed intracellular K/Na and selected reversal terms |
| P/V | P4 compiled Trovato / ToR-ORd-dynCl | 908-state coupled network; 250 µm mesh; PVJ 100 nS; 8 P and 12 V nodes. PH01 C sources and compiler flags recovered; exact WASM reproduced in REL01 |

The local model source identifiers and hashes are preserved in THIRD_PARTY_NOTICES.md. Full kinetic equations should be supplied as corresponding source, not recreated from the publications for the release archive.

## 3. Coupling and relay

- Accepted SAN upward crossing (sampled trough/slope gate) → provisional 30 ms delay → atrial stimulus.
- Eligible atrial capture → AN stimulus −2 nA for 1 ms; alternative independent AVN pacing disconnects this relay by design.
- Continuous propagation through the five-node AV chain.
- Accepted NH upward crossing, matched to a native fine-step event → provisional 20 ms delay → proximal Purkinje stimulus −66 A/F, 2 ms, first four nodes.
- Purkinje and ventricle are bidirectionally coupled through PVJ; no direct V stimulus. AVN and Purkinje do not share electrotonic coupling.

Conduction failure within the computed AVN chain can prevent downstream activation. The event gate is operational and does not classify arrhythmias. P/V comparison uses an additional sampled trough/slope heuristic to distinguish many plateau recrossings from regenerative APs; raw events are preserved. Anatomy illumination represents recorded regional activation, with display-only fades, not a spatial activation map or contraction.

## 4. Intervention engine

Conductance or permeability factors multiply native values. Retained 25% means a 75% reduction of that parameter, not 25% channel occupancy. Some controls act on specific model parameters or normalized signalling inputs, rather than a universal physical quantity. Changes are staged then committed across workers at a shared numerical boundary without resetting state. Applied region settings persist; global Apply commits all staged settings. Drug and disease modes are mutually exclusive with experimental settings; washout/restoration restores parameters, not the pre-exposure ionic state. Acute transients and history dependence are expected.

## 5. ECG observation model

Raw E(t) = 0.01 × [V1(t) − V12(t)] + 0.0012 × [A(t) − A(t − 30 ms)]. Voltages are in mV; E is a reduced projection in arbitrary units. The 30 ms atrial delay represents assumed spatial separation of the same atrial waveform. The ventricular endpoint difference measures a simplified spatial voltage gradient. The signal depends on actual samples, not profile identifiers or triggered templates.

Refined and Soft use symmetric Gaussian smoothing (σ 8 or 12 ms, ±3σ) of the atrial term only; ventricular term unchanged. Uses up to 36 ms computed lookahead for time-aligned display. No baseline correction or forced isoelectricity. Fixed scale 0.92458 mV equivalent per a.u., using the archived healthy ventricular peak 1.08157 a.u. Raw and filtered a.u. are preserved for export. This is not a physical torso voltage calibration. The atrial repolarization contribution is included. Direct SAN, AVN and Purkinje contributions are neglected because their tissue mass is small relative to working myocardium; their indirect influence on timing is retained.

The short ventricular chain produces a narrow QRS. Persistent endpoint plateau differences can create residual ST deviation. Reduced ECG is not a clinical Lead II and does not establish validated clinical PR/QT/QRS measurements. Time is actual simulated time. Comparison uses local atrial or ventricular activation alignment, not manual waveform stretching; two cycles require sufficient complete boundaries. Absent ventricular responses can be represented when aligning by atrium.

## 6. Recording and performance

Two workers and a synchronized producer/consumer pipeline. Default batch 8 ms; 0.2 ms Float64 sample spacing, separate integration steps. 90 columns in the current ECG build (87 previous plus three ECG modes). Display-only extrema summaries, bounded rolling retention, snapshot-based detailed readouts at 8 ms cadence. History readouts refer to actual stored snapshot timestamps; not every solver state is in CSV. Long timebases and ECG overlays add drawing cost. Auto/Eco display refresh changes drawing only. Faster systems can support higher playback rates; buffer protection may reduce effective speed.

## 7. Reproducibility

Use reset to recover the frozen initial preparation, allow baseline cycles to complete, specify regional settings, exact intervention time and duration, and save configuration, recordings and diagnostic metadata. A settings JSON is not a full state checkpoint. Archive the precise version/hash. The development tests and historical metrics are not a substitute for revalidation after model changes.
