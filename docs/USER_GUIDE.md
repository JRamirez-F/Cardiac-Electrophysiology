# User guide / tutorial

**[Launch the live simulator](https://jramirez-f.github.io/Cardiac-Electrophysiology/)** · RC02c

For the extensive, source-linked reference, see [English](COMPREHENSIVE_MANUAL_EN.md) or [Español](COMPREHENSIVE_MANUAL_ES.md), and the [37-control registry](../registries/parameter_reference_bilingual.csv).

## What is being simulated?

The cellular recordings are calculated in real time by numerically integrating differential equations from published biophysical models. Experimental interventions change parameters in those equations; the resulting changes in voltage, calcium, automaticity, conduction and repolarization are computed rather than selected from predefined waveforms. The simplified ECG is derived from the simulated electrical activity. These are model predictions, not experimental measurements or guaranteed physiological outcomes.


## 1. Start and navigate

Open the authorized standalone simulator. The interface starts in English and paused. The tutorial begins with language choice; follow it or skip. Press Play to initialize. Select 0.1× for teaching or 0.2× for faster viewing. Higher speeds and Max depend on hardware. A full reset clears recordings and comparisons, restores baseline and returns to pause. Export first.

## 2. Read the five regions

The heart illustrates sequential activation, not contraction. Compare the pacemaker potential in SAN, atrial AP, delayed AVN response, fast His–Purkinje AP and ventricular plateau. Choose AN/N1/N2/N3/NH, P1–P8 or V1–V12 in the corresponding selector. Additional calcium/current records are available where supported. The ECG is collapsed on arrival; open it below the ventricular record.

## 3. Navigate and measure

Choose sweep or rolling window, timebase, zoom and pan. Left arrow moves into retained history; Live returns to the current record. Enable Cursors; select A or B and click/drag on the record. The selected cursor drives historical cellular readouts using the stored snapshot time. Compare temporal differences and voltage values on the same axis. Do not interpret displayed ECG amplitudes as clinical mV.

## 4. Intervene

Experimental tab: open a regional panel, choose a parameter, then apply that region or Apply all changes for a combined experiment. Unapplied staged values are not active. 50% means half the native factor. Restore baseline before using a named drug or disease. Pharmacology: select one profile and Apply; Washout restores native factors. Pathophysiology: select one profile and Activate pathology; Restore healthy condition restores native settings. State is not rewound, so allow recovery and observe transient dynamics.

## 5. Compare complete cycles

AP comparison: wait until the first eligible baseline beat is available, choose a cell and capture the latest complete beat. Two successive local events are needed. Compare peak, duration and other displayed metrics at the original time scale. ECG comparison: allow three successive atrial boundaries for two complete control cycles, then apply a condition and wait for two complete experimental cycles. Select atrial alignment for conduction or ventricular alignment for repolarization; a blocked cycle may have no ventricular alignment reference. Observe cycle length/TP shortening under increased SAN adrenergic drive; use cursors rather than assuming automatic TP delineation. Raw/Refined/Soft are signal modes, not different cellular models. Enable optional faint ECG trace overlay in the cellular viewers if useful.

## 6. Suggested classroom experiments

| Question | Intervention | Observation |
|---|---|---|
| What controls pacemaking? | Increase SAN ISO, individually apply | Cycle length and atrial/ventricular timing |
| What controls plateau duration? | LQT2-like then restore, SQT1-like | V AP and repolarization component |
| How does extracellular K⁺ influence excitability? | Hyperkalemia vs baseline; restore; hypokalemia | Resting voltage, upstroke and APD |
| What happens when AV conduction deteriorates? | Progressive AV conduction impairment | Delay, atrial events without ventricular responses; may require longer recording |
| What does sodium-channel inhibition change? | Lidocaine profile | Sampled upstroke and AP duration |

These are mechanism explorations, not clinical treatment protocols. Start from fresh baseline for independent comparisons and document settings/time. Do not force expected outcomes; report unexpected responses.

## 7. Save and performance

Export recording CSV for retained sampled traces and ECG; export diagnostics JSON for event/timing/worker information; save settings JSON for staged experimental inputs and profile metadata. Load settings for review and explicit application; this does not restore ionic state. Use bounded memory, short timebases and Eco on modest computers. The recording speed may decrease automatically to avoid running ahead of computed data.

## 8. Troubleshooting

If no trace appears, ensure Play was pressed and initialization completed. If control is not ready, wait for complete baseline cycles before intervention. If capture is unavailable, wait for the next boundary; do not treat incomplete cycles as full measurements. If slow, lower playback or switch Eco; if old samples disappear, check retention. For any solver failure, export diagnostics and record version, exact settings, browser and hardware before reset. Language switching reloads the page; export first.
