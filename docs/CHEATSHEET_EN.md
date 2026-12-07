# Cardiac electrophysiology · Quick reference

## What is being simulated?

The cellular recordings are calculated in real time by numerically integrating differential equations from published biophysical models. Experimental interventions change parameters in those equations; the resulting changes in voltage, calcium, automaticity, conduction and repolarization are computed rather than selected from predefined waveforms. The simplified ECG is derived from the simulated electrical activity. These are model predictions, not experimental measurements or guaranteed physiological outcomes.


**Start paused → Play → 0.1× or 0.2× → record a baseline → intervene → compare → export.**

| Want to… | Do this |
|---|---|
| Change speed | Playback dropdown; Max depends on hardware |
| Inspect a region | Select AN/N1/N2/N3/NH, P1–P8 or V1–V12 |
| Zoom or inspect history | Timebase, +/−, pan arrows; Live returns to current record |
| Measure | Cursors → A or B → click/drag on record |
| Change one region | Experimental → region → set values → Apply changes |
| Combine interventions | Stage values in several regions → Apply all changes |
| Apply a drug | Pharmacology → profile → Apply; Washout restores parameters |
| Explore pathology | Pathophysiology → profile → Activate pathology; restore healthy condition |
| Compare APs | Open Beat comparison, allow full baseline beat, select cell, capture last beat |
| Compare ECG cycles | Open ECG and comparison; wait for two complete baseline cycles, intervene and capture last two cycles |
| Save | CSV = recordings; diagnostics JSON = events/performance; settings JSON = inputs |
| Start again | Reset all (clears recordings; returns to pause) |

**Three experiments:** (1) SAN adrenergic drive and RR/TP; (2) LQT2-like vs SQT1-like and AP duration; (3) progressive AV impairment and atrial cycles without ventricular activation.

**Remember:** 100% is native, 50% is half the parameter. Settings are not a saved cell state. ECG is a reduced educational signal in mV equivalent, not a clinical lead. No medical interpretation. Export before reset/language change.
