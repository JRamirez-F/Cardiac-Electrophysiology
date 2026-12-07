# Pharmacological and pathophysiological presets — scientific policy

## Named controls

Concise names such as **Lidocaine**, **Mexiletine**, **Dofetilide** are appropriate for the viewer, accompanied by a small persistent "Simplified ionic model" label and a visible target summary. The full documentation describes the modeled target(s), factor, source, species, preparation, rate/voltage protocol, limitations and validation status. Percentages describe remaining or blocked model parameters, never a patient dose. Global application is an idealized experimental exposure; region-specific scaling is an experimental intervention, not systemic delivery.

A conductance scaling preset modifies equations, not an outcome. No forced APD, arrhythmia, therapeutic success or ECG is permitted. Preserve native state vectors during exposure and washout. A restored parameter does not imply instantaneous restoration of ionic states.

## Published references to reproduce

Tomek et al. (2019), [eLife 8:e48890](https://doi.org/10.7554/eLife.48890), Fig. 5C: 10 µM mexiletine, 54% INaL, 9% IKr, 20% ICaL block. Remaining fractions 0.46, 0.91, 0.80. Fig. 4A: 0.1 µM dofetilide, approximately 85% IKr block, 0.25 Hz pacing. These are experimental/reference-model conditions, not prescriptions. The present dynCl ventricular implementation must independently reproduce relevant endpoints; do not assume the original publication validates this integrated simulator. No numeric extension of these conditions to SAN, atrial, AVN or Purkinje cells without separate evidence and calibration.

Crumb et al. (2016), [J Pharmacol Toxicol Methods 81:251–262](https://doi.org/10.1016/j.vascn.2016.03.009), is a source for experimentally informed multichannel blockade. Heterologous ion-channel assays have protocol/temperature limitations; numeric profiles for other drugs are not selected here. The [EHRA compendium](https://doi.org/10.1093/europace/euaf076) and [rabbit Purkinje lidocaine study](https://pubmed.ncbi.nlm.nih.gov/6306139/) motivate the lidocaine caveat: preferential inactivated-state binding, use dependence, voltage dependence and ischemic selectivity are not reproduced by uniform static INa block. Flecainide, verapamil, quinidine and metoprolol remain candidates. Do not treat different sodium blockers as equivalent drugs simply because they share an identical abstract factor.

## Disease candidates

LQT1-like: reduced IKs (KCNQ1); LQT2-like: reduced IKr (KCNH2); LQT3-like: increased INaL (SCN5A); SQT1-like: enhanced IKr. See [Diagnosis, management and therapeutic strategies for congenital long QT syndrome](https://doi.org/10.1136/heartjnl-2020-318259) and [Cardiac transmembrane ion channels and action potentials](https://doi.org/10.1152/physrev.00024.2019). These are mechanism-level approximations, not genotype-specific disease severity predictions. Native channel gating and mutation-specific effects are not interchangeable with scaling. No QT interval claim without a validated ECG. Electrolyte perturbations are planned separately. Brugada and ischemia-like ionic disturbances are deferred; the present homogeneous endocardial strand does not reproduce regional substrates, pH, ATP and metabolic responses.

## Validation rules

1. Source identity, target-specific mapping and baseline restoration.
2. Independent native RHS comparison, then paired standard/refined numerical integration.
3. Baseline, exposure and washout using unchanged state vectors; control-matched pacing and observation windows. Report capture, rate, activation delay, dV/dt, APD90, Ca amplitude, intracellular Na/K/Ca, afterdepolarization candidates and propagation where applicable. Declare capture and EAD detection rules before analyzing results. Do not silently classify ambiguous waveforms.
4. Quantitative comparison to the cited protocol where adequate data are available. If a direction of response is supported but an exact percentage is not, identify the exploratory factor as such. Never tune merely to force a desired clinical phenotype.
5. Integrated and browser parity tests, including precise intervention timestamp and parameter export; preserve recording and numerical state. No clinical therapeutic claims.

AF, AVNRT, torsades and reentrant VT are outside current spatial capabilities. EADs are not torsades. Acute ischemia-like ionic changes are not a full ischemia model. Escape rhythm requires our separately validated automatic Purkinje preparation, not a forced pulse after AV block.
