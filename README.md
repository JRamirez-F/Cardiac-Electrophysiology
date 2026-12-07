# Cardiac Electrophysiology — Virtual Laboratory


## Comprehensive scientific manual

- [English — extensive illustrated manual](docs/COMPREHENSIVE_MANUAL_EN.html) · [Markdown](docs/COMPREHENSIVE_MANUAL_EN.md)
- [Español — manual científico extenso](docs/COMPREHENSIVE_MANUAL_ES.html) · [Markdown](docs/COMPREHENSIVE_MANUAL_ES.md)
- [All 37 adjustable intervention controls, bilingual CSV](registries/parameter_reference_bilingual.csv)
- [Scientific references and derivation ancestry](docs/REFERENCES.md)

The full manual links scientific references directly to each model, intervention and implementation layer, separates project choices from published parameters, and explains the numerical computation, fixed network settings, measurement definitions and limitations. The illustrated cheatsheets remain the quick-start material.

**Interactive cardiac action potentials, electrical conduction, pharmacology, pathophysiology and electrocardiography.**

University-level educational software | English / Español | Frozen functional reference: v0.7o RC02c (7 December 2026)

> **Release status:** publicly available since 7 December 2026. **[Launch the cardiac electrophysiology simulator](https://jramirez-f.github.io/Cardiac-Electrophysiology/)**. The RC02c functional reference remains frozen. For physiology education and experimental reasoning, not clinical use. See [licensing](LICENSING.md) and [validation](docs/VALIDATION.md) for the scope of ongoing review.

## Overview

The laboratory connects five distinct cardiac electrophysiological model families in a 27-cell reduced preparation. It allows students to observe how ionic currents, extracellular ions, autonomic modulation and regional electrical conduction shape the cardiac cycle. Unlike a prerecorded animation, the preparation calculates cellular voltage and calcium dynamics during the experiment. A reduced ECG projection is generated from these recorded voltages and is not selected from a waveform library.

## A computational laboratory, not a collection of predefined recordings

This laboratory is built upon published biophysical models of cardiac electrophysiology. Cellular action potentials are generated dynamically by numerical integration of differential equations describing ionic currents, membrane potential, intracellular ionic concentrations and regulatory mechanisms.

The recorded waveforms and their responses to experimental interventions are numerical predictions of the implemented models, rather than predefined recordings, interpolated templates or scripted responses. Pharmacological and pathophysiological profiles set selected parameters within the equations. Changes in action potential morphology, automaticity, conduction and repolarization emerge from the resulting electrical behaviour of the simulated cells. Similarly, the simplified ECG is derived from simulated electrical activity rather than selected from a waveform library.

The regional coupling rules, intervention parameter sets, ECG projection and visual activation mapping are explicitly designed computational mechanisms. The behaviour they produce is constrained by model assumptions, parameters and numerical approximations. The simulator is not a clinical tool, and its predictions should not be mistaken for experimental observations or universally validated human physiology.


## Simplified architecture of the preparation

The simulator uses a reduced 27-cell preparation rather than a whole-heart anatomical mesh. This makes the system computationally light enough for browser use while still preserving the main educational sequence of excitation and conduction.

![Simplified model architecture](docs/figures/model_architecture_en.svg)

### Architecture at a glance

- **SAN pacemaker:** 1 pacemaker cell (main pacemaker).
- **Atrial cardiomyocyte:** 1 cell.
- **AV node:** 5 coupled nodal cells (`AN`, `N1`, `N2`, `N3`, `NH`).
- **His-Purkinje system:** 8 coupled Purkinje cells (`P1`–`P8`), with intrinsic automaticity (physiological escape rhythm not validated).
- **Ventricle:** 12 coupled ventricular cells (`V1`–`V12`).
- **Connections:** three unidirectional event-triggered interfaces (SAN→A, A→AN, NH→P1–P4); continuous bidirectional coupling within AVN and the P/V chain, including P8↔V1 at 100 nS.
- **ECG:** derived from the simulated electrical activity, not from a stored waveform library.

This figure is intentionally schematic and pedagogical. The scientific details, model ancestry and exact implementation choices are documented in [docs/SCIENTIFIC_MODEL.md](docs/SCIENTIFIC_MODEL.md), [docs/COMPREHENSIVE_MANUAL_EN.md](docs/COMPREHENSIVE_MANUAL_EN.md) and [docs/REFERENCES.md](docs/REFERENCES.md).


## How the ECG is calculated

The ECG is a project-specific reduced observation model, not a physical surface lead. At 0.2 ms sample spacing, use the simulated membrane voltages A(t), V1(t), V12(t) (mV):

- Atrial contribution: EA(t) = 0.0012 × [A(t) − A(t − 30 ms)]. The delayed copy represents assumed spatial separation; 30 ms = 150 samples.
- Ventricular contribution: EV(t) = 0.01 × [V1(t) − V12(t)]. This is an endpoint voltage difference, not a sum of APs.
- Raw ECG: E(t) = EA(t) + EV(t), in arbitrary units (a.u.). Refined/Soft apply a symmetric Gaussian to EA only (σ = 8/12 ms, ±3σ); EV is unchanged. Up to 36 ms computed lookahead supports aligned display.
- Display E × 0.92458 mV-equivalent/a.u.; this is a fixed scaling from a healthy reference, not a calibrated electrode voltage. Export preserves the arbitrary-unit signals.

The P-like component reflects the atrial temporal difference; QRS- and T-like components reflect changes in ventricular endpoint voltage difference during depolarization and repolarization. Atrial repolarization also contributes. No direct SAN, AVN or Purkinje term is included; their timing influences the downstream cells. No pathology-specific waveform is inserted. With AV block, no new ventricular activation is imposed; residual voltage differences may still contribute. No torso, lead field, transmural anatomy or electrode model is solved; ST offsets and narrow QRS can arise from the reduced chain. Do not interpret as clinical Lead II or diagnostic intervals. See [scientific model](docs/SCIENTIFIC_MODEL.md) and [full manual](docs/COMPREHENSIVE_MANUAL_EN.md).

## From published research to interactive experiments

**Qualitatively reproduced in archived development tests:** hypocalcaemic slowing and sympathetic compensation (Loewe 2019; Linder online 2025), plus ventricular drug-dependent AP duration changes (Tomek 2019). See [actual results, references and RC02c protocols](docs/REPRODUCED_FINDINGS.md) and the [Spanish version](docs/REPRODUCED_FINDINGS_ES.md). These are historical numerical results, not fresh RC02c or full published-protocol replications. A reciprocal P8–V1 loading experiment is also proposed.

## What can be explored?

| Region | Model family | Main teaching objectives |
|---|---|---|
| Sinoatrial node (SAN) | Loewe–Lutz–Fabbri–Severi with adapted autonomic signalling | Pacemaking, chronotropy, ionic modulation |
| Atrial cardiomyocyte | Voigt–Heijman / Grandi | Atrial AP, calcium and autonomic response |
| Atrioventricular node (AVN) | Inada et al. (rabbit), five coupled cells | Delay, calcium-dependent propagation, failure |
| His–Purkinje | Trovato et al., eight nodes | Fast activation and propagation |
| Ventricular cardiomyocytes | Tomek et al., ToR-ORd-dynCl, twelve nodes | Plateau, repolarization, excitability |

### Experimental environment

- Synchronized membrane potential recordings, selected currents and calcium signals; anatomical activation illustration.
- Five regional intervention panels, with individual or combined application of staged parameters.
- Six acute drug profiles: mexiletine, dofetilide, lidocaine, flecainide, quinidine and verapamil.
- Seven mechanism-based pathology profiles: LQT2-like, LQT3-like, SQT1-like, hyperkalemia, hypokalemia, sinus bradycardia and progressive AV conduction impairment.
- Single-cell action potential comparisons and two-cycle ECG comparisons, with original time scales.
- Zoom, pan, measurement cursors, historical readouts, configurable recording retention and CSV/JSON exports.
- English landing interface, Spanish language option, interactive tutorial, paused startup, reset and hardware-limited playback.

## Getting started

Open the [live simulator](https://jramirez-f.github.io/Cardiac-Electrophysiology/) in a modern desktop browser (Chromium/Chrome is the tested development family), or open the standalone `index.html` locally. No backend or numerical package installation is required.

1. Choose English or Español in the opening tutorial; skip or follow the walkthrough.
2. Press Play. Allow the engines to initialize and records to appear.
3. Begin at 0.1× or 0.2×. Choose a timebase and inspect the five synchronized regions.
4. Allow at least two successive cellular activations for a complete AP reference and three atrial boundaries for two ECG cycles.
5. Apply an intervention; observe the transient response before capturing a comparison.
6. Restore baseline or reset the preparation; export records before a reset or language reload.

See the [user guide](docs/USER_GUIDE.md), [English quick reference](docs/CHEATSHEET_EN.md) and [Spanish quick reference](docs/CHEATSHEET_ES.md).

## Architecture

```text
SAN → atrial pulse → atrial model → AN pulse → AN–N1–N2–N3–NH
                                                     ↓ gated relay
                        Purkinje P1–P8 ↔ ventricle V1–V12
                                    ↓
              synchronized voltage / calcium / current recording
                       ↙                         ↘
             cellular oscilloscopes      reduced ECG projection
```

Two numerical workers coordinate the upstream models and downstream Purkinje–ventricular preparation. Regional relay delays are explicitly assumed; the entire heart is not an anatomically resolved continuous tissue model. The downstream compiled WebAssembly engine and upstream numerical code are incorporated in a standalone HTML distribution. Recording samples are spaced by 0.2 ms; this is not the solver step size. Playback speed affects presentation and buffering, not model parameters.

## Scientific foundation and reproducibility

This project adapts published electrophysiological models; it does not claim authorship of those original models. Model references, regional parameters, protocols and assumptions are documented separately. The AV node is rabbit-derived, so the integrated preparation is not uniformly human. The fixed ECG projection is an educational approximation, not a clinical lead calculation.

- [Scientific and numerical documentation](docs/SCIENTIFIC_MODEL.md)
- [Parameter reference](docs/PARAMETERS.md)
- [Validation evidence and remaining tests](docs/VALIDATION.md)
- [Limitations](docs/LIMITATIONS.md)
- [Bibliography](docs/REFERENCES.md)
- [Development history](CHANGELOG.md)
- [License clearance and source obligations](LICENSING.md)

## Performance

All simulation runs locally in the browser. Actual throughput depends on single-thread performance, workload, operating system and display settings. 0.1× is a useful teaching speed; 0.2× is an intermediate option; Max is hardware limited. Adaptive buffering protects continuity. Eco reduces rendering workload, not physiological model complexity. At 90 Float64 columns and 0.2 ms sampling the raw sample payload is about 3.6 MB per simulated second, before indexes, snapshots and browser overhead. Use bounded history and export regularly.

## Scope and limitations

This is educational software for physiology and experimental reasoning. It is not a medical device, diagnostic tool, patient-specific simulator, clinical drug-response model or treatment guide. Disease profiles are acute parameter perturbations rather than mutation-specific models. The ECG has a simplified atrial representation, narrow QRS, residual baseline/plateau deviations and fixed amplitude scaling in mV equivalent; absolute body-surface voltage and clinical ECG intervals have not been validated. Conduction failure is computed, not inserted as a missing-beat template.

## Authorship and AI-assisted development

This software was conceived, scientifically directed, developed and validated by Jorge Ramírez Franco, with the assistance of OpenAI’s large language models (LLMs) for computational implementation, software engineering, debugging, numerical analysis and technical documentation. Scientific decisions, model selection, experimental design, interpretation and acceptance of validation milestones were undertaken under the author’s direction.

The use of large language models was intended to accelerate a multidisciplinary development process that, only a few years ago, would have required substantially more time and technical resources. LLM assistance does not replace scientific scrutiny, independent validation or critical evaluation. Despite extensive testing, computational errors, physiological inconsistencies and limitations may remain. Constructive criticism, suggestions for improvement, independent validation and reports of potential errors are warmly encouraged. The author welcomes feedback and will be happy to investigate and address substantiated issues. When reporting an issue, please include the simulator version, cellular region, intervention settings, steps to reproduce it and, where possible, exported data or screenshots.

Original model authors retain their respective attribution and rights. AI assistance does not confer ownership over third-party model code. See [credits](AUTHORS.md) and [licensing](LICENSING.md).

## Citing this project

Suggested citation: Ramírez Franco, J. (2026). *Cardiac Electrophysiology — Virtual Laboratory*. Version v0.7o RC02c, functional reference, 7 December 2026. Cite the published model papers as well when discussing their equations. Available at https://jramirez-f.github.io/Cardiac-Electrophysiology/. No DOI has been assigned.

## License and release status

The embedded ToR-ORd-derived engine is GPL-3.0. GPL-3.0 remains the intended combined-software license, subject to confirmation of applicable third-party terms. The repository is public; this does not establish that all redistribution rights have been cleared. A licensing clarification has been requested from Michael Clerx. See [LICENSING.md](LICENSING.md) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). No blanket new license grant is made by this documentation update.

## Reproducible build status (REL01)

The public repository contains editable HTML and JS workers, C engine sources, build scripts and selected original model inputs and historical generators. The separate REL01 master archive preserves additional historical material. The recorded Clang 17 rebuild and HTML assembly reproduced the frozen RC02c hashes exactly. This does not yet demonstrate regeneration of every JavaScript equation from original MMT files. See [build instructions](BUILD.md) and [licensing clearance](licensing/CLEARANCE.md).

## Illustrated resources (REL03)

![Actual RC02c baseline recording](docs/assets/overview_en.png)

[English quick reference](docs/Quick_reference_EN.pdf) · [Guía rápida](docs/Guia_rapida_ES.pdf) · [English illustrated manual](docs/User_manual_EN.html) · [Manual en español](docs/Manual_ES.html) · [Classroom exercises EN](docs/Classroom_exercises_EN.pdf) · [Prácticas ES](docs/Classroom_exercises_ES.pdf).

Actual screenshots captured with Chromium. The author reports successful operation of the deployed simulator; exhaustive independent browser regression remains outstanding. See [capture evidence](evidence/REL03_capture.md).

## Source recovery and licensing decision

See [final licensing decision](licensing/FINAL_DECISION.md) and [archived source index](source_provenance/README.md). Commercial use is intended to be permitted under applicable licenses. Combined-work licensing compatibility and complete preferred-source coverage remain under review.
