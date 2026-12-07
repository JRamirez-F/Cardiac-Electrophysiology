# Comprehensive user manual and scientific reference

**[Launch the live simulator](https://jramirez-f.github.io/Cardiac-Electrophysiology/)** · RC02c


## Simplified architecture of the preparation

This simulator uses a reduced 27-cell preparation designed for education and browser execution.

![Simplified model architecture](figures/model_architecture_en.svg)

The implemented sequence is:

- 1 SAN pacemaker cell,
- 1 atrial cardiomyocyte,
- 5 AV nodal cells (`AN`, `N1`, `N2`, `N3`, `NH`),
- 8 Purkinje cells (`P1`–`P8`),
- 12 ventricular cells (`V1`–`V12`).

This diagram is intentionally simple and schematic. Detailed model provenance and exact implementation choices are documented in `SCIENTIFIC_MODEL.md` and `REFERENCES.md`.


**Cardiac Electrophysiology Virtual Laboratory · RC02c · English**

## 1. What the laboratory computes

This is a numerical experiment, not a playback of precomputed physiological responses. Published ionic models specify differential equations for membrane potential, gates, concentrations and regulatory variables. In a capacitance-normalized representation, dV/dt = −(sum of ionic current densities + stimulation + coupling current density). A gating variable x commonly follows dx/dt = (x∞(V)−x)/τ(V). These are explanatory forms, not replacements for the complete model-specific equations; some currents use Goldman–Hodgkin–Katz permeation and some states use Markov transitions or concentration fluxes. The actual implementations are in `application_source/upstreamSource.js` and `engine/ionic_ph01.c`. Numerical solutions depend on initial states, parameters, time steps and coupling. Fixed intervention factors and relay delays are explicitly chosen by us; the response waveforms are computed. No clinical prediction is intended.

![Actual RC02c overview](assets/overview_en.png)

### Reading provenance

**Published** refers to the scientific foundation; **adaptation** means a project-specific equation or mapping; **numerical** refers to the solver and recording implementation. A reference supporting a model does not validate our chosen slider range, relay delay or drug transfer between tissues. The complete model source hashes are in [SOURCE_IDENTITY.csv](../licensing/SOURCE_IDENTITY.csv). Original rights remain subject to the licensing review. All adjustable interventions are listed below; fixed kinetic constants are available in the editable equations and historical registries, rather than individually claimed to be newly calibrated.

## 2. Operating the simulator

Start in English, select language in the tutorial, press Play to initialize. Wait for several complete baseline beats before making a comparison. The anatomical heart indicates electrical activation, not contraction. Pause freezes the view/advancement; Reset all clears the experiment and returns to the frozen initial preparation. Export before reset or language reload. Expand panels as needed. The current model time is not wall time. A slow computer may deliver less than the requested playback speed.

![Live recordings](assets/live.png)

## 3. Model families and derivation

### Sinoatrial node

One pacemaker cell; Fabbri human model derived from rabbit Severi, electrolyte extension and AC–cAMP–PKA donor cascade. Our integrated SAN keeps basal equations and modifies signalling couplings; provisional ICaL shift gain 0.5. Inputs are explicit concentrations, not a universal sympathetic index. Ca handling and membrane-clock dynamics interact; changing one current can alter both.

[S1 — Fabbri et al. (2017)](https://doi.org/10.1113/JP273259); [S2 — Loewe et al. (2019)](https://doi.org/10.1016/j.bpj.2019.07.037); [S3 — Linder et al. (2025)](https://doi.org/10.1113/JP287557).

### Atrial cardiomyocyte

One 42-state working atrial cell, Voigt–Heijman MMT 20251006 with Grandi ancestry. Our time-dependent adrenergic and cholinergic commands add filtered regulation; AF mode fixed at zero. Fixed intracellular K and Cl; no tissue-level atrial re-entry or AF model. Regional stimulation follows accepted SAN activation after 30 ms.

[A1 — Grandi et al. (2011)](https://doi.org/10.1161/CIRCRESAHA.111.253955); [A2 — Voigt](https://doi.org/10.1016/j.yjmcc.2013.03.011).

### Atrioventricular node

Rabbit Inada-derived AN, three N cells and NH; 145 states, 2 nS edge conductance. Native AN/NH sodium current is present; central N cells have zero coefficient for fast INa. Atrial capture triggers AN stimulation, or independent pacing can be selected. Species and topology limit interpretation. Corrected and legacy CellML archives are retained; N2 explains broader reproducibility issues, not proof that every proposed correction is used here.

[N1 — Inada et al. (2009)](https://doi.org/10.1016/j.bpj.2009.06.056); [N2 — Countering reproducibility issues in mathematical models with software engineering techniques: A case study using a one-dimensional mathematical model of the atrioventricular node (2021)](https://doi.org/10.1371/journal.pone.0254749).

### His–Purkinje system

Eight 46-state Trovato cells (MMT 20240904), coupled in a chain with 250 µm spacing; proximal four receive the relay pulse. Native model uses human Purkinje-specific kinetics and calcium handling. The chosen network and PV junction are project assumptions; no anatomical Purkinje tree or independently validated escape rhythm.

[P1 — Trovato et al. (2020)](https://doi.org/10.1016/j.yjmcc.2020.04.001).

### Ventricular cardiomyocytes

Twelve 45-state endocardial ToR-ORd-dynCl cells. Dynamic chloride is a subsequent update, not the original 2019 fixed-chloride formulation. The P/V engine integrates 908 states, with bidirectional coupling and no direct V stimulus in the normal laboratory. Endocardial-only, not transmural or whole-heart tissue.

[V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890); [V2 — Tomek et al. (2020)](https://doi.org/10.1101/2020.06.01.127043).

## 4. Every adjustable experimental parameter

Factors are retained fractions: 50% means f=0.5, not a 50% reduction in every measured current. Generic options are 25, 50, 75, 90, 100, 125, 150, 200%; 100% is native. Regional Apply commits that region; Apply all commits all staged controls. Other staged selections remain pending. Current units in the source are model-specific; numeric coefficients below are native code values, not harmonized conductance units.

![Intervention panel](assets/interventions_en.png)

### Sinoatrial node

[S1 — Fabbri et al. (2017)](https://doi.org/10.1113/JP273259); [S2 — Loewe et al. (2019)](https://doi.org/10.1016/j.bpj.2019.07.037); [S3 — Linder et al. (2025)](https://doi.org/10.1113/JP287557)

**INa (`fac_SAN_0`)** — Fast sodium current: regenerative depolarization and excitability; reduction can impair propagation.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `i_Na.g_Na = 0.0223 × f`.

**ICaL (`fac_SAN_1`)** — L-type calcium current: inward current during depolarization, plateau and calcium entry; particularly important for nodal excitation.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `i_CaL.P_CaL = 0.5046812 × f`.

**IKr (`fac_SAN_2`)** — Rapid delayed rectifier K⁺ current: outward repolarizing current; reduction can prolong repolarization.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `i_Kr.g_Kr = 0.004989099 × sqrt(Ko/5.4) × f`.

**IKs (`fac_SAN_3`)** — Slow delayed rectifier K⁺ current: contributes to repolarization reserve; effect depends strongly on rate and model.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `i_Ks.g_Ks_ = 0.000863714 × f`.

**ISO (nM) (`iso`)** — Isoproterenol, β-adrenergic agonist; stimulates cAMP-dependent regulation of pacemaking. This is a model agonist concentration, not a systemic dose.

Default / options / units: 0 / 0, 10, 100, 1000 / nM.

Implemented mapping: `Rate_modulation_experiments.Iso_cas → u[0]; cAMP.kiso`.

**ACh (nM) (`ach`)** — Acetylcholine command; changes muscarinic signalling and GIRK/IKACh. Slower pacemaking may result.

Default / options / units: 0 / 0, 10, 100, 1000 / nM.

Implemented mapping: `Rate_modulation_experiments.ACh_cas → u[1]; cAMP.kach and donor IKACh`.

**K⁺ outside (mM) (`ko`)** — Extracellular potassium alters reversal potential, current amplitudes and availability through resting voltage; effects can be non-monotonic.

Default / options / units: 5.4 / 3.2, 3.5, 5.4, 7 / mM.

Implemented mapping: `Ionic_values.Ko → u[2]`.

**Ca²⁺ outside (mM) (`cao`)** — Extracellular calcium alters driving force, influx and calcium-dependent feedback; not intracellular calcium or a global bath.

Default / options / units: 1.8 / 1.2, 1.8, 2.4 / mM.

Implemented mapping: `Ionic_values.Cao → u[3]`.


### Atrial cardiomyocyte

[A1 — Grandi et al. (2011)](https://doi.org/10.1161/CIRCRESAHA.111.253955); [A2 — Voigt](https://doi.org/10.1016/j.yjmcc.2013.03.011)

**INa (`fac_Atrium_0`)** — Fast sodium current: regenerative depolarization and excitability; reduction can impair propagation.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `ina.gNa = 23 × f`.

**ICaL (`fac_Atrium_1`)** — L-type calcium current: inward current during depolarization, plateau and calcium entry; particularly important for nodal excitation.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `ical.scale = (1 + 0.5 β) × f`.

**IKr (`fac_Atrium_2`)** — Rapid delayed rectifier K⁺ current: outward repolarizing current; reduction can prolong repolarization.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `ikr.gKr = 0.035 × f`.

**IKs (`fac_Atrium_3`)** — Slow delayed rectifier K⁺ current: contributes to repolarization reserve; effect depends strongly on rate and model.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `iks.gKs_base = 0.0035 × f; gKs = (1 + AF + 2β) × gKs_base`.

**β drive (%) (`abeta`)** — Normalized adrenergic command, not agonist concentration. ICaL, IKs, IKur, Na/K pump, SERCA, RyR and troponin-C targets.

Default / options / units: 0 / 0, 25, 50, 75, 100 / %.

Implemented mapping: `mode.beta_command → u[0]; dβ/dt=(command−β)/5000 ms`.

**IKACh target (%) (`achatr`)** — Target activation of the cholinergic K⁺ pathway, not percent current block; actual conductance also depends on voltage, Na⁺ and K⁺.

Default / options / units: 0 / 0, 9.1, 33.3, 50, 80, 90.9 (internal: 0, .0125, .0625, .125, .5, 1.25) / % target / internal CCh command.

Implemented mapping: `ikach.cch_command → u[1]; dC/dt=(command−C)/1000 ms; activation C/(C+0.125)`.

**K⁺ outside (mM) (`ako`)** — Extracellular potassium alters reversal potential, current amplitudes and availability through resting voltage; effects can be non-monotonic.

Default / options / units: 5.4 / 3.2, 2.5, 3.5, 5.4, 7, 9 / mM.

Implemented mapping: `ion.K_o → u[4]`.

**Ca²⁺ outside (mM) (`acao`)** — Extracellular calcium alters driving force, influx and calcium-dependent feedback; not intracellular calcium or a global bath.

Default / options / units: 1.8 / .9, 1.2, 1.8, 2.4, 3 / mM.

Implemented mapping: `ion.Ca_o → u[5]`.

**Na⁺ outside (mM) (`anao`)** — Extracellular sodium alters sodium driving force and exchange/pump-related terms in the atrial equations.

Default / options / units: 140 / 120, 130, 140, 150, 160 / mM.

Implemented mapping: `ion.Na_o → u[6]`.


### Atrioventricular node

[N1 — Inada et al. (2009)](https://doi.org/10.1016/j.bpj.2009.06.056); [N2 — Countering reproducibility issues in mathematical models with software engineering techniques: A case study using a one-dimensional mathematical model of the atrioventricular node (2021)](https://doi.org/10.1371/journal.pone.0254749)

**INa (`fac_AVN_0`)** — Fast sodium current: regenerative depolarization and excitability; reduction can impair propagation.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `PH.AVN[0]: AN/NH native coefficient 5e-7 × f; N1–N3 zero`.

**IKr (`fac_AVN_2`)** — Rapid delayed rectifier K⁺ current: outward repolarizing current; reduction can prolong repolarization.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `PH.AVN[2]: AN 0.0015, N1–N3 0.0035, NH 0.002, each × f`.

**Input source (`avnMode`)** — Follow uses accepted atrial capture; paced disconnects that input and delivers independent AN pulses. It does not impose ventricular capture.

Default / options / units: Atrial capture / Atrial capture, Independent pacing / mode.

Implemented mapping: `avnMode: follow / paced`.

**Lab BCL (ms) (`avnBCL`)** — Basic cycle length of independent AN stimulation; inactive in follow mode. Short cycles test recovery and conduction.

Default / options / units: 825 / 825, 325, 225, 190, 175, 150 / ms.

Implemented mapping: `avnBCL; nextAVNStim increment in paced mode`.

**ACh (µM) (`avnAch`)** — Acetylcholine in native AVN formulation; differs in units and signalling from SAN and atrial inputs.

Default / options / units: 0 / 0, 0.05, 0.1, 0.2, 0.35, 0.5, 1 / µM.

Implemented mapping: `AVN inputs u[0]`.

**gCaL (% native) (`avnG`)** — Native L-type calcium conductance scale; changes calcium-dependent depolarization and conduction. Can cause sustained failure, not a predefined block pattern.

Default / options / units: 100 / 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100, 105, 110, 115, 120, 125, 130, 135, 140, 145, 150, 155, 160, 165, 170, 175, 180, 185, 190, 195, 200 / %.

Implemented mapping: `AVN inputs u[1]; AN 0.0185, N1–N3 0.009, NH 0.021 × u[1] × PH.AVN[1]`.

**K⁺ outside (mM) (`avnK`)** — Extracellular potassium alters reversal potential, current amplitudes and availability through resting voltage; effects can be non-monotonic.

Default / options / units: 5.4 / 3.2, 3, 4, 5.4, 7, 9 / mM.

Implemented mapping: `AVN inputs u[2]`.


### His–Purkinje system

[P1 — Trovato et al. (2020)](https://doi.org/10.1016/j.yjmcc.2020.04.001)

**INa (`fac_Purkinje_0`)** — Fast sodium current: regenerative depolarization and excitability; reduction can impair propagation.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `pp[2]; ina.gNa = 39.4572 × f`.

**ICaL (`fac_Purkinje_1`)** — L-type calcium current: inward current during depolarization, plateau and calcium entry; particularly important for nodal excitation.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `pp[3]; ical.PCa scaling`.

**IKr (`fac_Purkinje_2`)** — Rapid delayed rectifier K⁺ current: outward repolarizing current; reduction can prolong repolarization.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `pp[4]; ikr.gKr = 0.0342 × f`.

**IKs (`fac_Purkinje_3`)** — Slow delayed rectifier K⁺ current: contributes to repolarization reserve; effect depends strongly on rate and model.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `pp[7]; iks.gKs = 0.0029 × f`.

**INaL (`fac_Purkinje_4`)** — Late sodium current: sustained inward component during the AP; increase can prolong the plateau.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `pp[8]; inal.gNaL = 0.0189 × f`.

**K⁺ outside (mM) (`pK`)** — Extracellular potassium alters reversal potential, current amplitudes and availability through resting voltage; effects can be non-monotonic.

Default / options / units: 5.4 / 3.2, 3.5, 4, 5.4, 7, 9 / mM.

Implemented mapping: `pp[0]`.

**Ca²⁺ outside (mM) (`pCa`)** — Extracellular calcium alters driving force, influx and calcium-dependent feedback; not intracellular calcium or a global bath.

Default / options / units: 1.8 / 1.2, 1.8, 2.4 / mM.

Implemented mapping: `pp[1]`.


### Ventricular cardiomyocytes

[V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890); [V2 — Tomek et al. (2020)](https://doi.org/10.1101/2020.06.01.127043)

**INa (`fac_Ventricle_0`)** — Fast sodium current: regenerative depolarization and excitability; reduction can impair propagation.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `vp[2] = 11.7802 × f; INa.GNa`.

**ICaL (`fac_Ventricle_1`)** — L-type calcium current: inward current during depolarization, plateau and calcium entry; particularly important for nodal excitation.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `vp[3] = 0.000083757 × f; ICaL.PCa_b`.

**IKr (`fac_Ventricle_2`)** — Rapid delayed rectifier K⁺ current: outward repolarizing current; reduction can prolong repolarization.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `vp[1] = 0.0321 × f; IKr.GKr_b`.

**IKs (`fac_Ventricle_3`)** — Slow delayed rectifier K⁺ current: contributes to repolarization reserve; effect depends strongly on rate and model.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `vp[4] = f; native IKs.GKs_b 0.0011`.

**INaL (`fac_Ventricle_4`)** — Late sodium current: sustained inward component during the AP; increase can prolong the plateau.

Default / options / units: 100 / 25, 50, 75, 90, 100, 125, 150, 200 / % native.

Implemented mapping: `vp[5] = f; native INaL.GNaL_b 0.0279`.

**K⁺ outside (mM) (`vK`)** — Extracellular potassium alters reversal potential, current amplitudes and availability through resting voltage; effects can be non-monotonic.

Default / options / units: 5 / 3.2, 3.5, 4, 5, 7, 9 / mM.

Implemented mapping: `vp[0]`.

## 5. Autonomic signalling in detail

The SAN implements a signalling extension informed by [S3 — Linder et al. (2025)](https://doi.org/10.1113/JP287557); [S4 — Behar & Yaniv (2016)](https://doi.org/10.1152/ajpheart.00076.2016). ISO and ACh affect cAMP/GIRK-dependent regulation; the exact coupling is the project adaptation, including the provisional ICaL shift gain. In the atrium, our filtered beta variable β approaches its command exponentially with τ=5000 ms. The static targets are based on the Grandi author code, with project-specific dynamic interpolation. At β=1, with AF=0 and all experimental factors native: ICaL scale 1.5, voltage arguments shifted by +3 mV; IKs and IKur conductance ×3, IKs voltage argument +40 mV; Na/K pump intracellular Na affinity parameter KmNai 11→8.25 mM; SERCA Kmf 0.000615→0.0003075 mM; RyR activation coefficient ×2; troponin-C off-rate ×1.5. These are equation parameters, not guarantees that each current changes by the same ratio. Cholinergic state C approaches its command with τ=1000 ms; activation C/(C+0.125). ACh input in AVN is native-model-specific and not interchangeable with either command. See the [archived target mapping](../registries/historical_model_registries/Atrial_beta_mapping.json) and [A1 — Grandi et al. (2011)](https://doi.org/10.1161/CIRCRESAHA.111.253955); [A2 — Voigt](https://doi.org/10.1016/j.yjmcc.2013.03.011).

## 6. Fixed pharmacological profiles

Select Pharmacology, choose one profile, Apply / washout. Factors multiply native conductances/permeabilities at a shared numerical boundary, preserving the current ionic state. Restore before applying another profile. The profiles are acute, not kinetic binding models, and concentration values below are historical reference probes, NOT UI doses or clinical exposures. For simple pore block, retained fraction f=1/(1+(C/IC50)^h), with h=1 in the candidate registry. The exact final regional matrix is provided below; unlisted entries remain unity. Model-specific conductance differences mean equal factors need not produce equal physiological effects.

### Mexiletine

Tomek 2019 Fig. 5C; 10 µM historic V probe. A INa 0.95 and P late block are project transfer assumptions. [V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890).

- Atrial cardiomyocyte: INa ×0.95
- His–Purkinje system: INaL ×0.46
- Ventricular cardiomyocytes: ICaL ×0.8, IKr ×0.91, INaL ×0.46

### Dofetilide

Tomek 2019 Fig. 4A/B; 0.1 µM historic V probe. A/P 0.5 are regional approximations, V 0.15 is outside generic UI range. [V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890).

- Atrial cardiomyocyte: IKr ×0.5
- His–Purkinje system: IKr ×0.5
- Ventricular cardiomyocytes: IKr ×0.15

### Lidocaine

10 µM illustrative; IC50 INa 44, INaL 10.79 µM cited in Tomek appendix via Passini/Crumb; A INa 0.95 is project choice. [V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890).

- Atrial cardiomyocyte: INa ×0.95
- His–Purkinje system: INa ×0.814815, INaL ×0.519
- Ventricular cardiomyocytes: INa ×0.814815, INaL ×0.519

### Flecainide

44 µM illustrative; IC50 INa 127, INaL 44 µM from Nagatomo as cited in Tomek; cross-region transfer approximate. [V1 — Tomek et al. (2019)](https://doi.org/10.7554/eLife.48890).

- Atrial cardiomyocyte: INa ×0.74269
- His–Purkinje system: INa ×0.74269, INaL ×0.5
- Ventricular cardiomyocytes: INa ×0.74269, INaL ×0.5

### Quinidine

Trovato 2022 Table 1, 3 µM; IC50 INa 35, ICaL 2.9, IKr 1.26 µM. Ito candidate omitted in integrated engine. [D1 — Trovato et al. (2022)](https://doi.org/10.3389/ftox.2022.992650).

- Atrial cardiomyocyte: INa ×0.921053, ICaL ×0.491525, IKr ×0.295775
- His–Purkinje system: INa ×0.921053, ICaL ×0.491525, IKr ×0.295775
- Ventricular cardiomyocytes: INa ×0.921053, ICaL ×0.491525, IKr ×0.295775

### Verapamil

Trovato 2022 Table 1, 0.1 µM; IC50 INa 29, ICaL 0.2, IKr 0.6 µM. SAN 0.9 and AVN 0.85 ICaL are project adjustments after testing, not published nodal IC50. Ito omitted. [D1 — Trovato et al. (2022)](https://doi.org/10.3389/ftox.2022.992650).

- Sinoatrial node: ICaL ×0.9
- Atrial cardiomyocyte: ICaL ×0.666667
- Atrioventricular node: ICaL ×0.85
- His–Purkinje system: INa ×0.996564, ICaL ×0.666667, IKr ×0.857143
- Ventricular cardiomyocytes: INa ×0.996564, ICaL ×0.666667, IKr ×0.857143

## 7. Pathophysiology and expected interpretation

These profiles are deliberately reduced parameter perturbations. They are not mutation-specific or patient-specific models. The disease label names a mechanism, not a programmed waveform or clinical diagnosis.

| Profile | Actual intervention | What to investigate |
|---|---|---|
| LQT2-like | P/V IKr ×0.5 | Loss of repolarization reserve; longer APD in DS02 |
| LQT3-like | P/V INaL ×2 | Sustained inward current; longer APD |
| SQT1-like | P/V IKr ×1.5 | Faster repolarization; not a specific KCNH2 gating mutation |
| Hyperkalemia | All five external K commands 7 mM | Depolarized baseline, sodium availability and APD |
| Hypokalemia | All five external K commands 3.2 mM | More negative baseline and prolonged APD in tested preparation |
| Sinus bradycardia | SAN ICaL ×0.9 | Reduced spontaneous rate; not a general model of sinus disease |
| Progressive AV impairment | AVN ICaL ×0.75 | Delay then possible sustained failure, no prescribed conduction ratio or validated escape rhythm |

Project-selected factors, informed by model physiology ([V1](https://doi.org/10.7554/eLife.48890), [N1](https://doi.org/10.1016/j.bpj.2009.06.056)); the precise percentages were screened locally, not taken as mutation-specific literature values. See [Validation](VALIDATION.md) for quantitative historical evidence. DS02 V1 mean APD90: control 285.20 ms, LQT2 379.29, LQT3 360.89, SQT1 229.90, hyperkalemia 230.72, hypokalemia 363.53; these are archived short-screen results, not guaranteed final UI outputs. LQT1 was deferred because tested IKs reductions had limited effect. Calcium disturbances were not retained as global presets because regional coverage is incomplete. Long-term equilibration and extreme combinations are not validated.

## 8. Recordings, measurements and comparison

![AP comparator](assets/ap_en.png)

The main traces report voltage (mV); calcium records are model-specific cytosolic values, not fluorescence. Atrial extra INa, ICaL, IKur, IKACh and AVN ICaL, IKACh, IKr, INaCa are current densities (pA/pF); AVN Cai is nM. Inspect available regional labels and units. P and V nodes are positions along computational chains, not named anatomical subregions. Activation markers denote detected voltage crossings, not stimulus onset. Readouts use snapshots; a cursor selects the nearest preceding retained snapshot. A/B cursors permit relative timing and amplitude measurements; use matching axes and report resolution.

AP comparison requires two adjacent eligible events. First control is a complete pre-intervention beat; capture last beat obtains the latest complete beat within the latest condition. The extraction requires at least 40 ms preceding activation, adjacent events at least 80 ms apart, and at least 20 sampled points; it retains up to 300 ms pre-event history. Baseline is minimum pre-event voltage, peak maximum in −3 to +100 ms, maximum sampled slope in −20 to +30 ms. APD90-like value is time from activation alignment (zero) to first downward crossing of baseline + 0.1×(peak−baseline) after peak, interpolated between adjacent samples, only when peak−baseline >10 mV. This is operational, not a threshold-to-repolarization standard; missing crossings are unavailable, not zero. Sample spacing 0.2 ms limits upstroke estimates. Pre-event history may contain earlier cycles. Report the exact definition, cell, profile and cycle length.

![ECG comparator](assets/ecg_en.png)

## 9. ECG: an observation model implemented in this project

Raw E(t)=0.01[V1(t)−V12(t)]+0.0012[A(t)−A(t−30 ms)]. Voltages in mV; result arbitrary units. The second atrial term assumes an effective spatial delay; the two ventricular endpoints represent a reduced voltage gradient. This is not a physical torso/lead-field solution or clinical Lead II. Refined and Soft smooth only the atrial term with a symmetric Gaussian kernel (σ=8 or 12 ms, ±3σ); the ventricular term is unchanged. Up to 36 ms computed lookahead avoids intentional time shifts; the beginning of a recording has limited history. Display scale is 0.92458 mV-equivalent/a.u. from a frozen healthy peak, not calibration against patient voltage. QRS is narrow because the chain is short; ST may remain non-isoelectric due to plateau gradients; P and T morphologies are approximate. Direct conduction-system ECG contributions omitted. Two complete cycles need three atrial boundaries; choose atrial depolarization alignment when studying block; ventricular alignment requires an available ventricular event. No waveform stretching. Compare timings at same signal mode and time scale; do not infer clinical QT/PR thresholds.

## 10. Fixed numerical and coupling settings

| Setting | RC02c implementation / interpretation |
|---|---|
| SAN | RK4, cap 20 µs; model time in seconds |
| Atrium | RK4, 5 µs maximum; analytic exprel singularity treatment |
| AVN | RK4, 10 µs maximum, retry with half steps; 145 states |
| P/V | Lawson integrating-factor RK4 method 2, selected gates transformed; remaining states ordinary RK4; max 0.04 ms, faster caps and rate-based restrictions; admissibility halving |
| P/V coupling | 250 µm spacing; P capacitance 399.1393461825 pF, V 153.3576 pF; internal conductances calculated as C×0.9/0.0625 (P) or C×0.1171/0.0625 (V); junction 100 nS |
| SAN→A | Accepted crossing +30 ms; event relay, not electrotonic continuity |
| A→AN | Accepted atrial event; −2 nA, 1 ms AN pulse |
| NH→P | Matched accepted NH crossing +20 ms; −66 A/F, 2 ms, first four P cells |
| Sampling | 0.2 ms Float64 records; 8 ms worker batch; 8 ms inspector snapshots; integration steps distinct |
| Seed | Frozen state arrays restored by Reset; not an adjustable random seed |

Source: editable worker and solver code in this package; scientific reference environment Myokit [M1](https://doi.org/10.1016/j.pbiomolbio.2015.12.008). Browser engines are not Myokit. Neither the network design nor numerical settings should be attributed to the original papers as if published there. See [BUILD.md](../BUILD.md), [Scientific architecture](SCIENTIFIC_MODEL.md) and [validation](VALIDATION.md). Exact binary/HTML rebuild establishes implementation identity, not physiological validity.

## 11. Reproducible experiments and interpretation

For each run, reset, choose the cell and recording mode, wait for eligible control, note baseline cycle length, apply one parameter or profile, record actual commit time and exposure duration, allow enough complete cycles, capture, export CSV and diagnostics, and save settings. For independent comparisons reset rather than assume washout resets intracellular state. Settings JSON stores commands, not state; exported CSV has retained samples only, not the complete solver state. Compare actual measured responses against the hypothesis, not a memorized expected curve. If an event fails to propagate, inspect upstream and downstream recordings before concluding block. If the solver stops, record settings, browser, diagnostics and version; do not interpret a numerical failure as pathology. See [limitations](LIMITATIONS.md) and [classroom exercises](CLASSROOM_EXERCISES.md).

## 12. Display and acquisition control index

| ID | Options (English UI / source) | Meaning |
|---|---|---|
| `speed` | 0.1×, 0.2×, 0.25×, 0.5×, 1×, Max · hardware limited | Requested simulated/wall speed, not integration step |
| `recording` | Left-to-right sweep, Rolling window | Sweep or trailing rolling window |
| `timebase` | 20 ms, 100 ms, 500 ms, 1 s, 3.3 s, 10 s, 30 s, 1 min, 2 min, 5 min, Fit recording, Custom… | Visible duration, not computed duration |
| `displayRefresh` | Auto (15–30 fps), 30 fps, 15 fps · Eco | Drawing frequency only |
| `traceHeight` | Compact, Normal, Tall | Visual height only |
| `voltageScale` | Fixed, Auto | Fixed/automatic axis bounds |
| `historyBudget` | 64 MiB, 128 MiB, 256 MiB, 512 MiB, Entire session (RAM; caution) | RAM retention budget; 0 unbounded |
| `compareCell` | SAN, A, AN, N1, N2, N3, NH, P1, P2, P3, P4, P5, P6, P7, P8, V1, V2, V3, V4, V5, V6, V7, V8, V9, V10, V11, V12 | Cell whose complete AP is compared |
| `sanExtra` | None, Cytosolic Ca²⁺ | Optional cytosolic calcium |
| `atrialExtra` | None, Cytosolic Ca²⁺, INa (pA/pF), ICaL (pA/pF), IKur (pA/pF), IKACh (pA/pF) | Optional calcium/current trace |
| `avnView` | AN, N1, N2, N3, NH, All five cells | Select AVN cell or overlay |
| `avnCell` | AN, N1, N2, N3, NH | AVN cell for extra trace |
| `avnSignal` | None, ICaL (pA/pF), IKACh (pA/pF), IKr (pA/pF), INaCa (pA/pF), Cai (nM) | AVN extra variable |
| `pNode` | P1 · proximal, P2, P3, P4, P5, P6, P7, P8 · junction | Purkinje recording node |
| `pExtra` | None, Cytosolic Ca²⁺ | Optional calcium |
| `vNode` | V1 · junction, V2, V3, V4, V5, V6, V7, V8, V9, V10, V11, V12 · distal | Ventricular recording node |
| `ventExtra` | None, Cytosolic Ca²⁺ | Optional calcium |
| `ecgMode` | Raw, Refined · σ 8 ms, Soft · σ 12 ms | Observation filtering, not ionic dynamics |
| `ecgAlign` | Atrial activation, Ventricular activation | Temporal reference for ECG comparison |
| `drugProfile` | No drug / washout, Mexiletine, Dofetilide, Lidocaine, Flecainide (approx.), Quinidine (approx.), Verapamil (approx.) | Staged named profile |
| `dsProfile` | Healthy condition, LQT2-like, LQT3-like, SQT1-like, Hyperkalemia, Hypokalemia, Sinus bradycardia, Progressive AV conduction impairment | Staged disease profile |

Additional controls: Play/Pause (global, repeated per panel), Reset all, Tutorial, fullscreen, custom seconds and Set, Inspect AP (latest distal V activation while integration continues), zoom ±, pan earlier/later, Live, Fit recording, Cursors A/B/Clear, activation markers, chain visibility, glow intensity (display only), export recording and diagnostics, Capture last beat, ECG shading/overlay and Expand, Capture last 2 cycles, regional/global Apply, washout/restore, Save/Load settings JSON. The language selector reloads the interface. Hidden file input is used for configuration import. Display settings do not change ionic kinetics.

## 13. Scientific references

- **S1.** Fabbri et al. (2017), Computational analysis of the human sinus node action potential: model development and effects of mutations. [DOI](https://doi.org/10.1113/JP273259).
- **S2.** Loewe et al. (2019), Hypocalcemia-Induced Slowing of Human Sinus Node Pacemaking. [DOI](https://doi.org/10.1016/j.bpj.2019.07.037).
- **S3.** Linder et al. (2025), Sympathetic stimulation can compensate for hypocalcaemia-induced bradycardia in human and rabbit sinoatrial node cells. [DOI](https://doi.org/10.1113/JP287557).
- **S4.** Behar & Yaniv (2016), Dynamics of PKA phosphorylation and gain of function in cardiac pacemaker cells: a computational model analysis. [DOI](https://doi.org/10.1152/ajpheart.00076.2016).
- **A1.** Grandi et al. (2011), Human atrial action potential and Ca2+ model: sinus rhythm and chronic atrial fibrillation. [DOI](https://doi.org/10.1161/CIRCRESAHA.111.253955).
- **A2.** Voigt, Heijman et al. (2013), Impaired Na+-dependent regulation of acetylcholine-activated inward-rectifier K+ current modulates action potential rate dependence in patients with chronic atrial fibrillation. [DOI](https://doi.org/10.1016/j.yjmcc.2013.03.011).
- **N1.** Inada et al. (2009), One-dimensional mathematical model of the atrioventricular node including atrio-nodal, nodal, and nodal-his cells. [DOI](https://doi.org/10.1016/j.bpj.2009.06.056).
- **N2.** Countering reproducibility issues in mathematical models with software engineering techniques: A case study using a one-dimensional mathematical model of the atrioventricular node (2021). [DOI](https://doi.org/10.1371/journal.pone.0254749).
- **P1.** Trovato et al. (2020), Human Purkinje in silico model enables mechanistic investigations into automaticity and pro-arrhythmic abnormalities. [DOI](https://doi.org/10.1016/j.yjmcc.2020.04.001).
- **V1.** Tomek et al. (2019), Development, calibration, and validation of a novel human ventricular myocyte model in health, disease, and drug block. [DOI](https://doi.org/10.7554/eLife.48890).
- **V2.** Tomek et al. (2020), ToR-ORd-dynCl update (preprint). [DOI](https://doi.org/10.1101/2020.06.01.127043).
- **D1.** Trovato et al. (2022), Cross clinical-experimental-computational qualification of in silico drug trials on human cardiac Purkinje cells for proarrhythmia risk prediction. [DOI](https://doi.org/10.3389/ftox.2022.992650).
- **M1.** Clerx et al. (2016), Myokit: A simple interface to cardiac cellular electrophysiology. [DOI](https://doi.org/10.1016/j.pbiomolbio.2015.12.008).

Additional ancestry and source repository links: [REFERENCES.md](REFERENCES.md). Secondary drug IC50 citations are traced through the primary model appendix; exact secondary bibliographic details remain flagged rather than invented. Full native equation constants are not individually interpreted here; see [historical registries](../registries/historical_model_registries/README.md) and executable source. Independent validation and error reports are welcome.

## Published findings and experimental protocols


**Evidence terminology.** Qualitatively reproduced = archived numerical experiment agrees with the direction of a published effect. This is not independent experimental validation, a quantitative replication, or a fresh run of RC02c. Proposed = protocol available but no dedicated confirming result inspected. Historical model versions and acute exposure windows differ from published preparations.

| Reference and finding | Evidence from development | RC02c protocol |
|---|---|---|
| [Loewe et al., 2019](https://doi.org/10.1016/j.bpj.2019.07.037): low extracellular calcium slows SAN pacemaking | **Qualitatively reproduced**, SAN-INTEGRATED-0.3: late exposure rate 72.76 → 46.34 bpm at 1.2 mM Ca | Reset; SAN Ca outside 1.8 → 1.2 mM, ISO 0; apply SAN changes; measure complete SAN cycles. |
| [Linder et al., online 2025](https://doi.org/10.1113/JP287557): sympathetic compensation for hypocalcaemia | **Qualitatively reproduced**, SAN-INTEGRATED-0.3: 46.34 bpm with low Ca alone vs 107.01 bpm with low Ca + ISO 100 nM; basal 72.76 bpm. Compensation overshoots basal rate, not exact restoration. | Independent runs at 1.8 mM / ISO 0, 1.2 mM / ISO 0, and 1.2 mM / ISO 10, 100 or 1000 nM. Apply SAN changes and compare cycle lengths. |
| [Tomek et al., 2019](https://doi.org/10.7554/eLife.48890), drug-block experiments (Fig. 5): mexiletine | **Qualitatively reproduced**, PH03c2b2a native coupled preparation: representative V1 APD90 crossing 285.06 → 264.06 ms, acute exposure | Reset; capture baseline V1, select Mexiletine in pharmacology, apply, capture complete exposure beat. Regional profile in RC02c differs from historical ventricle-only block. |
| [Tomek et al., 2019](https://doi.org/10.7554/eLife.48890), dofetilide/IKr block | **Qualitatively reproduced** for AP prolongation, PH03c2b2a: 285.06 → 375.40 ms. Not a reproduction of their slow-pacing EAD protocol. | Select Dofetilide, compare V1 APD90-like measurement at matched exposure duration. Do not infer EADs or torsade risk. |

Evidence: [SAN late and acute windows](../evidence/SAN_03_validation_metrics.csv), [SAN model validation summary](../evidence/SAN_03_validation_summary.json), [native drug screen](../evidence/PH03c2b2a_summary.json) (second exposure event in V1). Drug factors: [current registry](../registries/drug_factors.json). The historical SAN validation tested separate conditions, not sequential addition within one exposure; use independent resets to compare. Integrated DS02 low-Ca screening produced no SAN events in its short window, so final integrated compensation must be measured, not presumed. If no complete beat, report no measurable cycle length rather than zero bpm or solver failure. Allow sufficient simulated time for signalling/ionic adaptation; published equilibration and drug pacing protocols are not exactly reproduced by the interactive controls. All observations are numerical model outputs.

## Proposed experiment: reciprocal Purkinje–ventricular loading

At P8–V1, I = 100 nS × (V_P8 − V_V1). Equal and opposite junction currents enter the two membrane equations, divided by their respective capacitances. V1 voltage can affect P8 and, through continuous coupling, other Purkinje cells. In contrast, the NH→P relay has no retrograde electrotonic path into AVN.

1. Reset; capture baseline P8 and V1 action potentials. Record cycle length, APD90-like values and P8→V1 activation delay (cursor or CSV).
2. In Experimental interventions set ventricular IKr to 50% (`fac_Ventricle_2 = 0.5`), leave Purkinje IKr at 100%, apply ventricular changes only. The intervention affects all twelve ventricular cells, not V1 selectively; junction conductance stays 100 nS.
3. Compare P8, P1 and V1 at matched exposure duration and cycle length. Repeat with ventricular IKr 150% and independent reset; export CSV and diagnostics. A change in P8 despite unchanged P ionic factors supports reciprocal loading in the model. A null result is informative. No new evidence claimed here.

