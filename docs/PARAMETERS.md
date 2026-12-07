# Parameter reference

For the extensive, source-linked reference, see [English](COMPREHENSIVE_MANUAL_EN.md) or [Español](COMPREHENSIVE_MANUAL_ES.md), and the [37-control registry](../registries/parameter_reference_bilingual.csv).

## Experimental controls

All factors are retained fractions relative to native values, shown as percentages. Generic options: 25, 50, 75, 90, 100, 125, 150, 200%. AVN ICaL uses its separate native conductance scale (25–200% in 5% steps, as verified in the HTML options). Not every model implements every target. AVN INa is partial, reflecting its specific cell types.

| Region | Conductance controls | Other inputs |
|---|---|---|
| SAN | INa, ICaL, IKr, IKs | ISO and ACh model concentrations, extracellular K⁺ and Ca²⁺ |
| Atrium | INa, ICaL, IKr, IKs | Normalized β drive, carbachol/IKACh command, extracellular K⁺, Ca²⁺, Na⁺ |
| AVN | INa (partial), ICaL, IKr | ACh, extracellular K⁺, atrial capture / independent pacing, cycle length |
| Purkinje | INa, ICaL, IKr, IKs, INaL | Extracellular K⁺ and Ca²⁺ |
| Ventricle | INa, ICaL, IKr, IKs, INaL | Extracellular K⁺ |

Native extracellular K⁺ is 5.4 mM for SAN/A/AVN/P, 5.0 mM for V. Calcium and sodium controls are regional, not whole-heart. Autonomic commands are not interchangeable across regions. Exact UI options and selected defaults are extracted in [experimental_controls.json](../registries/experimental_controls.json). Inspect the source model mapping before interpreting internal commands as physical concentrations. Combined settings are exploratory.

## Fixed drug profiles

The exact matrix is in [drug_factors.json](../registries/drug_factors.json). All factors not listed are 1. Fixed acute regional block approximations; no binding kinetics, use dependence, drug metabolism, dose mapping or clinical prediction. Cross-region transfer and verapamil nodal factors are illustrative. Ito scaling is not implemented in the integrated drug layer.

| Drug | Non-unity factors (retained) |
|---|---|
| Mexiletine | Atrium: INa 0.95; Purkinje: INaL 0.46; Ventricle: ICaL 0.8, IKr 0.91, INaL 0.46 |
| Dofetilide | Atrium: IKr 0.5; Purkinje: IKr 0.5; Ventricle: IKr 0.15 |
| Lidocaine | Atrium: INa 0.95; Purkinje: INa 0.814815, INaL 0.519; Ventricle: INa 0.814815, INaL 0.519 |
| Flecainide | Atrium: INa 0.74269; Purkinje: INa 0.74269, INaL 0.5; Ventricle: INa 0.74269, INaL 0.5 |
| Quinidine | Atrium: INa 0.921053, ICaL 0.491525, IKr 0.295775; Purkinje: INa 0.921053, ICaL 0.491525, IKr 0.295775; Ventricle: INa 0.921053, ICaL 0.491525, IKr 0.295775 |
| Verapamil | SAN: ICaL 0.9; Atrium: ICaL 0.666667; AVN: ICaL 0.85; Purkinje: INa 0.996564, ICaL 0.666667, IKr 0.857143; Ventricle: INa 0.996564, ICaL 0.666667, IKr 0.857143 |

Historical source registries are included for reference; they describe earlier isolated-cell candidate settings, not the final regional matrix. Dofetilide V IKr 0.15 is a named exception outside generic control options. Restore native settings before applying another drug or pathology.

## Pathophysiology

| Profile | Perturbation | Interpretation |
|---|---|---|
| LQT2-like | P/V IKr 0.5 | Delayed repolarization |
| LQT3-like | P/V INaL 2 | Delayed repolarization |
| SQT1-like | P/V IKr 1.5 | Shortened AP |
| Hyperkalemia | Global K⁺ 7 mM | Altered excitability and repolarization |
| Hypokalemia | Global K⁺ 3.2 mM | Hyperpolarization and prolonged repolarization in tested preparation |
| Sinus bradycardia | SAN ICaL 0.9 | Reduced automaticity |
| Progressive AV conduction impairment | AVN ICaL 0.75 | Delay can progress to sustained conduction failure |

LQT1, global calcium disorders and intermittent second-degree AV block were screened but deferred. No stable escape-rhythm or mutation-specific model is validated. The clinical interpretation of the ECG is explicitly out of scope.
