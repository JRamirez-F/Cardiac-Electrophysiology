# Scientific references and source registry

## Core models

1. Fabbri A, Fantini M, Wilders R, Severi S. Computational analysis of the human sinus node action potential: model development and effects of mutations. *J Physiol* (2017). https://doi.org/10.1113/JP273259 . Foundational SAN model; later Loewe–Lutz–Fabbri–Severi implementation: https://models.physiomeproject.org/e/7cd . Archived SAN registry identifies Loewe et al. DOI https://doi.org/10.1016/j.bpj.2019.07.037 and Linder et al. DOI https://doi.org/10.1113/JP287557; exact source revision matching remains open.
2. Voigt N, Heijman J, et al. Human atrial AP model (2013 model repository designation). https://models.cellml.org/e/80e/voigt-heijman-2013-pmr.cellml/view . The archived MMT v20251006 identifies Voigt, Heijman et al., Impaired Na+-dependent regulation of acetylcholine-activated inward-rectifier K+ current modulates action potential rate dependence in patients with chronic atrial fibrillation, J Mol Cell Cardiol 61 (2013), 142–152, https://doi.org/10.1016/j.yjmcc.2013.03.011.
3. Grandi E, et al. Human atrial action potential and Ca²⁺ model (2011). https://doi.org/10.1161/CIRCRESAHA.111.253955 ; https://models.cellml.org/e/596 . Foundational atrial ionic and calcium handling model.
4. Inada S, Hancox JC, Zhang H, Boyett MR. One-dimensional mathematical model of the atrioventricular node including atrio-nodal, nodal, and nodal-his cells. *Biophys J* 97 (2009), 2117–2127. https://doi.org/10.1016/j.bpj.2009.06.056 . Rabbit AVN reference; https://models.cellml.org/e/d70 .
5. Trovato C, Passini E, Nagy N, et al. Human Purkinje in silico model enables mechanistic investigations into automaticity and pro-arrhythmic abnormalities. *J Mol Cell Cardiol* (2020). https://doi.org/10.1016/j.yjmcc.2020.04.001 ; https://models.cellml.org/e/5f2/ModTrovato2020.cellml/view .
6. Tomek J, et al. Development, calibration, and validation of a novel human ventricular myocyte model in health, disease, and drug block. *eLife* 8 (2019), e48890. https://doi.org/10.7554/eLife.48890 ; https://github.com/jtmff/torord . Our dynCl adaptation is not identical to the original fixed-chloride formulation in the article.

## Interventions

- Tomek et al. (2019), above: mexiletine/dofetilide reference experiments, and sodium-block literature cited in the appendix. The current integrated acute regional profiles differ from those isolated-cell protocols.
- Trovato et al. (2022), https://doi.org/10.3389/ftox.2022.992650 : source recorded in the PH03b registry for quinidine/verapamil pore-block assumptions. Rabbit Purkinje concentration/target data are not direct human clinical calibration.
- Exact secondary IC50 references (Passini et al. 2017, Crumb et al. 2016, Nagatomo et al. 2000) are named in the archived registry and must be matched to the cited primary publications before bibliographic release.

## ECG and numerical methods

The current projection and Gaussian filtering are project-specific reduced observation methods, not an implementation of a published full-heart ECG solver. A future reference expansion may include pseudo-ECG methods, lead-field models and signal-processing literature; do not imply those methods were implemented. Myokit was used as a developmental numerical reference (1.41.0 recorded in the project history); the browser is not running Myokit. The REL01 archive records an exact Clang 17 rebuild of PH01 WASM and complete HTML assembly. Myokit citation and full equation-generator chain remain to be verified.

See [scientific model](SCIENTIFIC_MODEL.md), [parameters](PARAMETERS.md), and original source/license inventory. Bibliography checked against public model pages and DOI records on 7 December 2026; unresolved entries are explicitly marked.

## Additional derivation references from archived model headers

- Atrial: Kneller et al. (2002), https://doi.org/10.1161/01.RES.0000019783.88094.BA; Courtemanche et al. (1998), https://doi.org/10.1152/ajpheart.1998.275.1.H301.
- Purkinje: O’Hara et al. (2011), https://doi.org/10.1371/journal.pcbi.1002061; Li and Rudy (2011), https://doi.org/10.1161/CIRCRESAHA.111.246512; Dutta et al. (2017), https://doi.org/10.1016/j.pbiomolbio.2017.02.007; Passini et al. (2016), https://doi.org/10.1016/j.yjmcc.2015.09.003.
- Dynamic chloride ventricular update: archived reference identifies https://doi.org/10.1101/2020.06.01.127043.

These are source-header citations; complete bibliographic verification remains a separate release task.

## Verified core bibliography and methodology index

- **S1** Fabbri et al. (2017), Computational analysis of the human sinus node action potential: model development and effects of mutations. https://doi.org/10.1113/JP273259
- **S2** Loewe et al. (2019), Hypocalcemia-Induced Slowing of Human Sinus Node Pacemaking. https://doi.org/10.1016/j.bpj.2019.07.037
- **S3** Linder et al. (2025), Sympathetic stimulation can compensate for hypocalcaemia-induced bradycardia in human and rabbit sinoatrial node cells. https://doi.org/10.1113/JP287557
- **S4** Behar & Yaniv (2016), Dynamics of PKA phosphorylation and gain of function in cardiac pacemaker cells: a computational model analysis. https://doi.org/10.1152/ajpheart.00076.2016
- **A1** Grandi et al. (2011), Human atrial action potential and Ca2+ model: sinus rhythm and chronic atrial fibrillation. https://doi.org/10.1161/CIRCRESAHA.111.253955
- **A2** Voigt, Heijman et al. (2013), Impaired Na+-dependent regulation of acetylcholine-activated inward-rectifier K+ current modulates action potential rate dependence in patients with chronic atrial fibrillation. https://doi.org/10.1016/j.yjmcc.2013.03.011
- **N1** Inada et al. (2009), One-dimensional mathematical model of the atrioventricular node including atrio-nodal, nodal, and nodal-his cells. https://doi.org/10.1016/j.bpj.2009.06.056
- **N2** Countering reproducibility issues in mathematical models with software engineering techniques: A case study using a one-dimensional mathematical model of the atrioventricular node (2021). https://doi.org/10.1371/journal.pone.0254749
- **P1** Trovato et al. (2020), Human Purkinje in silico model enables mechanistic investigations into automaticity and pro-arrhythmic abnormalities. https://doi.org/10.1016/j.yjmcc.2020.04.001
- **V1** Tomek et al. (2019), Development, calibration, and validation of a novel human ventricular myocyte model in health, disease, and drug block. https://doi.org/10.7554/eLife.48890
- **V2** Tomek et al. (2020), ToR-ORd-dynCl update (preprint). https://doi.org/10.1101/2020.06.01.127043
- **D1** Trovato et al. (2022), Cross clinical-experimental-computational qualification of in silico drug trials on human cardiac Purkinje cells for proarrhythmia risk prediction. https://doi.org/10.3389/ftox.2022.992650
- **M1** Clerx et al. (2016), Myokit: A simple interface to cardiac cellular electrophysiology. https://doi.org/10.1016/j.pbiomolbio.2015.12.008

Core primary records and repositories checked 7 December 2026; source revision identity and secondary drug citations remain as flagged.
