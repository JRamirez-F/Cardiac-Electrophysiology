# Historical licensing decision record — REL02 (7 December 2026)

This record documents the pre-publication assessment. The simulator is now publicly deployed; see [current status](FINAL_DECISION.md). The historical assessment below is retained for transparency.

**Decision: intended GPL-3.0 for the combined simulator, subject to clearance. No new license grant; do not publish.** The exact version election (only / or later) must follow the actual upstream grants and authorized original contributions. Independently authored documentation is proposed for CC BY 4.0, after ownership confirmation. Do not blanket-license historical material or add a noncommercial restriction to GPL-covered code.

## Evidence and action matrix

| Component | Evidence | Required closure |
|---|---|---|
| SAN basal | Archived CellML + MMT; PMR exposure e/7cd declares CC BY 3.0 | Match upstream revision/content; confirm attribution and GPL combination terms |
| SAN signalling | Archived Linder CellML; PMR e/d14 declares CC BY 3.0 at c858eebb4bdb; AC–cAMP–PKA chain based on Behar | Match archived file and revision; establish Behar derivation and permission if required |
| Atrium | Exact MMT 20251006; Henry Sutanto, Jordi Heijman, Michael Clerx named; Voigt–Heijman/Grandi derivation | Preserve explicit upstream reuse terms and verify coverage of transformed JS under GPLv3; contact only for a specific unresolved restriction |
| AVN | Corrected 2025 and legacy CellML, integrated MMT; 2025 AN/N exposure metadata identifies CC BY 3.0 at 48ca091bd032 | Record exact acquisition hashes and which sources used; verify NH and legacy notices; legal compatibility review |
| Purkinje | Exact MMT 20240904 by Michael Clerx, based on author-supplied Trovato CellML; unit and INaK corrections | Preserve upstream reuse terms and verify generated C/WASM redistribution coverage; contact only for a specific unresolved restriction |
| Ventricle | Archived GPLv3 text; upstream ToR-ORd repository identifies GPL-3.0; dynCl CellML and adapted MMT | Match upstream revision, applicable copyright/license notices, preserve upstream modification notices |
| Engine and UI | Editable JS, C, template, exact compiled WASM and assembly source recovered | Verify all generated-code inputs, embedded assets and runtime imports, authority to license original contributions; add source/license link in new release candidate |

## Compatibility
CC BY 3.0 is an attribution license, not a blanket grant to relicense every derivative as GPL. Preserve original terms, and obtain a legal determination for the actual combined program or additional explicit GPL-compatible grants where needed. Separate build tools from runtime components; the license of a generator does not automatically govern its inputs or all outputs. Do not infer code licenses from paper licenses. Public availability alone is not permission. The recovered GPL text is a historical artifact, not a new root LICENSE.

## Sources checked
- https://models.physiomeproject.org/e/7cd/LoeweLutzFabbriSeveri.cellml/license_citation (search result confirms public CC BY 3.0; direct page fetch failed in this session)
- https://models.physiomeproject.org/e/d14/HumanSAN_Fabbri_Fantini_Wilders_Severi_2017.cellml/license_citation (public CC BY 3.0, c858eebb4bdb)
- https://models.cellml.org/e/d70/inada_AN_2009.cellml/cmeta and https://models.cellml.org/e/d70/inada_N_2009.cellml/cmeta (public CC BY 3.0, 48ca091bd032)
- https://github.com/myokit/models (README encourages reuse/citation and marking modified MMT metadata; no blanket GPL grant identified)
- https://github.com/jtmff/torord (GPL-3.0 indicated)
- https://www.gnu.org/licenses/gpl-3.0.html and https://www.gnu.org/licenses/license-compatibility.html
- https://creativecommons.org/faq/ (software licensing distinction)
- https://www.boe.es/buscar/act.php?id=BOE-A-1996-8930 (Spanish intellectual property legislation, art. 97.4; applicability depends on circumstances)
- https://www.ucm.es/otri/propiedad-industrial-e-intelectual and https://ucm.es/otri/apoyo-juridico-otri-ucm

Exact archived identities are freshly calculated in SOURCE_IDENTITY.csv, relative to the unchanged REL01 master. Web evidence is not an independent byte-for-byte comparison to upstream files. This is a technical audit and proposed policy, not legal clearance.

REL03 decision: no institutional enquiry or routine author emails; the author states this was developed outside working hours. Existing rights and compatibility questions remain open.
