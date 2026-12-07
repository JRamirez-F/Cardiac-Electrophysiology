# Publication decision — 7 December 2026

**Public deployment; not a legal clearance.** GPL-3.0 remains the proposed combined software license, with commercial use permitted. No root license grant is issued. A permissive license for original contributions cannot override the ventricular upstream GPL.

## Specific remaining rights questions

1. For the SAN and AVN CellML-derived implementations (and Purkinje/atrial ancestry where applicable), determine whether the particular CC BY 3.0 grants and transformed code may be conveyed in the GPL combined program while preserving their conditions. CC BY is not ShareAlike; do not assume the formal CC BY-SA compatibility list applies. No blanket incompatibility or blanket compatibility is asserted.
2. For the Voigt–Heijman and Trovato MMT implementations, the Myokit models README invites downloading, reuse, modifications and submodules, but does not state an explicit GPL license for underlying model code. Determine whether upstream permissions cover the particular transformed implementations; contact a rights holder only if needed to resolve this specific question.
3. Verify the precise ventricular upstream revision and notices, and any separate SAN signalling ancestry. The local SHA hashes establish archived identity, not an upstream revision match.

## Technical coverage

All rows of SOURCE_IDENTITY.csv were independently checked against REL01. The exact archived cellular inputs and selected historical generators have been copied under source_provenance with a new hash index. The compiled module exposes only four math imports (exp, expm1, log, pow); this is not a complete audit of every asset or generated expression. The complete HTML and WASM were rebuilt and matched the frozen release. Historical MMT-to-JS/C regeneration has not been independently demonstrated end to end; retain REL01 and do not claim complete preferred-source clearance yet.

## Author action

Confirm that you authorize licensing your own contributions under GPLv3 and have the necessary rights. Obtain a focused licensing determination on points 1–3, or explicit additional permissions if required. No institutional enquiry is proposed. The integrated executable has been publicly deployed by the author; a clarification has been requested from Michael Clerx. The outstanding questions remain substantive and should be resolved promptly; publication itself does not establish permission. No restriction on commercial use is proposed.

Sources: https://github.com/jtmff/torord ; https://github.com/myokit/models (Re-use and Versioning); https://www.myokit.org/license/ ; https://creativecommons.org/licenses/by/3.0/legalcode ; https://creativecommons.org/faq/ ; https://www.gnu.org/licenses/gpl-3.0.html ; https://www.gnu.org/licenses/license-compatibility.html . Reviewed 7 December 2026.
