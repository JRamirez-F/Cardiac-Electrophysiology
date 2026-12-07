# Licensing and distribution status

**Status: public deployment; licensing review ongoing.** The frozen HTML includes compiled model code and identifies a GPL-3.0 ventricular component. A clarification has been requested from Michael Clerx. Public availability is not a completed rights audit or a new license grant. This document is not legal advice.

## Proposed policy

Use GPL-3.0 for the combined software if the exact incorporated source terms are compatible and the rights holders authorize the original contributions. Determine GPL-3.0-only versus GPL-3.0-or-later from the actual upstream notices, not merely the GitHub label. Preserve all original copyright, license and modification notices. Do not impose a non-commercial or educational-only restriction on GPL-covered code. Free educational use is a project purpose, not a restriction on GPL redistribution.

Independent original documentation and independently distributable original artwork may be offered under CC BY 4.0 if their ownership and independence are confirmed; third-party screenshots/figures are excluded unless separately cleared. Do not assume an embedded SVG or generated screenshot is a legally separate work. The simplest fallback is a consistent compatible license for all combined software and its integral assets.

## Why a standalone HTML is insufficient by itself

GPLv3 sections 1, 5 and 6 require attention to the preferred form for modification and corresponding source when conveying covered object code. GitHub Pages downloads JavaScript/WebAssembly to the browser. A link to an upstream model or an embedded GPL text is not in itself the corresponding source of the modified build. Provide exact model inputs, generated and editable code, integration scripts, compiler/build commands and relevant dependencies, including the files required to reproduce the compiled components. A public source link can accompany the browser distribution, if the actual requirements of the applicable GPL provision are met.

## Outstanding licensing and source questions

See [ongoing review checklist](licensing/RELEASE_GATE.md). Source recovery and exact application rebuild are documented; unresolved upstream grants and GPL compatibility remain. Rely on explicit grants where sufficient; a targeted author enquiry is underway.

## Proposed notice (not yet adopted)

Copyright © 2026 the verified rights holder(s) of the original project contributions. This program incorporates modified third-party electrophysiological models, credited in THIRD_PARTY_NOTICES.md. The combined software is distributed under the applicable GNU General Public License version 3 terms; see LICENSE and the corresponding source distribution. No warranty. Independent documentation/artwork licenses, if any, are identified individually. This notice is a draft and does not change existing upstream rights.

## Authorities consulted (7 December 2026)

- ToR-ORd repository: https://github.com/jtmff/torord (GPL-3.0 label).
- GPLv3 full terms: https://www.gnu.org/licenses/gpl-3.0.html ; FAQ: https://www.gnu.org/licenses/gpl-faq.html
- Creative Commons Attribution 3.0: https://creativecommons.org/licenses/by/3.0/ ; Attribution 4.0: https://creativecommons.org/licenses/by/4.0/
- OpenAI Europe Terms: https://openai.com/policies/eu-terms-of-use/ — output ownership as between user and OpenAI to the extent allowed by law; not clearance of third-party rights.

A root LICENSE has intentionally not been created. This avoids representing unresolved rights as settled.
