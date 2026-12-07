# Website integration — editorial and visual brief

Two distinct entry cards, one destination. Use the existing website visual identity and the final cleared simulator URL. Do not create two simulator forks. No website files modified in this draft.

## Main Education page — glowing heart

**Title:** Cardiac Electrophysiology

**Subtitle:** Virtual laboratory

**Copy (EN):** Explore the electrical activity of the heart, from pacemaker cells to ventricular repolarization. Observe cardiac conduction and investigate how ionic, autonomic, pharmacological and pathological changes shape the cardiac cycle and its ECG.

**Copy (ES):** Explorar la actividad eléctrica del corazón, desde las células marcapasos hasta la repolarización ventricular. Estudiar la conducción cardíaca y los efectos de las intervenciones iónicas, autonómicas, farmacológicas y fisiopatológicas sobre el ciclo cardíaco y su ECG.

**Visual:** the original simulator heart/conduction illustration, restrained glowing activation trail, no additional labels inside the image. Dark background harmonized with Education cards. Use static preview by default; optional hover/focus animation only, respecting reduced-motion preferences. No live solver in the card. Suggested asset `education_cardiac_heart.svg` (name proposal, not generated).

**CTA:** Explore the laboratory / Explorar el laboratorio.

## Electrophysiology Virtual Laboratory — Cardiac AP oscilloscope

**Title:** Cardiac Action Potentials & ECG

**Copy (EN):** Record and compare action potentials from five cardiac regions. Manipulate ionic conductances, investigate drug and disease mechanisms, and relate cellular electrical activity to a synchronized educational ECG.

**Copy (ES):** Registrar y comparar potenciales de acción de cinco regiones cardíacas. Modificar conductancias iónicas, estudiar mecanismos farmacológicos y fisiopatológicos y relacionar la actividad eléctrica celular con un ECG docente sincronizado.

**Visual:** five synchronized AP records and a faint ECG channel, matching the simulator palette, His–Purkinje whitish. Use actual exported healthy sample traces rather than hand-drawn physiological measurements. Static first frame; optional hover/focus sweep from prerecorded data only, with no numerical computation. Suggested asset `ephys_cardiac_ap_oscilloscope.svg` (not generated).

**CTA:** Launch simulator / Abrir simulador.

## Publication rules

Make both the card and visible CTA link to the same approved deployment. Link to documentation and repository separately as appropriate. Do not describe the ECG as clinically calibrated or label the entire preparation human. Provide accessible alt text, keyboard focus, and avoid autoplay. Final assets, page HTML and links need the current website sources and publication clearance. The existing frozen simulator artwork and recording provenance should be reviewed before reuse.

## REL03 actual preview assets

`assets/cardiac_glowing_heart.png` and `assets/cardiac_ap_oscilloscope.png` are static crops of the actual RC02c EN baseline recording. No engine runs in the card. They are provisional artwork; existing site layout and final integration have not been tested or modified.

## Final card decisions — editorial update

The electrophysiology laboratory card is already active according to the author; do not replace or redesign it. For the main Education page use the original heart artwork, unlit at rest and illuminated on hover or keyboard focus. `assets/education_cardiac_heart_off.svg` and `assets/education_cardiac_heart_on.svg` share exactly the original anatomical geometry; the on-state adds a static illustrative glow to the conduction-network mask, not a simulated beat. `education_heart.css` and `education_heart_preview.html` demonstrate the two-state behavior. Integrate the image pair into the existing card using `cardiac-education-card` on the existing clickable card, and use its actual destination URL; the preview uses only a local fragment. No autoplay, solver, external dependencies or site modifications. Respect reduced motion. Verify artwork rights before distribution.
