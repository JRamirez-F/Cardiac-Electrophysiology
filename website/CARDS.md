# Website integration

Both entry cards launch the same [public RC02c simulator](https://jramirez-f.github.io/Cardiac-Electrophysiology/).

## Education — second card

**The Electrical Activity of the Heart**. Existing resource-card layout; anatomical conduction illustration unlit at rest and illuminated on hover or keyboard focus. Assets: `education_cardiac_heart_off.svg` and `education_cardiac_heart_on.svg`. No live solver in the preview. The static graphical preview is not a simulated beat.

## Electrophysiology Virtual Lab

**Cardiac action potentials**. Existing oscilloscope artwork and hover-only sweep preserved. Static recording at rest; simulator launch and source/documentation links added. The oscilloscope artwork is illustrative, not live model output or experimental data.

## Implementation and accessibility

The website integration package was prepared from the author's latest HTML pages; the author reports everything works. Both cards link to the same deployment. Preserve keyboard focus, reduced-motion support and static defaults. Do not describe the reduced ECG as a clinical lead or the entire preparation as human.

## Archived preview assets

`assets/cardiac_glowing_heart.png` and `assets/cardiac_ap_oscilloscope.png` are static crops of actual RC02c baseline recordings. `education_heart_preview.html` and `education_heart.css` demonstrate the two-state heart graphic independently of the website.
