# Developmental validation and release test plan

Validation is staged evidence, not a claim of clinical validity. The numerical and qualitative findings below are drawn from archived development summaries, not a new independent execution of RC02c. Exact source versions and test conditions differ between stages.

## Acute disease screen (DS02)

3.2 simulated seconds per condition; applied at 800 ms; short post-exposure screen. Mean V1 APD90 of available complete measurements, and counted post-exposure activations. Missing APD means no complete qualifying measurement, not zero duration.

| Condition | Mean V1 APD90 (ms) | SAN events | V1 events |
|---|---:|---:|---:|
| control | 285.20 | 3 | 3 |
| lqt1 | 287.67 | 3 | 3 |
| lqt2 | 379.29 | 3 | 3 |
| lqt3 | 360.89 | 3 | 3 |
| sqt1 | 229.90 | 3 | 3 |
| hyperkalemia | 230.72 | 3 | 3 |
| hypokalemia | 363.53 | 2 | 2 |
| hypocalcemia | — | 0 | 0 |
| hypercalcemia | 271.71 | 4 | 4 |
| sinus_dysfunction | 289.35 | 2 | 2 |
| av1 | 285.35 | 3 | 3 |
| av2 | — | 3 | 0 |
| av2_stronger | — | 3 | 0 |

DS03 stronger IKs and AVN ICaL screening; DS04 8-second AVN screen at 72.5/70%: nine post-exposure atrial activations each, four/two NH and V1 activations respectively. No recovery in the recorded window. Later DS05 user browser diagnostic at 75% showed 31 SAN/atrial and 19 NH/V beats over ~25.9 s, supporting progressive conduction impairment rather than stable first-degree block. Last incomplete windows must be treated as censored.

## Other evidence

| Stage | Evidence | Boundary |
|---|---|---|
| PH03 | Acute named-profile native/refined comparisons | Not clinical dose or steady state |
| PH04.5 | Short verapamil test and revised regional factors | Regional approximations, not clinical replication |
| DS05 | 19 intervention transactions; short hyperkalemia comparison | Not exhaustive combined-setting validation |
| PERF01a | Reduced long-timebase rendering cost, preserved activation timestamps | Session-level rather than controlled benchmark |
| PERF01b/c | Headless numerical comparisons; no meaningful speedup from batch/cap changes; CSE candidate archived | Original engine retained; headless not browser throughput |
| ECG01 | Archived disease replay; reduced activation-to-repolarization timing changes; ventricular contribution disappears on AV failure | Not clinical QT or lead validation |
| ECG02c | Short browser smoke, configuration round-trip and alignment | Not sustained performance or final release regression |
| RC01–RC02c | Interface/tutorial/localization iteration, syntax/worker integrity checks reported | Final integrated browser test outstanding |

Compact original JSON evidence in [evidence/](../evidence/) is included unchanged. Large raw CSV files and full historical test archives are retained separately; the public repository includes recovered source/build files and selected historical inputs and generators. This evidence does not certify that every result is independently replicated.

## Extended regression checklist (not yet independently executed in full)

The author reports successful operation of the public deployment on 7 December 2026. This does not establish completion of every individual regression test below.

- [ ] Test actual RC02c standalone and deployed browser mode, desktop and representative lower-end hardware; verify both languages, initial English landing, tutorial skip/replay, pause/lazy startup and reset.
- [ ] Healthy baseline: successive activation sequence, ~73 bpm in frozen reference, no unexpected dropped activations or solver failures; compare timestamps/waveforms to frozen source.
- [ ] Regional and combined staged changes; ensure untouched regions persist, invalid configuration rejected, native restoration, pending transactions and state continuity.
- [ ] Drug regression: each profile apply/restore; verify exact regional factors and meaningful acute responses; no assumption of steady state.
- [ ] Pathology regression: LQT2/LQT3/SQT1, K⁺ disturbances, bradycardia, progressive AV failure; verify ECG follows actual atrial/ventricular activity, not forced events.
- [ ] AP and two-cycle ECG capture, both alignments, nonconducted atrial cycles, cursors/readouts, zoom/pan, collapsed panes, faint overlay, export/import, file reload warning.
- [ ] Check 0.1×/0.2×/Max, buffer stalls, long timebase and Eco; check memory eviction, no runaway computation in pause.
- [ ] Verify file hashes, corresponding source reconstruction, notices, bibliography, asset rights and final public links.

## REL01 reproducible build evidence

The archived [build verification](../evidence/rebuild_REL01.json) records exact binary and HTML hash equality using Clang 17 and the recovered source. This is build identity, not an independent physiological test or final browser regression.
