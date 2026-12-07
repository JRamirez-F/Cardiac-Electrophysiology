# PH-01a | Ionic intervention foundation

**Status: offline experimental candidate, not a replacement for v0.7c RC6.**

RC6 and the original P4 engine are frozen. This package implements an isolated five-target parameter layer and an absolute-factor planner covering the five cardiac regions. It does not expose drugs in the viewer, add a new arrhythmia generator, or perform a clinical dosing calculation.

## Run the independent audit on Windows

Extract the entire folder `PH01` into your `Cardiac_AP` directory, then use Anaconda Prompt:

```bat
conda activate cardiac-ap
cd /d "%USERPROFILE%\Desktop\Cardiac_AP\PH01"
python run_ph01_validation.py
```

The script is designed for the existing Python/Myokit environment. It checks the package hashes, exact source hashes and state order, then evaluates the native equations independently at the supplied fixed states. It creates `PH01a_myokit_validation.json` and `PH01a_review.zip` even if a test fails. Send the **review ZIP** for assessment. No new Python dependencies beyond Myokit and NumPy are required. No CVODE time integration is performed in this checkpoint.

Default independent comparisons: 17 fixtures (AVN 4, Purkinje 6, ventricular 7). The original SAN and atrial MMT files are not included in the accessible archives. Their generated RC6 equations were audited against the candidate, but independent Myokit verification is pending. Optional exact frozen MMTs can be supplied using `--san-model "path.mmt" --atrial-model "path.mmt"`; their SHA-256 values must match the embedded RC6 metadata. This expands the audit to 27 fixtures. The report distinguishes available-regions pass from all-five-region pass. Do not substitute newly downloaded or edited models.

The Python runner has been syntax checked; Myokit is not installed in the development sandbox, so the independent comparison has not yet been executed there.

## What changed

Five core targets: INa, ICaL, IKr, IKs, INaL. The same absolute scale factor can be assigned globally or to one region. Existing sympathetic/parasympathetic, electrolyte and Purkinje If/IK1 controls are not yet unified into this new planner. Scope is regional (not independent P1/P2 or V1/V2 modulation).

A factor of 0.5 represents 50% remaining maximum conductance/permeability; 2 represents twice the native parameter. This does not imply a 50% change in peak current during the ensuing AP. Factors are applied upstream of the corresponding current expressions and therefore propagate to membrane and ionic balance equations. ICaL scaling includes the native associated Na/K permeabilities where present. Existing native signaling and potassium-dependent factors remain in place. The baseline SAN and atrium have inactive INaL; the central AVN has zero native INa. AVN lacks separate IKs and INaL in this model. Unsupported or inactive targets are reported, not fabricated. A global plan reports partial AVN sodium availability.

`intervention_engine.js` builds a complete absolute factor plan and separates upstream and PVJ payloads. An empty plan restores control parameters; no multiplicative accumulation. Overlapping requests are rejected pending explicit combination semantics. Named drug presets are locked at this stage. The candidate numerical RHS hooks and compiled engine are implemented and tested independently, but the live browser worker message protocol, new readouts and synchronized parameter commits still need to be connected and validated. Do not replace the RC6 embedded wasm directly.

## Evidence and gate

- 792 fixed-state checks passed in Node, including target scaling, exact restoration, regional isolation and native derivative comparisons. These use frozen seed states with prescribed voltage probes; they are not 792 independent physiological protocols.
- 15 planner tests passed, including global expansion, unsupported targets, rejection of duplicate/invalid requests and locked named profiles.
- 800 ms integrated direct-worker replay: 348,087 values identical to RC6, all 27 regional/node activation events identical (1 SAN, 1 atrial, 5 AVN, 8 Purkinje, 12 ventricular). No graphical performance claim.
- Published mexiletine combination passes a fixed-state selectivity test; physiological response and washout are not yet validated.
- Full independent Myokit audit: pending. Dynamic exposure, steady-state effects, dose/condition calibration, rate dependence, washout, automaticity and propagation under interventions are future tests.

## Files

- `intervention_registry.json`: versioned parameters, availability, references, candidate drug profiles, disease mechanisms, limitations and validation status.
- `PH01a_audit.json`, `plan_audit.json`, `baseline_replay.json`: completed local evidence.
- `myokit_fixtures.json`: expected derivatives and state vectors for independent audit.
- `run_ph01_validation.py`: local audit and review ZIP creation.
- `build_ph01.py`, `upstream_candidate.js`, `ionic_ph01.c`, `solver_ph01.c`, `engine_ph01.wasm`: reproducible offline candidate sources/build.
- `upstreamSource.js`, `pvjSource.js`, `ionic_ghk.c`, `solver_ghk.c`, `models/`: unchanged parent evidence and source dependencies.

Developer-only reproducibility: in a separate scratch copy (not the checksum-verified distribution), rebuild with Python and clang wasm32, run `node audit_ph01.js`, `node audit_plan.js`, `node replay_ph01.js`. Rebuilding or rerunning changes evidence hashes and requires a new manifest. The end-user audit needs only the supplied files and Python.

## Next

PH-01b independent RHS checks and remaining target/adapter verification; PH-02 dynamic single-target validation; PH-03 multichannel and autonomic profiles; PH-04 channelopathy/electrolyte presets; PH-05 scenarios; PH-06 full scientific documentation. Freeze after evidence, not merely because the software runs.

Private development evidence; upstream licensing review remains outstanding.
