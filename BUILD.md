# Rebuild the frozen RC02c application

Python 3; optional Clang 17.0.0 (Swift LLVM revision 10999b6d034fe318f3d56c83bddb6572593a8bb0) with wasm32 and wasm-ld. Node is needed for syntax checks. No Python dependencies for assembly. For browser tests install Playwright and Chromium.

```
python build.py --rebuild-wasm --output rebuilt.html
```

Without `--rebuild-wasm`, assemble using the archived binary. The output basename for the temporary compiled binary must be `engine_ph01.wasm` to reproduce its custom metadata. The frozen HTML is never overwritten. The rebuild compares the compiled binary before proceeding; modified C requires a separate development build workflow. Exact original worker serialization is used only when its decoded text matches the editable worker. The HTML template contains two insertion markers.

Verified SHA256: WASM `5cb25a8039804de9fb5fed88b63b79997a4fb943390da3ff9e45723eafdda547`; HTML `b7c23c911999e21562d4ea9546a4f55349455553abfbd15dd7f9d7bf49f9d60d`.

The archived PH01 generator in the separate REL01 archive under historical_sources/Cardiac_PH01a/PH01 is historical, not the RC02c build entry point. Regenerating all upstream JS from MMT and auditing the generator derivation chain remains open. Browser regression: `python browser_smoke.py` (local HTTP required). The deployed application at https://jramirez-f.github.io/Cardiac-Electrophysiology/ uses the frozen standalone HTML as `index.html`. The author reports successful public operation; this is not a new exhaustive regression.
