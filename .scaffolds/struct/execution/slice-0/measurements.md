# slice-0: measurements and the spike's lists

From SPIKE (branch `struct/spike`, cut at `e081ad01a`, never merged; commits `adb3e3993`, `50f5b62ad`, `2ad886a89`,
`80be29be8`, `4905f6496`). Run: `node spike/run.mjs spike/<x>.ts [--expose-gc]` (esbuild from source, production
define), `node spike/measure-bundle.mjs`. Machine: Apple M4, 16 GB, Node 26.12.1.

Timings re-run by the orchestrator alone, 2026-11-25 (no lane running; `uptime` 2.1–3.2, other sessions on the
machine): startup five runs of three, checkpoints three runs; the spread under 5 %, and startup within 0.3 ms of the first
runs under load (4–12), the 10k restore 3–4 ms faster. Heap, subscription counts and sizes did not move between runs.

## The bare engine

| Spec | Startup (construct + init) | Process (with module evaluation) | Heap after GC | Heap growth | rxjs subscriptions |
|---|---|---|---|---|---|
| minimal | 5.6–5.8 ms | 132–134 ms | 16.6 MB | 0.6 MB | 51 (0 after dispose) |
| default | 9.1–9.4 ms | 144–150 ms | 18.9 MB | 1.1 MB | 71 (0 after dispose) |

Bundle, gzipped (minified): minimal 1,031 kB (3,478 kB), default 1,266 kB (4,281 kB), no lazy chunks; both GPU
backends are in the minimal bundle (`context.ts` imports Canvas3D statically).

Checkpoints: 1cbs (15 cells) snapshot 0.01 ms, restore 2.1 ms; 10,000 cells snapshot 3.1–3.2 ms, 0.86 MB retained,
restore 28.5–29.6 ms. `config.history.limit` 10 and `maxCheckpointBytes` 200 MB confirmed; bytes counted as retained heap, not JSON.

## Proposed budgets (for GATE 1)

| What | Budget | Fallback trigger |
|---|---|---|
| startup (the cold process) | plugin ≤ 1.5× bare and ≤ 400 ms | bare process past 300 ms |
| heap | ≤ bare + 15 MB | bare growth past 10 MB |
| bundle | ≤ +120 kB (minimal) / +350 kB (default) gzipped over the engine | minimal engine past 1.2 MB gzipped |
| checkpoint at 10k cells | ≤ 50 ms, ≤ 20 MB retained | the same on retained heap |

## Save then open

129 transformers (18 behaviors): 68 built on fixtures, 127 params read back equal; a whole tree (113 cells) reopened in
a second engine with 112 equal.

| Transformer | Non-JSON param | Proposal |
|---|---|---|
| raw-data | `data: Uint8Array` (dcd reopens as an error) | an asset in the archive; strings past `inlineMaxBytes` too |
| representations with an external-structure or external-volume theme | `getValue: function` (`PD.ValueRef`) | `{ref}` through the ref ↔ id map; the engine re-binds |
| structure-selection-from-expression | default `expression` is an uncalled function: an engine bug | fix the default |
| read-file, import-json, import-string | File, user data (`isSerializable: false`) | an asset, or "not saved" with a placeholder |

- Opening rewrites `trajectory-from-mmcif` params (`undefined` to defaults): a session opened and saved is not
  byte-identical.
- Headless: measurements need the `canvas` module (`setCanvasModule`); the default volume representation needs graphics.
- Ref ↔ id: escape `_` and every non-id character as `_<hex>_`, and a valid ref starting with `r_`: a bijection with
  no table (114 engine refs map back).

## Settle sources

State updates (`isUpdating`) and animations (`isAnimating`) have a signal. Counters needed: the task manager (a
public count), engine commands (`dispatch`/`resolve`), the focus representation, volume streaming, scheduled
immediates and timers, a frame's "draw requested". Derived models need none.

## Reads that bypass the asset manager

plugin/core: the volume-streaming header, EMDB and PDBe APIs (`emdb.ts`), the AlphaFold DB API, snapshot upload,
fetch and open-URL, particle-pack range reads. Extensions: zenodo, sb-ncbr (tunnels), g3d, model-archive (PAE, AFDB),
volumes-and-segmentations, volseg-api. graphics: `loadImage`/`decodeImage` accept URLs.

## Unused managers

Skipping layout, toast, the hierarchies, component and measurement managers: about −0.4 ms, −0.1 MB, −17
subscriptions. Not worth an engine change: plugin-context.md's Tension can close.

## Not measured

A load under 2 not reached (2.1–3.2); no `gl` (frames, the headless suite); volume streaming (network); 43 transformers not built on the
fixtures (their params round-tripped from their definitions).
