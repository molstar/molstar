# GATE 1: the decision sheet

**Answered** (the author, 2026-11-25): "As recommended". Every item below is decided as recommended.

slice-0's gate ([plan.md](plan.md), The gate): the budgets and their fallback triggers, the history bounds, the non-JSON
params, the unused managers, and the API frozen. Every lane is merged; the numbers are in
[measurements.md](measurements.md) (timings re-run alone, load 2.1–3.2, spread under 5 %). **Answer with "as
recommended, except G1-n: …"**. "Configurable when in doubt" applies: where a pick is one of several reasonable options,
it is a configuration item's default.

## Measured, no answer needed

- **`@molstar/ui`'s growth**: the modules UI-NOW touched (commands, shell, params form, action footer, markdown and the
  inline parser), minified and gzipped: 136.4 kB before, 139.6 kB after, **+3.2 kB** (budget ≤ +4 kB).
- **`run`'s concurrency**: `packages/ui/src/commands/_test/run.test.ts` green, well under its 2 s.
- **`@molstar/core` and Seq\***: core gained the asset policy and the archive bounds Seq\* lost (CORE-POLICY); the seq
  viewer's size check was already 1 kB over at the base (a followup, not this work's).

## G1-1 The budgets, each with its fallback trigger

| What | Budget (fails the build) | Fallback trigger (a separate number) | The bare engine now |
|---|---|---|---|
| startup, the cold process | plugin ≤ 1.5× bare and ≤ 400 ms | bare process past 300 ms | 132–150 ms; construct + init 5.6–9.4 ms |
| heap after startup | ≤ bare + 15 MB | bare growth past 10 MB | 16.6–18.9 MB; growth 0.6–1.1 MB |
| bundle, gzipped | ≤ +120 kB (minimal) / +350 kB (default) over the engine | minimal engine past 1.2 MB | 1,031 kB / 1,266 kB |
| checkpoint at 10k cells | ≤ 50 ms, ≤ 20 MB retained | the same on retained heap | 3.1–3.2 ms snapshot, 28.5–29.6 ms restore, 0.86 MB |

**Recommended**: as in the table. The budgets are what Struct\* adds; the triggers say when to act on the engine itself
(lazy GPU backends, the canvas split) instead of squeezing the plugin. Note: both GPU backends are in the minimal
bundle (`context.ts` imports Canvas3D statically); the trigger leaves 170 kB of room before that must move.

## G1-2 The history bounds

`config.history.limit` 10 and `config.history.maxCheckpointBytes` 200 MB, bytes counted as retained heap (not JSON). A
10k-cell checkpoint retains 0.86 MB, so 200 MB is about 230 such steps: the step limit binds first. **Recommended**:
keep both (already configuration items).

## G1-3 The params that are not JSON

| Transformer | Not JSON | Recommended |
|---|---|---|
| raw-data | `data: Uint8Array` | an asset in the archive (as `config.session.inlineMaxBytes` already says for strings past 64 kB) |
| representations with an external structure or volume theme | `getValue: function` (`PD.ValueRef`) | `{ref}` through the ref ↔ id map; the engine re-binds on open |
| structure-selection-from-expression | its default `expression` is an uncalled function | an engine bug: fixed at the fix point (G1-10) |
| read-file, import-json, import-string | a `File`, user data (`isSerializable: false`) | an asset when the bytes are at hand; else saved as "not saved" with a placeholder the person can re-supply. `config.session.unsavedInputs`: `'asset'` (default) or `'placeholder'` |

Also: opening rewrites `trajectory-from-mmcif` params (`undefined` to defaults), so a session opened and saved is not
byte-identical. **Recommended**: accept, and write it into session.md: a session round-trips by value (params equal, as the spike
compared them), not by bytes.

## G1-4 The managers the plugin does not use

Skipping layout, toast, the hierarchies, component and measurement managers saves about 0.4 ms, 0.1 MB and 17
subscriptions. **Recommended**: no engine change; plugin-context.md's Tension closes with the numbers.

## G1-5 `group` and nested runs (the drift note `command-group`, deleted at FINALIZE: commands.md, Running from a host)

UI-NOW landed `run` (concurrency by effect) and `describe` on ui's manager; `group` is missing, and a lane run that
awaits another is refused (`blocked`), where it used to hang. **Recommended**: the note's (a) with (c)'s rule:
`group(label, fn, hooks)` on ui's manager, runs started inside it pass its lane inline, the checkpoint a host hook
(`begin`, `commit`, `rollback`), one outcome for the group; any other nested lane run refused. A design line in
commands.md and ui's `commands/_spec`, built as slice-1's first lane, before presets and loaders compose commands.

## G1-6 What `plugin.commands.run` returns, and what reaches a run (NAMES review, Q1)

ui's `run` returns `RunOutcome<T>` (`ok`, `value`, `message`, `result`; or `code`, `message`, `hint`, `field`) and passes
the command only `(args, ctx, signal)`. The designs promise `StructResult` (with `changed`, the scene diff) and a run
that knows its `origin` (the `safe` check for links), its `gesture` (coalescing a drag), `confirm`, and progress.
**Recommended**: keep `plugin.commands` ui's manager (no layer, as review 1 decided); a Struct\* run returns ui's
`RunOutcome<R>`, its `value` the typed result and `changed` on ui's `CommandResult` as an optional field (one ui
addition); ui's `CommandRunOptions` gains `origin`, `gesture` and `onProgress`, passed to the command as a fourth
`run` argument; `confirm` stays a command's own step (a card), not a run option. In the same slice-1 lane as G1-5.

## G1-7 The places and the spec's own lists (NAMES review, Q2)

NAMES made `viewerSpec.places` the one list of contributions, built-ins included. Three spots also keep a spec list:
`toolbar` beside the `canvas-toolbar` place, `cards` beside `card`, `tabs` beside `rail-tab`. **Recommended**: one list
of contributions (`places`); `toolbar`, `cards` and `tabs` become lists of ids, which show and in what order
(configurable); the other places keep "the built-ins, then extensions' by order" (`api/viewer.ts`).

## G1-8 Two place names (NAMES review, Q3)

`scene-row` (a whole row in the scene's "Other" group) and `scene-row-part` (a part of any row). **Recommended**: rename
`scene-row` to `scene-other-row`; keep `scene-row-part`.

## G1-9 The places NAMES added (NAMES review, Q4)

To give every old slot a place: `selection-section`, `canvas-section`, `scene-row-part`, `summary-menu`, `node-menu`,
`canvas-toolbar`, with drafted rows in extensions.md (`animation-section` was dropped: the animation card lists
animations only). **Recommended**: accept as drafted; each is played when slice-2's PLACES lane builds it, and its row
amended then.

## G1-10 The fix point

**Recommended**: a FIX lane (fast) with: structure-selection-from-expression's default (G1-3, an engine bug, with a
test); `@molstar/ui`'s dismiss layer whose element is gone still claiming keys (seen in tests, possible in the app);
region-view's axe test failing on `aria-tooltip-name` under load. The rest of the followups stay in state.md.

## G1-11 The API frozen

The high-level shape freezes: the plugin object and its keys, the models, the commands (the table, `run`, `group`),
the spec composition (`viewerSpec`, `places`), the extension contract, the names as NAMES renamed them. `code/api/` and
its examples compile (`npx tsc -p packages/struct/storybook/tsconfig.json`). Small amendments as needs arise; a
composition mistake is revisited (the author, at Gate 0). **Recommended**: frozen with G1-5 to G1-9 applied.

## After the answer

The answers become dated lines of [plan.md](plan.md); G1-3 to G1-9 are written into the designs and the code mocks (one
lane, NAMES's files); G1-5 and G1-6 go into slice-1's plan as its first lane; G1-10 is the FIX brief. Then FINALIZE:
packages.md's slice column, the spike's lists into the designs, the fold-back, the record, slice-1's plan.
