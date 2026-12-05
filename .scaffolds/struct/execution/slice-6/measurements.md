# Measurements: slice-6 (MEASURE)

Every Struct\* budget at full size, on `struct/measure` at `62a843c5a` plus `dd21b4790` (prints only). Apple M4, Node
v26.12.1, 2026-12-01. Load is the 1-minute `uptime` average at the run's start (each under 3; nothing else ran: the lane
ran alone). Every Vitest run with the three excludes.

Runs:

- **H**: `pnpm test:heavy packages/struct packages/extensions apps/struct-viewer --silent=false` (10 files, 14 tests
  passed, 17.7 s; load 2.17 → 2.39). Struct\*'s heavy lane is the plugin's only: `packages/extensions` and
  `apps/struct-viewer` have no heavy test.
- **S**: `startup.test.ts` alone in the heavy lane, again (load 2.95), to check H's startup on its own.
- **P**: `pnpm -C packages/struct/plugin test:perf` (the perf tier, its table; `--reporter=verbose` replaces the table's
  reporter, so it is left out; load 2.06).
- **Z**: `node packages/struct/_measure/sizes.mjs` (load 2.21).
- **M**: `pnpm test:medium packages/struct/plugin/src/features/sequence --silent=false` (the band's size gate; load
  2.95).

## Budgets

| Representative | Budget | Measured | Load | Result | Harness |
|---|---|---|---|---|---|
| startup, the cold process (default spec, best of 5) | ≤ 1.5× bare and ≤ 400 ms | bare 173.8 ms, plugin 200.5 ms (1.15×); again bare 162.9, plugin 187.0 (1.15×); creation bare 5.2, plugin 26.3 ms | 2.17; 2.95 | pass | `plugin/src/_test/startup.test.ts`, H and S |
| heap after startup (best of 3) | ≤ bare + 15 MB | bare 18.5 MB, plugin 22.5 MB (+4.0) | 2.17; 2.95 | pass | same file, H and S |
| checkpoint at 10,000 cells | ≤ 50 ms taken; a full history's ≤ 20 MB retained | 0.00 ms; 10 kept retain −0.47 MB (a collection's noise: nothing measurable); restore 19.2 ms; estimate 0.86 MB each | 2.17 | pass | `plugin/src/_test/checkpoint.test.ts`, H |
| bundle over the engine, gzipped: minimal | ≤ +150 kB | +148.5 kB (1,194.9 over 1,046.4 kB) | 2.21 | **pass, near miss** (99 %, 1.5 kB left) | `_measure/sizes.mjs`, Z |
| bundle over the engine, gzipped: default | ≤ +350 kB | +49.5 kB (1,330.8 over 1,281.4 kB) | 2.21 | pass | same |
| the engine's own rows (tripwires) | minimal < 1,134 kB, default < 1,393 kB | 1,046.4 kB, 1,281.4 kB | 2.21 | pass | same |
| every built-in keyword on 1,000,725 atoms, once compiled | 16 ms; hydrogens, non-standard 50; ligand 160; backbone 250; sidechain 300; again 0.5 ms | all 0.5, polymer 4.2, protein 2.6, nucleic 1.5, ligand 73.5, water 0.0, ion 0.8, lipid 0.8, branched 1.3, coarse 0.8, non-standard 22.1, backbone 87.8, sidechain 98.0, hydrogens 17.6 ms; every lookup under 0.5 | 2.17 | pass | `plugin/src/selection/_test/scale.test.ts`, H |
| two `selection.toggle` runs, 1,000,725 atoms selected | ≤ 3× one atom per unit; ≤ 2 ms | 0.487 ms (0.580 with one atom per unit: 0.84×) | 2.17 | pass | same file, H |
| a session of 2,000 cells and 20 steps | ≤ 2 s each | save 105, open 57, translate 81 ms; 265 kB | 2.17 | pass | `plugin/src/session/_test/scale.test.ts`, H |
| the hover path, no listener (engine stubbed, 1CBS, 200 moves) | its microtask (32 B); baseline 30.5 + 4 B | 30.56 B a move | 2.06 | pass | `features/hover/_test/hover.quick.ts`, P |
| the hover path, one listener | the event; baseline 160.5 + 16 B | 160.42 B | 2.06 | pass | same, P |
| the hover path with the engine's highlight; with a focus; after its clear | baseline 940 + 94 B | 939.96; 939.78; 939.88 B | 2.06 | pass | same, P |
| the hover path through the engine's subject | baseline 1,227.9 + 122.8 B | 1,227.86 B | 2.06 | pass | same, P |
| the Shift hover onto a new residue (with the engine; engine stubbed) | baseline 3,591.4 + 359.1 B; 3,408 + 340.8 B | 3,904.62 B (+313.2); 3,721.34 B (+313.3) | 2.06 | **pass, near miss** (99 % and 98 % of the allowance's top; listed as moved) | same, P |
| the Shift hover on the same residue | baseline 0 + 4 B | −0.02 B | 2.06 | pass | same, P |
| a task's progress, published | baseline 272 + 27.2 B | 280.01 B (+8.0) | 2.06 | **pass, near miss** (94 % of the top; listed as moved) | `models/_test/tasks.quick.ts`, P |
| the overlay: an update; an idle read; a stream read | baselines 721.9; 0; 0 | 721.79; 0.00; 0.00 B | 2.06 | pass | `models/_test/overlay.quick.ts`, P |
| a preset's facts at 1,000,725 atoms; the catalog's builds on them | ≤ 250 ms; ≤ 16 ms | 2.3 ms; 0.17 ms | 2.17 | pass | `features/look/_test/build.test.ts`, H |
| the scene's facts at 1,000,725 atoms: the read; the pass (Scene › Facts) | read under 1 ms; the pass about 20 ms (bound 250) | read 0.088 ms; pass 19.4 ms | 2.17 | pass | `features/structure/_test/scale.test.ts`, H |
| Entities of 2,001 chains, once computed (Scene › Facts) | under a frame | rows 1.42 ms; the listing 0.07 ms | 2.17 | pass | same file, H |
| one scene change at 10,000 and 100,000 cells (Scene) | ≤ 1 ms | 0.195 ms; 0.123 ms | 2.17 | pass | `models/_test/scene.test.ts`, H |
| the core label providers, a residue (Hover › Labels) | under 0.1 ms each | element 0.0001, residue 0.0006, chain 0.0009, structure 0.0003 ms | 2.17 | pass | `features/hover/_test/hover.test.ts`, H |
| a theme preview's dry run, 1CBS (Look) | `config.themes.preview.budgetMs` (4 ms) | 1.54 ms | 2.17 | pass | `features/look/_test/menu.test.ts`, H |
| the band's Everything link table, 2,000 ligand and 2,000 water chains (Sequence) | 1,500 ms (the test's bound) | 2.6 ms | 2.17 | pass | `features/sequence/_test/everything-scale.test.ts`, H |
| the band's size gate, 50,000 residues (Sequence › Link) | none: a measurement (the spec's: 5.5, 3.3 ms, 1.3, 0.7 µs) | describe 14.0 ms, table 3.5 ms, hover 3D→band 1.4 µs, band→3D 0.7 µs | 2.95 | no budget | `features/sequence/_test/size-gate.test.ts`, M |
| an 8K PNG of 4V6X; a tiled 8,192² (Export) | its estimates (heavy) | not run: needs the `gl` module and 4V6X from `scripts/fetch-large-fixtures.mjs` (the network) | — | not measured | `features/export/_test/image-cases.ts` |

**Harnesses added**: none new; every row has one. Seven heavy tests that checked their bound without saying what they
measured now print it in the heavy lane only (`dd21b4790`: `look/_test/build`, `structure/_test/scale` (2),
`models/_test/scene` (2), `sequence/_test/everything-scale`, `hover/_test/hover`, `look/_test/menu`). No Struct\* package
has a `test:scaling` or `test:heap` tier, and no row needs one: the heap after startup is a fresh process
(`startup.test.ts`).

## The near misses and what drives them

- **The plugin's minimal bundle, +148.5 of +150 kB**: no single driver. The growth over the engine's minimal bundle is the
  plugin's own code (398 kB minified), spread: `ui/src/history/history-model.ts` 12.1 kB minified, `plugin.ts` 12.0,
  `models/scene.ts` 11.9, `features/look/layers.ts` 10.4, `ui/src/commands/manager.ts` 10.0, `features/structure` 10.0,
  `selection/reader.ts` 9.8, `behaviors/registry.ts` 9.5, `persistence/stores.ts` 8.8, `commands/runner.ts` 8.1; the
  engine's `repr/structure` 20.9 kB smaller (a diff of the two builds' inputs, the same esbuild options as `sizes.mjs`).
  Slice-4 closed at +146.8 of +147 and the bound went to +150; the next feature in the minimal spec passes it.
- **The Shift hover onto a new residue, +313 B a move (8.7 % over its baseline, the allowance 10 %)**: bisected to
  `621c48af4` (FIX-1, "Shift+click spans unit by unit"): `spanBetween` (`selection/sel.ts`) now makes a `Map` of the
  last pick's units and an elements array on every call, where it read one unit before. A correctness fix, not a
  one-line regression: not fixed. A fast path for a pick of one unit (no map) would take the bytes back.
- **A task's progress published, +8 B (272 → 280)**: bisected to `21b3d49b0` (slice-5, "the overlay is the task's
  choice"): the task record's `holds`. Intended; the baseline was not recorded again.

Observed, under budget: the cold process doubled since slice 1's record (bare 75.7 → 163 ms, the plugin 78.0 → 187 ms,
the ratio 1.03 → 1.15) and the plugin's creation went 5.9 → 26.3 ms; the band's describe at 50,000 residues 5.5 → 14.0
ms. The plugin spec's "Now" column is slice 1's; this record is the current one.

## The app's bytes

`apps/struct-viewer/package.json` `molstar.budgets`, after `pnpm -C apps/struct-viewer build` (load 2.66; the build
checks them and passed):

| File | Budget (B) | Actual (B) | gzip (B) | Room |
|---|---|---|---|---|
| `index.js` (the start: the entry and its static chunks, 278 files) | 5,060,000 | 5,042,757 | 1,553,093 | 17,243 B (0.3 %): near miss |
| `struct-viewer.js` (the single file) | 9,030,000 | 9,010,708 | 2,824,726 | 19,292 B (0.2 %): near miss |
| lazy chunks (not budgeted) | — | 4,252,698 | — | — |

Both are tripwires set just above the size at each merge (raised by EXT-DATA and HOSTS this slice); a near miss there is
their design, not a finding.

## The quick lane

| Scope | Command | Wall | Load at start | Files, tests |
|---|---|---|---|---|
| Struct\* | `pnpm test:unit packages/struct apps/struct-viewer` + the excludes | 28.7 s (Vitest 27.7 s) | 2.34 | 250 passed, 1 skipped; 2,311 tests |
| whole | `pnpm test:unit` + the excludes | 84.2 s (Vitest 82.9 s) | 2.87 | 2,002 passed, 86 skipped; 20,473 tests |
