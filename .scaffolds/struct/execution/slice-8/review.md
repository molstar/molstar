# Review: slice-8

The author's look at the whole viewer and a fresh strong review of Struct* (`briefs/review.md`), collected first; at
SORT every entry gets a decision: **fix** (a slice-8 lane), **TODO** (Struct*'s TODO, named) or **drop**.

Entries: `- <where> — saw: <what> — expected: <what> — <blocker | major | minor | polish> [— <screenshot>] — source:
<author | review> — decision: <fix | TODO | drop | open>`

## The author's look

Started 2026-12-01 (the author: "starting of review records, then we sort").

### Docs and status

- Storybook › Struct* › Docs › Principles (`packages/struct/storybook/src/_stories/docs/2-principles.mdx:110`) — saw:
  "Struct\* replaces Mol\* v5's viewer, so what v5 could do stays reachable" — expected: "aims to replace" (the
  author: "instead of replaces... aims to replace"); the same claim wherever else the docs, READMEs or the app say it —
  minor — source: author — decision: open
- Struct* as a whole — saw: no status marking; the app presented as finished — expected: marked **beta** for some time,
  until people test it (the author: "i think we should mark this "beta" for some time until people test it. it turned
  out to be quite a big app"); where: the docs' first page, the app (its title or about), the packages' READMEs and the
  changelog entry — major — source: author — decision: open

### Storybook

- Storybook › Struct* › Viewer › Extensions — saw: five entries (Assembly symmetry, Console, Icons, PAE, Video export);
  16 extensions have Struct* parts (anvil, assembly-symmetry, backgrounds, command-language, debug-helpers, dnatco,
  g3d, geo-export, kinemage, model-archive, pdbe, rcsb, sb-ncbr, video-export, wwpdb, zenodo) — expected: every
  extension gets an entry (the author: "every extension shuold get a storybook entry?"): what it adds (its panels,
  menus, formats, representations), shown live on a local fixture (no network: a fetching one with its loads stubbed)
  — major — source: author — decision: open
- Storybook › Struct* › Docs › Performance, the Specs list — saw: the spec citations (`packages/struct/.../_spec/
  README.md › Session`, …) as code chips that run past the page's right edge, cut off — expected: citations wrap in the
  page's width (a docs-page pattern for code in prose, shared by every docs page) — minor — source: author (the
  screenshot) — decision: open

### Home

- Home (1TQN loaded), the load sections — saw: the built-in sections (Download structure, Open files, Download density,
  Download file, Load trajectory, Download, Paste data) with their chevron right after the label; the extensions'
  sections (Zenodo Import: `packages/extensions/zenodo/src/struct-viewer.tsx`; Tunnels: `packages/extensions/sb-ncbr/
  src/struct-viewer.tsx`) with it at the row's right edge — expected: one section row for both, the chevron at the right
  edge (the author: "the top level ones should get the arrow all the way to the right"); one shared `@molstar/ui` row
  that the host renders for every section, built-in or an extension's, so they can't differ — minor — source: author
  (the screenshot) — decision: open
- Home, the "Download" section (`data.download`, `packages/struct/plugin/src/features/data-loads/index.ts:101`; v5's
  tree root `Download` transformer: raw text or bytes as a data node) — saw: "Download" beside "Download file" (which
  opens what it reads), the two told apart only by their descriptions; the comment above it garbled ("v5's and / v5's
  Download") — expected: "Download data" (the author: "download -> download data?"), the action's label and Home's
  form title (`home-forms.ts` 248, 269, 344 where they are this action's); the comment fixed — minor — source: author —
  decision: open

### Scene

- Scene, the tree and the inspector (1TQN; Components open, then folded) — saw: the divider and the inspector move up
  and down as rows fold and open (the tree hugs its rows above a minimum: SHELL's "the tree hugs its rows", PATTERNS-2's
  item 9 "a minimum, then it hugs"; the viewer spec › Inspector "the tree shrinking to scroll first") — expected: a
  fixed split: the tree and the inspector keep one ratio of the pane, the tree scrolling inside its part, so the UI
  doesn't move (the author: "i would like to ratio between the tree and inspect to stay the same so it the ui doesn't
  move"; slice-5's "the scene tree should have a minimal height" now a fixed part); the same for the State tree's split
  (`keptSplit`) if it hugs; a spec change (viewer › Inspector) — major — source: author (two screenshots) — decision:
  open
- Scene › Extras, Density's eye (1TQN; also "stream density") — saw: pressing it starts an async load that sometimes
  takes a while, and the row shows nothing meanwhile (the other rows' model has `busy(row)`,
  `scene-other-rows.tsx:80, 209`, but the row doesn't show it, or only a tree node pending past `busyAfterMs` 1,000 ms
  says "loading": `scene-tree.ts:93`) — expected: an active state on the row from the press until it settles (the
  author: "maybe some "async/active" state for the rows?"): the eye replaced by a spinner (or the row's icon), the eye
  disabled meanwhile, `aria-busy`; one `@molstar/ui` row pattern used by every tree row and list that runs async work
  (Scene's rows, the extensions' rows, the State tree) — major — source: author (the screenshot) — decision: open

### Selection

- Selection › Cut › Cuts, a cut's row (`views/selection/clipping-view.tsx:196-224`) — saw: the trailing controls
  (Options, "Draw it in the scene", Remove) shown on hover only (Options stays while open); the draw toggle an
  unlabelled icon (`scan`) whose meaning shows only in its tooltip — expected: (1) the controls always visible (the
  author: "should the controls be always visible?"): a list's rows (Cuts, Measurements, Snapshots, …) show their
  actions; a dense tree (Scene) may keep hover — one `@molstar/ui` row rule, decided once; (2) "Draw it in the scene" a
  labelled option in the cut's Options (a switch "Show the plane"), not a row icon (the author: "the "draw it in the
  scene" control to be option in the options instead so it's more obvious?") — minor — source: author (two screenshots)
  — decision: open

### Code and comments

- `storybook/packages.ts` 45, 52 — saw: Struct*'s entry called "its design mocks", Seq*'s "the new implementation" —
  expected: what each package is now (Struct*'s docs, viewer and design stories; Seq*) — polish — source: orchestrator
  (the deploy's check) — decision: open

## The strong review

REVIEW-STRONG (strong, a fresh agent, five area reviewers; every major re-checked in the code), 2026-12-01, on
`612e329f9`. Ran: Struct*'s quick lane (251 files, 2,317 tests, 27 s); the built app (`?pdb=1cbs`: cartoon, band,
data, no console errors). Paths are under `packages/struct/` unless named.

### Major

- `viewer/src/views/scene/scene-inspector.ts:428` (`scene-view.tsx:563`'s capture `pointerdown`) — saw: `beginGesture()`
  replaces `#press` without ending the open press: a second pointer orphans its transactions (`editing` stays true,
  `transactions.idle()` never resolves, `endGesture` twice) — expected: an open press ended or counted first — major —
  source: review (ran) — decision: open
- v5's Viewport settings (`packages/plugin/ui/src/left-panel.tsx:234`) against `plugin/src/features/canvas/device.ts:18`
  — saw: canvas params labelled "device" (`look.ts:108`) that no form or command sets: postprocessing antialiasing and
  enabled, `checkeredTransparentBackground`, `dpoitIterations`, `volumeResolutionScale`, `pickPadding`,
  `pickingAlphaThreshold`, the camera reset's duration and easing, `manualReset`, the trackball's others, stereo's eye
  separation and fov — expected: every v5 param reachable — major — source: review (read) — decision: open
- `plugin/src/features/trajectory/index.ts:335` — saw: `trajectory.set-options` has `mode` and `secondsPerPass` only;
  v5's direction and fps timing (`targetFps`, sequential `maxFps`) missing — expected: reachable — major — source:
  review (read) — decision: open
- `plugin/src/selection/keywords.ts` — saw: v5's `StructureSelectionQueries` trace, helix, sheet, rings, aromatic
  rings, disulfide bridges, ligand with connected, covalently bonded, surroundings missing (aromatic rings in no
  language) — expected: reachable — major — source: review (read) — decision: open
- `plugin/src/features/look/lazy.ts:29` — saw: v5's BlobSurface and Polyhedron representations missing (the comment
  claims v5's registry) — expected: reachable — major — source: review (read) — decision: open
- `plugin/src/events/types.ts:62` — saw: `resized`, `context-lost`, `context-restored` declared, never emitted (EC-247)
  — expected: emitted from the engine's context subjects through `bridge.ts`, or removed — major — source: review —
  decision: open
- `viewer/_spec/README.md:99` — saw: the default `tabs` list without `core.tab.state-tree` and `core.tab.animation`
  (`viewer/src/spec.ts:474-486` has them) — expected: the spec as the code — major — source: review — decision: open

### Minor

- `plugin/src/features/snapshots/model.ts:318-333` — a removed step's image asset never deleted (overwrite, timeout,
  clear, dispose) — leak — review (ran) — open
- `plugin/src/commands/runner.ts:150` — `commands.group()` after `dispose()` opens a group and a transaction; expected
  `struct.plugin.disposed` — review (ran) — open
- `plugin/src/features/volume/density.ts:100-122`, `look/layers.ts:330` — per-structure entries not pruned at the
  structure's removal (a stale streaming entry) — review — open
- `plugin/src/features/camera/index.ts:205` — `config.camera.framePadding` applied headless only (TODO.md half wrong) —
  review — open
- `plugin/src/features/volume/index.ts:137` — v5's streaming box view with corners, camera-target `radius` and
  `dynamicDetailLevel`, auto's `selectionDetailLevel` missing — review — open
- `plugin/src/features/component/index.ts:165` — `component.add` always reuses a match; v5's `checkExisting` defaults
  false; no recorded reason — review — open
- `plugin/src/features/snapshots/index.ts:268` — the camera transition `ms` only; v5's easing missing — review — open
- v5's Reset Axes (`packages/plugin/ui/src/viewport.tsx:195`) missing — review — open
- `viewer/src/views/snapshots/snapshots-view.tsx:103`, `views/particles/particle-view.tsx:79` — every option a Tab stop
  (hand-written arrows; particles none, buttons inside the listbox); expected ui's `rovingFocus` — review — open
- The plugin spec's Configuration: five rows' paths not the code's (`selection.measureFrom`, `focus.radius`/`frame`,
  `interaction.plot.click`, `data.entries`/`minIdLength`, `security.linkCommands`); `select.all` at `:1682` →
  `selection.all`; an empty second `## Sequence` at `:3542` — review (script) — open
- Code citing `.scaffolds` anchors (`§settings-as-set`: `look.ts:69`, `mark.ts:204`; `§ci-enforces` in 6 tests;
  `biome.json:208,212` naming "packages.md") — review — open
- Suspected, not confirmed: `features/sequence/runtime.ts` `show()` with no generation guard; `snapshots/model.ts:617`
  `playbackTick` not skipping while `#inFlight`; `persistence/stores.ts:276` `writePreference` after dispose — review —
  open

### Polish

- Stale spec citations naming no section (volume `run.ts:404`, `hover/index.ts:374`, "Scene › Edit" ×4, scene models,
  `session/types.ts:109`, `engine/bridge.ts:50`, `events/*`, "viewer › Escape" ×4, "viewer › Over the canvas" ×2,
  `sequence-band.ts:80`, `lazy-panels.test.ts:18`, `Console.stories.tsx:9`) — review (script) — open
- Dead exports (`ForTests`, `presets-model.ts:38,219`, `refOfId`, `PaletteLevelState`, `cutUpdate`, `MoveKindIcons`,
  `particleFramesKey`, the tab ids repeated as literals in `viewer/src/spec.ts:475`, `stateTree.splitBelowPx`) —
  review — open
- `commands/runner.ts:165` a group's finish signal never aborted; `views/sequence/band-view.ts:106` inline layout;
  image quality 0.92 against v5's 0.9 (`features/export/index.ts:182`) — review — open

### The open items, proposed

- Config read by nothing: EC-269 TODO and the spec's line 1361 fixed; EC-316 fix, 317 TODO; EC-325 touch keys dropped
  (TODO); also unread: `reporting.toast.minSeverity`/`holdMs`, `interaction.plot.click`, `labels.maxLines`,
  `channels.*.color`, `granularity.lasso`, `canvas.contextRestoreTimeoutMs`, `canvas.frameBudgetMs`,
  `particles.star.tomograms` (drop or TODO); `presets.defaultHierarchy` fix (`pipeline.ts:369`'s literal).
- EC-247: emit, or narrow the type (above). EC-332/333: retag, add EC-333's test. EC-327: the row's wording (the chosen
  numbering, the other bracketed) and a test on a fixture whose numberings differ. EC-165, EC-340: dropped, the rows'
  Behavior updated. framePadding: apply on the canvas or record headless only; TODO corrected.

### What held

The runner (lanes, checkpoint restore, coalescing, stop, dispose); all-or-nothing creation; the bridge's subscriptions
and rxjs confined; a load a commit; the viewer's listeners, observers and timers disposed; the features' paths checked;
v5 fidelity for loads, measurements, superposition, selection operations, components, themes, quick styles, the look's
canvas settings, Snapshots' basics, export; the budgets; ~150 spec citations resolve.

## Sort (proposed, for Gate 1)

Every entry above and every open item of `plan.md`, with its lane (`plan.md` › Fix lanes). **fix** unless named.

| # | Entry | Decision | Lane |
|---|---|---|---|
| A1 | "aims to replace" (Principles and anywhere else) | fix | DOCS-2 |
| A2 | Struct* marked beta (docs' first page, the app's header and About, READMEs, the changelog entry) | fix | DOCS-2 |
| A3 | a Storybook entry for every extension (14 missing) | fix | EXT-STORIES |
| A4 | docs' code in prose wraps | fix | UI-3 |
| A5 | Home's section rows: one row, chevron at the right | fix | UI-3 |
| A6 | Download → Download data | fix | DOCS-2 |
| A7 | Scene's fixed split (the tree and the inspector one ratio; the State tree's too) | fix (a spec change) | UI-3 |
| A8 | a row's async state (spinner, disabled, `aria-busy`), one pattern | fix | UI-3 |
| A9 | a list's row actions always visible (a tree's on hover); the cut's draw a labelled option | fix | UI-3 |
| A10 | `storybook/packages.ts` comments | fix | DOCS-2 |
| R1 | the inspector's second press | fix | PLUGIN-FIXES |
| R2 | v5's canvas params reachable (Settings › device) | fix | V5-3 |
| R3 | trajectory direction and fps timing | fix | V5-3 |
| R4 | v5's selection queries as keywords (aromatic rings included) | fix | V5-3 |
| R5 | BlobSurface and Polyhedron | fix | V5-3 |
| R6 | `resized`, `context-lost`, `context-restored` emitted (EC-247) | fix | PLUGIN-FIXES |
| R7 | the viewer spec's default tabs | fix | DOCS-2 |
| R8 | minor: the snapshot asset leak; `group()` after dispose; density's entries pruned; `framePadding` on the canvas; the three suspected (confirmed first, fixed if real) | fix | PLUGIN-FIXES |
| R9 | minor: volume streaming's box, radius and detail params; the camera transition's easing; Reset Axes; `component.add`'s `checkExisting` as v5's; image quality 0.9 | fix | V5-3 |
| R10 | minor: `rovingFocus` in Snapshots' and particles' lists | fix | UI-3 |
| R11 | spec rows' paths, `selection.all`, the second `## Sequence`; `.scaffolds` anchors in code; stale citations; dead exports; the finish signal; the band's inline layout | fix | DOCS-2 |
| O1 | config read by nothing: `presets.defaultHierarchy` and EC-316 read; the rest (toast, touch, plot click, `labels.maxLines`, channel colors, lasso, the canvas timeouts, star tomograms, EC-269's `reresolveOnFrame`, EC-317) dropped from the config and named in the TODO | fix + TODO | PLUGIN-FIXES |
| O2 | EC-332/333 retagged and EC-333's test; EC-327's row and a test; EC-165, EC-340 rows | fix | DOCS-2 |
| O3 | the recurring single quick-lane failure under full runs | fix | TESTS-3 |
| O4 | the ~40 counted waits | fix | TESTS-3 |
| O5 | `@molstar/ui`'s `typecheck:storybook` (16) and into CI | fix | TESTS-3 |
| O6 | the 28 untested edge cases: a test each where one exists in code | fix | TESTS-3 |
| O7 | the 36 not built; a lazy part's settings; stub representations; EC-349; SEL and BEHAVIORS followups; PDB export | TODO (Struct*'s TODO, as now) | — |
| O8 | the force push to `seq-dev`; the benchmark on a pack | the author's | — |

