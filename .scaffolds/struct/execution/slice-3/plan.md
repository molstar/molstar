# Plan: slice-3

The loop is [loop.md](loop.md) (slice-2's, with its fold-back applied); the items are [checklist.md](checklist.md).

Work id `slice-3`. The first extensions on Struct\*'s places, in full: Assembly symmetry, the command language
(PyMOL and VMD), Model Archive (quality and the PAE), and video export, with Scene's other rows they need. The
author, 2026-11-27: "i am thinking we should write a plan for slice-3, make video export, assembly-symmetry,
command-language, model-archive (for the PAE stuff) a priority, and only once the extensions are in place actually
start fixing things manually"; "start slice 3, do it fully, and then i will go though everything and we fix stuff as
part of slice 4".

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| slice-1 | the plugin | the headless plugin, its commands, the default composition |
| slice-2 | the views | every view's first version on the real plugin, the places with a stand-in, the first fixes |
| slice-3 | the first extensions | Scene's other rows, then Assembly symmetry, Command language, Model Archive, video export |
| slice-4 | fixing | the author's pass over the composed app, `fixes.md`'s carried Open, CLIPPING-3, HIST-LOG-2, GATE 2, the novice, the measurements (with an outcome column for the edge cases), GATE 3; `packages/sequences` deleted with Prism; CLIPPING-2's section folded into the designs after the volume work; `models.session.summary` |

## The designs

| Design | Lanes |
|---|---|
| [extensions.md](../../design/extensions.md) › The places (Scene other row) | SCENE-OTHER |
| [extensions.md](../../design/extensions.md) › Assembly symmetry (F-EXT-SYMM-1) | SYMMETRY |
| [extensions.md](../../design/extensions.md) › Command language (F-EXT-CMDL-1 … 3) | CMDLANG |
| [extensions.md](../../design/extensions.md) › Model Archive (F-EXT-MA-1 … 4) | MODEL-ARCHIVE |
| [extensions.md](../../design/extensions.md) › Video export (F-EXT-VIDEO-1) | VIDEO |

## How this work runs

- The loop (slice-2's with its fold-back): two lanes at once, a fix round counts as its lane; reviews fresh (fast);
  owners reused while warm; related work back to back; the orchestrator looks in the app (not only a story) and
  merges; nothing left running.
- Each extension package gains its two exports and their `_test` folders (extensions.md › Consequences), loads lazily
  (Lazy loading), runs every action as a command (`<extension>.<verb>`), and moves its reads onto the asset manager
  (EC-344: until then refused for `url` and `file` origins).
- A bug that breaks a core task or blocks an extension is fixed in this slice; a look or polish item goes to slice-4's
  list (`fixes.md`).
- The layout check: lanes their own stories, the orchestrator the full run at the merge (unchanged until slice-4).

## Done when

- Scene's other rows: an extension's row with its eye, line, fold, busy and Open (EC-222, EC-40, EC-224), tested with
  the stand-in and used by Assembly symmetry and PAE.
- Assembly symmetry: a symmetric PDB assembly's row (4HHB's C2) (the symmetry select, axes, Color by cluster), the fetch on
  the asset manager, its errors naming the service.
- Command language: the Console tab, `script.run` all or nothing, `pymol `, `vmd `, `!` in the command menu, scripts
  from Open files, the details the author kept ("Keep them").
- Model Archive: the confidence and QMEAN themes, the quality preset, the confidence track in the band, the PAE pane
  (docked and floating) with its toolbar button, scene other row and atom menu row, the details the author kept.
- Video export: Export's Image | Animation, the agreed animations, the task holding the app with progress and Cancel,
  every v5 option reachable.
- Each in the composed app (`apps/struct-viewer`), its stories, its specs; the plugin's minimal bundle unchanged by the
  extensions (they are not in the minimal spec); the app's start budget kept (extensions lazy).
- A gate where the author tries the four in the app.

## Gate 0

1. **Video export's design** (`drafts/video-export.md`, its asks with recommendations): agreed into extensions.md.
2. **The order**: SCENE-OTHER first; then SYMMETRY with CMDLANG; then MODEL-ARCHIVE with VIDEO. Recommended: as listed
   (the two that need Scene's other rows after it; the PAE last, as it uses the most places).
3. **The engine packages' reads** (EC-344): moved onto the asset manager in each lane (recommended), or refused for
   untrusted origins until a later slice.
4. **Slice-4's list**: carried as slice-2's `fixes.md` Open plus CLIPPING-3, HIST-LOG-2 and the gates (recommended),
   frozen until slice-4 starts except for bugs that block this slice.

**Answered** (the author, 2026-11-27): "these things should be configurable, but the defaults seem reasonable. other
ok as recommended". So: video export's design folded into extensions.md › Video export with each default a setting
(`config.video.defaults`) and its EC lines (EC-392 … EC-401, EC-197 amended); the order as listed; the engine packages'
reads moved onto the asset manager in each lane; slice-4's list as recommended, frozen but for blocking bugs.

## Stages and lanes

### Stage 0: the plan and video export's design

This plan and `drafts/video-export.md`, agreed at Gate 0.

### Stage 1: Scene's other rows

**SCENE-OTHER** (`briefs/scene-other.md`, strong): the place built (a row kind with its body, Open by Enter or a
double click, busy while its command runs, the inspector's primary action, a refresh on outside state), the stand-in
moved onto it; the empty Focus group dropped (slice-2's fixes, the same rows).

### Stage 2: Assembly symmetry, the command language

**SYMMETRY** (`briefs/symmetry.md`, strong) and **CMDLANG** (`briefs/cmdlang.md`, strong), side by side.

### Stage 3: Model Archive, video export

**MODEL-ARCHIVE** (`briefs/model-archive.md`, strong) and **VIDEO** (`briefs/video.md`, strong), side by side.

### Last: the author tries them; Finalize

A gate in the app (the four extensions on the composed app), its findings sorted: a blocking bug fixed here, the rest
to slice-4. Finalize (the loop's).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the plugin, minimal | `node packages/struct/_measure/sizes.mjs` | not grown (+145.9 of +147 kB) | each |
| the app's start | `pnpm -C apps/struct-viewer build` (`molstar.budgets`) | 4,930,000 B; extensions lazy | each |
| an extension's chunk | the app build's chunk list | reported per lane | 2, 3 |
| a video's frames | VIDEO's export of a 1TQN turntable | reported (time a frame, memory) | 3 |

## Order and parallelism

Two lanes at once. SCENE-OTHER alone (it changes Scene's rows, which SYMMETRY and MODEL-ARCHIVE fill). SYMMETRY and
CMDLANG touch different places; MODEL-ARCHIVE and VIDEO too (the stage pane and the band; Export).

## Hot files (the orchestrator's only)

The lockfile, the manifests, shared configs, `.v6/`, `packages/struct/TODO.md`, the work folder.

## Known risks

- The engine packages are v5's: their reads, params and UI assumptions (EC-344), and their tests in the heavy lane.
- The plugin's minimal bound has little room (+145.3 of +147 kB): the extensions' plugin parts must stay out of it.
- Video encoding in a browser: its cost and its cancel (VIDEO measures).

## Out of scope

Other extensions (Anvil, Zenodo, volume tools and the rest), the manual fixing (slice-4), a selection of any kind's
consumers past what slice-2's SELECTION-ANY lands.

## Briefs to write

scene-other, symmetry, cmdlang, model-archive, video: each before its lane starts.
