# Plan: slice-2 (draft, for the author's Gate 0)

**A draft**, written at slice-1's close (the author: "i will review the storybook, foldback, and slice 2 plan in the
morning"). Nothing here runs before Gate 0's answer. [loop.md](loop.md) and [checklist.md](checklist.md) are written for it,
slice-1's fold-back applied ([foldback](../slice-1/foldback.md)); Gate 0's answers amend them.

Work id `slice-2`. **The default UI**: the author opens `apps/struct-viewer` and uses every view over slice-1's plugin.
Written from the slicing plan's row ([slicing.md](../foundations/slicing.md), "slice-2: the default UI") as slice-1
taught it: the plugin's public surface first (G-11), the plugin commands the views run and slice-1 did not build
(G-10), the engine and `@molstar/ui` asks GATE 2 deferred (G2-2, G2-3).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` (closing) | a host creates the whole plugin in Node | every model and command headless; the minimal plugin +137 kB |
| **`slice-2`** (this) | the author uses `apps/struct-viewer` | the shell and every view; the mocks of built views deleted |
| `slice-3` | extensions plug in | Model Archive and the command language as the pattern, then the rest |
| `slice-4` | hosts and the close | embedded, the element, URL parameters, accessibility, every budget at full size |

## What slice-1 left for this one

From [gate-2.md](../slice-1/gate-2.md), [gaps.md](../slice-1/gaps.md) and `packages/struct/TODO.md`:

- **The public surface** (G-11): `Ref`, `StructBehavior`, the features, `SceneKind`, `StructPreset` and a dozen more
  reachable only by deep subpaths; the stock formats and presets as values, `loci`, `PluginRegistryEntry` missing.
  The root without the default spec's shared code (G-6) is the same lane's question.
- **Commands the views run** (G-10, MOCKS1 and MOCKS2's drift notes): measurements (`measurement.add`, `start`),
  `representation.show`/`hide`, the `sequence.*` family (tracks, style, colors, legend, chains), `audio.*`,
  `canvas.set-backend`, `scene.pick`, `structure.preview-preset`, `structure.apply-style`, `look.save-as-preset`,
  `export.cancel`, `export.copy-image`, `camera.save-view`, `files.pick`, `particles.set-targets`. Each joins the view
  lane that draws it, or a plugin lane before it where several views need it.
- **Engine** (G2-2): the canvas's click slop from config; volume streaming over the camera model, not a canvas, with
  `unregister` dropping its queue (G-8); `StateBuilder` retry. **`@molstar/ui`** (G2-3): a `signal` on `CommandRun`
  (G-7); several keys per command; **public API**: an `agent` origin (G-9).
- **Not applied at run time** for lazy or mounted extensions: settings, labels, presets, load actions (EXTHOST): the
  stub declares them or the composition refuses them, before slice-3 builds on the host.
- **The mocks**: 15 stay on the fake plugin (G-10). Each view lane deletes its mock at merge as planned; the fake
  plugin goes with the last.

## Stages and lanes

Three lanes at once; the slicing plan's lanes, with two added before them.

### Stage 0: the plan

Gate 0: this plan, its questions below, the fold-back's decision applied.

### Stage A: the surface and the shell (waves 1–2)

| Wave | Lane | Model | Builds |
|---|---|---|---|
| 1 | **PUBLIC** | strong | the root's public surface (a names sheet, NAMES-style: every name a host writes at the root), the stock formats and presets as values, `loci`; a root-only probe file (fold-back B9); the origin sweep test (B2); the examples import the root only; G-6's answer |
| 1 | **CMDS** | strong | the plugin commands two or more views need (measurements, `representation.show`/`hide`, `scene.pick`, `camera.save-view`, the `sequence.*` family), each designed where its design is, with probes and conformance |
| 1 | FORMS | fast | every params-form row (slicing plan) |
| 2 | SHELL | strong | the shell, the stage, `domPorts()`, `domCanvasHost` (replacing the Storybook's own), the app (slicing plan); moves the playback placement and fold rules out of the Storybook |
| 2 | HOME | fast | Home with its load actions and drop (slicing plan) |
| 2 | ENGINE2 | strong | the three engine asks (G2-2), each with its measurement and the author's word at Gate 0 |

### Stage B: the views (waves 3–6)

The slicing plan's SCENE, MENU, SELECTION, LOOKS, HIST-LOG, SETTINGS, HELP, SNAPSHOTS, EXPORT, SEQ-BAND, VOLUME,
PARTICLES, STATE-TREE, PLACES, each deleting its mock at merge; a command a view needs that CMDS did not build lands
with the view.

### Last

NOVICE over the app, MEASURE (the slicing plan's Measurements), GATE 3 (the author plays the app), FINALIZE.

## Measurements

The slicing plan's slice-2 rows, with one change: the plugin's minimal bound is **+140 kB** (raised in slice-1, G-3),
measured by subpath entry (G-6); the viewer's own bound is set by SHELL's first measurement, with about 10 % room.

## Known risks

- Views need commands slice-1 did not build (G-10): CMDS takes the shared ones first, so view lanes don't each grow
  the plugin.
- The minimal bundle has no room (+140.0 of +140, G-12): trim first; CMDS's commands live in default-spec features or lazy chunks.
- The fake plugin stays until the last view merges: the Storybook keeps both paths for a slice.

## Questions for Gate 0

1. PUBLIC and CMDS before the views: agree, or let each view grow what it needs?
2. ENGINE2 (click slop, streaming without a canvas, a state retry): now, later, or not at all?
3. G-6: a root entry without the default spec's shared code (a public-API change), or keep measuring by subpath?
4. The mocks that stay fake: retire each with its view (the plan), or keep the design-only ones (Selection's canvas,
   Snapshots' look) as references?
5. slice-3 beside slice-2's last waves (the slicing plan's Open item 2): still yes?

## Re-plan

(Dated lines, with the author's word.)
- 2026-11-26, Gate 0 (the author: "As recommended"): (1) PUBLIC and CMDS before the views; CMDS builds only the
  commands two or more views need, the rest land with their view; PUBLIC trims the minimal bundle first (G-12), and
  no lane lands while its row fails. (2) ENGINE2 in wave 2 with two asks: the click slop from config and volume
  streaming over the camera model with `unregister` dropping its queue (G-8); the `StateBuilder` retry later, when a
  view needs it. (3) G-6: the root without the default spec (a public-API change, in PUBLIC): the root exports the
  types, the minimal spec and `createStructPlugin`; the default spec and its features from a `default` subpath; the
  minimal measure imports the root; recorded in `breaking-v6-changes.md`. (4) Each mock retired with its view; its
  design-only parts become acceptance lines in the view lane's brief first. (5) slice-3 beside slice-2 once SHELL and
  PLACES merged, Model Archive and the command language first, inside the three-lane limit. The base's red checks
  (fixes.md) are green at `a4f4cef4d` with `lib/` built; a fresh worktree reads past the unbuilt-`lib/` lines.
- 2026-11-26, a quality pass (the author: "seems like we have a lot of gaps in general. what's going on?", then "Yes,
  quality pass"): new feature lanes paused after LOOKS and LAYERS; QA-LAYOUT (the layout rules and their Chrome
  check, the shared fixes) and QA-FIDELITY (v5's actions run with their defaults, the stories' security, a refused
  host's Allow once) run as the two lanes; then FOCUS, CLIPPING, SUPERPOSE, MOVE, HIST-LOG, SETTINGS under those gates.
- 2026-11-26, security (the author: "allow things by default, and leave options for people who care about these"):
  the browser's defaults (app and embedding) read any public host for every origin; the options stay for hosts that
  want a list; the private network stays refused for what a file names; Node stays strict (QA-FIDELITY item 4).
- 2026-11-26, the focus surroundings (the author: "it should be a configurable optional behavior again"): the
  plugin's focus feature composes the surroundings as an optional behavior (default spec on, minimal off, its v5
  params as settings), its cells transient; the plugin spec's "the view's" line amended (FOCUS, fix round item 8).
- 2026-11-26, press targets (the author: "keep 16px: this ui could be more dense from time to time imo"): L7 stays at
  16 px; density is welcome where it helps (a dense layout is a choice, not a fault the check flags).
- 2026-11-27, extensions first, then fixing (the author: "i am thinking we should write a plan for slice-3, make video
  export, assembly-symmetry, command-language, model-archive (for the PAE stuff) a priority, and only once the
  extensions are in place actually start fixing things manually"; "so we finish stage B for slice 2 first, then start
  slice 3, do it fully, and then i will go though everything and we fix stuff as part of slice 4?" — yes): slice-2
  ends with the four lanes in flight or briefed (SELECTION-ANY, SEQ-BAND-2's fix round, VOLUME-2, PROGRESS), then
  Finalize. Moved to slice-4 (fixing): CLIPPING-3, HIST-LOG-2, `fixes.md`'s Open, GATE 2, NOVICE, MEASURE, GATE 3, the
  layout check leaving the merge checks. Slice-3: SCENE-OTHER, then Assembly symmetry, Command language, Model Archive
  (PAE) and Video export (its design first), ending with the author trying them. A bug that breaks a core task or
  blocks an extension is fixed in the slice it is found in.
