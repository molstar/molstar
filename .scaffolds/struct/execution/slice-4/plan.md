# Plan: slice-4

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-4`. A fix slice: the queue slice-2 and slice-3 left, and nothing else. The queue is slice-2's
`fixes.md` › Slice-4, carried, the items `packages/struct/TODO.md` and the extensions' TODOs place in slice-4, and
slice-3's open questions; it is frozen when Gate 0 passes, and what is found while fixing goes to slice-5's list. The
author, 2026-11-29: "i am thinking we do slice 4 as 'fix slice' -- implementing what we have qued up, and then we do
slice 5: where i go though the UI and record everything that needs to be fixed. we will categorize that and create a
proper plan to fix all the issues. and only then as slice 6 we implement the remaining extensions … and the other stuff
'originally planned for slice 4'"; "yes, finalize with this and write slice 4 plan".

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| slice-1 | the plugin | the headless plugin, its commands, the default composition |
| slice-2 | the views | every view's first version on the real plugin, the places with a stand-in, the first fixes |
| slice-3 | the first extensions | Scene's other rows, Assembly symmetry, the console, Model Archive, video export; icons, the PAE box |
| **slice-4** (this) | the queue fixed | the carried fixes, the hover's allocation, the trims, CLIPPING-3, HIST-LOG-2 |
| slice-5 | the author's walk | the author walks the UI area by area, every item recorded (where, saw, expected, severity, a screenshot); the novice pass beside it; sorted (shared `@molstar/ui` patterns, one view's bugs, design questions, the engine) into a plan and fixed; GATE 2 and GATE 3 become its gate |
| slice-6 | the rest | the remaining extensions; hosts (embedded, the element, URL parameters, accessibility); `models.session.summary` and the v5 gaps in the TODOs; `packages/sequences` deleted with Prism; every budget at full size with the edge cases' outcome column |

What slice-3's plan placed in "slice-4", sorted (the author's split: fixing here, the rest planned):

| Item | Where | Why |
|---|---|---|
| `fixes.md`'s carried Open | slice-4 | the queue itself |
| CLIPPING-3 | slice-4 | the author's look found it (Through's chips); a fix of a built view, with `clipping/index.ts`'s split |
| HIST-LOG-2 | slice-4 | the author's ask on a built view (the Log with History, fewer categories) |
| CLIPPING-2's section into the designs | slice-4 | a reconcile of what is built (the volume work is done); keeps the designs true before slice-5's walk |
| GATE 2, GATE 3 (the author uses the app) | slice-5 | the author's walk is that use |
| the novice pass | slice-5 | it finds, it does not fix: its items join the walk's list |
| the measurements with the outcome column | slice-6 | at full size once the code settles; the hover's allocation and the trims are measured here |
| `packages/sequences` deleted with Prism | slice-6 | planned removal, not a fix; it moves the workspace and the docs |
| `models.session.summary` | slice-6 | a command not built yet (Home's design follows the built shape until then) |

## The designs

No new design. Each lane keeps its area's design true (the views, the interaction, the extensions, the visual
language); a change past a design is asked (the loop).

| Design | Lanes |
|---|---|
| [views.md](../../design/views.md) | UI-FIX, SCENE-FIX, CLIPPING-3, HIST-LOG-2 |
| [interaction.md](../../design/interaction.md) | HOVER-PERF, UI-FIX |
| [extensions.md](../../design/extensions.md) | SCENE-FIX, TRIM |

## How this work runs

- The loop (slice-3's with its fold-back, the author, 2026-11-29): two lanes at once; fresh reviews, strong where a lane touches the
  engine, the read policy or a shared pattern; the orchestrator's look before each fix round, driving the gestures;
  owners resumed while warm, the rest fresh agents briefed from the findings rows and the queue's lines.
- The queue frozen at Gate 0. A new find goes to slice-5's list (`fixes.md` › Slice-5), unless it blocks a lane here.
- A look bug is fixed in its shared `@molstar/ui` pattern, used by every view that has it.

## Done when

- Every item of the frozen queue fixed (a test red on its parent, or a look in the app for a look item), cut by the
  author's word, or carried with a reason.
- The hover's allocation back at its baseline (`hover.quick`, struct-plugin and graphics), the bench at each merge on
  its path.
- The plugin's minimal bound with at least 1.5 kB of headroom; the app's start under 4,940,000 B again or its raise
  named by the author; no file past 800 lines without its reason.
- No order-dependent or load-only test left unexplained in the touched folders (the four in the queue).
- The composed app's checks green at each merge; the layout check 0 findings.

## Gate 0

1. **The frozen queue** (checklist's lines; the TODOs' slice-4 items folded in). Recommended: as listed.
2. **The lanes and their order**: HOVER-PERF with TRIM; UI-FIX with SCENE-FIX; CLIPPING-3 with HIST-LOG-2; DATA-FIX with
   ORDER-FIX. Recommended: as listed (perf and size first, so the fixes after them land in headroom).
3. **An extension row's body** (slice-3, asked): in the inspector always, a compact body under its row too. Recommended:
   yes (SCENE-FIX builds it).
4. **Assembly symmetry's preset and axes** (its TODO): the preset declared in the stub; the axes' node under the
   structure's Other group. Recommended: both (SCENE-FIX).
5. **The PAE glyph**: kept, or redrawn as a heat map. Recommended: kept until slice-5's walk.

**Answered** (the author, 2026-11-29): "Yes, as recommended". So: the queue frozen as the checklist lists it (a new
find goes to slice-5's list); the lanes in the order listed, two at a time; an extension row's body in the inspector
and a compact body under its row; Assembly symmetry's preset declared in its stub and its axes' node under the
structure's Other group (both SCENE-FIX); the PAE glyph kept until slice-5's walk. Slice-3's fold-back questions are the
same three, answered so.

## Testing strategy

Each fix with a test red on its parent (B14), in the composition when the app composes it (B9); look items proven by
the layout check or the orchestrator's look in the app. HOVER-PERF and TRIM measure before and after (`test:perf`
hover, `sizes.mjs`, the app's build). ORDER-FIX runs the touched suites shuffled (file and in-file) with recorded seeds.

## Stages and lanes

### Stage 0: the plan

This plan, Gate 0.

### Stage 1: performance and size

**HOVER-PERF** (`briefs/hover-perf.md`, strong; HOVER's area, a fresh agent): bisect the hover's +4.25 kB a step
(`packages/struct/TODO.md`, open since `d0b8b5481`) and bring it to the baseline; `canvas-marks.test.ts`'s once-failed
hovered bond. **TRIM** (`briefs/trim.md`, Sonnet): the reporting catalog loaded with the first report, `behaviors/
registry.ts` split, the stubs' start cost (slice-3's B4); the files past 800 lines (`reporting/codes.ts` 1,412, `plugin.ts` 842,
`features/sequence/runtime.ts` 809, the Storybook's `visual-language.stories.tsx` 1,287) split or their reason.

### Stage 2: shared patterns and Scene

**UI-FIX** (`briefs/ui-fix.md`, strong; a fresh agent on `@molstar/ui` and the shell): a Select's disabled options with
a reason; every overlay follows the dismissal rule (Esc, a press outside); the busy card centred on the canvas; Help's
clicks table; Snapshots' list gap; Superpose's empty band. **SCENE-FIX** (`briefs/scene-fix.md`, strong; SCENE's area,
a fresh agent): a click on a Scene row closing the panel (reproduce first); Select mode squeezing Scene's panel with
Assembly symmetry; an extension row's compact body; Assembly symmetry's preset and axes (Gate 0's answers).

### Stage 3: Clipping and History

**CLIPPING-3** (`briefs/clipping-3.md`, strong; slice-2's brief carried and updated): one representations field for Through, Cuts
through and Selection's Representations; `clipping/index.ts` split; CLIPPING-2's section folded into the designs.
**HIST-LOG-2** (`briefs/hist-log-2.md`, strong; from slice-2's `hist-log.md` and the author's words): the Log with History, its filters a few icons and a popover; History's
and the legends' words.

### Stage 4: data and order

**DATA-FIX** (`briefs/data-fix.md`, Sonnet): the format sniffers on a truncated BinaryCIF header; a refused read's
`maxBytes` reason; `state.run-action`/`state.apply`'s bad params `invalid` before the lazy part loads; a level drag's
end message; the confidence track's band edges (one rule with the 3D theme). **ORDER-FIX** (`briefs/order-fix.md`,
Sonnet): the export test in a shuffled run; Seq\*'s `pairs-filter-bins`; the Storybook stand-in's marker transformer
without a display name (SYMMETRY's seed 1795820625252); the load-sensitive `webgpu-bundle-frag-depth`.

### Last: measure, finalize

The measurements below; a short look by the author at the fixed items (the gate), then Finalize (the loop's) with
slice-5's plan.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the hover's allocation | `test:perf` struct-plugin and graphics `hover.quick` | the baseline (no +4.25 kB a step) | 1, each merge on its path |
| the plugin, minimal | `node packages/struct/_measure/sizes.mjs` | +147 kB with ≥ 1.5 kB headroom | 1, each |
| the app's start | `pnpm -C apps/struct-viewer build` (`molstar.budgets`) | ≤ 4,940,000 B after TRIM, else the author's raise | 1, each |
| the single file | the same | ≤ 8,600,000 B | each |

## Order and parallelism

Two lanes at once, stage by stage. HOVER-PERF (the hover feature, graphics' marks) and TRIM (reporting, behaviors,
stubs) touch different files; UI-FIX (`@molstar/ui`, the shell) and SCENE-FIX (Scene, the extensions' rows) meet only
in a pattern UI-FIX owns: SCENE-FIX uses it after UI-FIX merges it. CLIPPING-3 and HIST-LOG-2, DATA-FIX and ORDER-FIX
are apart.

## Hot files (the orchestrator's only)

The lockfile, the manifests (`budgets` included), shared configs, `.v6/`, `packages/struct/TODO.md`, the work folder,
slice-2's `fixes.md`.

## Known risks

- The hover's regression may sit in the engine's marks (slice-3's marker bits) or older: the bisect crosses slices.
- TRIM's lazy reporting catalog changes when the first report's words arrive (a report before the chunk loads).
- The overlay rule touches every overlay: UI-FIX's layout run is the full one, not its stories'.

## Out of scope

New finds (slice-5's list); the remaining extensions, hosts, `models.session.summary`, the v5 gaps in the TODOs,
`packages/sequences` (slice-6); Prism.

## Briefs to write

hover-perf, trim, ui-fix, scene-fix, clipping-3 (slice-2's, carried and updated), hist-log-2, data-fix, order-fix: each
before its lane starts.
</content>
</invoke>
