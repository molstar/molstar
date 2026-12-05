# Plan: slice-5

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md); the input is [feedback.md](feedback.md)
(the author's walk, sorted in its Categories); the shared design is [design-transactions.md](design-transactions.md).

Work id `slice-5`. The author's walk, fixed. The author, 2026-11-30: "i think this is everything for now. we should
categorize this, write the plan, start with implementing the transaction pattern (prolly as part of packages/ui) and the
UI mocks where needed. after that we pause and review these two, and then schedule the rest of the plan. also we should
bundle the changes so that we essentially end up with a few lanes that implement this, not a 'lane per report'"; "and
also write the checklist alongside the plan obviously".

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| slice-1 … slice-3 | the plugin, the views, the first extensions | built |
| slice-4 | the queue fixed | the carried fixes, the hover's allocation, the trims |
| **slice-5** (this) | the walk fixed | transactions as the UI's source of truth; the mocked patterns; the walk's entries in five bundled lanes |
| slice-6 | the rest | the remaining extensions with the PAE items; hosts; `models.session.summary`; the TODOs' v5 gaps; `packages/sequences` deleted with Prism |

## The designs

| Design | Lanes |
|---|---|
| [design-transactions.md](design-transactions.md) (agreed: its six questions answered; three new in §10, Gate 1) | TX, then STATE; every lane with a form |
| the mocks (MOCKS' stories, approved at Gate 1) | PATTERNS, SELECTION, SEQUENCE |
| [views.md](../../design/views.md), [interaction.md](../../design/interaction.md), [visual-language.md](../../design/visual-language.md) | each lane keeps its area's lines true |

TX moves the transaction design into `design/transactions.md` and its rules into the specs §9 names, in its last commit.

## How this work runs

- **Bundled lanes** (the author: "a few lanes … not a 'lane per report'"): each lane owns a bucket of `feedback.md` ›
  Categories, whole; an entry is fixed once, in the lane that owns its bucket.
- **Two stages with a pause between**: stage 1 (TX and MOCKS) then Gate 1, the author's review of both, which
  schedules stage 2 (the author: "after that we pause and review these two, and then schedule the rest").
- The loop as slice-4's with its fold-back (B1–B8, in `_method/` and the instance): two lanes at once; fresh reviews,
  strong for shared patterns and the engine; the look drives the gestures; mindful of size, not bytes.

## Done when

- Every entry of `feedback.md` › Categories fixed (a test red on its parent, or the look for a look item), cut by the
  author's word, or carried to slice-6 with a reason.
- The transaction design in the specs; every live edit in the views goes through it; a second reader sees the drag.
- Scrubbing works in every form (a drag of N moves is one History step, the form never replaced).
- The composed app's checks green at each merge; layout 0 findings; the hover bench and the transaction bench at
  their baselines.

## Gate 0

Given by the author's words above: stage 1 starts (TX, MOCKS); the categories as sorted; the lanes as bundled below.
The rest of the plan is scheduled at Gate 1.

## Gate 1 (the review, after stage 1)

1. **TX in the app**: Density's sliders scrub; a second reader (Scene's channel row) follows the drag; Undo steps.
2. **The mocks**: approve, change or cut each (stories listed in MOCKS' report).
3. **Design questions** (`feedback.md` › Design questions; recommended as listed there).
4. **The transaction design's §10**: (1) the three new plugin models public, as every `plugin.models.*`
   (recommended); (2) a `live: false` edit's canvas shows the committed value until release (recommended: accept);
   (3) History shows nothing until commit (recommended). TX starts on these recommendations; Gate 1 confirms or
   reverses them.
5. **Stage 2's order** (below; recommended as listed).

**Answered** (the author, 2026-11-30): the mocks "otherwise i think the mocks are fine" (with the notes in
`feedback.md`); the design questions, §10 and stage 2's order "Yes, as recommended". So: Home's descriptions on the
header's tooltip and a short line inside when open; the band scrolls past a height only; a command declares a priority
(loading first while nothing is loaded); Scene's tree hugs its rows; Escape closes an open overlay before a canvas
tool; a run before an extension's part loads stays `failed` with its code; the three new plugin models public; a
`live: false` edit's canvas on the committed value until release; History silent until commit; stage 2 as listed.
Item 1 (TX in the app) after TX's fix round.

## Testing strategy

Each fix with a test red on its parent; look items by the layout check and the look in the app, driving the gestures.
TX's tests are quick-lane and deterministic (§8 of its design): a drag of N updates is one step and sends latest-wins;
a failure rolls back everywhere in one flush; a second reader sees each value; nothing allocated with no key open.
Mocks are stories only (no wiring), each with its states (empty, long text, RTL, dark).

## Stages and lanes

### Stage 1: the pattern and the mocks

**TX** (`briefs/tx.md`, strong; fresh): the design's migration steps 1–2 and Density from step 3 as the proof: ui's
`transactions.ts` on `CommandManager`, `endGesture`, `ParamsFormModel`'s phases and per-path hold, the range field's
begin/commit, the checklist's transaction; core state's cleared cell status; the plugin's overlay (`composeCell`, the
looks, `models.density`, `models.clipping.cuts`, `models.move.poses`), `committed(…)`, saving after `idle()`,
`contents.set-visibility`'s minimal rewrite with the hidden flag, `coalesce` on `volume.set-streaming`; Density's
inspector on it. **MOCKS** (`briefs/mocks.md`, strong; fresh): Storybook mocks, no wiring: actions vs content with
Selection's header and Measure's actions; the row pattern (eye, options, ⋯) and the concise expander with its inset;
the toast's timer band; the inspector header's reset; Show as merged with Make a component; Clipping's Cut with its
shape and the draw gesture; the sequence band (one-row navigation, the rail always shown, the wells, a large assembly);
the command menu's form (named chips, defaults inline, extras under Options).

### Gate 1 (pause)

### Stage 2: the walk's entries, bundled (scheduled at Gate 1)

**PATTERNS** (strong): the approved mocks into `@molstar/ui`'s patterns and every view; menus, key hints, segmented
controls, the docking rule, number precision, the multi-select's dialog lazy. **STATE** (strong; TX's agent while
warm): migration step 3–4 (Clipping, Move, Scene's inspector and eye, the volume representation, the canvas card,
Settings, Measure, Export with its flicker measured first), History's steps collapsed, Scene's second click, Hide's
toast. **SELECTION** (strong): Color, Show as, Clipping, Measure, Move, Focus, the Shift gesture everywhere.
**SHELL** (strong; may split in two at Gate 1: the panels, the command menu): Settings merged and the theme kept, the
state tree and Animation panels, Snapshots and Story, the view menu and layout modes, Fullscreen, Show controls,
Extras and Unit cell, the quick Types, Export's session form, the command menu, Select mode's squeeze. **SEQUENCE**
(strong): the band's entries.

Order: PATTERNS with STATE first (every other lane uses both), then SELECTION with SHELL, then SEQUENCE. SEQUENCE moved
up beside PATTERNS and STATE (the author, 2026-11-30: "Yes, start SEQUENCE"): neither touches the band; SELECTION and
SHELL wait on both (`briefs/sequence.md`). SHELL split in two at its start (the panels; COMMANDS the command
menu: `briefs/shell.md`, `briefs/commands.md`), three lanes beside each other as stage 2's first three ran.

### Last: measure, finalize

The measurements; the author's look at the fixed entries (the gate); Finalize with slice-6's plan.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| a transaction's update step | ui `test:perf` (a new `transactions.quick.ts`) | a small constant per update, 0 B with no key open | 1, each merge on its path |
| the hover | `test:perf` struct-plugin and graphics `hover.quick` | the baseline (940 B a move) | each merge on its path |
| sizes | `sizes.mjs`, the app's build | loose tripwires, raised at the merge | each |

## Order and parallelism

Two lanes at once. TX (ui's commands, forms, history; core state; the plugin's models and features; Density's view) and
MOCKS (stories only, under `packages/struct/storybook/src/_stories/design/` and ui's `_stories/`) share no file.

## Hot files (the orchestrator's only)

The lockfile, the manifests, shared configs, `.v6/`, `packages/struct/TODO.md`, the work folder, `.scaffolds/`.

## Known risks

- The overlay touches the models every view reads: a composition bug shows everywhere. TX's tests read through a
  second, unrelated reader.
- `contents.set-visibility`'s rewrite moves an engine-facing write (the hidden flag): its interactions with hover,
  select and marks asked before building (slice-3's B7).
- MOCKS could drift into wiring: stories only, models stubbed.

## Out of scope

Slice-6's (`feedback.md` › Later); Prism; `packages/sequences`.

## Briefs to write

tx, mocks now; stage 2's at Gate 1.
