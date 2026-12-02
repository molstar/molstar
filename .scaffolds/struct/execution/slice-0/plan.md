# Plan: slice-0

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-0`. **The spike and everything before the API freezes** (days, no UI): the Mol\* plugin engine wrapped
headless with the minimal spec and measured, so plugin-context.md's Performance budgets become fixed numbers before
slice-1; the `@molstar/ui` additions the designs mark **now** (`CommandManager.run` with concurrency by effect, the
field error, Back in a card's title bar, a reactive view title, `ActionFooter`'s disabled reason, the safe inline-HTML
parser); the asset policy and the archive bounds moved from Seq\* into `@molstar/core`; Seq\*'s `queries` module moved
into the shared principles package; and every name the code mocks invented kept or renamed by the author, so the public
API is frozen at the gate. Written from the slicing plan's row ([slicing.md](../foundations/slicing.md), "slice-0: the
spike and everything before the API freezes"); the author: "After we agree on the design, ux principles, etc, we should
figure out how to split the implementation into multiple slices", and on the slicing: "for slicing, can we batch things
more effectively?"

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` (closed, [record](../../records/foundations/2026-11-25-foundations.md)) | the designs agreed | 24 designs, every view's mock, the patterns, the code mocks, the slicing plan |
| **`slice-0`** (this) | nobody new; the API frozen | the engine measured headless, budgets as numbers, `@molstar/ui`'s **now** rows, the policy in core, `queries` shared, the names the author's |
| `slice-1` | a host creates the whole plugin in Node | every model and command headless; the author plays every mock on the real plugin |
| `slice-2` | the author uses `apps/struct-viewer` | the shell and every view, the mocks of built views deleted |
| `slice-3` | extensions plug in | Model Archive and the command language as the pattern, then the rest with a UI today; animation and video |
| `slice-4` | hosts and the close | embedded, the custom element, URL parameters, the late extensions, accessibility, every budget at full size |

## The designs

| Design | Lanes |
|---|---|
| [plugin-context.md](../../design/plugin-context.md) (Guardrail 3, Settle, Performance, Configuration, Consequences, Tensions) | SPIKE |
| [session.md](../../design/session.md) (The data level; Consequences: the spike line) | SPIKE |
| [security.md](../../design/security.md) (The asset policy: the reads that bypass the manager; Consequences) | SPIKE, CORE-POLICY |
| [packages.md](../../design/packages.md) (What `@molstar/ui` gains: the rows marked **now**; What `@molstar/core` gains) | UI-NOW, CORE-POLICY |
| [commands.md](../../design/commands.md) (Effects; Running from a host or a test; Consequences 1–2) | UI-NOW |
| [interaction.md](../../design/interaction.md) (Label lines: the `html` format) | UI-NOW |
| [visual-language.md](../../design/visual-language.md) (the field error, B9) | UI-NOW |
| [selection.md](../../design/selection.md) (Queries in the principles) | QUERIES |
| [storybook.md](../../design/storybook.md) (the code mocks) and every design whose API names the code mocks carry | NAMES |

No features row moves to built in this work: every row's plugin part is slice-1's or later (the slicing plan, Per
slice). The `@molstar/ui` rows land with their spec sections and stories (packages.md, Consequences).

## How this work runs

- The method's loop ([loop.md](loop.md), from [the template](../../../_method/loop.md)), three lanes at once; every agent
  counts (reviewers, the measurements).
- Foundations' fold-back, as merged ("Merge all"): **lanes never stage** on the shared checkout (B5; each lane commits
  on its own branch in its own worktree, the orchestrator merges and commits by path); **one sheet** for the author's
  answers (B4; here NAMES's names, and the gate's budgets); **code mocks compile** before the API is frozen (B2; the
  gate compiles `code/api/` and `code/examples/` after the renames); **configurable when in doubt** (B7; a pick between
  reasonable options is a configuration item's default). B1, B3 and B6 (patterns, a remark on a mock, promotion) do not
  apply: this work draws no view and promotes no draft.
- **The spike keeps nothing** in the repository but its numbers and lists: its code lives on its own branch, never
  merged, named in the record.
- **A public API change of `@molstar/ui`** (UI-NOW) lands with its spec sections, stories, a `.v6/changelogs/` entry and,
  where it breaks, a line in `.v6/plans/breaking-v6-changes.md` (root `AGENTS.md`).
- **No design is re-decided here.** A lane that finds a design wrong writes a drift note through its report; the gate asks.

## Done when

- The bare engine's startup in Node, its heap after startup and the minimal engine bundle (gzipped) are measured and
  recorded in `measurements.md` (written by the orchestrator from SPIKE's report), and plugin-context.md's
  Performance table carries fixed budgets with each fallback's trigger as a separate threshold (Guardrail 3), agreed at
  the gate.
- Save then open of every built-in transformer's params is run; the non-JSON params are listed, each with a serializer
  or "not saved", in session.md; the reads that bypass the asset manager are listed in security.md (and as a row of
  plugin-context.md's replacement list); each settle source is checked; the cost of constructed but unused managers is
  a number.
- `CommandManager.run(id, args, { signal, dryRun })` runs with concurrency by effect, tested in the quick lane (a `view`,
  `transient` or `read` run beside a commit; a commit queued behind a commit; `history` refused while a commit runs;
  abort before the effect lands); the field error, Back in a card's title bar, the reactive view title, `ActionFooter`'s
  disabled reason and the safe inline-HTML parser each land with a test, a story under the UI group and a `_spec` section.
- `policyAssets`, `AssetPolicy`, `ArchiveLimits` and the zip reader's bounds are in `@molstar/core`
  (`util/assets-policy`, `data/archive`); Seq\* imports them from there; the policy's tests moved with them and pass.
- `queries` is a module of `.scaffolds/principles/`; Seq\*'s and Struct\*'s manifests list it; both instances' id checks pass.
- Every invented name is kept or renamed by the author's word; `code/api/` and `code/examples/` compile; the designs and
  the Design pages say the same names. **The API is frozen** (a later change is a drift note and a re-plan line).

## Gate 0

The slicing plan is agreed; this work adds no design. The lanes need these answered before wave 1 (each with its
recommendation; the author may answer "as recommended"):

1. **The API frozen at the gate** (the slicing plan's Open 4). Recommended: yes; after slice-0's gate a change to the
   public API is a drift note and a dated re-plan line, never a lane's edit.
2. **Where NAMES applies the renames.** The slicing plan says "applied to `code/api/` and the drafts' examples", but the
   drafts are in `foundations`, a closed work folder never edited after its close. Recommended: the renames go into
   `design/*.md` (the agreed designs), `code/api/`, `code/examples/` and the Design pages (`code.mdx`), in one commit;
   the drafts stay as the record.
3. **The bare-engine baseline after the spike.** SPIKE keeps nothing, yet slice-1's budgets are ratios to the bare
   engine ("≤ 1.5× the bare engine's"). Recommended: the numbers go into `measurements.md` and
   plugin-context.md's Performance; the spike branch is kept, unmerged, until slice-1's ENGINE lane writes the bare
   engine's startup and heap as a heavy-lane test beside the plugin's (one machine, one run for the ratio); then it is
   deleted.
4. **`CommandManager`'s shape under concurrency.** Today `running` holds one run and `open` refuses while it runs.
   Recommended: an `effect` on `CommandDefinition`, optional, default `'commit'` (today's commands keep one commit at a
   time, now queued by `run` instead of refused); `running` keeps meaning the commit in flight and a new `runs` lists every
   run, so the change is additive; the menu's `open` of a commit while one runs still says it is running (a person sees
   the queue, a host's `run` waits in it). A line in `breaking-v6-changes.md` only if a consumer's behavior changes
   (UI-NOW checks Prism's and the apps' uses).
5. **CORE-POLICY: move or re-export.** `@molstar/seqx-core` has no released API (it is new in v6). Recommended: move the
   names outright, Seq\* importing them from `@molstar/core`, no re-export and no `breaking-v6-changes.md` line (nothing
   released breaks); a changelog entry for `@molstar/core`'s new exports.
6. **QUERIES and "re-sync, never fork".** The manifest says the shared package is re-synced from upstream, never forked;
   `.scaffolds/AGENTS.md` says a module moves into it when a second scaffold needs it. Recommended: move it into
   `.scaffolds/principles/` now, its Provenance line naming the local addition (2026-11-25, from Seq\*'s instance) and an
   upstream proposal drafted in the lane's report for the author to carry; `agent-interface` stays in Seq\*'s instance,
   `queries`' dependency on it made optional.
7. **packages.md's slice column** (the slicing plan's Open 5). Recommended: rewritten at this work's Finalize to the
   slicing plan's slices and lanes (the inline-HTML parser to **now**), by the orchestrator in the reconcile.

The answers, with the author's words, go into this plan's dated lines and the designs they touch, never the checklist.

## Testing strategy

- **Quick lane** (root `AGENTS.md`, Tests): UI-NOW's `run` (concurrency by effect, a commit queued behind a commit,
  `history` refused while a commit runs, abort before and after the effect, `dryRun` changing nothing), each **now**
  row's behavior, and the inline parser (an allowlisted tag, a dropped attribute, a disallowed tag shown as text, nested
  markup, an unclosed tag, no `innerHTML`); the parts under jsdom (`// @vitest-environment jsdom`), a gesture through its
  story's composition. CORE-POLICY: Seq\*'s policy and archive tests moved with the code, plus Seq\*'s tests unchanged and
  passing through the new imports.
- **Medium lane**: nothing new; the orchestrator runs it on the merged tree after each wave (`pnpm test:medium`).
- **Heavy lane**: none in the repository; SPIKE's numbers are measured by hand on its branch, on a quiet machine, the
  best of three, and recorded.
- **Scaffold lanes** (NAMES, QUERIES): the code mocks' type check and the scaffold's checks are their tests.

## Stages and lanes

### Stage 1: the spike and the now rows (wave 1)

- **SPIKE** ([briefs/spike.md](briefs/spike.md), strong): the engine wrapped headless with the minimal spec; save then
  open of every built-in transformer's params (the ref ↔ id map, the non-JSON params listed); the bare engine's startup,
  heap and bundle; the settle sources checked one by one; the reads that bypass the asset manager listed; the cost of
  constructed but unused managers. Nothing kept but its report.
- **UI-NOW** ([briefs/ui-now.md](briefs/ui-now.md), strong): `@molstar/ui`'s **now** rows.
- **NAMES** ([briefs/names.md](briefs/names.md), strong, a review): the sheet of invented names with a recommendation
  each, asked of the author; then applied (round 2, after UI-NOW merges).

### Stage 2: what slice-1 imports (wave 2)

- **CORE-POLICY** ([briefs/core-policy.md](briefs/core-policy.md), fast): the policy and the archive bounds into
  `@molstar/core`.
- **QUERIES** ([briefs/queries.md](briefs/queries.md), fast): `queries` into the shared principles package.

Waves are the limit at work, not a dependency: a wave-2 lane starts as soon as a seat opens.

### The gate (GATE 1)

The loop's Gates, and the slicing plan's: the author agrees the Performance budgets as fixed numbers and each fallback's
trigger as a separate threshold (Guardrail 3); `config.history.limit` and `config.history.maxCheckpointBytes` confirmed
or changed; the non-JSON params list; whether the engine's constructor needs a way to skip managers (plugin-context.md,
Tensions); **the API frozen**: every invented name kept or renamed, `code/api/` compiles, its examples with it. One sheet
(`measurements.md` with the questions), answered in a line.

### The fix point

**FIX** (`briefs/fix.md`, fast, written at the gate if `fixes.md` has open items): the review's and the gate's small
findings that need no design. None expected; the line is cut by the author's word if `fixes.md` is empty.

### Last: measure, finalize

No novice pass: this work draws no view (the inline parser and the **now** rows land as `@molstar/ui` parts with
stories, played by the orchestrator's look). Finalize is the loop's.

## Measurements

The baseline only (the slicing plan): numbers, not budgets, for the engine; budgets for what this work adds.

| What | Path and test | Budget | Stage |
|---|---|---|---|
| bare engine startup, Node | SPIKE's branch `struct/spike`: `spike/measure-startup.ts`, the engine with the minimal spec, constructed and `init()` resolved, best of three on a quiet machine | none: the baseline, recorded | 1 |
| heap after startup, bare engine | the same script under `node --expose-gc`, after a GC, with `@molstar/test-harness`'s heap helper (`test-harness/src/heap.ts`) | none: the baseline | 1 |
| bare engine bundle, gzipped | `spike/bundle-entry.ts` (the engine and the minimal spec only), built the way `packages/seq/_measure/sizes.mjs` measures Seq\*'s | none: the baseline | 1 |
| unused managers' cost | startup and heap with and without the managers the plugin ignores (a probe on the spike branch) | none: the number decides the Tensions question | 1 |
| `run`'s concurrency by effect | `packages/ui/src/commands/_test/run.test.ts` (quick) | green, under 2 s for `packages/ui/src/commands` | 1 |
| `@molstar/ui`'s growth | the package's built entry, gzipped, before and after UI-NOW | ≤ +4 kB (the parser, the run queue, four small parts) | 1 |
| `@molstar/core` and `@molstar/seqx-core` | their built entries, gzipped | core grows by what Seq\* loses; Seq\*'s `size` script not grown | 2 |

## Order and parallelism

Three lanes at once (the author's: "Three at once"). Wave 1: SPIKE, UI-NOW, NAMES (its sheet). Wave 2, as seats open:
CORE-POLICY, QUERIES; NAMES's round 2 (applying the answers) counts as NAMES and waits for UI-NOW's merge, since a rename
may touch a name UI-NOW lands in `@molstar/ui`. Files, one owner each:

| Files | Owner |
|---|---|
| `packages/plugin/**`, `packages/graphics/**` (probes only) | SPIKE, on its throwaway branch |
| `packages/ui/src/commands/`, `components/params/`, `components/action-footer/`, `components/markdown/` (or a new `components/inline-html/`), `shell/` | UI-NOW |
| `.scaffolds/struct/design/*.md`, `packages/struct/storybook/src/_stories/design/code/**`, `design/code.mdx` | NAMES |
| `packages/core/src/util/assets-policy*`, `packages/core/src/data/archive*`, `packages/seq/core/src/context/`, `packages/seq/core/src/data/archive.ts` | CORE-POLICY |
| `.scaffolds/principles/**`, `.scaffolds/seq/principles/**`, the Modules section of `.scaffolds/struct/principles/README.md` | QUERIES |

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, every `package.json` (exports, the `"./<dir>/_test/*": null` entries), `biome.json`,
`scripts/workspace/inventory.json`, the root `tsconfig.json`, `storybook/packages.ts`, `.v6/changelogs/`
(`ui-struct-slice-0.md`, `core-assets-policy.md`), `.v6/plans/breaking-v6-changes.md`, `.scaffolds/struct/_checks/*.json`,
this work folder.

## Known risks

- The spike finds the engine's params less serializable than session.md assumes: a design question, asked at the gate,
  never settled by the spike.
- The unused managers cost more than the budget room: the Tensions question (a way to skip managers) becomes a change to
  `@molstar/plugin`, the author's call, and a slice-1 lane.
- NAMES waits on the author's answers; the gate cannot pass without them.
- Concurrency by effect in `CommandManager` changes what consumers saw (one run at a time): checked against every consumer.

## Out of scope

Any `@molstar/struct-*` package (slice-1 creates them); every `@molstar/ui` row not marked **now**; engine changes kept
in the repository (attach after load, settle counters, tiling: slice-1); foundations' left-open items that are not this
row's (`visual-language.stories.tsx`'s size, the dark stage canvas in the mocks: slice-2's view lanes).

## Briefs to write

SPIKE, UI-NOW, NAMES, CORE-POLICY, QUERIES (written with this plan); FIX at the gate if needed.

## Re-plan

- 2026-11-25, Gate 0 answered. Question 1, the API freeze (the author: "about freezing the API .. the high level shape
  yes, small amendments are ok as needs arise. if we made a mistake in the composition, will have to revisit that."):
  at GATE 1 the API's shape is frozen (the plugin object, the models' and commands' structure, the spec composition,
  the extension entries and places); a small amendment (a field, an argument, a name) lands with its need, its design
  and the code mocks in the same change, no drift note; a mistake in the composition is revisited with a drift note
  and the author's word. Questions 2–7: "rest ok as recommended, start the loop."
- 2026-11-25, NAMES's sheet answered (the author: "As recommended"): the 13 renames, `CommandRunOptions` and
  `CommandEffect` in `@molstar/ui`, and the four questions as recommended (`group` and `describe` on `@molstar/ui`'s
  `CommandManager`; one list of places and slots with one spelling; `plugin.models.themes` kept; `ClickEvent.effect`
  renamed `command`). NAMES's round 2 applies them after UI-NOW merges.
- 2026-11-25, GATE 1 answered (the author: "As recommended"): every item of [gate-1.md](gate-1.md) as recommended; the
  API's high-level shape frozen with G1-5 to G1-9. Applied by GATE1-APPLY (`briefs/gate1-apply.md`, the designs and
  the code mocks) and FIX (`briefs/fix.md`, G1-10); G1-5 and G1-6 are built as slice-1's first lane.
