# ASYNC lane: work that takes time, and how it is shown

Scope: Struct\* viewer, its extension views, `@molstar/ui`, Seq\*'s viewer. All evidence is **read** (source and specs)
unless marked `guess`. Nothing was run or looked at in a browser. Paths are under
`packages/`; `V` = `struct/viewer/src`, `P` = `struct/plugin/src`,
`U` = `ui/core/src`, `X` = `extensions`.

## The answer

The parts of a primitive exist; the join between them does not, so each caller makes its own.

- The **command manager** knows every run in flight, with its args, and refuses a duplicate press (`U/commands/manager.ts`
  `press`, `#goesOn`, about 803-844).
- The **views** have a look for pending (`Button busy`, `U/components/button/button.tsx`) and a keyed counter (`Pending`,
  `U/components/button/pending.ts`).
- **Nothing connects them.**
  - The published `CommandRun` drops the args (`U/commands/run-queue.ts:13-24`, `#publish` 144-155).
  - `ActionNow` has no `busy` (`U/components/action/action.ts`).
  - Struct\*'s views mostly bypass both. `viewer.run` calls `commands.run`, not `press` (`V/viewer.tsx:215-216`). An action
    that names its command (`source={…commands}`) is used in 5 places: the stage (2), Home, the selection bar, the shell.

So: do not add a new system. Publish what the manager knows as a followed state, let `Action` carry it, and make the
parts draw it. Then one content-state view.

## 1. Findings

| id | What a person or integrator meets | Cause | Mark | Severity | Size | Owner |
| --- | --- | --- | --- | --- | --- | --- |
| ASYNC-1 | "Stream density" in the inspector: a press shows nothing until the network answers, except the status pill after 500 ms. The button stays enabled. The same command from the tree's eye spins. | `V/views/volume/volume-view.tsx:382` (header eye, no `busy`), `:412` (button, no `busy`); the tree's eye goes through `Pending` (`V/views/scene/scene-view.tsx:89`) | read | failure | small | struct viewer (root: ASYNC-3) |
| ASYNC-2 | Membrane needs two presses with three texts between: "Loads when opened" → "Its extension is not loaded yet." → "Show computes it here" + Show. The first press only loads code. | The stub row has no eye (`X/anvil/src/struct-viewer.tsx`, `AnvilViews`); picking loads (`V/views/scene/scene-other-rows.tsx:280`); texts at `:135-141`, `:488`, `X/anvil/src/struct/viewer.ts` `rowLine` and `Body` | read | confusing | normal | struct viewer, anvil |
| ASYNC-3 | One command shows pending from one control and not from another. A script's or another view's run shows on none. | Pending is kept per view, by the press: 4 `Pending` holders (`V/views/scene/scene-tree.ts:137`, `scene-other-rows.tsx:48`, `V/views/state-tree/state-tree-model.ts:238`, `X/kinemage/src/struct/panel-model.ts:215`) | read | confusing | core | ui |
| ASYNC-4 | A second press on slow work queues it again (Download image, Save session, Export geometry, Apply). | `viewer.run` and the export models use `run`, which has no duplicate check; only `press` has it | read (double file: from the code, not tried) | failure | normal | ui, struct viewer |
| ASYNC-5 | Export: Download, Copy, Save session, Save state, geometry and models never show busy. With Auto-crop, Download first waits for the preview to settle with nothing shown. | `V/views/export/export-panel.tsx:313` and `:356` pass no `busy`; `export-model.ts:629` | read | failure | small | struct viewer |
| ASYNC-6 | Selection: every section's Apply (color, show as, clip, superpose …) shows no busy. | `V/views/selection/selection-view.tsx:236` | read | confusing | small | struct viewer |
| ASYNC-7 | A lazy part whose chunk fails leaves an empty place with no message and no Retry. In six cases the failure is kept until reload. | 12 hand-made loaders, listed in §1.3 | read | failure | normal | ui (one loader), struct viewer |
| ASYNC-8 | "Superpose" stays greyed with the reason "Loading" for ever if its chunk fails. | `V/views/selection/selection-model.ts:173`, `:342`; no catch at `selection-view.tsx:367-378` | read | failure | small | struct viewer |
| ASYNC-9 | Two unrelated actions share one busy: Apply (Wiggle) spins and disables Play, and the reverse. Zenodo's list and import share one too, but never show together. | `V/views/animation/animation-model.ts:158`, used at `animation-view.tsx:39` and `:66`; `X/zenodo/src/struct/section-model.ts:90` | read | confusing | small | struct viewer |
| ASYNC-10 | A dropped or picked large file: nothing until it has been read into memory, and then nothing in the files well either (it has no footer). | `V/views/home/home-model.ts` `openFiles` awaits `readFiles` before `#run`; `home-view.tsx:55` draws a footer only for a well with a label | read; the well without a footer: guess | confusing | small | struct viewer |
| ASYNC-11 | Snapshots: "Saving…" and "Opening…" are only the tooltip of a greyed ⋯. Add, Retake and Apply show nothing. | `V/views/snapshots/snapshots-model.ts:492-515`; `snapshots-view.tsx:297`, `:351-354` | read | confusing | small | struct viewer |
| ASYNC-12 | A refused control cannot say why to a keyboard: native `disabled` with the reason in the tooltip. | `scene-other-rows.tsx:387` (Open), `V/views/scene/scene-eye.tsx` (`disabled`), `X/model-archive/src/struct/pane.tsx:106`, `X/command-language/src/struct/console-view.tsx:467`, `:546`, `snapshots-view.tsx:324` | read | confusing | small | each |
| ASYNC-13 | A form's button loses the focus the moment it is pressed. | `ActionFooter` uses native `disabled={busy}` (`U/components/action-footer/action-footer.tsx`), while `Button busy` stays focusable | read | polish | small | ui |
| ASYNC-14 | A text-only button cannot show busy at all: it only greys. "Stream density", "Show" and "Retry" are text-only. | `Button` draws the spinner only in an icon's place (`button.tsx`, the `props.icon !== undefined` branch) | read | confusing | small | ui |
| ASYNC-15 | Cancel is offered where it cannot stop the work. The pill's Cancel on Membrane has no effect on the computation; on Density the request runs to its end first. | `X/anvil/src/struct/plugin.ts:175` uses `signal` only for hide and is cancellable by default; `P/features/volume/run.ts:544-548` checks the signal after the awaited action | read | confusing | normal | anvil, struct plugin |
| ASYNC-16 | Different waits before anything shows: 0 ms (button), 300 (skeleton), 500 (pill), 1000 (row text, overlay). No minimum time shown, so a quick toggle flashes a spinner. | `button.tsx`; `U/components/skeleton/skeleton.tsx`; `P/config.ts:143`; `V/views/delayed.ts` | read; the flash: guess | polish | normal | ui |
| ASYNC-17 | A scene row can show two spinners: the node's pending mark beside its eye's. | `scene-view.tsx:80` and `:89` | read; both at once: guess | polish | small | struct viewer |
| ASYNC-18 | Failure looks different by place: Density's is the muted *empty* look, symmetry's and PAE's the error look, Membrane has none (the row says "Show computes it here" again). | `volume-view.tsx:394-405` (`ViewEmpty`), `X/assembly-symmetry/src/struct/viewer.ts` and `pane.tsx` (`ViewError`), `X/anvil/src/struct/viewer.ts` | read | confusing | small | each |
| ASYNC-19 | A leaf node's inspector eye shows no pending; a parent's does. | `V/views/scene/scene-inspector-view.tsx:75-90` | read | polish | small | struct viewer |
| ASYNC-20 | An integrator writing a row, a section or a pane writes the state machine again. Symmetry and PAE each have a `Phase`, a `fetching` counter and an `error`. | `X/assembly-symmetry/src/struct/plugin.ts:77`, `:115-124`, `:206-216`; `X/model-archive/src/struct/plugin.ts:62`, `:237-276`, `:400-433`; `pane.tsx:95-96` | read | confusing | core | ui, struct viewer |
| ASYNC-21 | The skeleton pattern the specs ask for is not used: `Loading` and `Loaded` have no user in Struct\*, its extensions or Seq\*. The one use is a bare `<Skeleton>`. | `volume-view.tsx:466` | read | polish | normal | struct viewer |

### 1.1 Inventory of async starts

Started: **T** tracked by the row's `Pending`; **F** `ActionFooter` with `busy`; **V** `void run(…)`, nothing kept.
"Status line" on failure means the shared error with Retry and Show (`V/status.ts`). Every command run also gets the pill
after 500 ms with Cancel unless it is `cancellable: false`. "Twice" = a second press starts or queues it again.

| Start | How | At once | During | On failure | Twice | Disabled says why |
| --- | --- | --- | --- | --- | --- | --- |
| **Scene** | | | | | | |
| Tree eye (node, group) | T | spinner in the eye | spinner; a pending node also a mark | status line | no | – |
| Inspector eye, parent / leaf | T / V | spinner / nothing | same | status line | no / yes | – |
| Density: tree eye | T | spinner | "X-ray 1abc · waiting" | row "failed: …"; status line | no | – |
| Density: inspector eye, "Stream density", Retry | V | nothing | nothing, then a skeleton while waiting | muted text + Retry; status line | yes | – |
| Density: row menu, structure menu | V | nothing | nothing | row text; status line | yes | – |
| Other row's eye, Open, Remove | T | spinner | spinner | status line | no | tooltip only, native `disabled` |
| Lazy other row's load (pick, Open, Retry) | T | mark "Working" | "Loading…" | "Could not load: …" + Retry | no | – |
| Membrane: Show, "Select embedded" | V | nothing | nothing | status line only | yes (second says "already shows") | – |
| Membrane: Fit… | command form | menu closes | pill | status line | – | command's reason |
| Symmetry: Show, Retry in the body | V, two runs by hand | "Fetching the symmetries from X…", no spinner | same | error look + Retry; status line | button replaced | – |
| PAE: Fetch in pane | V | loader + "Fetching the PAE from X…" | same | error look + Retry; status line | button replaced | tooltip only |
| PAE: row Open, inspector footer | T, F | spinner | "Fetching from X…" | "X failed", error look without Retry; status line | no | tooltip / footer reason |
| Unit cell: eye; properties | T; read | spinner; "Reading its properties…" | same | status line; the reading row stays | no | – |
| Menus: focus, rename, remove, visibility, representation | V | nothing | nothing | status line | yes | command's `when` |
| Particle target: file, URL | V | row "loading" with its icon | same | row warning mark; status line | yes | – |
| Lazy group open | read | nothing, then "Loading…" row | same | – | – | – |
| **Home** | | | | | | |
| Each well (Download structure …) | F | spinner | spinner | status line; form kept | no (`if (busy.value) return`) | field error |
| Files: pick, drop | own busy, set after the read | nothing | pill | status line | yes | – |
| Zenodo: Load Record, Import File | F | spinner | spinner | status line | no | yes / – |
| SB NCBR: Load Tunnels | F | spinner | spinner | status line | no | – |
| SB NCBR: charge set choice | V | nothing | nothing | status line | yes | – |
| **Selection** | | | | | | |
| Sections' Apply | V | nothing | pill; superpose: overlay after 1 s | status line | yes | yes (footer reason) |
| Bar and context menu actions, Save as | V | nothing | nothing | status line | yes | command's reason |
| Clipping, measure, move rows | V | nothing | nothing | status line | yes | partly |
| **Looks, settings** | | | | | | |
| Preset, theme, layers (validation reports are themes and presets here: rcsb, pdbe, wwpdb) | command | nothing in the form | pill | status line | yes | command's reason |
| Theme swatches (`loadAll`) | direct promise | empty swatches | – | – | no | – |
| Canvas effects (lazy parts) | setting | "Loading…" note under the row | same | "Could not be loaded. Turn it off and on to try again." | no | – |
| Behavior switches, params | transaction; read | switch moves; params read at unfold | – | "Its options could not be read: …" + Try again | – | – |
| Debug helpers' switches | V | switch moves | – | status line | yes | – |
| Kept data: forget, clear | command | nothing | – | status line | yes | – |
| **Export** | | | | | | |
| Image Download, Copy | V through `saying` | nothing | overlay after 1 s | status line | yes | yes (footer reason) |
| Crop to content | V | nothing | nothing | nothing | yes | – |
| Preview | own loop | "settling" on the picture | stale mark | – | – | – |
| Save session, Save state, geometry, models | V through `saying` | nothing | pill | status line | yes | yes |
| Copy MVS camera | V, `.then(say)`, no catch | nothing | – | none seen | yes | – |
| Animation (video) Render | F, own `footer` machine | spinner | overlay with frames and Cancel | footer info; status line | no | yes ("Checking the encoder…") |
| Animation (video) side itself | extension load | blank | blank | "Video export could not load: …", no Retry | – | – |
| **Snapshots, story, animation** | | | | | | |
| Save or Open session (⋯) | own busy | ⋯ greys | tooltip "Saving…" | status line | no | tooltip only |
| Add, Retake, Apply, transitions | V | nothing | pill | status line | yes | – |
| Story audio | model state | "Loading…" and a Cancel | same | "Could not play" | no | native `disabled`, no reason |
| Play, Apply (Wiggle) | F, one busy for both | both spin | – | status line | no | – |
| Frames, particle frames (scrub) | latest wins, one in flight | the bar follows | – | status line | no | – |
| **State tree** | | | | | | |
| Eye, Retry in a row | T | spinner | spinner; pending mark | row mark, error look + Retry; status line | no | – |
| Update, Apply, Add | F | spinner | spinner | status line; draft kept | no | yes |
| Parameters' read | read | "Reading its parameters…" | same | the reading row stays | – | – |
| **Shell** | | | | | | |
| Lazy panels (`lazyView`, `chunkView`) | mount | blank | blank | "… could not load" + Retry, `role="status"` | no | – |
| Lazy chunks by hand (12) | mount | blank | blank | silent | – | – |
| Command menu: a pick; a lazy command | `press` path | menu closes; "Loading…" | pill | in the menu or status line | refused: "X is still running." | yes |
| Console: run; its load | own entries; extension load | loader per entry; "Loading the PyMOL and VMD commands…" | same | entry mark; muted text + Retry | – | tooltip only |
| Kinemage: eye, view, Next frame | T | spinner | spinner | status line | no | native `disabled`, no reason |
| Unknown hosts prompt | waits on the person | toolbar asks | – | – | – | – |

### 1.2 The distinct patterns in use

1. `Pending` by row key: **4** holders (ASYNC-3).
2. A hand-kept `busy` with try/finally: **8** sites in **6** files: `home-model.ts:195`, `animation-model.ts:212`,
   `snapshots-model.ts:492`, `state-tree-model.ts:165` and `:218`, zenodo `section-model.ts` (list, load), sb-ncbr
   `section.tsx:54`.
3. A `fetching` counter with `error` and a `Phase`: **2** (symmetry, PAE).
4. Own state machines: **4** (video footer, export preview, places' `stub | loading | failed`, console).
5. Fire and forget, `void run(…)`: **45** lines in `V` match my search; a floor, and it includes instant commands.
6. Lazy code: **4** kinds: `lazyView`, `LoadOnce` (1 user), `loadSceneOther` (retries, logs), and **12** by hand.
7. Waits: **4** values (ASYNC-16).

### 1.3 Lazy chunks loaded by hand, silent on failure

- `V/views/scene/scene-density-view.tsx:38`
- `scene-inspector-view.tsx:295` (failure kept)
- `scene-density.ts:47` and `:53` (asked once, failure kept)
- `V/views/particles/scene-particles.ts:54` (asked once, failure kept)
- `particles/particle-section.tsx:25`
- `V/views/selection/selection-view.tsx:356` and `:367` (failure kept: their models' `??=`, `selection-model.ts:325`, `:342`)
- `V/views/sequence/group-inspector.tsx:29`
- `sequence/sequence-band.ts:69` and `:86`
- `V/views/story/story-card-view.tsx:31`
- `V/views/help/help-tab.ts:34`
- `V/views/trajectory/frames-bar.tsx:35-38` (failure kept)

`scene-density.ts` counts as one, `sequence-band.ts` as one: 12 loaders with `selection-view.tsx`'s two.

### 1.4 Seq\*

- **Data in view** is modelled well and is the best example here. A tile is `pending | failed | …`
  (`seq/core/src/data/store-types.ts:61-77`), a failed one is retried with backoff, then a cooldown, and layers draw
  placeholders for both.
- **Per track** nothing says pending: known, `seq/TODO.md:235`.
- **Header menus and parts** load at first open: the press shows nothing meanwhile, and the promise is kept with `??=` and
  no catch, so a failed chunk is kept (`seq/viewer/src/mount-header-menu.ts:32`, `:58`; the legend's eyes,
  `mount-legend.ts:62`). Severity confusing, size small, owner seq viewer: use `LoadOnce`.
- **Commands** from headers and the legend are `void viewer.execute(…)`: no pending. Most are instant view changes.
  I did not list each one.

## 2. The patterns proposed

### 2.1 Activity: the runs of a command, as a state (`@molstar/ui/commands`)

```ts
interface Activity {
  readonly state: 'idle' | 'loading' | 'queued' | 'running' | 'cancelling'; // loading: a lazy command's part
  readonly progress?: { current: number; max: number; label?: string };
  /** The last run's failure, until one with the same values starts. */
  readonly failed?: { readonly message: string };
  cancel?(): void; // absent when it cannot stop
}
manager.activity(of: { command: string | readonly string[]; values?: CommandArgs }): ReadonlyState<Activity>;
```

- **Derived**, from `runs` plus `args` (add `args` to `CommandRun`) and the presses not in the queue yet (`#pressed`).
- `values` match when they are a subset of the run's args. `{ structure }` finds every run about that structure.
- It shows the same thing whoever asked: the tree's eye, the inspector's button, a menu, a script.
- It is headless and outlives the view. The failure moves out of `DensityRows.#failed` and the two `Status` maps.
- `models.tasks` should carry the command id and args too. Its own comment asks for a link: "`CommandRun` carries no signal
  to match by" (`P/models/tasks.ts:178-181`).

### 2.2 Action carries it

```ts
interface ActionNow { /* … */ readonly busy?: boolean; readonly progress?: Activity['progress']; cancel?(): void }
interface OwnAction { /* … */ run?(at?: HTMLElement): void | Promise<unknown>; readonly busy?: Live<boolean | undefined> }
```

- A command action's `busy` comes from its activity (`actionOf`, `followAction`).
- An own action that returns a promise is tracked by the part, with `Pending` inside `readAction`; a second press meanwhile
  does nothing.
- Drawn by `Button`, `ActionFooter`, `ActionToolbar`, `MenuItem`, `SwitchRow` and Struct\*'s `Eye`. Each part's own `busy`
  prop stays, for work that is no action.
- `viewer.run` gets a sibling, `viewer.press(id, args)`, with the manager's duplicate check. Controls use it; scripts and
  followed edits keep `run`.

**A third party gets it for free**: an extension that writes `action={{ command: 'my.fetch', values: { structure } }}`, or
returns its promise from `run`, gets pending, no double start, the reason, progress and Cancel with no state of its own.

### 2.3 One rule for time and place (`@molstar/ui`)

| Moment | What |
| --- | --- |
| at the press | inert, `aria-disabled` (never `disabled`: the focus stays), `aria-busy` |
| after 150 ms | the spinner |
| once shown | at least 400 ms |
| after 500 ms | the pill, as now |
| after 1 s | the overlay for work that holds the app, as now |

- The numbers are proposals, not measured. One helper with injected timers replaces `V/views/delayed.ts`.
- **No jump**: the spinner takes the icon's box. A text-only button keeps its width and draws the spinner over its label.
- **Announced once**, by the status line. A button's `aria-busy` is silent, so nothing is read twice.
- **Error**: the message is posted once to the status line, with Retry. A thing with a place of its own also keeps the
  failed state there (see 2.4 and §3).

### 2.4 Content states: one model, one view

```ts
type ContentState<T> =
  | { state: 'idle'; offer?: string; action?: Action } // off, or not there yet: what turning it on does
  | { state: 'loading'; what?: string; cancel?(): void }
  | { state: 'empty'; why: string; action?: Action }
  | { state: 'unavailable'; why: string }
  | { state: 'failed'; message: string; retry?: Action }
  | { state: 'ready'; value: T };

<ViewContent state={s} placeholder={shapes}>{(value) => …}</ViewContent>
```

It is built on what is there: `Loaded` and `Loading`, `ViewEmpty`, `ViewError`. A row's line reads the same model, so row
and inspector cannot disagree. `LazyPart`, a small part over `LoadOnce`, gives code the same states.

| State | Row's line | Inspector or view | Replaces |
| --- | --- | --- | --- |
| off | "Off" (+ a fact: "Off · 30.2 Å thick") | what turning on costs, and the switch | "off", "Streaming is off.", "Show computes it here", "Not loaded · X", "Loads when opened" |
| loading | "Loading…" or the verb and source: "Fetching from RCSB PDB…" | placeholder, or the same words; Cancel | "loading", "Working", "waiting", "Waiting for density", "Reading its …", "Its extension is not loaded yet." |
| empty | the fact: "No symmetry but C1" | the same, and what to do | – |
| unavailable | "Not available: why" | the why | unchanged |
| failed | "Failed: why" | error look, the why, Retry | "failed: …", "Could not load: …", "Streaming failed: …", "X failed", "X could not load" |

Applies to: `DensityView`, symmetry's and PAE's `Phase`, the PAE pane, Membrane's body, the unit cell's and state tree's
"Reading …" rows, `lazyView`, the 12 loaders, the video side, the console tab, behavior params, canvas effects.

### 2.5 Off features are switches

For density, membrane, unit cell, symmetry and any extension row:

1. **One press on the row's eye** does all of it: load the code, fetch or compute, show. Pending is on that eye throughout,
   and the line says the step ("Loading…", "Computing…", "Fetching from X…").
2. **A lazy stub declares its eye**: `eye: { command: 'anvil.show' }`, `shown` being false until the part is in. This needs
   no new loading: the plugin stub already lists the command, and the manager loads a stub command's part within its run.
   The words "extension" and "not loaded" leave the UI.
3. **Picking the row never starts the work.** It may load the code quietly. The inspector says the cost in a line
   ("Computed here with ANVIL", "Fetched from RCSB PDB") beside one switch, which is the same action as the eye, so it
   shows the same pending.
4. **Failure**: the eye goes back to off, the line says "Failed: why", the inspector has Retry; the eye also retries.
5. **Cancel**: in the pill and the inspector's loading state. A command that cannot stop says `cancellable: false`.
6. **`eye.first` goes**: `assembly-symmetry.show` already fetches (`plugin.ts:317-320`). An answer of C1 only must then be
   an ordinary result of that command, not a refusal, or it is said twice, which is why `first` was made.

### 2.6 Order

1. ui: `args` on `CommandRun`, `activity`, `busy` in `Action`, spinner on text-only buttons, footer keeps focus.
2. Struct\*: density, membrane stub eye, export, selection Apply, snapshots.
3. ui: `ContentState`, `ViewContent`, `LazyPart`; move the 12 loaders and `lazyView` onto it.
4. Symmetry and PAE drop their `Phase`; Seq\* uses `LoadOnce`.

ASYNC-1, 5, 6, 9 and 19 can be fixed first with today's `Pending`, but that adds holders the pattern then removes.

## 3. Rules and designs it changes

| Where | Words | Change |
| --- | --- | --- |
| `ui/core/src/styles/_spec/README.md` §8.5 (about 607-613) | "**A row's async state**: from a press until its work settles (`Pending` … held by the view's model …" | Every action's, not only a row's; derived from the runs; with a delay and a minimum |
| `ui/core/src/commands/_spec/README.md` §4.7 (482) | "`runs` lists every run in flight as `CommandRun` (`id`, `command`, `effect`, `status` … `progress?`" | adds `args`; new `activity` |
| ui's action `_spec` §1, §4 | an action's fields | adds `busy`, `progress`, `cancel`; `run` may return a promise |
| `ui/core/src/components/action-footer/_spec/README.md:26` | "**`busy`**: a spinner, the action `disabled`" | `aria-disabled`, as `Button` |
| `struct/viewer/_spec/scene.md:207` | "its label, "Loads when opened" (then "Loading…", or "Could not load: …" with Retry); picked or opened, it loads" | a stub may declare an eye; "Off" |
| `scene.md` (The row) | "the placeholder has no eye" | it has one when declared |
| `scene.md:372` | "off, "Streaming is off." with Stream density; failed, why with Retry" | the switch, with pending; error look |
| `frame.md:187` | "A lazy chunk that fails to load leaves one line in its place with Retry" | kept, and made true for the 12 loaders |
| `.scaffolds/struct/design/edge-cases.md` EC-223 | "a failure in the status line naming the service, with Retry, the row's offer as it was" | the row keeps "Failed: why" |

**Not contradicted.** `visual-language.md` B9 says a command's failure goes to the status line and "never shows inline in a
form or a panel", but keeps in place "a failure that is the lasting state of a thing (… a failed density stream on its row
…)". The proposal applies that exception to every row that can be on or off. Forms keep the rule.

**Rules the code breaks today**: `ux-principles.md` §6, "A press shows its effect, or its pending state, within a frame or
two" (ASYNC-1, 5, 6) and "Never a blank pane, never a spinner without a label" (ASYNC-7); styles §8.5, "never hidden or
`disabled` silently" (ASYNC-12); styles §8.4, "loading is a skeleton in place" (ASYNC-21).

**Already known**: `seq/TODO.md:235` only. I found no entry for the rest in `struct/TODO.md`; `ui` has no TODO file at the
paths I tried.

## 4. Questions for the author

1. **May one press on a row's eye fetch from the network?** Recommend yes: Density's and Symmetry's eyes already do, and
   the line names the service beforehand.
2. **What does a press on a busy eye do: nothing, or cancel?** Recommend nothing. Cancel stands in the inspector and the
   pill, so a nervous second click never undoes the first.
3. **Should a feature that failed say so on its row until it is retried, besides the status line?** Recommend yes, for
   things with a row; forms stay as they are.
4. **150 ms before a spinner and 400 ms at least: fine as a start?** Recommend yes, then judge them by eye on density,
   membrane and a quick eye toggle.

## 5. Not verified

- Nothing was seen running: the spinner flash, two spinners on one row, two files from a double press on Download, and the
  empty places after a failed chunk are read from code.
- The author's "Pick a row to see it here" after a first click on Membrane. By the code the pick should survive the load.
  A second click on a picked row unpicks it and shows exactly that text. The row could also be unpicked for a moment if
  its `when` turns false while the facts are read again. Both are guesses; the SCENE lane can try it.
- What a cancelled Density turn-on leaves in the tree.
- Seq\*'s commands one by one, and its storybook hosts.
