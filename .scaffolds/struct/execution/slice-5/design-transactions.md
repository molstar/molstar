# Optimistic transactions: the design (slice-5)

For the author's approval before any code (the author, 2026-11-30: "some concept of an 'optimistic transaction' which
we use consistently across the entire app where appropriate … combined with 'transaction manager' on the root reactive
model"). Feedback: `feedback.md` ("Every edit, an optimistic transaction" and the entries it names). Agents: a rule and
its reason each; `path:line` is the evidence; **confirmed** = read in the code, **suspected** = a measurement named.

## 0. In one paragraph

An edit shows at once (its optimistic value), is sent as the latest value per key with at most one run in flight,
ends as one history step, and either settles into the authoritative value with no visible change or rolls back with
its reason. A transaction manager on `CommandManager` (the root reactive model every view and the plugin already
share) keys them. **The optimistic value is the UI's source of truth**: the plugin's read models (the scene's cells,
the looks, density streams, cuts, poses) are each composed once as committed ⊕ pending (§4.7), so every reader, the
ones that never heard of transactions included, sees an edit in the flush it is made and its settle or rollback in
one flush; only History, saving and agents read the committed value, by name. That alone does not fix the symptoms: four of the six come from **views that rebuild what they
edit** (a `For`/`Show` keyed by a value, an inspector emptied before the next is read) and one from **the engine
marking a whole subtree pending**. The design is therefore three rules that go together: transactions (§4), stable
identity under an edit (§5), and minimal engine writes (§6).

## 1. How an edit travels today

control (`<input type=range>`, `frameInput`, `packages/ui/src/components/params/params-fields.tsx:282-295`, one set a
frame) → `ParamsFormModel.set/setAt` (`packages/ui/src/forms/params-form.ts:82-88,152-163`: a new values record,
`onChange`) → the view model's handler → `viewer.run(id, args, { gesture? })` → ui's `CommandManager` lane (commands
§4.7) → struct runner (`packages/struct/plugin/src/commands/runner.ts:495-569`: a commit is a history step; same
`gesture` + the definition's `coalesce` = one open group, EC-134) → engine transaction → the plugin's models change →
the view model reads back (`scene.read-node`, `clipping.list`, `move.list`, `volume.get-streaming`) → `form.load(…)`
(`params-form.ts:91-93`, `Object.is` on the record) **or a new form / a new DOM subtree** → view.

What survives a read-back depends on each view's model. The Scene inspector's full form is the one done right: one
form per node, loaded in place with `keepSame` (`packages/struct/viewer/src/views/scene/scene-inspector.ts:116-129,
314-325`), held while focused or pressed (EC-42, `:157-161,304-348`). The others differ, below.

## 2. The symptoms' causes

| #   | Symptom                                     | Cause                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | Confidence                                                                                                                                                                                                                                                                                    |
| --- | ------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1a  | Entity eye: the whole Scene tree flashes    | `contents.set-visibility` retags the **structure** (`packages/struct/plugin/src/features/component/index.ts:374-375`) and rewrites **every** component's `type` with a fresh object (`:377-386`; `setParams`' `shallowEqual` sees a new `type`, `packages/core/src/state/tree/transient.ts:240-253`). A tag change is a new version (`transient.ts:257-272`), so the structure is an update root and `initCellStatus` marks its **whole subtree** `pending` (`packages/core/src/state/state.ts:751-754,877-893`). The scene model maps `pending` to the row's "loading" description and mark (`packages/struct/plugin/src/models/scene.ts:326`, `packages/struct/viewer/src/views/scene/scene-tree.ts:626-627`, `scene-view.tsx:112,117`). | confirmed (the marking); suspected that rows are also re-made: `DomProbe` counts during one toggle (ui dom §9)                                                                                                                                                                               |
| 1b  | The Ligand's row "loading" for good         | Hiding the only heme empties the Ligand component, whose transform returns `StateObject.Null` when empty (`packages/plugin/core/src/state/helpers/structure-component.ts:167`). Below a Null result the children are cleared by `doError(…, silent)` (`state.ts:1378-1381`), which never resets the status `initCellStatus` set: the representation stays `pending` until some later pass reaches it (`state.ts:1264-1297`; reconcile.md §5 says "cleared", not with what status). No inspector body: `scene.read-node` of a cell with no object has no params.         | confirmed by reading; one check: the Ligand cell's `obj === StateObject.Null` after the hide (its `nullIfEmpty`)                                                                                                                                                                              |
| 2a  | Density: a param scrolls the inspector away | The channel forms are a `For` keyed by **every value** (`packages/struct/viewer/src/views/volume/volume-view.tsx:443-448`), so each edit makes a new `ChannelForm` and a new `ParamsFormModel` (`:332-338`, `volume-inspector.ts:540-564`): the subtree is replaced, its height moves, the scroll with it. The group levels re-render too: `groups` makes new objects on each state (`volume-inspector.ts:425-444`) and a `For` renders anew a new value under a kept key (ui dom §5).                                                                                 | confirmed                                                                                                                                                                                                                                                                                     |
| 2b  | Density: a slider can't be scrubbed         | Same replacement: the `<input type=range>` under the pointer is removed after the first frame's set. Also every frame is its own `volume.set-streaming` (no gesture, and the command has no `coalesce`: `packages/struct/plugin/src/features/volume/index.ts:417-421`), each awaited with a read (`density-rows.ts:137-139`), none dropped: a backlog of runs and steps.                                                                                                                                                                                              | confirmed                                                                                                                                                                                                                                                                                     |
| 2c  | Density channels: the empty state flashes   | `SceneInspectorModel.#pick` disposes and **sets `undefined`** before reading the next node (`scene-inspector.ts:476-483`), the read is a command (`:507-524`), and the view's `For` falls back to "Pick a row" meanwhile (`scene-view.tsx:615-621`). `LazyVolume` adds a frame: the chunk's promise resolves late even when loaded (`scene-density-view.tsx:30-34`).                                                                                                                                                                                                    | confirmed (the empty frame is in the DOM); painted only across a task boundary in the read, as the author saw                                                                                                                                                                                 |
| 3a  | Clipping: Depth can't be scrubbed           | The cut rows are a `For` keyed by the cut's JSON (`packages/struct/viewer/src/views/selection/clipping-view.tsx:253`): each `clipping.update` + `refresh` (`clipping-model.ts:656-668`) changes `scale`, so the `CutRow`, its `CutEditor` and the slider are made again (`clipping-view.tsx:229,150`). The form model survives (model-owned `editForm`, `clipping-model.ts:309-338`); its DOM does not.                                                                                                                                                             | confirmed                                                                                                                                                                                                                                                                                     |
| 3b  | Move: Turn can't be scrubbed                | Each `move.set` re-reads `move.list` (`move-model.ts:141-145,115-119`), whose new objects make `shown` a new value (`move-model.ts:73-76`); `<Show when={model.shown}>` renders anew on a new identity (`move-view.tsx:76`, ui dom §5), so `PoseForm` and its slider are made again.                                                                                                                                                                                                                                                                                  | confirmed                                                                                                                                                                                                                                                                                     |
| 4   | Clipping: None refused mid-choice           | Each checklist toggle is applied at once (`clipping-model.ts:731-742`, `#through` `:713-729`), and `clipping.apply … on: false` for every representation throws `struct.clipping.last-representation` (`packages/struct/plugin/src/features/clipping/index.ts:142-143`, EC-97); the field is put back (`clipping-model.ts:745-751`). Validation is judged per toggle, not at the end of the choice.                                                                                                                                                                   | confirmed                                                                                                                                                                                                                                                                                     |
| 5   | Export: Axes/Legend flicker the whole UI    | Not a view remount (the orchestrator's 12 mutations; the form round trip `export-model.ts:201` loads primitives, no row renders). Every request change marks the preview stale and re-renders it 300 ms later (`export-model.ts:289-301`) through `export.image` on the **main canvas's** `Canvas3D` and GL context (`packages/struct/plugin/src/features/export/render.ts:187-196`: `c.commit(true)`, a shared `ImagePass`). Suspect: that render disturbs the main canvas's frame (its sample accumulation or drawing buffer). Aside: the preview's own args name no overlays (`export-model.ts:383-387`), relevant to Legend's "changes nothing". | suspected. Measure: (a) when the flicker comes: at the toggle (state) or ~300 ms after (preview); (b) toggle with the preview stopped (`watch`'s stop): gone ⇒ the preview render; (c) count `Canvas3D` draws and resets of its multisample/illumination accumulation during one preview render |
| 6   | Color › Reset adds an entry                 | By design today: Reset is `representation.add-layer { value: 'clear' }` (`selection-model.ts:546-550`, v5's Reset). Unrelated to transactions: the feedback's own fix (a ✕ per entry, drop Reset) stands.                                                                                                                                                                                                                                                                                                                                                         | confirmed                                                                                                                                                                                                                                                                                     |

Shared causes: **2a, 2b, 3a, 3b** are one: a subtree keyed or shown by a value the edit changes (§5). **1a, 2c** are
"an intermediate state shown" (a whole-subtree `pending`; an emptied inspector) (§5.3, §6). **4** is validation timing
(§4.6). **1b** is the engine's status (§6). **5** is likely graphics, outside transactions. **6** stands alone.

## 3. What exists (reused, not duplicated)

| Exists                                                                                                                                                        | Where                                                                    | Becomes                                                                                                |
| ------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------ |
| Gesture coalescing: same `gesture` + `coalesce` = one open history group, closed by the next other run                                                       | `runner.ts:505-528,560-565`; ui `CommandRunOptions.gesture` (`types.ts:75`) | a transaction's step; gains an explicit end (§4.4)                                                     |
| History groups, rollback of a failed run/group, "no inner change: no step"                                                                                    | `packages/ui/src/history/history-model.ts` (history §1)                   | the rollback of a failed commit; a cancelled drag is no step                                          |
| The lane: commits one at a time                                                                                                                               | ui commands §4.7                                                          | the serialisation against the state: the manager adds no lock                                         |
| `KeyedState` / `KeyedSelector`: per-key followers, `replace` costs the followed keys                                                                          | `packages/core/src/reactive/keyed.ts` (reactive §8)                       | the manager's pending table                                                                           |
| `batch`, "a set back keeps the version"                                                                                                                       | reactive §4                                                               | settling writes nothing when the read-back equals the optimistic value                                |
| `latestWins` (one run, the latest again after it)                                                                                                             | `clipping-model.ts:33-55` (private)                                       | moved into the manager: one send in flight per key                                                    |
| `editForm` (one in flight, fields merged, reload after)                                                                                                       | `clipping-model.ts:309-338`                                               | replaced by a form bound to transactions                                                              |
| EC-42 hold: `#focused`/`#gesture`/`#pending`, `beginGesture`/`endGesture`, `keepSame`                                                                         | `scene-inspector.ts:157-161,294-348`; `scene-view.tsx:500-527`            | generalised per path: a path with an open transaction is not loaded; `keepSame` kept                  |
| Ad-hoc optimistic values: `#drag`, `#sent`, `#inflight`; `#points`; Density's `#drag` map                                                                     | `volume-inspector.ts:99-123,194-220,300-344,373-374,517-537`              | each one transaction                                                                                  |
| `CellDraft` (a draft until Update, `stale`, `editing`)                                                                                                        | `state-tree-model.ts:64-188`                                              | stays: an explicit draft with Update is not optimistic (§4.2)                                         |
| `beginGesture` wrappers on pointerdown capture                                                                                                                | `scene-view.tsx:517-527`, `clipping-view.tsx:36-58`, `move-view.tsx:21-38` | replaced by the field's own begin/commit (§4.5)                                                       |
| DOM: `latest` (abort older), `restartable`, `workQueue`, `drag`                                                                                               | ui dom §6, §8                                                            | not used by the manager (they need a view scope; the manager is headless). `drag` stays the controls' |

## 4. Transactions

### 4.1 What one is

- **A transaction is one person's edit of one key**: `key` (what it edits: `cell:<ref>/type.params.alpha`,
  `cut:<ref>/size`, `density:<structure>/2fo-fc/opacity`, `cell:<ref>/visible`), its `base` (the authoritative value at
  begin), its `value` (the optimistic one), a `gesture` id, and a phase: `open` → `committing` → `settled`, or
  `failed` (with the reason) / `cancelled`. Why a key, not a form: two controls never edit one key, and a view follows
  exactly the keys it draws.
- **Keys are the model's identity, never a view's string**: a view begins a transaction through the read model that
  holds the value (`models.scene.edit(ref, path)`, `models.density.edit(structure, channel, field)`, §4.7), which
  makes the spec and its key (`cell:<ref>/<param path>`, `density:<structure>/<channel>/<field>`, `cut:<ref>/<field>`,
  `pose:<ref>`, `look:<view>/<path>`, `layer:<ref>`) with one key function per area beside the model. Why: the writer
  and every reader compose through the same function, so two readers of one value cannot disagree.
- **API** (headless, `@molstar/ui/commands/transactions.ts`; the generic part, keys opaque to it):
  - `begin(spec): Transaction<T>`; `spec`: `key`, `read: ReadonlyState<T>` (the authoritative value), `send(value,
    { gesture }) → Promise<CommandOutcome>`, `equals?` (default `Object.is`; forms pass `PD.isParamEqual`),
    `validate?(value) → reason | undefined`, `live?` (default true), `label?`.
  - **Live by default; a command that `Recreate`s (a surface, a density re-made) is `live: false`: one send at
    release** (decided by the author, 2026-11-30). The area's `edit` sets it from the command, not the view.
  - `Transaction`: `update(value)`, `commit() → Promise<TxOutcome>`, `cancel(reason?)`.
  - `edit(spec, value)`: begin, update, commit in one (a click, a typed value, a pick).
- **`update` is synchronous and local**: the key's optimistic value is set (one state set); with `live`, a send is
  asked (§4.3). Why: the control and every view of the key change in the same flush as the input, whatever the engine
  takes.
- **`commit`** judges `validate` on the last value (§4.6), sends it if not yet sent, waits for the sends, ends the
  gesture (one step, §4.4), then **settles** (§4.5). **`cancel`** drops the optimistic value; a `live` one that sent
  something sends `base` within the same gesture, so the group has no inner change and is no step (history §1).
- **A failure rolls back**: a refused or thrown send (or a refused `validate`) ends the transaction `failed` with the
  outcome's message; the optimistic value goes, the authoritative shows; the history group's own rollback restored
  the engine (F-HIST-1). The reason is the status line's (as every failed run's) and the key's (`state(key)`), so a
  field can say it beside itself.

### 4.2 When not to use one

- **No local value to show**: load, a preset, a download, an export, a query: their result is the engine's to make.
  They run as commands with the status line.
- **A draft with an explicit apply**: the state tree's cell (`CellDraft`), command forms, dialogs. The person chose
  "edit, then Update"; nothing is sent before.
- **Several keys at once that must agree** (a preset over many nodes, Clear all): a history `group`, not N
  transactions.
- **Irreversible effects** (remove a node, delete a snapshot): no optimistic removal; the row goes when the engine says.
- **Reads and navigation** (picking a row, opening an inspector): not an edit, but the same rule of no intermediate
  state applies (§5.3).

### 4.3 The manager

- **Where**: `CommandManager.transactions` (`packages/ui/src/commands/manager.ts:97`, a `ReactiveModel`: the root model
  the plugin is built on, `plugin.commands`). Why there: it owns the lane (serialisation), the history hooks
  (gestures), the origins and the run outcomes; it is headless (memory: UI works headless); the plugin, every view and
  an agent reach it as `plugin.commands`; layering holds (`@molstar/ui` is below `@molstar/struct-plugin`, which already
  imports its manager). The struct viewer adds nothing of its own: `viewer.run` passes the gesture through as today.
  (Decided by the author, 2026-11-30.) The overlay (§4.7) is composed in the plugin, which owns the read models; the
  manager stays generic.
- **Keyed and latest per key**: one open transaction per key; a `begin` on a key with an open one commits the old one
  first (a second press). Sends: at most **one in flight per key**; `update`s meanwhile replace the one queued value
  (never a queue), sent when the in-flight one resolves (`latestWins`, moved here). Why: a drag at 60 Hz over a
  200 ms update sends ~5 runs, not 60, and ends on the last value.
- **Serialised against the state by the lane**: sends are ordinary command runs; commits are one at a time (§4.7);
  keys do not order among themselves beyond that. Why: a second lock would deadlock with groups and agents' turns.
- **The table, observable app-wide**: a `KeyedState<string, Tx>` (reactive §8: a change tells only that key's
  followers). `state(key)` → `ReadonlyState<TxState | undefined>` (phase, reason); `under(prefix)` →
  `ReadonlyState<boolean>` (any open key of a subject: a node's `cell:<ref>/`, a cut's); `pending` →
  `ReadonlyState<number>` (open and committing); `failures` → the stream of rollbacks (key, reason); `idle(key?)` → a
  promise for tests, `settle()` and agents. Views do **not** compose values from it: they read the models (§4.7).
- **Who shows it**: a row's pending mark and the inspector header (`under(<subject>)`, past the wait of §5.3); a
  field's failure reason beside it (`state(key).reason`, until the next edit of the key); the status line (a rollback's
  message, as every failed run's today; `pending` keeps the pill's "Saving…" only past the wait); History (an open
  transaction as its latest row, provisional, labelled by the command, until commit).
- **Origin**: the person's by default; an agent's tool calls do not open transactions (they are whole runs), but see
  `pending` and wait for it before a write that touches an open key (`idle(key)`). Why: an agent must not overwrite a
  drag under the person's hand.
- **Dispose**: the manager's `retire` cancels the open ones (no send).

### 4.4 History and undo

- **A transaction is one step**: its sends carry its gesture; the definition's `coalesce` joins them (EC-134). A
  command a transaction sends must declare `coalesce` (add it to `volume.set-streaming`, check the others at adoption);
  without it, `live` is forced off (one send at commit). Why: one drag, one Undo.
- **The step ends at commit, not at the next run**: ui's `CommandManager.endGesture(id)` → a host hook (the struct
  runner's `#gesture.end()`, `runner.ts:509-512,518-526`), so `committed` is told at release. Today a step stays open
  until another run (`viewer.tsx:107-111`: "there is no `endGesture`"), which also lets an unrelated later run of the
  same coalesce key join it.
- **Undo while one is open** cancels it first (its optimistic value goes, `base` sent within the gesture), then
  undoes the step before (decided by the author, 2026-11-30). Why: History's Undo is the person's latest intent; a pointer still down then ends as a cancel
  (dom §6, `drag`).
- **Undo after a commit** changes `read`; no transaction is open, so the views follow it (the EC-42 hold applies only
  to keys with an open transaction).

### 4.5 Forms and controls

- **A field says its gesture**: begin on press (pointerdown on a range, a drag's `start`, keydown of an arrow), live
  updates (`input`, once a frame via `frameInput`), commit on release (the range's native `change`; a drag's `end`
  `up`), cancel on `pointercancel`/Escape/the scope's end (dom §6's `drag` rules). Text and number fields: one `edit`
  at commit (blur or Enter: `NumberInput`'s `commit`, already there). A switch, select, swatch, tile: one `edit`. A
  checklist: one transaction from open to close, `live: false` (§4.6). Why the field: the views' pointerdown-capture
  wrappers (`scene-view.tsx:517-527`, `clipping-view.tsx:36-58`, `move-view.tsx:21-38`) guess the end with timers and
  `setTimeout(…, 0)`, and miss keyboard drags.
- **`ParamsFormModel` gains the phase**: `begin(path)`, `set`/`setAt` (live), `commit(path)`, `cancel(path)`, and
  `ParamsFormOptions.transactions?: { begin(path) → Transaction }` (the area's `edit`, §4.1). With it, the form opens a
  transaction per path at `begin` (or a one-shot `edit` for a set without `begin`), and **`load` skips the paths with an
  open transaction** and shares the rest (`keepSame` moves from `scene-inspector.ts:116` into the form). Without it,
  `onChange` as today. Why in the form: every view's forms gain it at once (memory: UI fixes as common patterns), and
  EC-42's hold becomes per path instead of the whole form.
- **The read-back never replaces the form**: a form is made once per subject (a node, a cut, a channel, a model) and
  loaded in place; a settle loads the authoritative value into the path, which writes nothing when it equals the
  optimistic one (`equals`, reactive §4's set-back). A value the engine normalised (clamped, rounded) loads as one write
  of that row. Why: the control under the pointer is the same element before, during and after.
- **Settled** means the last send resolved and `read` moved past it: equal to the sent value, or its source's version
  moved after the send began. Until then the optimistic value shows (no flash back to the old value between the run's
  end and the read).

### 4.6 Validation at commit

- **`validate` runs at commit, not on `update`**: an intermediate value (None while choosing, an empty field while
  typing) is allowed and shown. Why: a choice is several clicks; judging each refuses the path to a valid end
  (symptom 4).
- **A command's own check is the last word**: `validate` is the view's early say (the same rule as the command's, worded
  for the field), the command still refuses at run; both roll back the same way.
- **Clipping's Representations**: one transaction from the checklist's open to its close (params §3's dialog), `live:
  false`; at close the set is applied as today's `on` then `off` (one gesture, one step); an empty set is refused at
  close with EC-97's words beside the field and rolled back (decided by the author, 2026-11-30).

### 4.7 The overlay: committed ⊕ pending in the read models

- **Every read model is composed once, in the plugin, as committed ⊕ pending**: its value is the committed one with
  each open key's optimistic value laid over at its path. No reader opts in; a view that reads `models.scene` or the
  channel row's "3.47 σ" sees the drag. Why: a value shown in two places must be one value (the author, 2026-11-30:
  "the 'optimistic part' should become the source of truth for the entire UI").
- **The models and where each is composed** (the plugin imports ui's manager: `plugin → ui` holds; headless):

  | Read model                                                            | Keys                      | Composed in                                                                                                                             |
  | --------------------------------------------------------------------- | ------------------------- | --------------------------------------------------------------------------------------------------------------------------------------- |
  | scene nodes (`visible`) and a node's params (`scene.read-node`)       | `cell:<ref>/<path>`       | `plugin/src/models/scene.ts` (`makeNode`'s `visible`) and `features/scene/read-node.ts` (params), through one `composeCell(ref, params)` |
  | looks and style layers                                                | `look:…`, `layer:<ref>`   | `plugin/src/models/looks.ts`; the canvas look in `features/canvas/model.ts`                                                             |
  | density streams (today read by `volume.get-streaming`)                | `density:<s>/<ch>/<f>`    | a new `models.density` in `features/volume/`, the command returning its value                                                          |
  | cuts (today `clipping.list`)                                          | `cut:<ref>/<field>`       | `models.clipping.cuts` beside `active` (`features/clipping/settings.ts:45`), `clipping.list` returning it                              |
  | poses (today `move.list`)                                             | `pose:<ref>`              | `models.move.poses` beside `active` (`features/move/index.ts:42`), `move.list` returning it                                            |

  Why new models for the three read by command: a command's result is a snapshot no one can lay a change over; a
  reactive model is the one place both the views and the read commands take from. The views' own copies
  (`DensityRows.streamState`, `ClippingSectionModel.cuts`, `MoveSectionModel.models`) become derives of them.
- **Composition cost**: each model keeps the count of its open keys; at zero it returns the committed value as is (no
  copy). With keys open, only the records on their paths are copied (`withValueAt`, structural sharing); the rest stay
  identical, so `keepSame` and `For … by` see no change elsewhere.
- **The engine is a reader of sends, not of the overlay**: the canvas, the export preview and whatever derives from the
  engine's objects (the sequence band's colours, if they come from the representations' themes: checked at adoption
  in `features/sequence/`) show what was sent. With `live` they follow the drag a send behind; a `live: false` edit
  shows in the UI before the canvas, by design (§4.1).
- **The committed value, by name, for the few that need it**: `models.<area>.committed(…)` (and `scene.read-node`'s
  `{ committed: true }`). History and checkpoints read the engine's tree (committed by construction; a live send
  inside an open gesture is in it, and the cancel or commit decides). Saving a session or a snapshot waits for
  `idle()` then reads committed (never a half-dragged value saved). A transaction's `base` is the committed value at
  begin. Agents read committed plus `state(key)` (a tool result says a value is being edited by the person).
- **Settle and rollback are one flush**: the overlay entry's removal and (on settle) the read-back that lands it run
  in one `batch` (reactive §4), so every reader changes together, glitch-free (`derive` over the committed source and
  the key's slot); a settle to an equal value tells nothing anywhere; a rollback is seen everywhere at once.

## 5. Stable identity under an edit (views)

### 5.1 The rule

- **Nothing that holds a control is keyed or shown by a value that control edits.** `For … by` keys are identities
  (a ref, a channel's name, a cut's ref), never a value; a `For`'s items for a kept key are kept objects (a model
  derives them with `keepSame`, or the item is the key and the row reads its values from states); a `Show` over a
  record that a read makes anew derives a stable key first (`derive(shown, (m) => m?.ref)`). Why: ui dom §5 renders a
  new value under a key anew, so a keyed-by-value list remounts on each change (symptoms 2a, 2b, 3a, 3b).
- **A form is the subject's, made once**: `channelForm`, `formFor`, the cut editor's forms and `pose` are created per
  subject and kept (a `Map` by key in the model), never per render.
- **A view reads values from the plugin's models only** (§4.7): no view keeps an optimistic copy of its own
  (`#drag`, `#points`, `#sent` go); a form's `load` takes the composed value, so its own edit loads back as itself.

### 5.2 Fixes it implies

- Density: channels `For … by={(c) => c.name}`, each row's values from `derive(state, …)` by name; groups by `id` with
  their objects kept (`keepSame`); the channel forms kept per name and loaded in place (`volume-view.tsx:443-448,
  425-431`; `volume-inspector.ts:425-444,540-564`).
- Clipping: cuts `For … by={(c) => c.ref}`; `CutRow`/`CutEditor` read the cut by ref from `model.cuts`
  (`clipping-view.tsx:253,186-229`).
- Move: `<Show when={derive(model.shown, (m) => m?.ref)}>`; the rows read `shown` (`move-view.tsx:76`).

### 5.3 No intermediate state shown

- **A pick replaces the inspector when the next one is read**: `#pick` keeps the current `NodeInspector` (marked
  `switching`, its body inert) until the new read lands; only a node that goes (EC-37) empties it
  (`scene-inspector.ts:476-524`). `LazyVolume` resolves synchronously once its chunk is loaded (a module cache read
  before the promise). Why: an empty frame between two rows is a state that never existed (2c).
- **"Loading" shows only past a wait**: a row's pending mark and "loading" description show after the status
  bridge's `busyAfterMs`, one constant reused (`status.ts:24-27`; decided by the author, 2026-11-30), one shared `@molstar/ui` helper (`delayed(state, ms)`,
  dom-scoped, paused with its scope). Why: a sub-second re-evaluation is not news; a stuck one still shows.

## 6. The engine side (symptom 1)

- **An entity eye rewrites only what changes**: `contents.set-visibility` updates a component only when its compiled
  `type` differs from the cell's (`deepEqual`), and the hidden list is not a tag on the structure's transform
  (`component/index.ts:374-375`): a tag is a version, and a version on the structure marks every cell below it
  `pending`. It is a cell state flag without a version (core tree.md, "State flags without versions"; decided by the
  author, 2026-11-30). Why: one entity hidden should evaluate the components that hold it, nothing else.
- **A cell cleared below a Null ends `ok` with a Null object**, the same as `updateNode`'s parent-Null case
  (`state.ts:1412-1430`), instead of keeping the `pending` it was marked with (`state.ts:1378-1381`). Why: `pending`
  means "this pass will produce it"; nothing will. The scene then reads it as an empty representation (its row says
  "empty", no spinner; its inspector says why). Core state change: reconcile.md §5.
- **The eye is optimistic**: an eye is a transaction on `cell:<ref>/visible` (an Entities row's on its own row id), so
  the scene model's `visible` (§4.7) flips in the same flush for the tree, the inspector header and every other
  reader.
- **A param that is a uniform** (opacity, a color, a size factor where the visual supports it) should update a
  representation in place, not rebuild it: already the engine's `Updated` path for most representations; Density's
  "the visuals are made again locally" for a level, color or opacity (viewer spec › Density) is not. Check at adoption
  which of the transaction-sent commands `Recreate`; each one found is an engine item, not a view fix.

## 7. Symptoms and the design

| #   | Removed by                                                                                                                                              |
| --- | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1a  | §6 minimal rewrite (no structure-wide `pending`); §5.3 pending shown only past a wait; the eye optimistic (§6)                                         |
| 1b  | §6 a cleared cell ends `ok` with a Null object; the row reads "empty"                                                                                   |
| 2a  | §5.1 channels keyed by name, forms kept and loaded in place; §4.5 load skips the edited path; §4.7 Scene's channel row reads the same composed level |
| 2b  | §5.1 (the slider survives); §4.3 latest per key; §4.4 one step (`coalesce` on `volume.set-streaming`)                                                    |
| 2c  | §5.3 the inspector replaced when the next is read; `LazyVolume` synchronous once loaded                                                                 |
| 3a  | §5.2 cuts keyed by ref; the depth a transaction (`cut:<ref>/size`), `editForm` gone                                                                     |
| 3b  | §5.2 `Show` by ref; the pose a transaction per field                                                                                                    |
| 4   | §4.6 one transaction per checklist opening, judged at close                                                                                             |
| 5   | not by transactions unless (a) in §2 shows the flicker at the toggle; if the preview render is the cause, a graphics item (the export pass apart from the main canvas's frame) |
| 6   | outside this design: the feedback's per-entry ✕                                                                                                         |
| all | §4.7: every reader (the tree's rows, the selection bar, History, a second inspector) shows the edit, its settle and its rollback in the same flush |

## 8. Tests and the perf bound

Quick lane, deterministic, no network, the manual clock (`testStructPlugin()`, `settle()`); DOM tests `// @vitest-environment jsdom`.

- **ui `commands/_test/transactions.test.ts`** (a stub `send` with controllable promises):
  - a drag: `begin`, 60 `update`s with one send in flight, `commit`: sends are `[v1, v60]`; `state(key)` open then
    committing; one `endGesture`.
  - failure: the send resolves `ok: false` → phase `failed` with its message on `state(key)` and `failures`.
  - cancel of a live transaction sends `base` with the same gesture; of a non-live one sends nothing.
  - `validate`: `[]` mid-choice accepted on `update`, refused at `commit` (rolled back with the reason); `[]` then `[x]`
    commits `[x]`.
  - a `begin` on an open key commits the old one first; `retire` cancels all, sends nothing.
- **ui `forms/_test/params-form-transactions.test.ts`**: `load` during an open transaction leaves that path and loads
  the others; the form instance and each untouched field's state identity unchanged.
- **struct plugin** (`plugin/src/_test/`): N coalesced `representation.update` runs under one gesture then `endGesture`
  are one history step told `committed` once, at the end (not at a later run); a later run of the same coalesce key is
  its own step. `contents.set-visibility` on the 1TQN-like fixture (`testing-cifs.ts`) hiding the hemes: the cells of
  the components that hold no heme keep their transform version; no representation outside the Ligand passes through
  `pending`.
- **The overlay, a second reader** (plugin, quick): a `models.density` channel's opacity dragged through
  `models.density.edit`; an unrelated listener on `models.density` (not the editor) gets each `vi` in the flush it is
  set, and after a failed send the committed value, in the same flush as the editor's form (one listener call each);
  after a settle to an equal value, neither is told. The same for `cell:<ref>/visible` read by `models.scene.node(ref)`
  and by `scene.read-node`; `committed(…)` stays the committed value throughout; a session saved mid-drag waits for
  `idle()` and holds no dragged value.
- **core state** (`core/src/state/_test/`): a component made empty (`nullIfEmpty`) leaves its representation's cell
  `ok` with a Null object after the update, not `pending`.
- **struct viewer** (jsdom, one test per view: Scene quick Opacity, Density channel Opacity, Clipping Depth, Move
  Turn): press, 20 `input` events over frames, release: **one** history step; the `<input type=range>` is the same
  element throughout (`toBe`), its form the same instance, and no scope under the form disposed (`DomProbe`); the
  value shown after release equals the last input with no intermediate write back to an older value.
- **Inspector switch**: picking channel A then B never puts "Pick a row to see it here." in the DOM (a
  `MutationObserver` over the inspector across the read's microtasks and tasks).
- **Perf** (`pnpm -C packages/ui test:perf`, a `transactions.quick.ts` case with its positive control): an `update` of
  an open transaction (the key followed, a send in flight) allocates a small constant per event, judged, not zero (the
  args object is made per send, not per update); the baseline goes into `perf-baseline.json`. With the overlay in the
  read path (`pnpm -C packages/struct/plugin test:perf`, a quick case over `models.density` with one open key and three
  readers): an update allocates the copied records on the key's path only (one channel record, the channel array: a
  small constant, judged), and a read model with no open key allocates nothing per read (the committed value
  returned as is; a positive control with a key open). A heavy-lane bound
  (`itWithin`): a 600-update drag over a 50 ms stub send makes ≤ 13 sends.

## 9. Migration

Order: the shared layer first, then the views by how broken they are, then the rest.

1. ui: `transactions.ts` on `CommandManager`, `endGesture` (commands §4.6), `latestWins` moved in; the struct runner's
   `endGesture` hook; `ParamsFormModel` phases and per-path hold; the range field's begin/commit; the checklist's
   transaction; `delayed`.
2. core state: the cleared cell's status (reconcile.md §5). Plugin: the overlay (§4.7): `composeCell` in the scene
   model and `scene.read-node`, the looks, then `models.density`, `models.clipping.cuts`, `models.move.poses` with
   their read commands returning them, each area's `edit` and key function, `committed(…)`; saving waits for
   `idle()`; `contents.set-visibility`'s minimal rewrite and the hidden flag; `coalesce` on `volume.set-streaming`.
3. Views, each with its test: Density (2a, 2b, the inspector switch 2c), Clipping (3a, 4), Move (3b), Scene inspector
   (move from EC-42's whole-form hold and the capture wrapper to the form's transactions; the eye; the pick switch),
   the volume representation's level and curve (`VolumeReprModel`'s `#drag/#sent/#inflight`, `#points` become
   transactions), Density's level drag (`#drag` map).
4. Then each form with live edits: the canvas card (`looks/canvas-card-model.ts`), Settings, Measure options, the
   particle inspector, Export's form (its Axes and Legend once 5's measurement is in).

Spec sections that change (named, not edited here):

- `packages/ui/src/commands/_spec/README.md`: §4.6 (a host's run: `endGesture`), a new §4.8 Transactions.
- `packages/ui/src/history/_spec/README.md`: §1 Steps (a gesture's step ends at its end).
- `packages/ui/src/components/params/_spec/README.md`: §2 (a row's control: begin, live, commit), §3 (the checklist
  commits at close, judged there), a new §4 (a form under edit is kept: identity rule, per-path hold).
- `packages/ui/src/dom/_spec/README.md`: §6 if `delayed` lands there.
- `packages/core/src/state/_spec/reconcile.md`: §5 (a cleared cell's status).
- `packages/struct/plugin/_spec/README.md`: Models (committed ⊕ pending, the key functions, `committed`), History
  (gestures end at `endGesture`; checkpoints read committed), Commands (a transaction's command coalesces; the read
  commands return the composed models), Scene › Read a node, › Visibility and › Components (the minimal rewrite, the
  hidden flag), Persistence (saving waits for `idle()`), and the volume, clipping and move areas' new models.
- `packages/core/src/state/_spec/tree.md`: "State flags without versions" (the hidden contents flag).
- `packages/struct/viewer/_spec/README.md`: Composition (`StructViewer.run`'s "no `endGesture`"), Scene › Tree (pending
  past a wait), Scene › Inspector ("A press is a gesture", "Following (EC-42)", the pick switch), Volume › Density,
  Selection › Panel (Clipping's Representations "None refused, EC-97", the cut rows; Move).

## 10. Open questions for the author

The first six were answered (the author, 2026-11-30: "yes, answer the questions as recommended") and are in the body
as decisions (§4.1 live, §4.3 the root model, §4.4 Undo, §4.6 Clipping's empty set, §5.3 the wait, §6 the hidden
flag). The source-of-truth revision raises these:

1. **New models for what is read by command today**: density streams, cuts and poses become reactive models in the
   plugin (`models.density`, `models.clipping.cuts`, `models.move.poses`), the read commands returning them (§4.7).
   That widens the plugin's public models: agree, or keep them internal with only the commands public?
2. **The canvas behind a `live: false` edit**: the UI shows the released-to-be value while the canvas and the export
   preview show the committed one until release (they render the engine, §4.7). Accept, or should such edits draw a
   cheap preview on the canvas (a transient cell) meanwhile?
3. **History's provisional row**: show an open transaction as History's latest row (§4.3), or nothing until commit?
