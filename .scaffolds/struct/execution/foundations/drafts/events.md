# Events: what happened, beside what is

**Provisional: for review with the other drafts.**

## Intent

A host hooks into the plugin: shows its own tooltip on hover, opens its own panel on a click, logs every load, syncs
another view when the selection changes, reacts when a session opens. Today the drafts give it **states**
(`plugin.models.*`: what is true now) and **commands** (what to do), but no **events** (what happened). This draft
adds the event layer, on `@molstar/core/reactive`, and says how hosts observe, how they change behavior, and what it
costs.

The plugin's part: `plugin.events`, the event types, their sources. The viewer's: none of its own; its views listen to
the same events and states a host does.

## Precedents

- **The Mol\* plugin engine's interaction streams** (hover, click, drag, key as behavior subjects of a `Loci`, its
  modifiers and buttons; log and task events): taken, the event kinds and their payloads' content. Taken: hover as a
  behavior (a current value). Not taken: click and key as behaviors (a stale "current click" replayed to a late
  subscriber), `Loci` as the public payload (not
  serializable, ties a host to `@molstar/model`), rxjs.
- **DOM events**: taken, a source surface, modifiers, the page position, a phase-free model; not taken, bubbling and
  `preventDefault` (behavior changes go through bindings, below).
- **Seq\*'s structure link** (`onHover`, `onSelect`, `onFocus` on the host's adapter): taken, the same three as events a
  link listens to.

## Decision

### States for what is, events for what happened

| | State (`plugin.models.*`) | Event (`plugin.events.*`) |
|---|---|---|
| reactive kind | `ReadonlyState<T>` (`State`, `derive`) | stream (`Subject`, read-only as `Observable<T>`) |
| current value | always | none: a late subscriber hears only what happens after |
| equal value | not told | told (two clicks on the same atom are two clicks) |
| examples | the hover target, the selection, the scene, busy | a click, a command run, a load done, a session opened |

A thing that has a current value is a state, never also an event of "it changed" (subscribe to the state: every state
is an `Observable`, reactive §1). An event is for an occurrence: it has no current value.

### `plugin.events`

```ts
interface StructEvents {
  // Pointer and keys, from every surface: the canvas, the scene panel, the sequence band, a host calling a command.
  readonly hover: Observable<HoverEvent>;        // also plugin.models.hover (the current target) for what is hovered now
  readonly click: Observable<ClickEvent>;
  readonly drag: Observable<DragEvent>;          // start, move, end of a drag the canvas did not claim; plugin.models.drag holds the one in progress
  readonly key: Observable<KeyEvent>;            // keys the plugin's scope received and no binding took

  // The document and the work.
  readonly command: Observable<CommandRunEvent>; // every run: id, args, origin, result (ok or code), duration
  readonly loaded: Observable<LoadEvent>;        // a load done: what it made (refs, kinds), skipped, issues
  readonly removed: Observable<RemovedEvent>;    // nodes that left the scene
  readonly session: Observable<SessionEvent>;    // opened, saved, cleared; with its issues
  readonly history: Observable<HistoryEvent>;    // committed, undone, redone: the step's label
  readonly snapshot: Observable<SnapshotEvent>;  // a step applied, a transition started or ended
  readonly issue: Observable<Issue>;             // each issue as it is reported (plugin.issues holds them)
  readonly log: Observable<LogEntry>;            // each log line

  // The canvas.
  readonly frame: Observable<FrameEvent>;        // after a frame drew (only while observed)
  readonly canvas: Observable<CanvasEvent>;      // a view attached, detached, resized, its context lost or restored (with viewId)
}
```

- **Typed, read-only**: each is an `Observable` of `@molstar/core/reactive` (rxjs 7's shape), backed by a `Subject` the
  plugin owns; a host gets `subscribe` and `pipe` (`filter`, `throttleTime`, `map`, …) and cannot `next`. Extensions add
  theirs under their id (`plugin.events.ext['anvil']`), declared in their entry (composition.md).
- **One helper for the common cases**: `plugin.on('click', fn, { surface?, button?, modifiers? }) → unlisten`, a
  `filter` and a `listen` in one call, for hosts that do not want streams.
- **Disposal**: `plugin.dispose()` completes every event stream; a host's subscriptions end with it (no leak test
  needed by the host; the plugin's guard counts zero listeners after dispose).

### Pointer events: serializable targets, `Loci` on request

```ts
interface HoverEvent {
  surface: 'canvas' | 'scene' | 'sequence' | 'selection' | 'command' | string;   // an extension's surface by its id
  target: Target | undefined;          // serializable: the structure's ref and an address (a query or element bundle)
  label: string;                       // the hover label's text (interaction's label providers)
  viewId?: string;                     // the view a canvas event came from ('main' in v6)
  modifiers: ModifierKeys; buttons: number; button: number;
  page?: [x: number, y: number];       // where on the page, when from a pointer
  loci(): Loci;                        // the engine's Loci for this target, made on request (not stored)
}
interface ClickEvent extends HoverEvent { effect: string | undefined }   // the command the binding ran, if any
```

- **The target is the plugin's `Target`** (selection.md): a ref and an address, the same type commands take, so a host
  can pass it straight back (`plugin.commands.run('focus.set', { target: e.target })`) and it survives `JSON`.
  `loci()` is for a host that speaks `@molstar/model`; it is computed on call.
- **Every surface emits the same events**: a hover in the sequence band is a hover with `surface: 'sequence'`, so a host
  that wants "whatever is hovered" listens once.
### Both forms, where "current" means something

The author (2026-11-24): "some of these (like hover) are naturally behaviors .. but maybe we should have both event and
behavior/stateful version of these?" Yes, by one rule: **every interaction has an event; it also has a state when it
has a meaningful current value.** The state is the behavior (a `ReadonlyState`: a value now, replayed to a new
subscriber, equal values not told); the event is each occurrence.

| Interaction | State (`plugin.models.*`, a behavior) | Event (`plugin.events.*`) |
|---|---|---|
| hover | `hover`: the current target per surface and view, or none (`{ surface, viewId, target, label }`) | `hover`: each move onto a new target, and each leave |
| drag | `drag`: the drag in progress or none (start, current, its view) | `drag`: start, move, end |
| modifiers and buttons | `input`: the modifiers held and buttons pressed now | (none: read with the pointer events) |
| click | none: a click has no "now" | `click`, with `effect` (the command its binding ran) |
| key | none | `key` (unbound keys in the plugin's scope) |
| selection, focus, highlight | `selection`, `focus`, `highlight` (selection.md) | none of their own: subscribe to the state; the command that changed them is a `command` event |
| loading, busy | `tasks`, `busy` | `loaded`, `command` |

- **The state is derived from the same source** as the event, in the same delivery, so a listener of the event reads
  the state already updated (the state first, then the event).
- **The hover state is per surface and view** with one merged current (`hover.current`: the last surface's), so the
  sequence band and the canvas each show their own and a host reads "what is hovered" once.
- **Cost**: the states exist always (one value each, updated in place when unobserved: no allocation); the events
  allocate only when observed (below).

### Changing behavior: bindings and commands, not interception

Events are **observe-only**: a listener cannot stop the plugin's own reaction. To change what a click does, a host
changes the **binding** (`config.bindings`: gesture × surface × modifiers → a command, or none; ux-principles'
interaction matrix is its default) and listens to `click` to run its own command or code. Why: every effect stays a
command (recorded, undoable, the same in Node), the order of listeners never matters, and the default UI and a custom
UI see the same behavior. The binding table is configuration (§parametrized): `{ 'canvas.click': 'selection.toggle',
'canvas.click+shift': 'selection.extend', 'canvas.dblclick': 'focus.set', … }`, `null` to do nothing.

### Cost: nothing when nobody listens

- An event object is made only when its stream is **observed** (`Listened.observed`); the hover hot path with no host
  listener allocates nothing (the zero-allocation guard of plugin-context.md runs with and without a listener: without,
  0 B; with, one object per event).
- `frame` is driven only while observed; `hover` from the canvas is coalesced to one per frame
  (`config.events.hoverPerFrame`, on).
- Delivery is synchronous, after the plugin's own reaction to the occurrence (the state updated, the command run), so a
  listener reads consistent models. A listener that throws is reported (`ReactiveConfig.onUnhandledError`) and does not
  stop the others.

### The engine on `@molstar/core/reactive`

The author (2026-11-24): "Actually, we should move packages/plugin to core/src/reactive as part of this." So the
event layer is not a bridge from rxjs: **`@molstar/plugin` moves from rxjs to `@molstar/core/reactive`** as an early
lane of the first slice, and its streams become the sources the plugin's events are derived from.

- `@molstar/core/reactive` already has rxjs 7's shape (`Observable`, `Subject`, `BehaviorSubject`, `Subscription`, the
  operators Mol\* uses) and an interop both ways (reactive §3.1), so the move is mostly imports; the operators it lacks
  are added there with their tests (`sample`, `delay`, `interval`, `zip`, `finalize`, `first`, `buffer`-like uses as
  found), each by rxjs's semantics (reactive §3.2).
- **Scope**: `packages/plugin/core` (17 files with rxjs) and `packages/plugin/headless` (2) in this work. Also using
  rxjs: `packages/graphics` (39: the canvas's input and interaction streams, the hover source), `packages/plugin/ui`
  (24, the React UI), the extensions (20) and `packages/core/src` (2). Recommended: graphics with the plugin (the hover
  and click events start there, so a half move leaves the hot path on the interop), the extensions as each gets its
  Struct\* entry, `plugin/ui` last (or never: it is not Struct\*'s), core's two at once.
- With the engine on `@molstar/core/reactive`, plugin-context.md's "rxjs only in one bridge module" becomes "no rxjs":
  the bridge shrinks to adapters of shape (an engine `BehaviorSubject` read as a `ReadonlyState`), and a lint rule bans
  `rxjs` in `packages/struct/*` and, after the move, in the moved packages.
- **Breaking changes**: the types the engine exposes change from rxjs's to ours (`Observable` is not assignable to
  rxjs's class, reactive §3.1); recorded in `.v6/plans/breaking-v6-changes.md` by the lane that moves it, with the
  interop as the migration path for host code.

### Code mocks

```ts
// A host's tooltip on hover, from any surface.
const unlisten = plugin.on('hover', (e) => myTooltip.show(e.label, e.page), { surface: 'canvas' });

// A host's own panel on click, keeping the default selection behavior.
plugin.events.click
  .pipe(filter((e) => e.surface === 'canvas' && !!e.target))
  .subscribe((e) => myPanel.open(e.target!));

// Replacing what a click does: bindings, then listen.
const plugin2 = await createStructPlugin({
  ...DefaultStructPluginSpec(),
  config: { bindings: { 'canvas.click': null, 'canvas.dblclick': 'focus.set' } },
});
plugin2.on('click', (e) => e.target && plugin2.commands.run('my-ext.inspect', { target: e.target }));

// Logging every command and load, headless.
plugin.events.command.subscribe((r) => audit.write({ id: r.id, ok: r.result.ok, ms: r.durationMs }));
plugin.events.loaded.subscribe((l) => console.log('loaded', l.made.map((m) => m.kind)));

// Syncing another view: states, not events.
plugin.models.selection.subscribe((sel) => otherView.select(sel.targets));
```

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.bindings` | the interaction matrix (ux-principles.md) | behavior changes through commands, not interception | a host's table; `null` per gesture |
| `config.events.hoverPerFrame` | on (one hover event per frame from the canvas) | the pointer moves faster than frames | every pointer move |
| `config.events.frame` | driven only while observed | a frame event costs a delivery per frame | always |

## Rejected alternatives

- **Events only, or states only**: hover has a natural current value a late subscriber needs (a tooltip mounted
  after the pointer arrived); a click has none, and two clicks on the same atom must be two. Both, by the rule above.
- **Interceptable events** (`preventDefault`, a listener returning false): order-dependent, effects outside commands,
  different behavior headless and in the UI.
- **`Loci` as the payload**: not serializable, binds hosts to `@molstar/model`; kept as `loci()` on request.
- **A bridge from the engine's rxjs streams** (the earlier guardrail): the author chose to move the engine instead.

## Consequences

- plugin-context.md: `StructPlugin` gains `events` and `on`; the rxjs guardrail becomes "no rxjs" after the move; the
  hover guard runs with and without a listener; the bridge row of the replacement list goes.
- composition.md: `StructFeature.events` (an extension's declared events); `config.bindings`.
- ux-principles.md: the interaction matrix is the default of `config.bindings`.
- selection.md (to be drafted): `Target`, the type events carry.
- [interaction.md](interaction.md): the pipeline, the label providers the `label` field reads, granularity per
  gesture, highlight channels.
- packages.md: `@molstar/plugin`, `@molstar/graphics` and `@molstar/core` drop rxjs; the operators added to
  `@molstar/core/reactive`; the lint rule.
- Tests: each event fired by its source on every surface (headless where the surface is: the scene and the sequence
  by command, the canvas through the headless renderer's picking); no event without a listener (allocation guard);
  `dispose` completes every stream; a throwing listener does not stop the others.

## Tensions

- **Synchronous delivery** keeps models consistent but puts a slow listener on the hover path; carried: the hover
  guard measures with a listener, and a host is told to `throttleTime` its own.
- **Moving graphics with the plugin** widens the first slice; the alternative (graphics later, the interop on the hover
  path meanwhile) costs a conversion per hover until then.

## Self-check

The claim: hosts observe through events and states, and change behavior only through bindings and commands. Negated:
a host needs to veto a gesture conditionally (a click on a locked component does nothing). Bindings to a host command
that decides, plus `when` on commands, cover it without interception; carried if a real host shows otherwise.

## In the specs

| Decision | Where |
|---|---|
| States for what is, events for what happened | plugin › Events |
| `plugin.events`, `plugin.on`, payloads with `Target` and `loci()` | plugin › Events › Pointer |
| Observe-only; bindings change behavior | plugin › Events › Bindings |
| Nothing allocated when unobserved | plugin › Performance |
| The engine on `@molstar/core/reactive` | design-only: a migration of `@molstar/plugin`, recorded in `.v6/plans/breaking-v6-changes.md` |

## Gate questions

1. **Both forms by one rule**: every interaction an event; a state (a behavior) where it has a current value (hover,
   drag, input, selection, focus, highlight, busy), none for click and key: recommended yes.
2. **Observe-only events, behavior through `config.bindings`**: recommended yes.
3. **Payloads carry a serializable `Target`, `Loci` on request**: recommended yes.
4. **Move `@molstar/graphics` with `@molstar/plugin`** in the first slice: recommended yes (the hover source).
5. **Synchronous delivery** after the plugin's own reaction: recommended yes.
