# Events: what happened, beside what is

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
is an `Observable`, reactive section 1). An event is for an occurrence: it has no current value.

### `plugin.events`

```ts
interface StructEvents {
  // Pointer and keys, from every surface: the canvas, the scene panel, the sequence band, a host calling a command.
  readonly hover: Observable<HoverEvent>;        // also plugin.models.hover (the current target) for what is hovered now
  readonly click: Observable<ClickEvent>;        // after the gesture behaviors ran: `command` says what ran
  readonly drag: Observable<DragEvent>;          // start, move, end of a drag the canvas did not claim; plugin.models.drag holds the one in progress
  readonly key: Observable<KeyEvent>;            // keys the plugin's scope received and no key behavior took

  // The document and the work.
  readonly command: Observable<CommandRunEvent>; // every run: id, args, origin, result (ok or code), duration
  readonly loaded: Observable<LoadEvent>;        // a load done: what it made (refs, kinds), skipped, issues; its
                                                 // origin, whether the scene was empty before it, whether it set the
                                                 // camera itself (a session, a MolViewSpec file with a camera)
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
interface ClickEvent extends HoverEvent {
  count: 1 | 2;                        // 2: the second click of a double click
  command: string | undefined;         // the command a gesture behavior started, if any (the first, if several)
}
```

- **The target is the plugin's `Target`** (selection.md): a ref and an address, the same type commands take, so a host
  can pass it straight back (`plugin.commands.run('focus.set', { target: e.target })`) and it survives `JSON`.
  `loci()` is for a host that speaks `@molstar/model`; it is computed on call.
- **Every surface emits the same events**: a hover in the sequence band is a hover with `surface: 'sequence'`, a
  plot's crosshair a hover with the plot's surface (`'pae'`), so a host that wants "whatever is hovered" listens once.
  On touch a hover is a hold (the interaction's hold time, 400 ms; [interaction.md](interaction.md)).
- **A double click is two clicks, then the double**: no click waits to see whether a second follows; each click runs
  its binding at once, then the double click's (`focus.set`). A repeated selection writes one selection-history entry
  ([selection.md](selection.md)).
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
| click | none: a click has no "now" | `click`, with `command` (the command its binding ran) |
| key | none | `key` (unbound keys in the plugin's scope) |
| selection, focus, highlight | `selection`, `focus`, `highlight` (selection.md) | none of their own: subscribe to the state; the command that changed them is a `command` event |
| loading, busy | `tasks`, `busy` | `loaded`, `command` |

- **The state is derived from the same source** as the event, in the same delivery, so a listener of the event reads
  the state already updated (the state first, then the event).
- **The hover state is per surface and view** with one merged current (`hover.current`: the last surface's), so the
  sequence band and the canvas each show their own and a host reads "what is hovered" once.
- **Cost**: the states exist always (one value each, updated in place when unobserved: no allocation); the events
  allocate only when observed (below).

### Changing behavior: bindings are a behavior, not interception

Events are **observe-only**: a listener cannot stop the plugin's own reaction. What a gesture does is a **behavior**
([composition.md](composition.md), Behaviors): `core.behavior.pointer-bindings`, triggered by every pointer gesture on
every surface before its event, its params the **binding table** (gesture × surface × modifiers → a command, or none;
ux-principles' interaction matrix is its default). A host changes a binding by an `update` of that table at run time
or a patch of its params in the spec's `overrides`, switches the behavior off, or replaces it by id with its own (a
host's tool that decides per click), and listens to `click` for anything else. Why: every effect stays a command
(recorded, undoable, the same in Node), the order of listeners never matters, the default UI and a custom UI see the
same behavior, and a host's change is one `update`, not a re-creation. The table (§parametrized): a key is
`<surface>.<gesture>[+<modifiers>][@<mode>]`, its value a command id, `null` to do nothing. Its default is
ux-principles' interaction matrix, with the two click modes (`config.interaction.clickMode`, `interact` at start):

```ts
{
  'canvas.click@interact': 'focus.set',      // Interact: a click looks at it; selecting is a decision
  'canvas.click@select': 'selection.set',    // Select: a click selects
  'canvas.dblclick': 'focus.set',
  '*.click+mod': 'selection.toggle',         // Cmd/Ctrl+click toggles, on every surface, in both modes
  '*.click+shift': 'selection.extend',       // Shift+click extends from the last picked (a plain add with none)
  'sequence.click': 'selection.set',
  'pae.click': 'selection.set',              // a plot cell selects the pair: an act, with Restore
  'pae.drag': 'highlight.mark',              // a plot's drag only marks; hover and drag never change the selection
  …
}
```

A binding names the gesture's command only; a surface without a mode has no `@mode` key. A binding to a command the
composition lacks (the minimal plugin has no selection feature) runs nothing (a less specific key never takes over); a
default binding is skipped silently, a host's or a person's said in one info issue at register (EC-390; the
coordinator, 2026-11-25). The
mode is read when the gesture comes (`models.selection.mode`), not a trigger. Keys are the same kind of behavior,
`core.behavior.keys` ([commands.md](commands.md), Keys).

### Cost: nothing when nobody listens

- An event object is made only when its stream is **observed** (`Listened.observed`); the plugin's part of the hover
  path (from the engine's hover event on) with no host listener allocates nothing: the hover state updates in place and
  computes its `target` and `label` only when read (the guard of plugin-context.md, Performance, runs with and without a
  listener: without, 0 B; with, one object per event). The engine's own hover path allocates per tick until graphics is
  made allocation-free in the rxjs lane.
- `frame` is driven only while observed; `hover` from the canvas is coalesced to one per frame
  (`config.events.hoverPerFrame`, on).
- Delivery is synchronous, after the plugin's own reaction to the occurrence (the state updated, the command run), so a
  listener reads consistent models. The behaviors get each occurrence first, in one pass, then the host's listeners
  ([composition.md](composition.md), Behaviors). Occurrences of runs inside a `group` reach the behaviors only when the
  group commits, and none if it rolls back (EC-391); host listeners hear them as they come (observe-only: nothing they
  run joins the group). A listener that throws is reported to the plugin's log (per plugin, not
  `ReactiveConfig`'s process-wide handler) and does not stop the others.

### The engine and rxjs

The author (2026-11-24) asked to move `packages/plugin` to `@molstar/core/reactive` as part of this; review 1 measured
the move and, by its A2 (the author, "Yes, as recommended"), **it runs after the viewer being replaced and its packages
are deleted, in a lane of its own**. Until then:

- **One bridge file** of `@molstar/struct-plugin` is the only rxjs in Struct\*: it subscribes to the engine's streams
  (interaction, state, log, tasks, canvas) and feeds the plugin's models and `plugin.events`. A lint rule bans `rxjs`
  everywhere else in `packages/struct/*` (packages.md).
- `plugin.events` and the models are `@molstar/core/reactive` from the start, so the move changes the bridge, not the
  public API.

**The move's facts** (review 1's reading of the code): files importing rxjs in their sources: `packages/engine/core`
11, `packages/engine/headless` 2, `packages/graphics` 20, `packages/plugin-v5/ui` 12, the extensions 11,
`packages/core/src` 5 (among them the helper that builds the engine's event subjects and the input observer, the
pointer source). The engine's consumers, the React plugin UI and the viewer being replaced, are typed to rxjs's
`Observable` class, which `@molstar/core/reactive`'s is not assignable to (reactive section 3.1): a move before they are gone
means adapting them too, which is the reason for the order. The operators the engine uses all exist in
`@molstar/core/reactive`; the one gap is a scheduler (`asyncScheduler`), added with the move; no operator is added
before a consumer needs it.

**When it runs**: `@molstar/core`'s two helpers, `@molstar/engine` (core, headless), `@molstar/graphics` (the hover
source, made allocation-free on the hover path in the same lane) and the extensions as each gets its Struct\* entry;
the breaking type changes recorded in the migration notes (`.changelogs/`); the bridge file removed.

### Code mocks

The public surface as a host uses it; `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`, and what the host brings is declared at the top.

```ts
import { filter } from '@molstar/core/reactive';
import { createStructPlugin, DefaultStructPluginSpec, type StructPlugin, type Target } from '../api/index.js';

declare const myTooltip: { show(text: string, at?: readonly [number, number]): void };
declare const myPanel: { open(target: Target): void };
declare const audit: { write(entry: { id: string; ok: boolean; ms: number }): void };
declare const otherView: { select(target: Target): void };

export async function exampleEvents(plugin: StructPlugin) {
  // A host's tooltip on hover, from any surface.
  const unlisten = plugin.on('hover', (e) => myTooltip.show(e.label, e.page), { surface: 'canvas' });

  // A host's own panel on click, keeping the default selection behavior.
  plugin.events.click
    .pipe(filter((e) => e.surface === 'canvas' && !!e.target))
    .subscribe((e) => e.target && myPanel.open(e.target));

  // Replacing what a click does: the bindings behavior's table patched in the spec, then listen.
  const plugin2 = await createStructPlugin({
    ...DefaultStructPluginSpec(),
    overrides: {
      'core.behavior.pointer-bindings': {
        params: {
          table: { 'canvas.click@interact': null, 'canvas.click@select': null, 'canvas.dblclick': 'focus.set' },
        },
      },
    },
  });
  plugin2.on('click', (e) => e.target && plugin2.commands.run('my-ext.inspect', { target: e.target }));

  // Logging every command and load, headless.
  plugin.events.command.subscribe((r) => audit.write({ id: r.id, ok: r.result.ok, ms: r.durationMs }));
  plugin.events.loaded.subscribe((l) =>
    console.log(
      'loaded',
      l.made.map((m) => m.kind),
    ),
  );

  // Syncing another view: states, not events.
  plugin.models.selection.byStructure.subscribe(() => otherView.select(plugin.models.selection.asTarget()));

  return unlisten;
}
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/events.ts`.

## Defaults

What events draw is nothing of their own: they are data a host listens to. The default UI draws their effects from the
same events and states, in [views.md](views.md): the status column for what a run reports, the hover label (Stage chrome),
the selection bar. With no listener an event costs nothing and nothing is drawn. **Mock**: `Viewer/Viewer` (the mock retired) (the chrome that
reacts to them). **Precedent**: a desktop toolkit's signals, which draw nothing themselves.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `core.behavior.pointer-bindings` | on; `table`: the interaction matrix (ux-principles.md), keyed by surface, gesture, modifiers and click mode | behavior changes through commands, not interception; one `update` changes it | a host's table (`update`, or a patch in `overrides`); `null` per gesture; off; a host's behavior in its place |
| `config.events.doubleClick` | `immediate` (each click runs at once, then the double) | a click answers at once; the double click's focus only adds to it | `wait` (a click waits the double-click time and runs only if no second follows) |
| `config.events.delivery` | `sync` (after the plugin's own reaction) | a listener reads consistent models | — (shape) |
| `config.events.hoverPerFrame` | on (one hover event per frame from the canvas) | the pointer moves faster than frames | every pointer move |
| `config.events.frame` | driven only while observed | a frame event costs a delivery per frame | always |

## Rejected alternatives

- **Events only, or states only**: hover has a natural current value a late subscriber needs (a tooltip mounted
  after the pointer arrived); a click has none, and two clicks on the same atom must be two. Both, by the rule above.
- **Interceptable events** (`preventDefault`, a listener returning false): order-dependent, effects outside commands,
  different behavior headless and in the UI.
- **`Loci` as the payload**: not serializable, binds hosts to `@molstar/model`; kept as `loci()` on request.
- **Moving the engine off rxjs in the first slice**: its consumers (the React plugin UI, the viewer being replaced) are
  typed to rxjs's `Observable` and would have to be adapted though they will be deleted; review 1, A2.

## Consequences

- plugin-context.md: `StructPlugin` has `events` and `on`; guardrail 4 (one bridge file is the only rxjs); the hover
  guard runs with and without a listener; the bridge is a replacement-list row until the move.
- composition.md: `StructFeature.events` (an extension's declared events); the bindings behavior among the default
  behaviors (Behaviors).
- ux-principles.md: the interaction matrix is the default table of `core.behavior.pointer-bindings`.
- [selection.md](selection.md): `Target`, the type events carry.
- [interaction.md](interaction.md): the pipeline, the label providers the `label` field reads, granularity per
  gesture, highlight channels.
- packages.md: the lint rule (rxjs only in the bridge file); the later move's packages.
- Tests: each event fired by its source on every surface (headless where the surface is: the scene and the sequence
  by command, the canvas through the headless renderer's picking); no event without a listener (allocation guard);
  `dispose` completes every stream; a throwing listener does not stop the others.

## Tensions

- **Synchronous delivery** keeps models consistent but puts a slow listener on the hover path; carried: the hover
  guard measures with a listener, and a host is told to `throttleTime` its own.
- **The bridge on the hover path** costs one delivery per hover tick through rxjs until the move; measured by the hover
  guard (the plugin's part only).

## Self-check

The claim: hosts observe through events and states, and change behavior only through bindings and commands. Negated:
a host needs to veto a gesture conditionally (a click on a locked component does nothing). Bindings to a host command
that decides, plus `when` on commands, cover it without interception; carried if a real host shows otherwise.

## In the specs

| Decision | Where |
|---|---|
| States for what is, events for what happened | plugin/events-and-canvas › Events |
| `plugin.events`, `plugin.on`, payloads with `Target` and `loci()` | plugin/events-and-canvas › Events › Pointer |
| Observe-only; bindings are a behavior and change what a gesture does | plugin/events-and-canvas › Events › Bindings |
| Nothing allocated when unobserved | plugin/reporting › Performance |
| One bridge file until the engine moves; the move later | plugin › Engine bridge; the move itself design-only (a migration recorded in the migration notes (`.changelogs/`)) |
