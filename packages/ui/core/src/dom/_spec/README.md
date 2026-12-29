# Mol\* DOM runtime: the specification

`@molstar/ui/dom` (`packages/ui/core/src/dom/`): a JSX runtime that builds real DOM once and updates it from states
(`@molstar/core/reactive`), with no virtual DOM. This spec is the rules the code relies on and why; code comments cite
its sections (`dom §2.2`). The code is the truth for how.

| File                                                             | What                                                                                                               |
| ---------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------ |
| `scope.ts`                                                       | `ViewScope`, `getScope`, `requireScope`, `runInScope`, `onCleanup`, `createRoot`, `onActive`, `MaybeReactive` (§1) |
| `watch.ts`                                                       | `watch`, `bind`, `follow`, `effect`, `flush`, `frameState` (§2)                                                    |
| `frame.ts`, `host.ts`, `painted.ts`                              | the frame lane, `FrameState`, frame callbacks; `DomHost`; `pagePainted` (§3)                                       |
| `jsx-runtime.ts`, `jsx-types.ts`, `render.ts`, `writes.ts`       | JSX, props, regions, event delegation, `render`; the writes (§4)                                                   |
| `control-flow.ts`, `motion.ts`                                   | `Show`, `Switch`/`Match`, `Dynamic`, `For`, `activity`, time slicing; `Motion` (§5)                                |
| `kept.ts`                                                        | `Kept` (§1)                                                                                                        |
| `scoped.ts`                                                      | `on`, observers, `frame`, `frames`, `timeout`, `restartable`, `drag` (§6)                                          |
| `drag-escape.ts`                                                 | `dragEscape` (§6)                                                                                                  |
| `drop-target.ts`                                                 | `dropTarget`, `dragHasFiles` (§6)                                                                                  |
| `rest-place.ts`                                                  | `restPlace` (§6)                                                                                                   |
| `long-press.ts`                                                  | `longPress` (§6)                                                                                                   |
| `element.ts`, `view.ts`, `focus.ts`, `tree-keys.ts`, `events.ts` | `ViewElement`, the view contract, focus and keyboard helpers (§7)                                                  |
| `probe.ts`                                                       | `DomProbe`, `DomCounts` (§8)                                                                                       |
| `announce.ts`                                                    | `announce`, `flushAnnouncements` (§7)                                                                              |

## 1. Scopes

- **Every binding belongs to the current scope** (`ViewScope`), opened by `render`, a `ViewElement`, each region's
  content and each `For` entry. A component opens none: its bindings live as long as the region it was rendered in. A
  reactive binding or a watch outside any scope throws instead of leaking.
- **A `ViewScope` is core's `Scope`** (`reactive §7`: cleanups last added first, every one attempted) plus a parent, a
  depth, children and activity. Children are an intrusive list (no allocation per child, O(1) removal). Disposing
  disposes the children first (newest first), then the cleanups; a failing cleanup is reported
  (`ReactiveConfig.onUnhandledError`) and the rest run. **Walks of the children read the list again after each child**
  (disposing unlinks each one first; a sync reads its next after it, and starts over when it was disposed), never
  through a saved link: the scope's own bindings are live meanwhile, so a child's cleanup or resume can make a region
  dispose a sibling.
- **Activity**: a paused scope (`setActive(false)`, or a paused parent) holds no listener for its bindings and watches;
  resumed, each binding writes its source's current value and each watch renders once. Nothing is rebuilt. The parts
  that pause are kept apart from the cleanups, so a pause visits only them. Resuming starts the scope's own bindings,
  then its `onActive` hooks, then the children; pausing runs the hooks first. A child made while paused starts paused.
  Why: hidden UI that stays mounted does no work.
- `heard(sources, fn)` is `listen` that pauses with the scope (`fn` once as it resumes): for what is written at once as
  a state changes, without a render (a button's busy marks). A bare `listen` in a component is a hidden part at work.
- `onAsked(state, fn)` is `effect` for a request (a section to show, a step to bring into view): each once. Why: a
  binding writes again at every resume, and a view shown again would leave the person's scroll for an old request. Once
  a reader, so it is for a part that is kept; for one made again, whoever asked takes the request away once done.
- `onActive(fn)` is for what bindings cannot pause (observers, frame loops, timers); `scope.follow(state)` makes a scope
  active while a state is true (its own subscription never pauses).
- **A kept part** (`Kept({ when, children, returnFocus? })`): `children` built the first time `when` holds, in a scope
  of its own, then only shown (`display: contents`: no box of its own) and hidden (`display: none`, the scope paused, as
  `activity`'s), never built again; it follows `when` while an outer scope is paused. A `when` that turns false during
  the build lets it finish, then hides. Hidden with the focus inside, the focus goes to `returnFocus()`, else its
  nearest focusable ancestor (§7). Why: a part hidden and shown again (a folded group's body, a tab's panel) keeps its
  state and costs nothing while hidden, and one never shown is never built. `Show` is for what goes when hidden.

- **What the runtime itself puts on the page goes with the last root** (`whenNoRoots`, a microtask after it ends): the
  document's delegated listeners, the announcer's regions; the next root brings them again. Why: a part of somebody's
  page, taken out, leaves the page as it was.

## 2. Updates

### 2.1 Bindings

- `bind(source, fn)`: a plain value is applied once; a reactive one is written now and after each change while the scope
  is active. **On a graph node** (a `State`, a derived value, a keyed value, a `FrameState`) the binding is a **sink**
  (`reactive §4.1`): a dependent slot in the node, run in the state flush once per change with a consistent value; its
  first write runs in a `batch`, so a set made by it is written after it, not nested. **Parents first**: a sink's run
  only queues the binding, and the queue is written by one sink of the runtime's own, marked behind the first binding
  queued, by depth (a stable counting sort, nothing when in order), skipping those stopped meanwhile. Why: core runs
  sinks in their sources' dependents order, which a removal reorders; a binding inside a `Show` must not run (and read a
  value its content no longer has) before the `Show` removes it. **On a foreign source with a value** (a
  `BehaviorSubject`) a subscriber in its listener list, then its current value (written again if it moved meanwhile).
  **On any other stream** a subscription, which replays its current value if it has one.
- `follow(source, fn, stopped)` tells `fn` whether a value is the first since the binding started (made or resumed) and
  calls `stopped` when it stops; `effect` is `bind` for a side effect (the probe does not count it as a write).

### 2.2 `watch`

- `watch(sources, render)`: **the first render is synchronous**; **a change marks, a microtask renders**, so many sets
  in a task (or a `batch`) are one render per watch.
- **A watch is a sink**: one dependent slot per graph source, no listener object; only a foreign source (a subject, a
  stream, a `Listenable` that is not a node) costs a subscriber. Why: a watch of N states is one object (and, for more
  than one, an array of their versions), and marking and rendering it allocate nothing (the state flush's queue, then
  the dirty array, both reused; `test:perf`). A diamond renders once with consistent values (the render reads `.value`,
  which pulls).
- **A marked watch renders only when a version moved**: it keeps its graph sources' versions as of its last render; a
  state set and set back in a batch keeps its version (`reactive §4`), so neither a watch nor a binding runs for it. A
  foreign source has no version: its change always renders.
- **Order**: dirty watches render parents first (depth, a stable counting sort only when out of order), siblings in the
  order marked; paused and disposed ones are skipped. A render that marks others has them rendered in the same flush;
  one that keeps marking itself is dropped after 100 passes, reported.
- **A render owns nothing**: it runs outside any scope (a binding made in it throws); it reads `.value` and writes
  through `writes.ts` (`setText`, `setAttr`, `setClass`, `setStyle`, `setShown`: each compares with the DOM, reads no
  layout). A render that throws is reported and the watch goes on.
- `flush()` renders now: for code that sets state and then reads the DOM. Every delegated event's dispatch flushes at
  its end. `retarget(sources)` follows other sources (a recycled row).

## 3. Scheduling

- **Microtask lane**: marked watches, one microtask a burst.
- **Frame lane**: a `FrameState` keeps only the latest `offer` (nothing allocated, no listener told); the first offer in
  a frame asks for the page's one animation frame (asked again of a new `DomHost.requestAnimationFrame`: a tick pending
  on a swapped host, a test's stub dropped with its queue, would never run and the lane would stall). The tick runs the
  frame callbacks (`requestFrameCallback`, in the order asked; a cancel reaches one of the running frame too), publishes
  the offered frame states in one `batch` (each a `set`: compared, marked in the graph, so `derive` follows it as any
  state; a value over several sees none torn), then runs the microtask lane and the watches with a frame state among
  their sources. Why: input comes several times a frame; it is batched at its source, once a frame for the whole page.
  `flushFrame()` runs the tick's publish and renders now; `flush()` never publishes.
- **`DomHost`**: the microtask, frame, timer and clock APIs are read through one object, whose defaults read the globals
  at each call (fake timers drive them). A test or a host without a browser replaces them.
- **`pagePainted()`** (`@molstar/ui/dom/painted`): ends once what is set now is on the screen: the next frame, which
  renders it, then a task, as a frame's callbacks run before its paint. Given up after 100 ms, and nothing (`undefined`)
  without a page or in a hidden tab. Why: no frame comes there, and what waits (the lane, commands §4.7) would hang.

## 4. JSX and rendering

- The automatic runtime at `@molstar/ui/dom/jsx-runtime` (`"jsxImportSource": "@molstar/ui/dom"`). Every source of the
  library with JSX names it in its first line too. Why: an app with React's JSX may bundle the sources, its own setting
  for all. A component runs once and returns DOM. Custom elements add their JSX props to `CustomElements` by declaration
  merging.
- **Namespace**: SVG tags in the SVG namespace. The tags HTML shares (`a`, `title`, `style`, `script`) are SVG when made
  under an SVG element (a function child of one, a region's or a `For` entry's render whose place is in one: not a
  `foreignObject`; a render into a fragment keeps the namespace of what renders it), when they hold SVG content (an
  `<a>` around a `<text>`), or as a static child of an SVG element: JSX makes children before their parent, so such a
  child is made again there (attributes, delegated handlers, children moved; a bound prop, listener or `ref` on it stays
  with the first element, and warns). What a component or a control flow placed directly in an SVG element renders first
  is made before its place exists: give it as a function child (`{() => <For …/>}`).
- **Props**: names with a dash, SVG attributes and a few read-only properties as attributes; other names an element has
  as properties; on a custom element, properties. `attr:`, `prop:` force either; `on:type` is a native listener. `class`
  and `classList` combine. `style` is a string or an object (numbers are pixels except unitless properties; custom
  properties by `setProperty`). `ref` gets the element after its props and children. A static value is written once, no
  binding.
- **Regions**: a reactive child writes between anchors. Text updates one node in place (anchors come only when the value
  is nodes); anything else renders anew in a child scope, the previous one disposed. A control-flow region writes the
  same function while its content stays, and the region does not render it again (a resume keeps the content).
- **Events**: bubbling events are delegated, one listener per root and type, walking the composed path to the root and
  calling handlers with `currentTarget` as their element; `stopPropagation` ends the walk; nested roots hand over to the
  next; the walk ends with `flush()`. A non-bubbling dispatch reaches its target's handler. Pointer move, over and out,
  focus, blur, enter, leave, touch and wheel stay native. Why: one listener per root instead of one per handler, and a
  click's change is on screen when its dispatch returns.

## 5. Control flow

- **`Show`** renders anew, in a fresh scope, when the value changes identity (a flag: when it flips); resumed with a
  value shallow-equal to the shown one, it keeps the content. `reveal` marks opening content with `data-reveal` once
  (`markReveal`, one reveal an element at a time: marked again, the last one's handlers go and it restarts; the mark
  goes when its animation ends, or on the next frame when none runs, none started (reduced motion, `animation: none`) or
  it was cancelled (a cancel the last reveal's delivered after a restart leaves the running one marked), so content
  shown again, a kept view put back or an ancestor out of `display: none`, never replays it; the shell's node and view
  reveals use it too) and plays a closing back through `Motion.close` (the content is `inert` while it closes; when it
  plays for only some top elements, the content goes at once and the started animations are cancelled); `swap` runs a
  replacement through `Motion.swap`. Motion is the application's (`motion.ts`): unset, content goes at once.
- **`Switch`/`Match`** decides once every case has a value, then on each change; **`Dynamic`** renders the current
  component.
- **`For each by`**: an entry keeps its nodes and scope while its key stays **and** its item is the same value; a new
  value under a key renders anew. Entries are placed with as few moves as possible (the longest run of kept places
  stays). `index` is a state, made only when `children` takes it. A duplicate key warns once. Not `key=`: the JSX
  runtime keeps `key`.
- **Time slicing** (on in a browser, off in jsdom; `timeSlicing`): past 64 new entries in a 12 ms slice, the rest wait
  for a fresh task (a `MessageChannel` task, not a clamped timer). A slice makes only the deferred entries, never a
  reconcile of the whole list (that was quadratic). Existing entries update at once.
- **`activity(active, render)`** renders in a child scope that follows `active` and sets `inert` on its top elements
  while inactive.

## 6. Scoped attachments and gestures

- What a component attaches imperatively is released by construction: `on` (detached while paused, removed at the end),
  `observeResize`, `observeIntersection` (disconnected at the end), `onRemoved` (an element out of the document: what
  floats over a UI ends with it), `frame` (the next tick; after a resume when paused), `frames` (a request from
  anywhere, once a frame, put off while paused), `timeout`, `restartable` (one wait at a time, held while paused; a
  start after the end does nothing). Each asks for its scope before it makes anything (outside one it throws, and leaks
  nothing); so does `held`.
- **`drag(target, { start, move, end })`**: listeners attached once with the scope; the pointer captured at the press.
  It follows the pointer that started it. It ends on a release (`up`, the only commit), and as a cancel on
  `pointercancel`, a lost capture, a move with no button held, a new press, and the scope's pause or end. A capture lost
  with no button held waits 100 ms for its release on the document (Chrome drops the capture just before it). Why: a
  release lost to a window switch leaves no listener and no drag on. `capture`: its target's listeners in the capture
  phase, so it has a press before what is in the target.
- **`dragEscape(document)`** (`drag-escape.ts`): Escape during a drag is the drag's: while one is held (`hold(cancel)` …
  `release()`) the key cancels it, its default prevented, and reaches nothing else, its repeats neither; the next Escape
  is whatever is open's. One listener a document, on the window's capture, there while a gesture that asked for it
  lives. Why: the hand is on the drag, not on the card around it; heard any later, a layer's dismissal (the document's
  capture) takes the key first. A text's edit holds it too (field §3), so a key that ends an IME composition is let
  through. **A pointer's drag that began says so** (`dragBegan`, by `hold` but for an edit by a key or by typing, and by
  a drag without it; `onDragBegan` hears it, `isDragging` asks whether it is on still, so it ends however it ends): a
  tip goes and a held press shows none until the release (styles §10). Why: a drag lifts under the same held finger, and
  neither knows the other.
- **`dropTarget(el, { onDrop, onOver? })`** (`drop-target.ts`): one element that takes the files dropped on it, for the
  scope's life. Only a drag carrying files counts (`dragHasFiles`, which makes no array: it runs on every drag-over);
  the element carries `data-dragging` while one is over it or what it holds (entered and left counted); the cursor says
  copy; a drop calls `onDrop` once with every file and prevents its default, so the shell's whole-area drop leaves it
  alone, and does not stop it, so the shell clears its overlay; a drop already taken by a target inside it (default
  prevented) is left to that one. Why: the files are one gesture, and a well that is a drop target must not leave the
  overlay on. A drag over allocates nothing (`drop-target.quick.ts`).
- **`longPress(el, { onPress, ms?, slopPx? })`** (`long-press.ts`): a touch or pen press held `ms` (500) without moving
  past `slopPx` (10) calls `onPress` at its client point; a mouse is left to its right-click; once it fired (unless
  `onPress` said `false`: not taken), the `contextmenu` and `click` the browser sends for that press are prevented (none
  within 350 ms of the release, or a key: the next click is its own). Why: iOS sends no `contextmenu`, so a view's menu
  on touch is this one gesture, never each view's own timer.

- **`restPlace(el, ms?)`** (`rest-place.ts`): once `el` is seen gone (from the paint without it: a long frame takes none
  of the time), its place takes no press for `ms` (400), by the pointer where it was, by Enter and Space when it had the
  focus; a press begun within the time, or a key held, is swallowed to its end (its click, a `pointercancel`, a
  `pointerup` with no click after it, or the next press: never one begun later). For a control that goes by itself (a
  load's ✕, a task pill's). Why: a press aimed at it and come a moment late opened what had landed there.

## 7. Elements, views, focus

- **`ViewElement<M>`**: renders a view of its `model` into its light DOM when connected with a model; a disconnect
  disposes the rendering on the next microtask unless it is connected again (a move keeps it). `onConnected(root)` and
  `onReleased(root)` are the application's hooks (its styles, a root class). A model it creates itself (`createModel`)
  is mounted while rendered. `defineElements` registers once.
- **The view contract** (`ViewRenderer`, `domView`, `elementView`): render into a host under the host's scope, return a
  disposer.
- **Late parts read now**: a view or form that mounts late (a lazily loaded chunk, a form made after a read) takes the
  state as it is first, then its changes, and is made again on a new definition (its choices changed), never only from
  the first one it saw; a picker lists the whole catalog, the choices not loaded yet by name, never only what has
  loaded. A chunk that fails to load says so in its place, never an empty view. Why: forms and a panel showed only what
  had loaded before them.
- **A removal says where the focus goes**: a part whose action removes the focused element (its ✕, a Dismiss, a Remove,
  a step pressed, a mode left) gives the focus to a named place: the app's `returnFocus`, the next control, the list
  (`keepFocus` for an item in a roving group); never the page. Its test reads `document.activeElement` after a keyboard
  press. Why: a selection bar's and a status line's ✕, two notices' Dismiss, a list's Remove and a breadcrumb step each
  left the focus on `body`, where the app's keys go unheard.
- **A name holds the visible words** (WCAG 2.5.3): a control's accessible name holds the words it shows, first, with no
  exception: a control showing a key is named by its action, the key its `aria-keyshortcuts` and drawn as a hint; the
  rule and its check (`axeViolations`' `label-content-name-mismatch`) are styles §10's.
- **One announcer; a part never makes its own region.** What a part says to assistive tech and does not show (a moved
  row's place, a drop's result, a search's count, a range's count, the status's message) goes through
  `announce(text, { politeness?, scope?, from? })`: `polite` by default (a `role="status"`), `assertive` by name (a
  `role="alert"`). **Where a region lives**: one a politeness per container, made at the call (never two), `fixed` (one
  in the flow's end makes a page of the screen's height scroll) and visually hidden by its own style (no sheet: the body
  may hold none of the package's; the package has no shared visually-hidden rule), gone with its container. The
  container is the topmost live modal of the caller's document, whether or not the caller is in it, else the document's
  body: a `showModal` dialog (the top layer, `:modal`) over any other, else the last `[aria-modal="true"]` in tree order
  (the one opened last); a `show()` dialog is no modal, and where the platform has no `:modal` an open `dialog` counts
  only with `aria-modal`. A modal counts only while shown and live: not `hidden`, not `display: none`, not `inert` nor
  in an inert part (a closing one: `Show`'s fade keeps it inert while it goes). `from` picks the document and the shadow
  roots it is in (searched innermost first), not the container. Why: VoiceOver prunes what is outside an open
  `aria-modal`, and a `showModal` dialog makes the rest of the page inert: a region at the body's end said nothing while
  a modal was open, and the person is in the modal (the status line's words while the busy overlay is up are heard in
  it). **When it changes**: only in the announcer's frame work (the frame lane, §3; asked once a frame, never cancelled
  and asked again a call), which decides again where each message goes (a modal closed since the call: the next live
  one, else the body; words asked just before a modal closes are never dropped); the frame's regions are emptied, then
  given their words, each a node of its own, an addition, so the same words again are said again. The region is made at
  the call, before its words (one made with its words is not read); one the frame work has to make waits a frame with
  its words. Words asked for after the work in the same tick (a frame-lane effect) wait for the next frame, never wiping
  what was just written. **Repeats**: the same words of the same politeness (trimmed: a model's trailing no-break space,
  its way of saying a repeat again, is the same words) asked for again before the frame are one message, its owners each
  kept once (a hidden tab, whose frames do not run, keeps one entry and one owner however often it is asked), said if
  any owner is alive (`scope`: a view's, by default the current one, or any `{ disposed }`, a mount's life), where the
  latest caller's words go: two viewers' same words in one frame are said once; an assertive and a polite of the same
  words are both said, each in its region. Nothing is said for empty words, without a document, or once every caller's
  scope is disposed, and words not said yet when the last root goes are dropped with the region (the frame work after
  would make it again, with no root left to take it). A part that follows a state says its changes, not its value when
  made (`follow`, not the first). `flushAnnouncements()` runs the frame work now, a deferred one too (a test);
  `testing/announcer.ts` reads a region. Visible words that are themselves a status stay where they are shown (a tool's
  hint, a window's adjust hint, a playback position, a skeleton's loading line, a load failure with Retry). Why: each
  part made its own hidden region (seven of them), a region inside a hidden or inert panel says nothing, and a repeat
  was handled three ways.
- **Focus and keys**: `trapTab`, `rememberFocus`, `menuKeys`, `rovingFocus` (one Tab stop, arrows on an axis; `dir=rtl`
  swaps ← and →; a modified arrow left to the item; the stop written as the `tabindex` attribute, so an item that is no
  control is focusable; `resetOnLeave` makes a `preferred` stop (the rail's selected view) the stop again once the focus
  leaves the group, else keeps the last focused (default: the last focused keeps it); `itemControls: 'out'` takes the
  controls inside an item out of the Tab order; `keepFocus` gives a focus lost with its item (a press that removed its
  own button) to the item now in its place, else the last; `rovingTabs` is it over tabs, `rovingOptions` over a
  listbox's options, the arrows stopping at its ends (`wrap: false`): a notes list's, the particle targets'),
  `focusables`, `deepActiveElement`, `TreeNavigation` (an ARIA tree's keyboard by its rows' model, roving focus;
  `inFrame`: a key's move focuses its row in the frame lane's next tick, §3, once a frame, a later move going on from
  it, any other key landing it first and read as its row's by `keyRow`, never re-sent; the tree's own DOM moves run in
  `own`, so the blur Chrome sends for a focused element moved does not drop it; `extend`: Shift+↑↓, Shift+Home and
  Shift+End, no other modifier, move as the key without Shift and are told the rows moved from and to within the key and
  whether it was Home or End (an end's range says its count, selection §1), a selection's range (Home and End with the
  focus already at that end too: from the anchor); a key a row's own handler took, `defaultPrevented`, is not the
  tree's), across shadow roots; `events.ts` for composed targets. A menu's `aria-disabled` items take the focus (APG:
  their reason is read), only `disabled` or hidden ones are skipped.

## 8. Probe

- `DomProbe` (unset: one branch a write and a render): `on(kind, scope)` is told each binding write and watch render;
  `run(kind, site, first, fn)` runs each with where it was made and whether it is a binding's first write since it
  started (made, or resumed after a pause; false for a render). `DomCounts` counts renders and writes.

## Tests

`_test/` (jsdom): the rules above in order (`render`, `watch`, `control-flow`, `scoped`, `element`). The frame tick is
run by the tests through `DomHost.requestAnimationFrame`. `pnpm -C packages/ui/core test:perf` (opt in, by hand): the
quick allocation tier (`*.quick.ts`, `src/_test/perf-baseline.json`): a binding's write, a watch of five states, a set
back in a batch, ten frame offers: 0 bytes a step, each with its positive control.

**Helpers** (`testing/`): what a test of any package here needs of a view (axe, the announcer's region, gestures,
popovers in jsdom, a virtual list's rows, a sheet as jsdom applies it), imported as `@molstar/ui/testing/<file>`. Its
export has the workspace's source condition alone and the package ships none of it. Why: an app's own copy drifts from
the helper it copied, and a canary guards one of the two.

**Canaries**: every check helper the tests share has one, a test that plants what the check must report inside the real
composition it guards and fails when the check reports nothing (`testing/_test/`); each helper's comment names it. Why:
a check that reports nothing passes every test that uses it, and a change to the test environment (its sheets, jsdom's
sizeless boxes under the shell's clipping root, a tier's flags) can blind it without failing any of them.

- `axe-canary.test.tsx`: `axeViolations` over the real shell, its styles adopted, reports a name without its visible
  words and an unnamed button planted in an open view, under the root's `overflow: hidden` and one of their own, and
  nothing else. An app's copy of the helper has its own, over the app's real composition, in the app's tests.
- `sheets-canary.test.ts`: the test setup's flattening (`vitest.setup.ts`, `flattenSheet`) gives the computed styles of
  the shell's own sheet that only a flat rule gives: a rule in a layer (the root's clip), a nested rule whose selector
  does not begin with `&`.
- `alloc-canary.quick.ts` (the `test:perf` tier): the allocation guard (`@molstar/test-harness/quick`) fails a frame
  that allocates 88 bytes on purpose, measured as a case whose baseline row (read from the file, the update flag off) is
  0, and passes the same frame allocating nothing, its control seen.

A change to the test environment (`vitest.setup.ts`, `vitest.config.ts`, the tier's flags or reading, axe-core's or
jsdom's version) runs them: the first two in the quick lane (`pnpm test:unit packages/ui/core/src/testing`), an app's
copy's in the app's lane, the third by `pnpm -C packages/ui/core test:perf testing`.
