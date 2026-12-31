# @molstar/seq-viewer: composition, ports, the backend

Part of the specification indexed in [README.md](README.md).

## Composition

`viewer-spec.ts`, `viewer.ts`, `default-spec.ts`: a viewer is composed from an explicit spec, as a Mol* plugin is.
`viewer.ts` composes and wires; each concern is a module beside it: the behaviors (`viewer-behaviors.ts`), the frame
clock (`viewer-clock.ts`), motion and the frame slot (`viewer-motion.ts`), the viewports a frame reads as the slot shows
them (`viewer-viewports.ts`), the rails and navigators (`viewer-rails.ts`), the emphasis (`viewer-emphasis.ts`), what a
selection moves (`viewer-selection.ts`) and the frame (`viewer-frame.ts`).

- **Extensions** (`SeqViewerSpec.extensions`, `SeqViewerExtension`: the core's descriptor, core's "Context", Extensions,
  and the viewer's kinds as the built-ins': `behaviors`, `commands`, `bindings`, `headerActions`), made by
  `defineViewerExtension` (`@molstar/seq-viewer/extension`, so a viewer with none bundles none of it), which writes
  `composeViewer`: composed, its entries are the context's, its behaviors after the spec's (its commands a behavior's,
  `<id>:commands`), its bindings a layer over the spec's naming the viewer's actions or its own (`<id>:…`), its header
  entries beside the built-ins'; one with viewer parts and no `composeViewer` is refused (they would be dropped).
  `viewer.extend(ext)` registers one at run time and resolves to its undo: the context's checks (nothing changed on an
  error; a format runtime or a query entry is refused, since it changes what the open spec resolves to; so is a behavior
  with a part over the canvas, `attach`, since nothing reads it late; its settings compose, the render config made again
  with the composition's pairs under its namespace, and go with its undo: core's "Context", Settings), its behaviors
  (`composed` called), commands and bindings, its header entries on the `headers` behavior (`register`, once its
  commands are there; none composed: unread); a failure takes away only what it made; the view is resolved again with
  the new layer kinds (`ViewModel.setKinds`), so the frame is a new renderer's and a layer drawn as its fallback is
  drawn as its type; the undo takes them away in reverse (behaviors disposed) and the fallback comes back. The same
  descriptor again is counted; one composed is the viewer's. A lazy chunk (`viewer-extend.ts`): registering late is
  rare, and a composition that never does bundles none of it.

- **Navigators** (`mount-navigator.ts`): parts the host places, like the legends. `mountNavigator(element, viewer, id)`
  draws one navigator (a declared node's id, or a host's `viewer.navigator(def)`) into an element the host owns: its own
  canvases sized by the element (its form's thickness where the element has no height), its listeners on it alone, one
  tab stop (`role="slider"`, its focused window's `aria-valuetext` and `aria-disabled` as the model says them, never a
  frame; its focus told to the model), its readout (the part's first line, `ReadoutLinePx` (16) of the container's
  padding above the canvases, right-aligned at its top right corner, never moving with the window or the pointer, so
  never over the control in use or the picture; a side part's picture is the form's box less the line, the part the
  view's height; one line (the system's name gives way, to an ellipsis and then nothing; a value wider than the part
  runs left; the value and `· row N` never; `readoutParts` is the model's split); the window's region at rest (the one
  last acted on; a rows-only overview the short form, `401–440 / 10,000`), the position and band under the pointer while
  it hovers, the window's region as drawn, every frame, while a window moves from any source until the pointer moves
  again; a position as `name: 1,234`), its clicks with their count; its disposer takes it away. It draws over every
  frame of the viewer's (a hover's too) and writes its text and box only when they change: a write a frame dirtied the
  page's layout, which the canvas's next pointer move read back (its rect), a forced layout a move. `ui.navigators`
  (`navigatorsMount`, on in the default spec) places the view's shown navigators by `place` around the canvas (top
  before it, bottom after it, left and right beside it in a row) through the same call, again when they change; each
  side part's room is the row less the other side parts (`NavigatorModel.setRoom`: a vertical overview of its form's
  size narrows and hides by the plot it leaves, core's "Render", A narrow frame; one hidden so counts as hidden for the
  rows rail, `narrowed.ts`, so under `unlessOverview` the rail comes back), and the canvas keeps the layout's least
  width (`narrow.minWidth`, its `min-width`), the middle of the row scrolling only past it. What a navigator draws is
  its picture, a registry entry (`navigator-picture`: the default spec lists the core's four, a host adds its own
  `<id>:<name>`; core's "Render", Navigators, Pictures); a host that draws its navigator itself mounts none and calls
  its `NavigatorModel` (Models, NavigatorModel: the contract). `ui.railToggle` (`railToggleMount`; for a viewer embedded
  in a host's cell) puts a button in the canvas's corner that hides and shows the ruler rails (`setRailsShown`,
  `railsShown`: the reader's session, never the spec).
- **The fit control** (`ui.fitControl`: `fitControlMount` of `@molstar/seq-viewer/mount-fit-control`, on in the default
  spec): one button a scroll group over the canvas, there only while the group is not fitted (Models, ViewModel,
  Fitted), that shows the whole (`view.fit`). An icon in a button's filled look, pressable at rest; "Show the whole
  sequence" with the command's key is its tooltip and its accessible name. At the end of the first section's rail that
  has one, above the rail's row (over the ruler's last numbers, the window's grip free; on a rail with no ruler, on the
  rail), or in the top right corner of a ring or a grid; a text has none (it wraps the whole). An attached follower's is
  its leader's. A keyboard's focus on it goes to the canvas when it goes. Placed after each frame, writing its style
  only when it moves. A host's navigator takes one of its own at the start of its readout's line (`mountNavigator`'s
  `fitControl: true`), for a canvas that has none. Why always shown while zoomed: a way back found only on a hover, or
  by a double-click on the rail, is not found. Why no words: they took the ruler's room.
- **The rails** (`navigator.form: rail`, the default): every linear section, beside a declared navigator too
  (`navigator.positionsRail`: `always`; `unlessNavigator` the old rule: no shown navigator binds the section along its
  positions, the view's declared ones and a host's (`viewer.navigator(def)`) alike, a hidden one bringing the rail back;
  `none`) in the row `navigator.railPlace` says (`railSections`, `railRows`: core's "Render", Navigators); each active
  while the `navigator` behavior is listed and its window is not idle, found again after the layout placed the view (an
  idle flip drawn in the same frame, the window pass alone). Each rows layer's band has a rows rail (`rowsRailTracks`,
  by its track: beside a shown overview or miniature over its section, `navigator.rowsRail`), live while the behavior is
  listed, idle only while every row shows and would at the zoom-in limit too (the layout's: navigators' idle rule, so a
  rail zoomed out to the whole band keeps its grips). The viewer's export leaves the rails out with its navigators (its
  picture without its chrome: no slim row); with `navigators: include` they are drawn plain.
- `SeqViewerSpec`: `registry` (the core's entries: format runtimes, layer types, layouts; and the viewer's own kind,
  `header-action`, the `headers` behavior's, left out of the core's context; `viewer.registry` as listed), `behaviors`
  (a provider and its params), `bindings` (a preset, override layers, extra action ids), `config` (`[item, value]`
  pairs), `ports` (factories with ownership), `ui` (the parts; none for a headless viewer), `history` (the history
  port), `story` (the story part). `DefaultSeqViewerSpec()` (`@molstar/seq-viewer/default-spec`) lists the `seq` and
  records runtimes, the core's layer types and layouts (`BuiltInRenderRegistry`), the header entries
  (`BuiltInHeaderEntries`), the `hover`, `navigate`, `select`, `cursor`, `addressing`, `editing`, `navigator`, `rows`,
  `hoverCard` (its port `hoverCardOverlay()`), `keysPanel`, `headers` (its menu `headerMenuOverlay()`,
  `contextClick: everywhere`) and `linkedPairs` behaviors, the story part (`StoryPart`), the default ports and the UI
  (`canvas`, and `history: uiHistory`: a mounted viewer with no `history` given gets a stack of its own from the
  factory); an application spreads it. A headless spread (`ui: undefined`) has no history, so its edits apply at once
  (`refs.add` and the editing commands answer at once); a mounted one runs them in turn through its stack (`execute`
  waits for their message, `runCommand` gives `''`).
- **Parts** (`parts/`): the built-ins past letters and tracks as extensions' descriptors, one a module: `RingsPart`,
  `PairsPart` (it registers the bridges), `GridPart` (matrices; it registers the categorical axes), `RowsPart` (logos),
  `RegionsPart` (bands, frames, variants); `LettersRegistry` (`letters-registry.ts`) is the rest. The two make
  `BuiltInRenderRegistry` (tested), which is listed in place of them, never beside: the same object again is no change.
  Why extensions: `extensions` composes one and `extend` registers one late. Why made here (`builtInPart`): they keep
  the built-ins' plain names, which `defineExtension` refuses. `FilesPart` (`parts/files.ts`) has the file readers for a
  host that is not the default spec: their formats' names, each reader imported at its first source.
- **Headless entry** (`headless.ts`, `@molstar/seq-viewer/headless`): what a host with no view of Seq*'s composes a
  viewer from, in one subpath: `createSeqViewer` (with no target), `SeqViewer` (its `spec` the spec model), the history
  and animation ports' types, the five model behaviors a headless spec lists (hover, navigate, select, addressing,
  editing), the host link and the structure link (`linkHost`, `linkStructure` and their types), and the core's pieces
  such a host needs (the seq runtime, the built-in render registry and the letters’ alone (Parts), `createSeqSpec`,
  `checkSeqSpec`, `readArchive`, `archiveReader`, `structureFacts`, `DefaultSyncLimits`, `location`, `locationsEqual`,
  `isEmptyLocation`, `residueClassOf`), what a lens's cells are given (`TrackReading`, `TrackCell`, `ValueCell`), and
  the core's config items (`SeqCoreConfig`, with `RenderConfigOverrides`: a host sets the layout's numbers, such as
  `labelWidth: 0` and `labelGap: 0` for no label column, core's "Render", Configuration) and the viewer's (`viewerItem`:
  a host's `pointer.verticalWheel`). Never a view, a mount, an overlay or the default spec (it lists the UI's parts).
  Why: a structure plugin imports Seq* headless through one subpath its lint allows, until these modules move into the
  core. What it bundles is `viewer.ts`'s graph (its canvas mount included, never run without a target).
- **Injected, opt in**: what the spec does not list is not in the viewer's bundle. `createSeqViewer` imports no layer
  type, layout, navigator, story, history or rows piece: the context is `composeSeqContext` of the spec's registry (the
  canvas, the navigation's layouts and `renderSvg` draw its layer types and layouts alone; a layer of another type or a
  section of another layout is said, `seq.render.layer.type`, `seq.render.layout`, and laid out as tracks); the
  navigators (their models, `navigatorModel` and `navigator(def)`, and their export) are the `navigators` part
  (`NavigatorsPart`: without it a declared navigator is not drawn, the ruler rail it would replace stays, and one issue
  says so, `seq.viewer.navigators.none`; `navigator(def)` throws; an export asked to include them says so,
  `seq.render.navigator.export`, and keeps the rails), their gestures the `navigator` behavior's; the rows rail's drags
  are the `rows` behavior's (`RowsBehavior.railGesture`); story steps and transitions are the `story` part (none: jumps
  and steps are cuts, `spec.enterStep` refuses, `seq.viewer.step.none`); the mounted history is `ui.history`, a factory.
  Why: one rule for every part, listed or absent, and the size a host pays follows what it lists; the size script's
  minimal entry checks it (none of the unlisted modules in its bundle). **Lazy chunks**: a listed part used rarely or
  late (the header entries' icons, their menu and DOM parts, the headers' late parts, a runtime such as mmCIF, the
  molecule letters) may load by a dynamic `import()` on first use, which every bundler splits; the size script lists
  each entry's chunks. The first frame does not wait for one: what it would draw is drawn plainly (a slot's letter for
  its icon, core's built-in states before the headers' late parts) and drawn again when it lands; `settle` waits for the
  chunks asked for.
- `createSeqViewer(spec, target?)` makes, in this order: the core's context (registry, configuration, ports), the models
  (spec, view, hover, store, selection, highlight, addresses), the history (`spec.history`, else `ui.history()` when
  mounted; bound to the spec), the binding table (the selection's and the rows' actions bound only when their behavior
  is listed), the behaviors (one of each name; a behavior's `commands` join the viewer's), then the UI into `target`
  when there is one: the toolbar the spec lists (`ui.toolbar`, a function the host gives: `mountToolbar` of
  `@molstar/seq-viewer/mount-toolbar`), then the canvas when the spec has `ui.canvas`. Without a target it is headless:
  models, commands, frames, `hit`, SVG. Why the order: behaviors read the models and the bindings, the UI the behaviors.
- The document is not part of the spec: `load(root, { view? })` sets the root and opens the sources; `settle()` waits
  for the picture (sources open, wanted data arrived, the view at rest).
- **The frame** (`draw`): the renderer lays the view out when anything it reads changed, else redraws the emphasis
  passes alone (a hover); the layout's wants go to the store through the viewer's want set; the backend draws. Each
  leading section's window goes in the frame (and `renderSvg`) as its own viewport (`viewports` by address, the first as
  `viewport`): sections of different axes share no offsets. A frame is asked for by `schedule`, one frame callback
  (`@molstar/ui/dom`, on `DomHost`) however many changes asked; the wheel's own frame is asked for first, so its deltas
  apply in the frame that draws them. Changes that ask: the model, the resolved view, a viewport, the hover, the
  selection, the cursor, a highlight channel, the store's version and settledness, a resize. A frame whose base passes
  were drawn again (`Frame.base`: the selection's tint under the data) redraws the base canvas.
- **In memory**: what a layout wants of a source in memory is in the store when the asking returns, and the frame is
  laid out again with it before it is drawn (twice at most; what that wants more comes the next frame), the navigators'
  too: no picture of data at hand is drawn without it. Every view of one viewer or of one over it goes this way: a lens,
  a pin, a band zoomed to its letters; a card takes in the letter it names (`DataStore.bring`).
- **Settled**: the view counts as settled `canvas.settleMs` after its last move and while the store has nothing pending
  (open domains computed, lanes packed).
- **Size**: the width is the target's; the data box is the width less the layout's inset, label column and gap
  (`dataX`), set as every section's width. The height is the layout's content (`canvas.height: 'content'`: laid out at
  the last content height, again when it changed, at most `canvas.maxHeight`) or fixed. The renderer takes one window
  for all sections: the first section that leads gives it.
- **Motion** (`view.jumps`): a jump (a focus, a fit, a reveal, back, forward, a step zoom) is a plan (the core's `plan`)
  from every leading section's viewport drawn last (`drawnViewports`: its window, a text's anchor and letter size) to
  the model's, requested of the animation port over `view.jumpMs` (240): each section its own view channel, eased in and
  out, its width and letter size geometric and its centre along, a ring's window round its shortest arc (`cyclic` totals
  of the sections that wrap). A host that enters no story step lists the transitions alone (`motion: MotionPart`, in the
  headless entry). A loaded document's first view is a cut (its sections may have the last one's addresses, whose window
  is no way to it). The view is unsettled while it runs; the model is there at once, and hits read the frame drawn.
  Pointer input (a press, a click, a double-click but of a motion its own second click began, a wheel) first stops a
  motion, a jump's or a story's, or a host's frame, where it is drawn (`stopMotion`: each leading section takes the
  viewport drawn, `setViewport`, the state's spec is shown, and a frame is drawn), so what it hits, the pointer's offset
  and a drag read one picture; a key and a side button act on the model (a repeated `-` steps from where the last one
  went). A move by hand ends any motion and clears a host's frame. Whether motion plays is one item for jumps and
  stories alike, `view.motion`: `platform` (a cut under reduced motion: `reducedMotion`, the mounted UI's media query,
  or `hostReducedMotion()`, a setting of the host's app), `cut`, `animate`; a jump is also a cut with `jumpMs` 0. Why
  one item: two that both decide whether motion plays overlap, and a reader asks it once. `drawnViewport` is the first
  section's window the last frame drew; `viewport` and `renderSvg` read the model during a jump (the destination), a
  story's frame as shown. Why the drawn window, not the model: the model's state is the destination (tests, links, the
  history read it), and only the eye needs the way there.
- **Stories** (`playStep(id | undefined, { run })`): entering a step (or leaving one) is a transition: the step's state
  is shown at once in the model (the spec's step, its view's sections placed from positions by `setViewport`, its view
  shown), and a plan from what was drawn to it, timed by the step (`duration`, `easing`; else `story.transition`), runs
  on the animation port (`run`, the default) or is shown at its start for the application to drive
  (`animation.progress`, `animation.clear`). Each frame is shown in the frame slot: the frame's spec
  (`SpecModel.setFrame`, when the plan changes the spec) and each leading section's viewport (its `top` too, and a
  frame's `bands`; the model's viewport has no bands yet: the rows layer's). A token color blends through the viewer's
  token table (`resolveColor`). A section entering or a view switched during a transition is placed as the frame's spec
  gives it (the view switched at the start). A cut under `view.motion` (as a jump), its plan's duration 0. A step
  entered elsewhere (the `step.enter` and `step.leave` commands, a host's `spec.enterStep`) is the same transition, from
  the spec and viewports drawn last: a snapshot's view is a jump that animates.
- **The picture as SVG** (`renderSvg`): the context's export of the shown spec, size and window through the viewer's
  store, at the last frame's device pixel ratio (the density steps are in device pixels, so it is the picture the canvas
  shows); the context's `renderSvg` of the same spec, size and window gives the same string.
- **Links** (`runLink(text)`): a link's actions, in order, each through the model method its command runs (the
  `addressing` behavior's); undefined when the text is no link or the behavior is not listed.
- **The host's ruler numbering** (`setRulerNumbering(id | undefined)`, `viewer.rulerNumbering` a state): the numbering
  the rulers that name none count by where their system has it (core's "Render", Layer types, `ruler`), the viewer's and
  every lens's at once, with what a lens says of its range and its ruler's value, and the exported picture. A setting of
  the view: in no spec, no history. Seq\* gives no numbering a meaning: the host declares it on its sequences
  (`numbering('author', …)`) and names it here. `shownNumberAt(viewer, system, position)` (headless): a position as the
  shown ruler of its system numbers it, for a host's own words of a range.
- **Over another viewer** (`SeqViewerSpec.over`: `{ viewer, view, viewKey?, lights?, ask? }`, `viewer-over.ts`): a
  second viewer of the first's document. Borrowed, never retired by it: the context (as it stands, a late extension with
  it), the spec's model, the store and its sources, the highlights, the legends, the settings (its own spec's laid over
  them), the image cache and the held domains (`viewKey`: a layer's key as the first says it, so a value has one color
  in both), and the selection, whose value is one and whose cursor and drag are each viewer's (`SelectionModel.shared`).
  Its own: the view (`view`, resolved over the first's model at an address no view of the spec has), the hover, the
  input, the clock and frames, the store's overlay slot (StoreModel), one ambient want set (core's `store.md`), so its
  data never unsettles the first, and its `settled` (`SeqViewer.settled`: the store's in an ordinary viewer). It edits
  nothing, loads nothing (`load` throws) and exports the first (`renderSvg`); it rewrites none of the first's addresses
  on a spec change. A view that is undefined draws nothing and wants nothing. It ends when the first retires, while the
  first's models stand; retired before, it takes away only its own. Why a resolved view and not a node: the view and the
  model it is resolved over change together, and a lens gives it its block's axis. Why not a second spec over a shared
  store: each spec makes its own source objects, and the two would detach each other's.
- **Retire** (`retire()`): the viewer is marked retired first (its disposer is registered last, so it runs first), so
  the teardown that follows asks for no frame; the frame callback and the settle timer are cancelled, then the mounted
  UI, the behaviors, the want set, the models and the context's owned ports go. After it no frame is pending and input
  is ignored. A spec that fails to compose (a behavior listed twice) retires what it made. `retiredSignal` (an
  `AbortSignal`) is aborted as the viewer is marked retired, before its models go: a helper over the viewer (a structure
  link) ends on it and clears what it set while the models stand. Why: `retired` is a getter and the dispose hooks are
  protected; any helper needs the end.
- **Composed** (`BehaviorHandle.composed(viewer)`): called once every behavior and the frame are made, before the UI;
  what reads the viewer's commands or registry (the header entries' checks). A throw retires what was made.
  `viewer.headers` is the `headers` behavior's geometry (undefined without it).
- **Behaviors by name**: the input finds a behavior by its provider's name (`viewer.behavior<HoverBehavior>('hover')`,
  or a provider), so it imports no provider; one the spec does not list is a `seq.viewer.behavior.missing` issue
  (`behaviorIssues`), once, and the gesture does nothing. A handle under a built-in's name is checked for the methods
  the viewer calls on it (`BehaviorShapes`) before it is handed out: a host's provider of that name with another shape
  is a `seq.viewer.behavior.shape` issue, once, and the gesture does nothing. Why: the name is the only link, so the
  shape is what the viewer can check.
- `rested` moves once each time the picture comes to rest: when the frame laid out settled is drawn, `canvas.settleMs`
  after the view's last move; or `canvas.settleMs` after the last layout that changed what is drawn while the view was
  still (data arriving, the content's height). A move before the settled frame is drawn cancels that rest. What follows
  the picture (the SVG beside it) redraws on it. `load` opens the sources once.
- **Signals publish on change only**: a state derived each frame (`layoutIssues`, `behaviorIssues`, the frame's issues)
  is set only when it differs (lists compared item by item). Why: a listener that redraws on each set (an SVG beside the
  canvas) otherwise redraws every frame, and the churn hides bugs.
- **A signal named for the picture fires on every cause** that changes the picture: `rested` after a move, after data
  arriving and after a resize, each driven in its test. Why: a signal tied to one cause misses the picture that changed
  for another.

## Ports

`ports/index.ts`: the viewer's defaults for the core's port factories (core `_spec`, Context). Assets:
`browserAssetsPort(policy?)`, a `DefaultAssetManager` under the browser policy with the page as base (a host passes its
own manager with `disposeWithViewer: false`). Text metrics: a canvas where there is a DOM (`browserTextMetrics`, the
same CSS fonts the backend draws with), else the core's bundled table.

- **A port or a registry entry**: what is one per viewer and reaches outside it is a port, a factory with ownership;
  what there are several of, looked up by name (formats, layer types, schemes, pictures, header and card entries), is a
  registry entry; nothing is both. A UI port a behavior owns is that behavior's param (the hover card, the header menu
  and parts), and so is a behavior's write to the platform (the clipboard: the `select` behavior's `write`, a
  `CopyWrite`, `clipboardWrite` by default), so a viewer without the behavior carries no adapter. The application's
  clock is a port (Animation); the frame scheduling under it is not: `DomHost`, which the UI runtime reads directly (a
  per-viewer host would diverge from its scheduling). Not ports either: a structure viewer (Structure link), archives
  (functions over the assets port, core's Archives), links (commands over addresses). Why: a port has one adapter a
  viewer and a lifetime to own; a name lookup needs neither.

### Animation

`ports/animation.ts`: Seq* owns no clock; the application does (the history port's twin). `SeqViewerSpec.animation` is a
factory given the participant, called once per viewer; none: the page's frames.

- **The participant** (the application drives Seq*, `viewer.animation`): `progress(plan, t)` (the plan sampled at `t`
  into its frame) or `show(plan, frame)`, `clear()` back to the state, `draw()` now (a headless clock), `drawn` (moves
  per frame drawn while a frame is shown), `durationOf(plan)`.
- **The animation** (Seq* asks the application): `request(plan, { duration, done })`, cancelled by its handle; the
  viewer's own motions (a jump, a story step) go through it, so a host that animates a structure's camera runs both on
  one clock, or cuts both. Ownership as the history's (`disposeWithViewer`, `dispose`).
- **Adapters** (`animation.ts`, the entry `@molstar/seq-viewer/animation`), in the composition roots: `frameAnimation()`
  (the default spec's: `@molstar/ui/dom`'s frame callbacks, timed by `DomHost.now` from the request, its last frame at
  `t` 1; a frame moves it on by 50 ms at most, so work that holds the page up pauses a motion, not skips it);
  `headlessAnimation()` (`{ port, clock }`: a fake clock that moves only by `tick(ms)`, each tick showing every running
  plan at its time and drawing it; `runAll(stepMs)`), what a headless twin and an export run on.

### Hover card

`hover-card.ts` (the data and `placeCard`), `mount-hover-card.ts` (the default adapter; its DOM, `hover-card-dom.ts`, a
lazy chunk): what the pointer rests on is shown by the host (the author: "so apps can easily provide their own styles").
The port is the `hoverCard` behavior's param (`port`, a `HoverCardPortFactory` given the canvas's element, none
headless; the author decided, 2026-11-19), not `spec.ports`: the core's ports are the core's.

- **Supplied, never imported**: the behavior draws nothing itself; the default spec gives `hoverCardOverlay()` as the
  param's value, as it gives `frameAnimation()` as the animation port. A host passes its own adapter there and bundles
  no default card; no `port`: the card's state moves (`shown`) and nothing is drawn. A viewer that leaves the behavior
  out bundles neither.
- **Made once a viewer**: the factory is called at the mount (with the canvas's element), or headless at the first card
  (with none); a mount after a headless card gives that port up first (disposed when the viewer owns it). The mount's
  removal hides the card and gives the port up.
- **Ownership** (`HoverCardPort.disposeWithViewer`, as the history's and the animation's): false, the host owns it (one
  adapter shared by several viewers) and the viewer never disposes it; else the viewer does when it lets it go.

- **The data** (`HoverCard`): a `title`, `rows` of `{ label, value }` (`item` on a row naming an item at the place: a
  feature under it, a group's member) and `text`, the announcer's sentence for the place (`describe.ts`, Announcements):
  one description for the live region and the card. The title is said once: no row repeats it (a row's card is titled by
  its label). A card of more than `hover.cardItems` (8) item rows goes to the port cut (`cutItems`): the first ones,
  then a row `+k more`, the rest in `more`; the behavior's `shown` keeps the whole card and the live region says every
  item. Why: a ring's position under 20 features filled the page; a host that wants the list whole draws its own card
  from `more` (the port).
- **Items under a place**: one item seen through two layers of one data node is one row; two distinct items sharing a
  label and an extent stay two (by identity: the data, the item's key, its system). Over blocks the items are read from
  the pointer's block's own strip; a place naming no block (an extension's hit) takes the block of its system whose
  range holds the position, never the system's first. Why: a stem on chr14 listed chr1's band, twice.
- **Providers** (`card-provider.ts`, `card-providers.ts`): the card is composed by the application, as Mol\*'s plugin
  composes its labels: registry entries `{ kind: 'card-provider', name, order?, describe(at, out) }` in the viewer spec,
  beside `header-action`, run by `order`, then name (the header entries' rule; no order: after the ordered ones). `at`
  is the place (the hit, its section and layer in the last frame, the floored positions, the view resolved, the store,
  the `hover.cardItems` cap) and the viewer's lookups (`CardReads`); `out` is the parts so far (`CardParts`: `title`,
  set when empty; `rows`; `words`, the sentence's phrases, never one a row; `whole`, set by a provider that says all
  there is; `moreCount`, matches past the cap not made into rows). The viewer's own sections are `BuiltInCardProviders`
  (`seq:layer` 1: a layer type's own words, core's `LayerType.describe` for a hit of its layer, the first line the title
  (`seq:item` keeps a title set), the rest rows, and at the keyboard cursor's cell what each layer of its section
  `announce`s, never `whole`; `seq:region` 10, `seq:pair` 20, `seq:group` 30, `seq:item` 40, `seq:columns-hidden` 50,
  `seq:row` 60, `seq:grid` 70, `seq:residue` 80, `seq:place` 90, `seq:tooltips` 95, `seq:block` 110), listed by the
  default spec; their rows and words are the card's and the live region's as they were (the hover sweep's digests hold
  them). A host adds an entry, leaves one out of the registry it spreads, or lists its own under a built-in's name (a
  later entry under a name replaces the earlier). A registry listing none keeps the built-ins. Providers change rows,
  never the hit or the emphasis: the hover contract's floor is `seq:item` and `seq:place`, and a composition without
  either is said (`seq.viewer.card.floor`, a warning). A provider that throws has what it added dropped (rows, words,
  title), the rest shown, said once a provider (`seq.viewer.card.provider`). A run of small blocks is said by
  `seq:block` alone. Why entries, not internal sections: the application composing the card is the outside user; one
  registry rule orders header entries and providers.
- **Tooltips** (`card-tooltips.ts`, `seq:tooltips`, order 95): the spec's tooltips over the core's `tooltipsAt` (core
  "Render", Tooltips), its body loaded with the tooltips (core "Resolve", Tooltip tables, Loaded when used; the entry
  stays in the registry). It answers only on drawn marks (an element under the pointer, a layer that marks every
  position it shows: letters, values, grid, rows, matrix, logo; a density bin), never on an empty band or a gap (a gap
  letter, a missing value or cell, EC-254); it ignores `whole` (a note shows over an item, a region cell or a pair said
  whole, EC-260). The place it reads: the pointer's position and a cell's y, a pair's two ends, a density bin's stretch
  (the positions its pixel column spans, EC-259), an item given by the caller its extent (an export's); an item by key
  (by data). A table failed under the mark gives no rows and `seq.viewer.card.tooltip` on the tooltip, once (EC-174). A
  warm show allocates within a few hundred bytes of the card without (its rows, texts and keys kept, its buffers reused:
  `tooltips.quick.ts`). Its rows come after the place's, share the `hover.cardItems` cap with the place's items (a
  single row on the mark always shows), the matches past it counted in `HoverCard.moreCount` (`cutItems`'s `+k more`
  says `more.length + moreCount`). A row carries its Markdown tree (`HoverCardRow.rich`) for an adapter that draws it;
  `value` (the label, a row with no label) is its plain text. The live region says the rows shown and the count
  (`…; and 47 more`), never a million texts. Addresses resolve through the address model, once resolved.
- **Export titles** (`cardTitles`): the viewer's `renderSvg` passes its composed card (title and rows, a line each, at
  the item's middle) for an export with `card` titles, composed over the export's own section, layer and item
  (`Describer.composeAt`, `CardAt.item`): nothing looked up in the viewer's frame, linear in the items.
- **By region** (`describe-region.ts`): a pairs bin, a region grid's cell and a matrix cell are said in the core's words
  (`pairsBinHover`, `gridCellHover`, `matrixCellHover`: core "Render", Hover texts by region), their rows the card's (a
  matrix cell's `Sample` row reads `S11 · 0/1 (heterozygous)`); first of the sections, the whole description. Why the
  core's: an export's accessible layer and a host's own card say a bin as the viewer does.
- **A liftover's places** (the store's `regions.places`, the core's): an item with at least two images through a map
  read by region (a duplicated stretch, EC-20) has a row `Places` listing them
  (`2 places: chr1 62,001–68,000, chr2 62,001–68,000`, at most four named), and its words say `in 2 places`, the same
  hovered on the item or on any image (symmetric: an image's other images lit too). A place is a colinear chain of the
  item's runs (core "Render", A liftover: an insertion splits none). One place says nothing: it is the projected hover
  itself. A lifted item's `Strand` is its row's as carried (turned by an inverted run, `describe-lift.ts`).
- **A place's letter** (`CardReads.letterAt`) is its own system's: on a section of blocks the layer of the block it is
  on, a merged copy's the block that stands for it, else none. A molecule, its atoms and a sequence of `X` alone (a
  ligand written as one) have none. Why: a section's first letters layer is its first block's, so every chain was told
  that one's letters.
- **A residue over its codon**: a hit on a letters layer whose data is on another system than its section's through a
  codon step (a protein's letters over its gene; an alignment row, an offset or a pairwise map keeps the place's card)
  is titled by the residue (`p 12`), with its `Index`, its letter and the codon's positions on the section's system, a
  codon split by an intron naming each part (`Codon: g 6–7, 13`). Why: the place's own rows named the nucleotide under
  the pointer and the first letters layer's letter, not what the pointer is on.
- **The place** (`HoverCardPlace`): the `anchor` (the hovered cell or item, the cursor's cell: never covered), the
  `pointer`, the `view` (the canvas) and the side and position `placeCard` gives a card of `CardEstimate`'s size; an
  adapter places its own card by its measured size with `placeCard(anchor, pointer, view, size)`: beside the pointer,
  above the anchor, else below it, else to its right or left, inside the view. Why boxes: the host's card has its own
  size; the viewer knows what it must not cover.
- **The port** (`HoverCardPort`): `show(card, place, options)` (one card: a show replaces the last), `hide()`,
  `lens?(lens)` (A lens, below), `dispose()`, `disposeWithViewer`. `options` (`HoverCardShowOptions`): `lines`
  (`hover.tooltipLines`, 3) and, for a card with a link (`cardHasLink`), `link(href)` (run through the viewer's
  `runLink`, the card hidden), `enter()` and `leave()` (the enterable card, Behaviors, hoverCard).
- **The default adapter** (`hoverCardOverlay()`): `@molstar/ui`'s primitives in the canvas's element (`msui-surface`,
  its tokens and squircle, a header, a form of rows; the rows' elements kept across shows), `aria-hidden` (the live
  region says the same), never in the draw lists or an export. **It floats as the library's parts do** (`@molstar/ui`'s
  `float`, ui popover §2: the top layer, moved with the page, not drawn while its anchor is scrolled out of sight), tied
  to a seat, an unseen element in the canvas at the anchor's box (laid out only meanwhile, so it never lengthens the
  page); where, `placeCard` says: inside what shows of the canvas, or the window where the canvas has no room clear of
  the anchor. Over an open menu it is not drawn: what is shown later lies above in the top layer, and a menu stays on
  top. The DOM is a lazy chunk, asked for as the pointer comes onto the canvas (a card waits for its rest, longer than
  the load), at the latest by the first card, which shows once it lands (`loaded`, which `settle` waits for). Why: the
  floating rule is 32 kB of the first load for what no page shows at once. Why it floats: in a canvas small both ways
  the card covered the item it was about, and a panel's edge cut it. Compact: the title a text line, each row a text
  line (not a control row's height), the value next to its label (the label column as wide as its longest label, no
  control inset). Why: a card is read at a glance, beside the pointer. **Its width capped** (`CardMaxPx`, 320, or
  `maxWidth`), bounding the value column (`max-content minmax(0, 1fr)`): a long value wraps there, at `,` `;` `|` `:`
  first (a zero-width break after each, `breakable`) and anywhere in a token with none, to `lines` lines, then an
  ellipsis (a line clamp); the title to two. Why: a VCF's `CLNDISDB` ran past the card's edge. A row's Markdown (`rich`)
  is drawn as elements (strong, emphasis, code, a link an anchor whose click runs `link`), never HTML, in the value's
  place. A row with no value (a tooltip's text without a `label`) spans the row and wraps as a value does (the label
  column is as wide as its longest label: a long text there would never wrap). A card with a link (in the rows drawn,
  past `cutItems`) takes the pointer (`pointer-events: auto`, its `pointerenter` and `pointerleave` the options' `enter`
  and `leave`); one without never does, so it never steals a hover from the data.

#### A lens

`lens-places.ts` (`@molstar/seq-viewer/lens-places`; its DOM, `lens-dom.tsx`, a lazy chunk): two ready places for the
lenses of [models.md](models.md), which an application passes to `createLenses`; it may write its own (`LensPlace`).

- **One surface with the card** (`lensPopover()`): a lens is given to the card's port (`HoverCardPort.lens`: an element
  and a `place` function), which draws it in the card's surface, the card's rows beside it as they come and go. It takes
  no pointer. The data's side of the surface is the lens's, so its rows move nothing. A viewer without the behavior gets
  a surface of the lens's own, in the UI's root as a pin is (the UI's colors, whatever the view is drawn on); a host's
  port with no `lens` draws none, said once (`seq.viewer.lens.port`).
- **Where** (`lens-place.ts`, DOM-free): centred on the cell, below the section, else above it, clear of the pins; where
  the window has no such room, clear of the track pointed at. It keeps its side while the other is little better. The
  rows are cut to the room left, the lens never.
- **In the page** (`lensIn(element)`): there from the first picture, as wide as the element. No surface, background or
  edge of its own: those are the page's.
- **Its line** says its range as the ruler numbers it and what it is of; an application that numbers residues another
  way says both itself (`LensOptions.where`, given the window; undefined: Seq\*'s own).
- **A pin** is a popover of its own that takes the pointer: dragged by its line, kept in the window and off the section
  where there is room, raised at a press, closed by its button or Esc in it. `pinsIn` puts the pins in an element
  instead. While a lens at the pointer shows that could not stand beside it (the window narrower than two), it is its
  line alone (`data-folded`; clipped, its data kept). Its canvas is the one it had. A finger's lens gets its Pin button
  when the finger lifts (`Lenses.left`).
- **The marks** (`lens.mark`): what each lens shows, on the first viewer, as two edges (two pairs over an origin); a pin
  has its number there, at the nearest place that covers no number of the ruler and no block's name, which lights its
  lens and is lit by it. Only on a layout with a line of positions.

#### A track's value

`track-reading.ts` (DOM-free). The view reads (`TrackReading`: the system and the position, the number, the letter, the
value, the item with its extent and the value it is drawn by), the application says (`TrackCell`, by the track's name in
the spec): a text, a muted note, a meter. With none composed the reading is said as it is. A cell is data, so a lens's
column and the card's row of the track say the same. A position is matched by an item's runs, never by where it is
drawn: over an origin those differ. An item on the position's own system is asked of its layer (`LayerType.itemAt`), so
a move describes no other item.

### Header menu and Header parts

The `headers` behavior's params, as the hover card's port is its behavior's.

- **The menu** (`menu`, a `HeaderMenuPortFactory` given the canvas's element, none headless; made at the first menu
  headless, given up at the mount): `show(menu, place, behavior)` (`HeaderMenu`: its target, its `title` and groups of
  `HeaderMenuItem`s: name, kind, label, icon, chip text, key, enabled or `why`, checked, slot, command and args, a
  submenu), `hide()`. A choice runs `behavior.runItem(item)` (`viewer.execute`), a hovered scheme `behavior.preview`, a
  menu closed without a choice `behavior.closeMenu()` (a preview ends in nothing); `loaded()`, its DOM's chunk while
  pending (`settle` waits for it). `headerMenu(viewer, target)` is the data, DOM-free. The default adapter,
  `headerMenuOverlay()` (`mount-header-menu.ts`; its DOM, `header-menu-dom.ts`, a lazy chunk loaded at the first open),
  is `@molstar/ui`'s context menu at the place, titled with the menu's `title`: what it is about, as its header reads
  (the element's by its entries' `title`; else the track's or folded group's name, a nameless one's as the list of
  hidden tracks says it; else the block's it was opened on; else the section's). Why: a menu opened over a mark covers
  the row it acts on. An item with a submenu opens a **flyout beside its row** (right of it, left of the menu where
  there is no room, inside the window), the parent staying open and its row `aria-expanded`: never in the parent's
  place. A click, →, Enter, Space or the pointer resting on the row (`submenuRestMs`, Configuration) opens it; the same
  rest on another row closes it, arriving in the flyout cancels that (a diagonal move keeps it: the tolerance is that
  time window, not a geometric triangle; leaving the menu stops any rest); Tab in a flyout closes the whole menu; the
  row `aria-controls` its flyout, the flyout is `aria-labelledby` its row and scrolls inside the window; ← or Esc in it
  closes it alone, the focus on its row (a preview ends: `behavior.cancelPreview`), Esc again the menu; a choice closes
  all, a press outside closes all. The flyouts are `@molstar/ui`'s `MenuItem.items` (`openMenu`), each a dismiss layer
  of its own; its keyboard is the menu's, and closed the focus goes back to the canvas. Opened from a drawn part (a "⋯",
  a slot, a chip: `place.part`), it is by an element kept in that part's box while it is open (`geometry`), so the part
  is the menu's button as any (ui context-menu §3): a press on it closes it and opens none, it moves with its header,
  and a scroll elsewhere in the page leaves it. Why: at a point, a second press opened it again. The view resolving
  again (a source's answer, an edit, a scheme previewed in the menu, an undo) keeps the menu while its header is shown,
  and closes it when its section or track is gone or hidden. Why: a load landing just after the menu opened, or its own
  preview, closed it at once (the menu opened nothing, a submenu closed at its first hovered row).
- **The parts** (`parts`: `canvas`, the default, or a `HeaderPartsPortFactory` given the canvas's element and the
  behavior): the layout lays out every header as the canvas's (the same boxes); once the port's `loaded()` resolves (the
  DOM in place) the lines are `hosted` and the canvas draws nothing in their slot, "⋯" and chip boxes (until then it
  draws them; an export draws the states). Why: the parts are the DOM's alone, never a button over a drawn chip. The
  port is given `headerParts(viewer)` (`HeaderPartsState`: each shown header's geometry, whether its actions show, and
  the items `headerMenu` gives it) on change, and `focus(target)` when the keyboard cursor comes onto a header. A press
  runs `behavior.run(name, target)`, the slot click's path. `headerPartsDom()` (`mount-header-menu.ts`;
  `header-parts-dom.ts` a lazy chunk loaded at the first update: `@molstar/ui` buttons and icons): a part at each slot
  box of a header whose actions show and a chip at each state's box (its words, or a mark's squircle); one tab stop a
  header (the library's `rovingFocus`: ← →, Home and End between its parts; Enter or Space runs; Esc back to the canvas,
  after a layer open over it has had it); drawn anew, the part with the focus keeps it, and one that is gone gives it to
  the canvas, never to the page; Tab never captured (EC-155); its events stopped at its root (the canvas sees no press
  there).
- **Ownership** as the hover card's (`disposeWithViewer`).

### History

`ports/history.ts`: Seq* owns no undo stack; the host does. `SeqViewerSpec.history` is a factory given the participant
(`SpecModel`), called once per viewer; none: edits apply at once and nothing undoes them.

- **The participant** (the host drives Seq*): `checkpoint()` a `SpecCommit`, `restore(c)`, `changed`.
- **The history** (Seq* asks the host): `run(step, work, { changed, failed, within })` an edit as one step, or part of
  the host's run `within` (`EditStep`: its label, its kind, always `patch`, its origin), `beginTurn(label, origin)` an
  agent's turn, `isActive(context)`, `outside(reason)` a change outside a run (whether it invalidates the earlier steps
  is the host's rule), `root(revision)` a root the host's stack holds, and its ownership (`disposeWithViewer`,
  `dispose`).
- **Only spec patches enter it**: session, navigation and configuration never do (Commands).
- **Adapters** (`ui-history.ts`, the entry `@molstar/seq-viewer/ui-history`, on `@molstar/ui/history/history-model`), in
  the composition roots only; the ports and the models never import it. `uiHistory(options)`: a stack of the spec alone
  (`UiHistory.stack`), a mounted viewer's; it invalidates on an outside change. `hostHistory(stack, participants, key)`:
  a host's stack over `HistoryParticipants`, one `HistoryPort` of several participants by key (Seq*'s spec beside a
  structure's state), the spec joining while the viewer lives, under a key of its own a viewer unless `key` is given.
  Both resolve `root(revision)` from the commits their stack checkpointed.

## Canvas2D backend

`canvas/`: `CanvasBackend` draws the core's draw lists on four stacked canvases at a device pixel ratio, the order of
the passes.

- The canvases stack as the passes do, bottom to top: the base (background, data), the overlay (window, highlight,
  selection, hover, cursor, which takes no events), the labels and the tip (the hovered cell read whole over the labels,
  redrawn with the hover; a backend given no tip canvas draws the pass last on the overlay), so the picture is the SVG's
  (a test compares the two orders). A hover redraws the overlay only: it is cleared and its passes drawn; an overlay
  with nothing to clear and nothing to draw is not touched. A rebuilt layout draws the base and the labels (a canvas
  cleared first) and then the overlay.
- The scale a canvas is drawn at is its backing size over its CSS size (the backing size is rounded), not the ratio
  asked for.
- A placed glyph run draws each letter at its place, turned and scaled about it, through the context's transform (the
  base transform composed with the letter's, then set back).
- A rect with a radius is the core's `squirclePath` replayed; a path is replayed from its commands; a clip is `save` +
  `clip` (a squircle clip, a track's well, the core's `squirclePath` traced first), a pass left open is closed; a text
  past its max width fades through a gradient clip (never ellipsized); an image goes through one pixel buffer a size,
  copied at each draw.
- **Reused**: colors are strings kept per value, fonts per shorthand (`FontCache`, a role written as the token table's
  stack, written again when the tokens' stacks change), glyphs per code; nothing is allocated per frame once warm (a
  faded text makes a gradient; a dashed path an array).
- **Tokens** (`canvas/theme-tokens.ts`, `themeTables(root)`): a mounted viewer reads the token table from the computed
  style of its container, by `@molstar/ui`'s reader (`styles/drawing`, ui styles §1.1): `--msui-*` (its theme: the
  chrome tokens and `--msui-font-sans|mono`) and `--seq-*` (data colors a host sets) as `createTokens` takes them;
  `--msui-radius-lg` its corners' radius (two thirds of it where the UI draws CSS squircles, whose radii are half more).
  Every token the CSS does not define is the built-in table's, light or dark as the root shows (`themeKindOf`), and so
  is the table's `theme`: what `light-dark()` and the color schemes pick by, in a dark theme by any name. The window
  (the navigators, a rail in use) is the accent and the wash the page, unless the host sets the `--seq-*`. Why: blue
  windows beside a yellow accent read as another state. A theme the tables are not drawn for (blue, high contrast, a
  host's) also gives the wells (`seq-track`) its surface, the ruler and the grips its muted text. Why: a dark well tuned
  for one page is wrong on another. Why not in light and dark: there a well is a step fainter than a surface, a ruler
  than muted text. Why not the config's theme: a host's theme switch is CSS, and the viewer must follow it without being
  told. That is `theme.source: root` (the default); `config` reads the core's `theme` item instead, and so does a
  headless viewer always (it has no root). Why the choice: a host that sets the theme in its spec wants no CSS to
  override it.
- **A theme switch**: `watchTokens` (ui styles §1.1) reads the table again, with every other canvas of the page, when
  the theme or a host's own colors around the container change, the system's do, or the UI's styles or the page's own
  place for it come after the canvas; never per frame. `viewer.setTokens` keeps the current one when its version is
  equal (no redraw, no new layout key), else the renderer's tokens change, the base canvas is redrawn and
  `tokensVersion` moves (the SVG beside the canvas redraws on it). `retire()` ends the watch. `viewer.renderSvg` draws
  with the same table, so the SVG shows the theme the canvas shows; under forced colors with the root's own
  (`setTokens`' second), never the reader's system colors.
- `Context2D` and `CanvasLike` are what the backend calls of a 2D context and a canvas: the tests record the calls with
  a fake context.
- `canvasTextMetrics(ctx)`: the text metrics port over a context's `measureText`, the font set only when it changes; its
  `capHeight` the `actualBoundingBoxAscent` of `H` (a letter's size follows from it).
