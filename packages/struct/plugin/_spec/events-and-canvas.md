# Struct\* plugin: events and canvas

Part of the specification indexed in [README.md](README.md).

## Events

`plugin.events` (`src/events/`): what happened, beside the models' states (what is). A stream per kind of
`StructEventTable` (`command`, `history`, `hover`, `click`, `drag`, `key`, `issue`, `log`, `frame`, `canvas`, and what
the areas add with `declare module`, `loaded` among them), and `ext[id][name]` for an extension's (`ext.<id>.<name>`).
Each is `@molstar/core/reactive`'s `Observable`: `subscribe` and `pipe`, never `next`. `plugin.on(kind, fn, filter?)` is
a `filter` and a listener in one call (`surface`, `button`, `modifiers`; a field the event lacks never passes),
returning the unlisten. Why: a host observes the same occurrences the behaviors hear, typed, and changes nothing by
listening.

- **A pointer event's `place()`** is what it is of, as plain data (plugin › Targets › Places); undefined of nothing or
  of what is no structure. Computed when asked.
- **A click's `onNothing`** tells empty space from a volume, a shape or a label's link, which have no `target` either.
- **Opened with the first subscriber**, closed with the last: with none the registry hears nobody and no event object is
  made (`wants`). Delivery is the registry's (plugin › Behaviors › Events): synchronous, the behaviors first.
- **A subscriber that throws** is the plugin's log (`struct.behavior.listener-threw`), never the process-wide handler;
  the others still hear.
- **`dispose`** completes every stream; a subscribe after it completes at once.
- **Sources**: `log` and `issue` from the log (each entry written, each issue reported); `canvas` from the views
  (attached, detached) and from the engine's own subjects through the bridge (`resized`: `Canvas3D.resized`;
  `context-lost`, `context-restored`: the canvas context's); `frame` after the canvas drew, only while observed; the
  pointer kinds from the pointer input. `session` and `snapshot` are not emitted yet (their areas' followups).

### Bindings

`core.behavior.pointer-bindings` (the core's, on): every gesture on every surface reaches it before its event; its
params are one table, `<surface>.<gesture>[+<modifiers>][@<mode>]` → a command id, `null` for nothing. Gestures:
`click`, `dblclick`, `click-empty` and `dblclick-empty` (on nothing: never the command of a click on something, run
without its target), `click-link` (a click on a visual that links: its props' `snapshotKey` or `markdownCommands`, a
MolViewSpec label: tried first, so focus does not also take it; a plain `click` when nothing takes it: the Select mode,
a modifier, its behavior off), `drag`; modifiers `+alt`, `+mod` (Cmd or Ctrl), `+shift`, written in that order (a key is
made canonical: `ctrl`, `cmd`, `meta` read as `mod`); the mode is the selection's (`models.selection.mode`,
`config.interaction.clickMode` at start; `interact` without a selection). A gesture's binding is the first of: the
surface's with the mode, the surface's, `*`'s with the mode, `*`'s. The command runs with the gesture's target
(`{ target }`; `highlight.mark` with the surface as `owner`; a click on nothing with none); a pick of a volume, a shape
or a list with its node's part (`{ part }`, Selection › A selection of any kind), and only a selection op runs on it
(another binding runs nothing: a part is no click on nothing). The default is the interaction matrix:

| Key                             | Command            |
| ------------------------------- | ------------------ |
| `canvas.click@interact`         | `focus.toggle`     |
| `canvas.click@select`           | `selection.toggle` |
| `canvas.click-empty@interact`   | `focus.leave`      |
| `canvas.click-empty@select`     | `selection.clear`  |
| `canvas.click-empty+mod@select` | `camera.reset`     |
| `canvas.dblclick`               | `focus.set`        |
| `canvas.dblclick-empty`         | `camera.reset`     |
| `*.click+mod`                   | `selection.toggle` |
| `*.click+shift`                 | `selection.extend` |
| `sequence.click`                | `selection.toggle` |
| `sequence.click-empty`          | `focus.escape`     |
| `sequence.dblclick`             | `focus.set`        |
| `scene.dblclick`                | `focus.set`        |
| `pae.click`                     | `selection.set`    |
| `pae.drag`                      | `highlight.mark`   |

- **Select mode's click is v5's** (its select behavior's toggle): a click adds what it picks, a click on what is all
  selected removes it, Shift toggles the range from the last pick; a double click's two clicks toggle in and out, so it
  focuses and leaves the selection as it was, and its second toggle is quiet (no "Selection cleared": the focus is what
  it did). Why: picking several parts one by one is what Select mode is for (the author, 2026-11-27); a replace made
  each click undo the one before. Selection stays view state: no undo step a click.
- **The band's click is the canvas's** (`sequence.click`, in both modes: a click there is always a selection's; at the
  selection's level; its double click `sequence.dblclick`, counted as the canvas's): it adds, a click on what is all
  selected removes it in one click, Shift extends, Cmd/Ctrl toggles, through this table and the selection's ops, never a
  path of the band's own (Sequence › Link: Seq\*'s clicks are the plugin's to decide). Why: the author, 2026-12-01: the
  sequence selection "additive by default", as on the structure, and one click to deselect.
- **A click on nothing is made in passing** (`passing`, Commands › Runner, Who is told): where it changes nothing it
  says nothing. **A held key's repeat is no press**, on the canvas (the engine's `KeyInput.repeat`) as in the page's
  keydowns.
- **A click on nothing** ends the focus in Interact (`focus.leave`; plugin › Focus › Its end), and with nothing focused
  it resets the camera (v5's): the binding then runs `camera.reset` by its own name, so a double click resets once.
  Select clears the selection (Cmd/Ctrl resets the camera there), a double click resets the camera in both modes; in the
  band it is `focus.escape`, the focus, else the selection. Why: a click on empty canvas never runs a command that needs
  a target (it said "'selection' selects nothing").
- **A click on what is focused** ends the focus (`focus.toggle`, v5's), and a double click focuses once: its second
  click runs no toggle (`OnceADouble`), and its own binding is in passing, so "Already focused" is not said.
- **Without the feature** a binding falls back (`boundCommand`: `focus.leave` to `camera.reset`, `focus.escape` to
  `selection.clear`), in the table, in `clickRuns` and in Help alike.
- **A tool on takes the canvas** (plugin › Tools › Tool mode): the table yields every canvas gesture to it, the other
  surfaces keep theirs.
- **A binding to a command the composition lacks runs nothing** (kept as `null`: a less specific key never takes the
  gesture). A default one is skipped silently (the minimal spec's); a host's or a person's is said in one info issue,
  again when the set changes (`struct.binding.missing-command`, EC-390).
- **A host changes what a gesture does** by `plugin.behaviors.update('core.behavior.pointer-bindings', { table })`
  (merged by entry), a patch in `overrides`, switching it off, or a behavior of its own under the id; then listens to
  `click`. Events are observe-only.
- **The engine's own click behaviors** (select, focus and highlight on click) are not composed: a click acts once,
  through the bindings.

### Pointer

The pointer input (`src/events/input.ts`): the canvas's hover, click, drag and key through the bridge (`followInput`,
the engine's interaction behaviors, their replayed values skipped), and a surface's gestures forwarded by the viewer
(`input.gesture`, `input.keyInput`). Payloads carry the plugin's `Target` (JSON-safe, what commands take); `loci()`
makes the engine's atoms on request; a pointer event's `label` is made when read, and empty without the hover feature,
which makes the labels (the minimal spec).

- **A right click is the canvas menu's** (the viewer's): it runs no binding and goes out as no click. Why: a right click
  on nothing reset the camera and then opened the menu.
- **A host takes the canvas's clicks** (`StructExtensionContext.canvasClicks.take(take)`, `input.takeCanvasClicks`):
  while `take()` says so, a canvas click runs no binding and goes out as no event. Why: an overlay a press outside
  closes (the viewer's command menu) closes on that click without it also focusing or resetting the camera; a drag is no
  click, so the camera still turns.

- **A click**: the bindings first (the command started), then `click` with `command` (the first a behavior started) and
  `count`. A surface that forwards where a press went `down` is judged by the engine's rule (`isClickMove`, core's
  `util/input/click-slop`) with `config.interaction.clickSlopPx` (4 px; 10 on touch): a mouse or pen moved under it, a
  touch at most it, a touch measured by its `path` when given (else the straight line). The canvas never forwards
  `down`: its clicks are the engine's input observer's, the same rule, whose slop the bridge sets from `clickSlopPx` on
  attach (`followCanvas`; XR keeps the engine's 20). Why: one value and one rule for what a click is, wherever the press
  was.
- **A double click**: a second click on the same target (by pick at the select level, else by value) within
  `config.events.doubleClickMs` (500, the systems' own), or a surface's `count: 2`; never on the canvas while a tool is
  on (each click its pick). `config.events.doubleClick`: `immediate` (each click runs at once, then the double's
  binding; the event's `command` the first of them) or `wait` (a click waits on the clock port's frames and runs only if
  no second follows; the second runs the double's only). A waiting click is a settle source: `settle()` waits for it,
  stepping a manual clock. A surface's own second (`count: 2`) starts no third. On nothing the second click runs only
  the double's binding, and not the command its first click ran (`GestureInput.ran`): Interact one reset; Select one
  clear, then one reset. Why: a reset or a clear run twice is a stutter.
- **On the canvas the second click is the first's by its place**: within that time and the click's slop of the first (24
  px on touch), it has the first's target, whatever is under it by then; timed by when each press ended
  (`ClickInput.time`), not when it was heard. A click elsewhere, or later, is one of its own. Why: the first click's
  focus moves the camera, so a double click on a residue hit nothing and ended the focus it began.
- **A drag** the canvas did not claim: the bindings' `drag`, then `drag` (`phase`).
- **A key** (`mod+z` form, its scope): the nearest key behavior takes it (plugin › Behaviors); else `key`.
- **Hover** goes to the one registered hover sink: the hover feature's, when composed (plugin › Interaction).

## Canvas

### Look and device

- **Every Canvas3D prop is the look or the device** (`CanvasPropSides`, `features/canvas/look.ts`; a group holding both
  by its items): the look changes the picture another person sees, the device what this machine does. The table test
  lists every engine prop: a new one fails until classified. Why: a session opened elsewhere looks the same (the look
  travels) and runs as well as that machine allows (the device stays).
- **The look** (`plugin.models.canvas.look(view)`, `StructView.canvas`) is by section, each item the engine's param of
  the same meaning: background (color, transparent, style), lighting (lights, ambient, environment, exposure, colour
  space), occlusion, shadow, outline, depth of field, bloom, glow light, tone mapping (each `{ on, params }`, the params
  kept while off), the effects' order (`effectOrder`, the canvas's `postprocessing.priority` by effect id: lower runs
  earlier where the effects' groups and constraints leave it open; a patch replaces it whole and the canvas draws it
  whole, an effect it does not name at its own order; `canvas.set` refuses anything but a map of numbers, and with a
  canvas attached an id it does not list, `struct.canvas.unknown-item`; a look saved before it is read over the
  defaults' empty map, today's order), fog, illumination (its look; its iteration budget is the device's), marking (the
  3D marks' colors and strengths, dimming, edges), camera (projection, field of view in degrees; stereo is the device's:
  the viewer's hardware), clipping (radius, near, far, minimum near, the scene's radius factor, the clip ghost; `near`
  off keeps the near plane at the scene's radius, the engine's `cameraClipping.near`, as `far` does the far plane).
- **The model follows the engine's own writes** of the view's props (`settingsUpdated`, the bridge's `settings` canvas
  event: a snapshot step's canvas, the MolViewSpec runtime's reset): their look items become the model's look (a
  background equal to the shown one is the model's own draw; another is the engine's, taken, and the shown one drawn
  over it again), so the model stays the one owner of what is drawn again, saved and undone. Why: a write the model
  missed is undone by its next draw (a MolViewSpec's white background drawn black). Two items read from the canvas are
  not taken: an effect this device cannot draw (`drawn.unsupported`: the engine turns it off, whatever the write asked)
  keeps the look's value, `drawn` read in the same step (the engine tells a new backend and its settings at once; the
  view code loaded, it is read synchronously), and the effects' order stays the look's (a person's or a session's, drawn
  again over the write's: a reset writes each effect's own order, a change no one made). An effect the canvas does not
  list needs nothing: the canvas keeps its value aside and reads it back as given (`EffectList.apply`).
- **What the canvas draws** (`models.canvas.drawn`, `CanvasDrawn`; none while no view is attached): the effects the main
  view's canvas lists and the optional passes its context composes (the canvas's own, `Canvas3D.effects` and the
  context's pass registry: the engine's lists stay empty for a canvas attached to it), why the device cannot draw a
  feature (`getUnsupportedReasons`, by effect id or pass kind), the order param of the output chain's effects it lists
  (the engine's, `getPostprocessingParams(...).priority`) and the display range in effect for the one the device asks
  (`describeDisplayRange`). Made in the lazy view code (`drawnOf`, `view-props.ts`) at attach, again as the canvas's
  list, its passes, its context (the screen's range), every screen change (`(dynamic-range: high)`: the context tells
  one only while its range is automatic, a forced one says what this screen shows), the backend (a restore) or the
  device's settings change. Why: a view's settings show what the canvas draws, never reaching the engine; the
  composition says it (Parts), and a host may give its canvas its own.
- **`canvas.set { view, look }`** is a commit (one undo step; a slider's gesture one step, `coalesce`), a patch by
  section and item, colors as numbers or `#rrggbb`; an unknown section or item is refused (`struct.canvas.unknown-item`,
  the allowed names in `data`); "already so" changes nothing. The look is a checkpoint level (`canvas`): undo restores
  it. A second view starts with a copy of the first's.
- **The session keeps the look per view, never the device**: the `scene` level's `look` nodes (`params.props`: the look
  by section, with `background.own`, whether a person or a story's step set the background's color: optional, a look
  without it judged by its color; an engine props object's leaves it as it was). The model's look always says it, so a
  checkpoint takes the look itself and undoing another step writes nothing to the canvas. The canvas feature gives them
  (`provideLooks`, `session/looks.ts`, apart from the session's lazy code); an engine props object (a v5 session's) is
  read as its look items, the device's dropped. A snapshot step keeps the look as the engine's custom state
  (`struct:canvas-look`), never Canvas3D's props or its context; showing a step restores its look through the model. A
  step whose canvas is the engine's props (a MolViewSpec's) is saved with the look they show, whose its background is
  too, under the same key: the props hold the device's settings; a reader's own look and a document's spin are not in
  it. What a file says, a look or a transition frame's props, is checked before it is kept (`look-of-file.ts`): the
  items there are, each of its param's kind, a number at its nearest in range, a list no longer than what is drawn of it
  (16 lights), the rest as if not said. A frame keeps the look's side of `CanvasPropSides` alone and says so
  (`canvas3d.isPartial`: what it leaves out stays the canvas's, not the default), a document's spin in it dropped. So no
  session changes the device (`session/_test/device.test.ts` says another value of every item, wherever one can be
  said). Why: a stranger's file could ask for a trillion steps of light, write what is no color into the renderer, or
  leave a 1 × 1 viewport behind it. Without the canvas feature nothing of the canvas is saved or read.
- **Undo and the story's step shown**: showing a step is no undo step, so an undo or a redo of a change made while
  another step was shown gives back the look of then, but for its background, which stays the shown step's
  (`CheckpointLevel.restore`'s `isMove`). A step shown by the change itself (a load's first, a group's) is undone with
  it. Why: step 1 stayed shown on step 0's red.
- **The shown mark** (`models.canvas.shownMark`, the selection's reaction's, plugin › Selection › Marks): the selection
  color, edge and strength drawn over the look's, never saved, no undo step, never read back into the look. While one is
  shown, an engine-side write of the view's props keeps the look's `marking` as it was (the engine's own `marking`
  change is replaced, as the shown mark's draw cannot be told from it); with none shown it is adopted as any look item.
- **The shown background** (`canvas.set-shown-background { color | null }`, a view effect): drawn over the look's, never
  saved, no undo step; `null` draws the look's. `look.behavior.background-follows-ui` (off; a host's option) shows
  `light` (white) or `dark` (black) by `models.settings.uiTheme`, unless a person set the background or a document of
  the scene says one, any color, black too (`models.canvas.documentBackground`, read from the canvas's record, so an
  undo and a session have it; one the page shows already is the look's all the same; `models.canvas.backgroundSet` is
  either). A story's step says whether its background is its own (the snapshot's `canvas3d.ownBackground`, the
  runtime's): its color is the look's then and `background.own` as it says, so a step that names none shows the page's,
  after a person's too; a snapshot that does not say leaves it as it was. Set by a person: a `canvas.set` of a person's
  origin with a background color, any color: the origin as the runner reads it, `runOrigin`, so a run with none is a
  person's, as a look row's transaction is; undone, redone and saved with the look, `background.own`; a look saved
  without it says it by its color, the defaults' unset. The look's shows then; switched off, the look's shows again.
  Black picked over the theme's white is an undo step, though the look's color is the same. The color's edit
  (`models.canvas.edit(view, 'background.color')`) starts from the color shown and counts whose it is: the look's own
  color picked under the theme's is a change, cancelled the theme's shows again. Why: black, the look's default, could
  not be picked in a light theme. An image asks for the look's background, but the engine's image pass draws with the
  canvas's renderer: the picture is of the background shown. Why: what the person sees is what they export, and the
  look's would need the engine's pass to honour `renderer.backgroundColor`.
- **The shown look** (`canvas.set-shown-look { background?, effects? }`, a view effect; `models.canvas.shownLook`): a
  reader's own over the look: a plain background, an effect on or off with the look's params. Never saved, no undo step;
  it stays as a step, a session or an undo changes the look under it; an item left out stays, `null` takes it back.
  `drawnLook` is the look with it, what the canvas, its parts and an export draw. A snapshot's or a transition frame's
  canvas props are the document's: taken into the look, then drawn over again (`snapshotCanvas`); a document read
  meanwhile gets the props without the reader's (`lookProps`, `canvasProps` of the runtime's load), so nothing of a
  reader's enters a step. A reader's illumination waits while a step's animation plays (the story's clock), the engine
  animates or the scene spins (`illuminationWaits`): each frame starts the light anew, grainy; an export's frames have
  it. `refining` says how far it is. Why apart from the shown background: that is the page's, one at a time, and yields
  to a document's; this is a person's word, over both.
- **The helper's inks** (`helper-ink.ts`): the axes and the canvas's own scale line are drawn in inks read on the
  background shown: lighter axes on a dark one, a soft grey line at 3:1 at least with its label outlined in the
  background. Only the colors nobody set (the engine's defaults); drawn by the canvas and an image alike, and no props,
  setting, snapshot or session say so (as the raise). Why: the engine's half-transparent red, green and blue do not read
  on black, and a rule at the one place that draws holds for every host.
- **Background styles** (`models.canvas.backgroundStyles`, `addBackgroundStyles` from an extension's `init`, undone with
  it): named values of the look's `background.style` (v5's `PluginConfig.Background.Styles`: an image, a skybox), drawn
  by the canvas settings as the style's Presets; a pick is an ordinary `canvas.set`. An id offered twice is refused. Why
  a registry on the model: the look's params stay the engine's, the styles are data an extension adds; their files are
  read by the engine only when drawn.
- **The device** is the settings model's `device` area (the canvas feature's `settings`, `StructFeature.settingsArea`):
  `settings.set { area: 'device' }`, a preference, never undone, never in a session. Applied to each view as it attaches
  and on each change: pixel scale, resolution mode, pick scale, transparency and the display range (the canvas context),
  multi-sampling (v5's group: mode, level, flicker, occlusion reuse), sharpening (its params), hierarchical-Z culling
  (its group), illumination's budget and pace (renders per frame, target frame rate), the trackball's spin or rock
  (`animate`, `camera.spin`: the toolbar's Spin), the camera helper (axes, shorter and lower than the engine's: viewer ›
  Stage, The axes; scale bar), the controls' speeds, stereo; reduced motion makes camera moves cuts. The rest of v5's
  Viewport, each the engine's param with its default: postprocessing on and its antialiasing, the checkered transparent
  background, depth peeling's passes, the volumes' resolution, pick padding and alpha threshold, the interaction release
  time, the engine's own camera reset (duration, easing, trajectory: a reset Canvas3D asks for without a duration; the
  plugin's moves ease by `config.camera.transition`, Camera), manual reset, the trackball's other params, stereo's eyes
  (`stereoCamera`, while `stereo` is on), the interaction helper, the renderer's device items (`rendering`), the
  viewport, the XR pointer and XR's scene (`xrView`); and the stats display (`stats`, for development: frame times and
  memory drawn on the canvas; not in a session, set again it starts over). Every engine prop of the device side has a
  device setting that reaches it, every look prop is read into the look and written back
  (`features/canvas/_test/device.test.ts`, a sweep: a new engine prop fails until routed). The backend, power
  preference, XR, frame-rate cap and drawing while hidden are kept for the viewer to apply (it makes the canvas and runs
  the loop). The page over the canvas has its say in the camera helper: the axes are drawn further up from the canvas's
  bottom edge while the viewer says something lies there (`canvas.setHelperRaise`, `helperAtBottom`: the room they
  take), and the scale line is not drawn while the page shows one of its own (`canvas.showScaleOnPage`, its undo
  returned; over `camera.perPixel`). Only the helper is written (a scene's own spin goes on), and the canvas's props
  never say it (`helper-raise.ts`): what reads them (a snapshot, a session, an image) has the helper as it was asked
  for, and what writes them (a reset, a snapshot, an animation's frame) is drawn as the page has it. Why there: a
  snapshot is a copy of the props by whoever takes it, and one that held a raise or no scale would put it back with
  nothing over the canvas; and an image keeps its scale. Why not off by default: a host with no scale of its own has the
  canvas's. One default is the device's own: the checkered transparent background is on (the engine's is off), so a
  transparent look shows as checkers on the canvas (its element's style) while an image exported keeps the transparency,
  no checkers in it; the person may turn them off on this device. Why: the page paints the stage's color behind a
  transparent canvas, so without them transparency looked like the stage's color. Why not forced on while transparent:
  the setting would then do nothing.
- **The look as params** (`features/canvas/look-params.ts`, imported by a view only): each section of the look as the
  engine's params of the same meaning (`canvasLookParams`), a section's values from the look (`canvasLookValues`) and
  the `canvas.set` patch of edited values (`canvasLookPatch`); illumination's section is one param, the engine's group
  of its look items switched by its `enabled` (a form draws it as one switch row), the look's value and its patch as
  before. Why: the canvas settings card draws every item with the one form, so a new engine param is a row there, not a
  control.
- **The model writes the view**: the look over what the canvas has (so the device's props stay), on attach and on each
  change. What writes Canvas3D (`features/canvas/view-props.ts`) loads with the first view; `settle` waits for it
  (`lazy`). Why: a plugin with no view never loads it (the bundle budget).

### Parts

What the canvas can draw with beside the scene, each a **part** (`features/canvas/part.ts`): a post-processing effect
(occlusion, outline, shadow, bloom, glow light, depth of field, tone mapping, antialiasing, sharpening) or an optional
pass of the canvas's context (the transparencies `wboit` and `dpoit`, volumes, the clip ghost, splats that add light,
illumination, multi-sampling).

- **A composition names each part one of two ways, or not at all** (`Canvas.with({ parts })`): the part
  (`features/canvas/parts/<id>`: `ShadowPart`), its code in the start, or its lazy loader (`features/canvas/parts/lazy`:
  `LazyShadow`), a declaration whose code comes at the first use. Named neither way, the canvas has none: its settings
  are not shown, a look that asks for it is kept and not drawn. Nothing is lazy unless the composition says so. Why: the
  parts are 111 kB gzipped, and only the composition knows whether its first picture draws with one.
- **A module a part**: a part's shaders register as its module is read, so no bundler drops one that is imported.
  `parts/all` (`AllCanvasParts`) is every part; `parts/lazy` reaches the parts by `import()` alone. No other module of
  the plugin imports a part's code (tested), nor a viewer module the default composition's.
- **A loader says**: its id, kind and title; `needed(use)`, whether a look and the device's settings draw with it; its
  place in the output chain (`chain`), so the effects' order shows it before it loads. Its settings are the look's and
  the device's, which name no part's code (`canvas3d/effects/params`).
- **Loaded when needed** (`PartLoading`): what the committed look and the device's settings use, while a view is
  attached; then registered with the engine, whose canvas makes it and draws the values it kept. A loader needed by the
  default look loads as the view attaches: it helps the first response, not the total. `drawn` lists a lazy part with
  the parts from the start, `loading` and `failed` say which are on their way or missing; the setting says so under its
  row.
- **Waited for**: `settle()` (a source a part on its way), a session or a snapshot step before it shows, an image and
  its plan (multi-sampling with it; a draft without). Why: no picture without it is taken for the finished one.
- **A part that joins writes nothing**: the engine tells of it as of any change of its settings, and the look is not
  read back from the canvas then. Why: the canvas does not hold all a look does (what an effect that is off keeps), and
  says some of it by the camera (the clipping radius).
- **Not all save something**: the engine's output step has the tone mapping and its renderer the weighted transparency,
  so those two cost nothing in the start.
- **A failure** (`struct.canvas.part-failed`) is in the log and at the setting, which keeps what was asked for: a
  session saved meanwhile says what the person set. Turned off and on, or asked for by an image, it is fetched again; an
  image that needs it fails with the code.
- **The compositions**: the minimal has the antialiasing and the multi-sampling from the start, the default every part
  (`AllCanvasParts`), `FullStructPluginSpec(canvas, sequence)` (`spec-full`) every feature with the canvas and the
  sequence (plugin › Sequence, Parts) given. Why the minimal's two: jagged edges read as a fault, not as a plainer
  picture; they are 50 kB gzipped, SMAA's tables most of it.
- **The package says `sideEffects: false`**: the root exports the minimal spec, and a bundle that composes another drops
  that spec with its two parts. So no module of the plugin is imported for its effect alone (tested).
- **A host that lists its canvas's own** effects or passes (viewer › Ports › Canvas host) draws with those: the
  composition's parts are not joined to them.

### Backends

The graphics APIs a page's canvas may draw with (`features/canvas/backend.ts`), by the parts' rule.

- **A composition lists them in the order tried** (`Canvas.with({ backends })`), any or all: `features/canvas/backends/`
  `webgpu` (`WebGPU`) and `webgl` (`WebGL`: WebGL2, else WebGL1), their code in the start; `lazy` (`LazyWebGPU`,
  `LazyWebGL`, `AllLazyBackends`), fetched when a canvas is made with one; `all` (`AllBackends`). A lazy one says
  without its code whether the browser has it.
- **None listed is both, lazy.** Why, where a part named neither way is not there: a canvas draws with one in any case,
  and a page then fetches what it tries: one, or both where the browser has WebGPU and its device turns out not to do.
  The default spec has both in the start.
- **Automatic** (the device's `backend`): in the order listed, WebGPU beside another only where it has what WebGL2 has;
  alone, wherever it runs. **One asked for** comes first, whatever it lacks; WebGPU then falls back to the others, WebGL
  never to WebGPU (who asks for WebGL avoids it), and one the composition lacks is as automatic.
- **Asked for ahead** (`requestViewCode(backends, choice)`, `features/canvas/request.ts`): the code of the lazy one
  tried first, and of what writes the look to a view, for a viewer that is about to make a canvas. It waits for nothing
  and says no failure: who needs the code asks as before. Why: asked for as the canvas is made, it is a round trip after
  the page.
- **One that cannot be fetched** is one that cannot make a context: the next is tried.
- **They reach the canvas by its host** (`CanvasHostCreateOptions.backends`; the headless host has its own), and the
  setting by `drawn.backends`: it offers what is listed, and is not shown where that is one choice.
- **What a build still has**: a build that splits no code carries the lazy ones too; and the effects' and passes'
  shaders are in both languages whatever is listed, as their modules import both (graphics).

### Camera

- **`plugin.models.camera`**: `view(id)` (`StructView.camera`, `CameraState`: position, target, up, field of view in
  degrees, projection, near, far, radius) and `history(id)`, per view. Commands write the engine's camera through its
  camera manager and the model follows; during gestures and Canvas3D's own transitions the model mirrors the camera on
  each drawn frame (the engine has no hook to route a gesture through a model), compared in place with the engine
  camera's state and written only when it moved: a still frame (TAA, illumination) allocates nothing in the plugin (the
  bridge's events are made once). The guard: `npx vitest run -c packages/struct/plugin/vitest.perf.config.ts`.
- **A placed camera** (a step's, a saved view, a focus, a person's own move, a page's) is kept as the picture changes:
  every canvas attached gets `keepPlacedCamera` (`@molstar/graphics` canvas §1). Why: nobody asked for the scene's frame
  over it. Frame and Reset hand the camera back to the scene, whose next content out of view is framed again; so does a
  focus's way back to such a view.
- **`camera.perPixel(id)`**: how long a CSS pixel is at the camera's target (Å; the engine's `worldPerPixel`, the
  canvas's own line's), a pixel of the view as laid out (`Canvas3D.shownScale`), for a scale on the page. Told as a
  frame is drawn, only when it changed (over a part in 10⁶: a turn allocates and tells nothing); `undefined` with no
  view or a lost context.
- **Every move a command makes** (`frame`, `reset`, `orient`, `reset-axes`, `back`, `set`) passes
  `config.camera.transition.easing` (`cubic-in-out`) with `config.camera.transition.durationMs` (250; a command's
  `durationMs` wins); never the engine's own default (linear). Under the device's reduced motion a move is a cut. A
  transition runs from the first frame after it was set (the engine's `CameraTransitionManager`), not from the last
  frame drawn: the loop ticks only while the canvas has work (plugin › Ports, the clock), so the last frame may be
  seconds old and a start there would cut.
- **History**: every finished move keeps the camera it left, `config.camera.historySize` (20) deep, per view;
  `camera.back` returns to the newest and takes it off; with none it cannot run ("No earlier camera"), so a menu greys
  it. Moving the camera is never an undo step. Canvas3D resolves a move at its next frame's commit (where the scene's
  bounds are known), so a move the command cannot see settled is remembered at that commit, if it moved the camera, and
  reports `changed` (its "already there" is known only then; a canvas idle after the request applied it at once). What
  comes next before that frame, a move, `camera.snapshot`, a view saved or a step taken, first has it made
  (`CameraMoves.settle`): it starts from where the camera was put, and both moves are remembered. Why: `camera.set` and
  then `camera.frame` framed from the view before the set, which was lost. A move waiting on a canvas that ends or is
  replaced is dropped, so the next view's moves are remembered. A reset says "already there" before the commit where the
  visible scene's focus is the camera now, and goes nowhere with nothing visible (Canvas3D's reset does neither);
  nothing is remembered for either.
- **One path** (`features/camera/moves.ts`, `cameraMoves(ctx)`): the camera's commands and the focus's framing are
  moved, eased and remembered by it. Why: a focus that moved the camera itself left Previous view with nothing to go to.
- **Keys** (`config.camera.bindings`, `DefaultCameraBindings`): the engine's trackball bindings (v5's: W A S D, Q E,
  Shift+arrows, the drags, the wheel), given to each canvas attached (`Canvas3D.setAttribs`), but up and down on Page Up
  and Page Down, and a letter taken alone or with Shift only. Why: R and F are Reset's and Frame's, ⌘S saved and moved
  back at once; a test holds every camera key against every command's. They act where W A S D do, the pointer on the
  canvas and no field in focus; there the page does not scroll by them as well, elsewhere the key is the page's. The
  classic UI keeps the engine's. Read by Help, a host's own table replaces them.
- **A camera is checked** (`camera.set`'s `check`): position, target and up three finite numbers, fov, near, far and
  radius finite, the projection perspective or orthographic; else `invalid` before the engine sees it. Why: its camera
  may come from a file, a link or a session (untrusted), and NaN in the engine's camera blanks the view.
- **Headless**: the model exists with no view (a pending camera): `camera.set` writes it, `camera.snapshot` reads it,
  the view attached next applies it. `camera.frame` frames it as the engine's focus would (the target's spheres, else
  every top-level structure's, or, with none, every volume's where it is drawn (moved, its instances);
  `config.camera.headlessSize`, `framePadding`; `features/camera/headless.ts`), so `frame-on-load` frames a headless
  load and what reads the camera (streaming around it) sees the structure, not the origin. The other moves (`reset`,
  `orient`, `reset-axes`, `back`) need a view (`struct.view.none`); while one is made they wait (plugin › Commands ›
  Runner), `back` only with an earlier camera to go to.
- **A snapshot's camera with no view** (a MolViewSpec's, a story step's: the engine drops it) stays pending as the rest:
  its camera, or its focus, framed by the engine at the attach (it needs the view's size). Its canvas settings go into
  the look (`lookWithProps`), in the same step. Why here: each state's owner takes it, so a headless read, a saved
  session and a canvas attached later (or tried again) all have the document's picture, and no second path applies it.
- **Framing (v5's)**: `camera.frame` frames what is where it is drawn (a target's atoms are the loaded structure's:
  `placedLoci` takes them to where a move or a superposition put it, as the engine's focus does), a target at v5's focus
  (its sphere's `r` + 4 Å, at least 1: the engine's `extraRadius` and `minRadius`) and the whole scene as v5's reset
  (`r`), with a view and headless alike (`framedRadius`, `features/camera/headless.ts`). The command's `padding`, else
  `config.camera.framePadding` (0), adds `r × padding` on top of either; the scene's by a snapshot provider the canvas
  resolves at its reset. A negative one (-0.9 at most) takes that part of the whole framed radius away, margin included,
  so that an atom comes closer too, and moves the camera alone (`paddedFocus`): the snapshot's `radius` is what is cut
  away before and behind the target, and stays. `camera.reset` stays the engine's and takes no padding. Why: v5
  fidelity, a small target (an atom, a ligand) framed as v5 frames it; a padding as a fraction alone framed an atom at
  0.01 Å.
- **Saved views** (the camera feature's: the model and the `camera-views` level in `index.ts`, `model.ts`; the command a
  lazy one, its code `saved-views.ts`): `camera.save-view { name, view? }` (a `commit`, one step labelled by the name)
  keeps the view's camera (the drawn one, else the pending one) under a trimmed name in `plugin.models.savedViews`, in
  the order first saved; the same name replaces its camera (the same camera: `changed: false`); no name is `invalid`.
  The list is the `camera-views` checkpoint level: undone and redone. A view restores one with `camera.set { camera }`
  (no second restore command). Saved and opened as the session's `camera-views` level (with `camera`; plugin › Session,
  Levels). Why the document: a saved view is authored, as a snapshot's camera is, unlike the camera's position (the
  view's: saved, never undone).

### Image

- **One path for every picture** (`export.image`, `StructView.image(request)`): a screenshot, the export card's preview,
  a video frame (`format: 'rgba'`), a headless render. `StructView.image` runs `export.image` for its view (a request's
  `signal` is the run's) and rejects with the run's code. With no view the run is `blocked` (`struct.view.none`,
  `when`); it waits for one being made. A cancel is read after every wait (the render's code, the pixels, the encoding):
  a cancelled image is never saved.
- **Resolve** (`resolvePlan`, synchronous: the command's `check`, its dry run and `models.export.resolve`): the size
  (`viewport`: the view's, else `config.camera.headlessSize`; a name of `config.export.image.sizes`; custom pixels; a
  print size in mm or in at a DPI, default `config.export.image.dpi`), `config.export.image.maxPixels` the one bound
  (`struct.export.too-large`, a print size with the largest DPI that fits), at least `config.export.crop.minPx` a side
  (`struct.export.bad-size`), a crop box inside the frame (`struct.export.bad-crop`), an image its format can hold
  (`struct.export.too-large`: a WebP's side at most 16,383 px, a JPEG's 32,767, the canvas that encodes it; with
  Auto-crop not asked, its size known only once rendered). `models.export.frameSize` is the frame asked for even when
  refused (a crop of it is in its pixels, and often the cure). The names' sizes, the print's pixels and what a format
  holds are ui's (picture §1, §2). All `invalid`, before any render. A run resolves again when it starts (the look or
  the view may have changed while it waited), once the lazy parts it draws with are there (Parts).
- **Tiles**: past the device's render target (its smaller of renderbuffer and texture size;
  `config.export.tile.maxTargetPx` caps it, 0: the device's), the engine's image pass renders the frame as tiles
  (`ImagePass.getPixels`: sub-frusta of the one camera by `Camera.Crop`, each rendering an overlap past its part,
  stitched; a gradient or image background spans the frame). The overlap is the effects' screen reach at the view's
  camera (the engine's `chainReach`: each effect states its own, `reach(value, view)` in frame pixels, the view's height
  as laid out whatever scale it is shown at, as the image pass counts it: else the plan's grid is not the render's; the
  scene's passes side by side, the largest counts, the output chain's added), at least `config.export.tile.overlapPx`
  (64), at most three eighths of the target. Bloom in emissive mode counts at render only (it draws with something
  emissive). An effect that reaches past an eighth of the target (raised to what the tiles overlap anyway: the engine's
  `ImageTiles.tileBudget`) reads the frame's context past a tile where it can (occlusion's samples, the shadows' and
  illumination's rays: the whole frame rendered once at a power-of-two fraction, its depths and with illumination its
  tracing input, counted in the memory estimate); bloom past three eighths, its coarser levels gathered from the tiles.
  One that cannot (depth of field at its widest on a small target) keeps its reach up to three eighths, past it it is
  turned off for that render with one warning (`struct.export.effects-off`). The grid is known when the frame resolves.
  `config.export.image.guardBand: 'auto'` renders past the frame's edges as far as the effects reach (the engine's
  `ImageParams.guardBand`, at most an eighth of the longer side), so that its edges are shaded by what lies outside the
  view: the frame one tile only where it fits with its band, the band counted in the estimate. A request's `guardBand`
  overrides the config's (the image panel's Guard band, sent where it differs).
- **Render** with the export's own image pass (one per canvas, kept; its targets released after each render): the
  canvas's props (the image as the canvas draws it), the look's background asked for (the pass draws the canvas's: the
  shown one, `drawnBackground`), the request's transparency and overlays (axes, scale drawn into the pixels; the Legend,
  the themes in use as the canvas corner has them, `lookMenu.legends`, drawn over the top-right corner after a crop and
  into every frame of a video, the top-left mirrored when the document reads right to left: `legend-overlay.ts`, its
  swatches and a gradient's ramp (its first and last labels at its ends) into the RGBA, its words through a 2D canvas
  where the platform has one), illumination at `config.illumination.exportIterations`, or, a person's choice on the
  request, v5's `illumination: { extraIterations }` (the canvas's rays doubled that many times: its `rendersPerFrame`
  goes into the iterations, of one ray each; an image traces at full quality, never adapted to the frame time, the same
  however it tiles). The canvas, its props, the scene and the camera are untouched; the export is never a step
  (`output`).
- **Crop, then encode**: a box (clamped to the frame) reads only its part of the frame (tiles outside it are not
  rendered); `auto` is the render's content box (pixels not the background drawn, the canvas's renderer's as v5's
  `canvasProps.renderer.backgroundColor`, or not transparent: a light theme's white read as content made the whole
  frame) with a margin of `config.export.crop.autoMargin` (5 %) of its size on each side, kept inside the frame
  (`withMargin`), at least `minPx` a side. Why the margin: the content box touched the drawing's edge (a ribbon cut at
  the picture's border). **Expand**: a crop's `expand` (`{ x, y, width, height, expand }`, `{ auto: true, expand }`)
  adds that many frame pixels on each side of the drawn box or of Auto-crop's (after its margin), kept inside the frame
  (`expandRegion`, `drawnRegion`; default 0; under 0 or not a number `struct.export.bad-crop`, "Expand is a number of
  pixels, 0 or more", `data: { expand }`: the crop's code, its own words). Why pixels, not a share of the box: the same
  margin on every side whatever the box's shape, and the number reads as what the file gains. PNG by core's deflate (the
  same bytes in the browser and in Node), raw RGBA; JPEG and WebP by the platform's encoder (`OffscreenCanvas`), else
  `struct.export.format-unsupported`, before anything is rendered (`noEncoder`, in `check` and the dry run). JPEG HDR
  (`jpeg-hdr`, v5's): the frame rendered again in the extended range (`ImagePass.getHdrImagePixels`, tiled as the
  standard one, cropped with it, the legend's pixels its standard ones), its gain map against the standard image up to
  `headroom` (default 4, two stops), both encoded as JPEG and written as one gain-map JPEG (`@molstar/io`'s
  `writeGainMapJpeg`); a plain JPEG and `struct.export.no-hdr` where nothing is brighter than white or the device has no
  half-float images. Why: an HDR screen shows the emitters, bloom and glow light brighter than white, as the canvas
  does.
- **Memory**: the plan's `bytes` is the peak (`peakBytes`): the frame as RGBA, a tile's read-back when tiled, an auto
  crop's copy, for PNG the filtered rows and the deflate's buffer (about 3.1 frames); for JPEG HDR the frame again as
  floats (with its tile and crop), the gain map and its gains. Streaming the crop and the rows is a TODO.
- **The frame renderer** (`models.export.frames(request)`, `render.ts`'s `frameRenderer`): for a run that holds the
  export lane (a video), which cannot run `export.image` per frame (it would wait behind itself) and should not resolve
  and prepare per frame. The request resolved once (refused with the plan's code, `struct.view.none` with no view), the
  pass's props set once (what cannot tile turned off with the one warning), the background prepared once; then
  `frame(signal?)` sets the props again (the pass is shared: a preview may run between frames) and reads the scene as it
  is now as raw RGBA, the overlays drawn in, aborted between tiles. The frames' part (`frameRegion`): a drawn crop's box
  every frame, else the whole frame (an Auto-crop's box would jump: a video's Auto-crop is its run's, the box every
  frame fits given as a drawn crop, from `turnBox`, `drawnBox` and `autoRegion`), its sides made multiples of the
  request's `align` (an encoder's even sides, EC-394): a crop's outward, a pixel more of the frame at its end (at its
  start where the end is the frame's), the region encoded never cut (the preview outlines it); the whole frame's inward
  (its edge: `rounded`, said). An image's crop is as drawn (no `align`). A `draft` request (a video's Auto-crop samples:
  read for what they draw, not their light) renders without multi-sampling and with the path tracer off.
  `models.export.region`: the region another output (an extension's: hence a public writer, `setRegion`) encodes,
  fractions of the frame, none where it is the whole frame. The rule: only the picked output's view writes it, for the
  current request (its plan's region, then its run's; cleared at once when the request changes, never an earlier run's
  or a kept file's); it is cleared when the output picked changes (the image model, before the new one writes), when
  that view goes (the panel closed, the output dropped) and when its plan is refused or its run fails or is cancelled;
  readers (the viewer's preview, which outlines it) take it as the last plan's or run's region, never as live. The code
  is the image's chunk; the model's method alone is in the minimal bundle.
- **One at a time**: an export takes the lane (`output`): a second waits behind it (`config.export.queue: 'wait'`,
  listed in `models.export.queue.waiting`) or is blocked while one is in flight (`refuse`, `struct.export.busy`).
  Cancelled only by its signal, between tiles (`aborted`); there is no `export.cancel`. Progress: the run's `onProgress`
  ("Rendering 4 of 16 tiles") and `models.export.queue`.

### Export

- **A dry run** returns the `ExportPlan` (`{ width, height, tiles, off, bytes }`), or the refusal as an `invalid` run
  with the bound in `detail.data`: `export.image` with `dryRun` where a view is attached (the manager asks `when` of a
  dry run too), `models.export.resolve(request)` with or without one (`{ refused, code, data }` for a refusal).
  `StructDryRunTable['export.image']` types it.
- **`plugin.models.export`** (view state, never saved): `request` (an `ImageRequest` and the output, image or
  animation), `plan` (its resolution, re-resolved when the look or the view's size changes), `preview` (`idle`,
  `rendering`, `settled`, `stale` after an edit or a re-resolve, the look's or the view's: EC-195), `queue` (the running
  export's tiles done of N, the waiting ones). `edit(patch)` is the Export view's write; the preview's state is the
  viewer's (its preview is the same path).
- **Files** (the `export-files` feature, default spec only: the minimal one carries none of it):
  `export.models { format?: 'mmcif' | 'bcif', selection? }` is v5's model export (each structure a file named by its
  label, its categories copied whole, its atoms where they are drawn: the tip's data, after a superposition's or a
  move's transform, a selection's loci remapped onto it; several zipped, a name again numbered; multi-model and coarse
  ones left out with a warning; `selection` the selected atoms, a structure with none left out; greyed with nothing
  loaded (EC-6), refused with nothing selected); `session.upload { name?, description? }` is v5's remote states' Upload
  (kept for an app that offers it; the Struct\* viewer does not: no state server there, viewer › Snapshots, Session):
  `session.save`'s tree, joined to its run by a group (a lane run composing another), posted as JSON to
  `<config.session.stateServer>/set?name=…&description=…` through the engine's asset manager judged in the run's own
  scope (an output runs beside the lane: the read policy's hosts, private network and bounds), without credentials, with
  the run's signal; it returns the state's own link `{ url: <server>/get/<id>, id }` (the id in the answer, else the
  newest entry of that name in `<server>/list`: v5's server answers nothing); blocked without a server (none by default)
  or with one not on https (a state is never sent in the clear, no mixed content), refused for a binary state. Both
  outputs: no step. The work is a chunk. Geometry (glTF/GLB, STL, OBJ, USDZ: v5's geo-export) is an extension's:
  `@molstar/geo-export-extension/struct` (`GeometryExport`, `export.geometry { format?, name? }`, output: what the
  canvas shows, its visible render objects, through the engine hook; blocked without a view, `struct.export.nothing`
  with nothing shown; the exporters chunks of their own). The plugin does not depend on it; the app composes it.

### Headless

- A view in Node is `attachCanvas(headlessCanvasHost({ width, height }))` (plugin › Lifetime): the same commands and
  models; the image is the same path, its PNG the same encoder.
- Its canvas says whether it draws text (`HostedCanvas.text`): the engine's labels need a 2D canvas for their font
  atlas, which Node has not, so a headless view there keeps the scale bar off (`applyDevice`). Why: its label threw from
  the font atlas, outside any command.
- Not built yet: waiting for a lost context's restore before an image; an image while the context is lost fails as the
  engine's read does (TODO).

### Animation

The `animation` feature (`src/features/animation/`, in the default composition; its runs a chunk, `run.ts`): v5's state
animations as commands, played on the engine's animation manager, whose frames the clock port steps (the same frames as
the canvas's; headless, a settle with `frames` steps them).

- **`animation.play { animation, durationMs?, loop?, structure?, axis?, origin? }`** (a view): `unwind` (v5's Unwind
  assembly: `structure` one structure, default every one), `spin` (Spin structure: `axis` `a`, `b`, `c` (the principal
  axes) or a vector, default `[0, 0, 1]`; `origin` a point, default the structure's center, v5's), `explode` (Explode
  units) and `interpolate` (the engine's state interpolation between the snapshots, `durationMs` each; fewer than two
  snapshots is `struct.animation.cannot`). `durationMs` is one cycle (default 3000; the interpolation's 2000); `loop`
  (default true) false plays unwind and spin once and stops. What plays stops first (the engine has one state
  animation); Spin structure is v5's with the transformer's axis and a loop that can end
  (`struct.animate-structure-spin`, `run.ts`), the others v5's own.
- **`animation.stop`** stops what `animation.play` started (the cells it made go with it); nothing playing is unchanged.
- **`plugin.models.animation.playing`**: which of them plays now, `unwind`, `spin`, `explode` or `interpolate`, read
  from the engine (`engineAnimation`, the bridge's): one that ends by itself (`loop: false`) is no longer playing.
- **The cells are a drawing**: the representation-state cells an animation makes carry its own tags (`animate-*`) and
  are transient (Engine › Transient cells) while it plays, so the run is no step and the document is what it was; the
  filter is installed with the animation's start and removed with its stop. Why: the frames move a transformer's `t`,
  and a step that kept them would restore a half-played state.
- The effects' own cells (Effects) carry other tags, and the animation never drives one: `animation.play` of unwind or
  explode while that effect is set is `struct.animation.effect-set` (take the effect off first), so a stop never leaves
  the document's cell at a frame's `t`. With no representation shown it is `struct.animation.cannot`, "Nothing shown to
  animate".
- A run that renders an animation (video export) plays the engine's animations through its engine hook (Ports):
  `engine/animations.ts` lists the exportable ones no feature registers for that hook; it is a module of its own, in no
  bundle but its importer's chunk.
