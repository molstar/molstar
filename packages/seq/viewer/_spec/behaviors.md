# @molstar/seq-viewer: input, behaviors, bindings

Part of the specification indexed in [README.md](README.md).

## Input

`input.ts` (`ViewerInput`, `viewer.input`): pointer, wheel and key events as calls in canvas coordinates, DOM-free; the
mounted UI (`mount.ts`) translates events into them and a test makes the same calls. Every gesture goes through the
binding table; per move one hit record and one modifiers record are reused.

- **A drag ends wherever the button is released**: besides pointer capture (which fails silently where it is refused: an
  iframe boundary, a pointer already up), every drag a mount starts (`mount.ts`, `mount-navigator.ts`, a story's own)
  runs a drag session (`drag-session.ts`) for as long as it lasts: `pointerup`, `pointercancel` and a `pointermove` with
  no button on the element's own window (`ownerDocument.defaultView`, an iframe's own), the window's `blur` and the
  document turning hidden end it, as do the element's `pointerup`, `pointercancel` and `lostpointercapture`. Each path
  ends it once (`up` is idempotent), the listeners are removed with it and on unmount, and a press ends a drag whose
  release never came before it begins. Why: a window listener alone misses a release outside the browser window; capture
  alone misses where it is refused.
- **Overlays own their events** (`overlay-events.ts`, `isViewEvent`): an event is the view's only when it happened on
  the container or one of its canvases; in any other element inside the container (the header menu, the header parts,
  the keys panel, a part a behavior attaches) it is the overlay's. The pointer moving onto an overlay is a `leave` for
  the view (its hover cleared, the card gone, once), except onto the header parts (they stop the move: the pointer on
  them is still on their header, which keeps its actions shown), and the overlay's presses, clicks, double-clicks,
  wheel, keys and secondary click (`header-gestures.ts`) never reach the view; a release and the losses of the pointer
  still end the view's drag. Why: the overlays live in the container (its tokens, its place) so their events bubble to
  its listeners; a press on a menu item over the data began the view's drag and captured the pointer, so its click went
  to the container (the item never ran) and selected what was under it.
- **A press that closes a menu does nothing else** (ui popover §4): its click is not told to the view (`mount.ts`).
- **A window's part under the pointer** (a ring's, a rail's) is lit (`windowHit`, drawn as the emphasis's hover; outside
  a window its place, the rail's mark, a change at every move along it, so the mark follows the pointer and goes when it
  leaves), and the window being dragged grows its rail wherever the pointer goes (`dragHit`, `Emphasis.drag`); the
  cursor follows the part (`partCursor`, `cursor` set by the mounted canvas, `NavigatorModel.cursor` alike): a grip
  `ew-resize` (`ns-resize` on the rows rail, an overview, a miniature's rows grips), held through its drag; the body
  `grab`, `grabbing` dragged; outside `pointer`; a ring's window `grab`. A finger's pointer (`pointerType: touch`) hits
  a window wider (`navigator.window.touchHitPx`).
- **A ruler rail** (Composition, Navigators): a press on its grab zone goes to the `navigator` behavior at the rail's
  scale (`railUnitAt`): its body pans, its grips zoom, outside it a drag sweeps; a press that never moved acts at the
  click the platform sends after it (the rail's: no selection): outside the window it centres there, on a grip or the
  body nothing; a double-click on the rail is the navigator's (`toggle-fit`, `navigator.zoomPx` at the rail's scale). An
  idle rail is no target: the press falls through to the ruler (on an alignment's columns, a column pick above the grab
  zone).
- **A double-click on a block** of a row with nothing under the point (its label, its band's ground; where the binding
  is a fit) or only a position (a ruler, letters, a value: no item to focus) fits that block (`view.focus` with its
  units), and from that fit the whole (`toggle-fit`, one level deeper: never a zoom to one base of a chromosome). An
  item under the point is focused as anywhere. The hover card names a block's row by its system: `Sequence` for a
  nucleic sequence (an assembly's chromosome or contig, a plain DNA or RNA sequence), `Chain` for a complex's or a
  protein's.
- **The rows rail** (`RowsRailGesture`, `behaviors/rows-rail.ts`): a press on its grab zone, in display rows at the
  rail's scale (`railUnitAt` of the page's y): its body scrolls the rows (`bandTop`, clamped to the last rows), a grip
  zooms them about the other end, which stays (`rowScale` within the rows' bounds, core's `MinRowScale` to
  `MaxRowScale`, never past the rows there are), each by the rows the pointer travelled (a floored window reaches every
  row); a drag farther than the rows in view, or a zoom, is one step (`navigator.dragStep`); Esc puts the band back. A
  press that never moved acts at its click: outside the window the rows centre there (a scroll, no step), on the window
  nothing; a double-click on the window resets the rows' zoom (`resetZoom`: `rowScale` unset, the band's top row kept; a
  jump), outside it nothing more. A vertical overview's rows grips (its window's top and bottom bars) are this gesture
  over its window, never a scroll; a double-click on its window resets zoomed rows the same, else it is the positions'
  (one gesture, one step). Why: the rows rail and the overview are one window over the rows. `]` and `[` (the rows
  behavior's `rows.zoom-in`, `rows.zoom-out`) zoom the rows; PageDown and PageUp (`cursor.page-down`, `cursor.page-up`,
  with no cursor shown on rows: as `rows.page-down`, `rows.page-up`) move the window by the rows it shows less one, the
  page's own key at an end.
- **The one rail** (core's "Render", Section scroll): every box that scrolls answers one gesture (a drag on its window,
  a press beside it centring there, a scroll and never a history step, Esc back to where the press found it). A section
  past its cap is the viewer's own (`section-scroll.ts`: its top in px, a tracks section's viewport `top` through
  `setTop` (a follower's too), a text's anchor moved by px; `SectionRailGesture`; `SectionWheel`; the stored top kept
  within the content after each layout, `clampSectionTops`): every composition scrolls it, a minimal one too. A rows or
  a lanes band's is the rows behavior's (`RowsRailGesture`; the rows rail adds its grips). The keys' scrollers
  (`behaviors/scrollers.ts`: a rows band in display rows, a lanes band in lanes, a section in px). **The wheel's
  chain**: its vertical delta (no modifier, mostly vertical) scrolls a rows band or a lanes band under the pointer, at
  its end the section past its cap, at the section's end the page (false); over a section past its cap and none of its
  scrolling bands it is the section's at once, coalesced to the frame (allocating nothing, as the navigation's wheel).
  **Keys**: PageDown and PageUp (`cursor.page-*`) and Home and End (`cursor.scroll-start`, `cursor.scroll-end`,
  `view.keys`) move the innermost scroller under the pointer that can (a cursor shown on rows takes the page keys first;
  the page keys fall back to the first rows band); at the ends the key is the page's. The keyboard cursor on a band's
  row below the cap scrolls the section the least to show it. Why one rail: a scroll affordance that looks the same but
  answers differently is worse than none.

- **Round a ring** (a section whose window `wraps`), the placement read by angle: a zoom keeps the unit under the
  pointer's angle (the turn nearest the window, `RingsNav.zoom`); a pan drag (Space+drag) moves the window by the units
  the pointer swept round the ring, the shorter way; a drag-select takes the shorter arc between its ends (over the
  origin, two runs); a double-click focuses an item by the arc its pieces cover (the circle less their widest gap; its
  whole extent from `selection.extentOfHit`, a layer's hit being the piece hit). Only these read two ends as an arc: a
  range set (`setRange`, a grip, a step back) is kept as given, wider than half the ring too.
- **Pointer**: a move drags when a drag is begun (`down` on a target whose `drag` binding exists) and hovers through the
  hover behavior (but during a drag-select past the slop: SelectionModel and HighlightModel, Drags). `leave` clears what
  this pointer owns. A drag bound to a drag-select (`drag-select`, `drag-add`, `drag-subtract`, `drag-extend`) begins on
  what was hit (nothing selectable: no drag) and selects once the pointer moved 3 px (either way); its range reaches the
  unit the placement has under the pointer (`offsetAt`: in a text's reading order across lines, the nearest between
  lines, a line's last past its end), past the data too, once a frame (SelectionModel and HighlightModel, Drags). A
  drag-select held past a scrolling box's top or bottom (a text that overflows) scrolls it toward the pointer, 8 px a
  second for each px past (to 1,200), timed by the clock, never by frames, the selection extending to what comes under
  the held pointer; it stops when the pointer comes back, the content ends or the drag ends. A window's part (the hit's
  `target: 'window'` with its `part`) is dragged by the `window` behavior before the bindings (Space+drag still pans).
- **Click**: `click(x, y, e)` through the bindings (the `select` behavior); the click the platform sends after a drag
  that moved, and the second of a double-click (`detail` 2), are none.
- **A resting pointer is hit again** once a frame in which the layout was rebuilt (EC-143, `pointer.rehit`): the hover
  follows the data under the pointer while the view moves, with no pointer event. Why once a frame: several moves of the
  view in one frame change what is under the pointer once. Not while dragging, nor after a leave.
- **Canvas coordinates** are the element's own px, whatever size it is shown at (a CSS transform): `@molstar/core`'s
  `clientToLocal` for the canvas, the navigator and the headers' gestures; what is placed by the window from them (the
  header menu, the hover card, a lens) is turned back by `shownScale`. Why: under a scale the residue found was not the
  one pointed at. Tests: `scaled-view.test.ts`.
- **Wheel**: the `wheel` gesture with the event's modifiers (pixels; lines and pages scaled). **Pinch**: a trackpad's
  pinch arrives as a wheel with Ctrl held and small pixel deltas (`pointer.pinchFromCtrlWheel`, at most
  `pointer.pinchMaxDelta`): it is the `pinch` gesture with no modifiers (the Ctrl is the gesture's), zoom factor
  `exp(−deltaY · pointer.pinchSpeed)`. On macOS every Ctrl+wheel is a pinch (Ctrl is no zoom modifier there); elsewhere
  a larger delta is a mouse wheel with Ctrl, which is `mod`: zoom. Line deltas are `pointer.lineHeight` px, a page the
  viewport's own width or height. A zoom is about the unit the placement has under the pointer (over the label column
  the section's first visible). A text (`Placement.clip`) takes a wheel without Cmd/Ctrl only while its content
  overflows the box, scrolling it through its layout's `pan`, and gives it back to the page at its top and bottom
  (scroll chaining); a tracks section past its cap takes the wheel's vertical delta by the one rail's chain. True when a
  binding took it, and the page does not scroll. **The wheel over a plot is the plot's**: over a grid's data box (x's
  extent, the blocks' gaps included, and the well's height; not the label column nor the y blocks' labels in it) it is
  always true, so the page never scrolls from inside the plot, even where a pan stops at an axis's end; outside it, as
  anywhere. Why: a plot whose wheel fell through at an end moved the page under the pointer. **A plain vertical wheel**
  (no modifier, mostly vertical) that nothing of the view scrolled by (a rows band, lanes, a section past its cap, a
  text) pans the view (`pointer.verticalWheel: pan`, the default) or, with `page`, is given back to the page; the
  horizontal and the modified wheels stay the view's, a plot's stays the plot's. Why `page`: a view embedded in a
  scrolling host (a band over a canvas) that is not past its height keeps the page's wheel. The axis is a gesture's, not
  a wheel's: its first wheel's, kept until a pause of 150 ms or a wheel four times larger on the other axis. Why: a
  diagonal swipe decided wheel by wheel alternated between the page and a pan.
- **The ring's zoom is a cut** (`ring-cut.ts`, `RingCut`; the block under the pointer is the placement's `blockAt`): a
  zoom (wheel with the zoom modifier, or a pinch) inside the box of a ring nobody follows (a polar placement, blocks; no
  follow on its resolved section, as `ViewModel`'s idle ring reads it, and no section following it) is not its window's
  but `section.include`, run as the stem menu's "Show only" runs it, one patch and one step of the history. In over a
  chromosome's block opens it; out over an opened one (an `include` of chromosome names) shows every block again; one
  cut a gesture (`navigate.cutNotch` px of deltas, then nothing until `navigate.cutRestMs` without a wheel). A zoom that
  changes nothing says so once a gesture in the live region, and is taken: the whole genome (out anywhere, in over the
  hole) "The ring shows the whole genome: open a chromosome from its label's menu or the square"; an opened ring (in
  over what is shown alone, out over the hole) "The ring shows chr4: wheel out over it to show every chromosome" (n
  chromosomes: "The ring shows 3 chromosomes: wheel out over one …"); an `include` that is an author's filter (a
  pattern, `{ min_length }`) is never cleared or replaced: "The ring shows the chromosomes its view selects: open one
  from its label's menu or the square". Outside the ring's box (the margin) the cut is none: the bindings' zoom of the
  window stands. A ring a section follows, or a detached follower, keeps the zoom of its window. Why: the wheel over a
  ring at the fit moved a window the ring never draws (taken, nothing seen); the designs call opening a chromosome the
  ring's zoom, and the cut gives it the gesture; one cut a gesture because a wheel's notches come many; taken only where
  something happens or is said.
- **A double-click on an idle ring's chromosome opens it** (`RingCut.open`): on a chromosome's label or arc (the
  placement's `blockAt` over a block, not a pairs layer's or an extension's ribbons' hit) of a ring nobody follows, when
  the double-click's binding is the focus or the fit (no modifier), the cut of the zoom: `section.include` of that
  block, one patch and one step of the history; an author's filter is kept and said. Not taken (the bindings' own): over
  the hole, on a ring that shows one chromosome already, a followed ring, a ribbon or a stem. Why: a double-click is
  what a reader tries on a chromosome (the novice pass found nothing opened it).
- **Double click**: the bound command with the section, what to focus (the element's hull on the section, its extent
  carried along the layer's path, else the position's cell, in offsets; a Shift+click's extend before it is given back,
  as a clear one is), the unit the placement has under the pointer (`at`) and the double-click's zoom factor (`step`,
  `navigate.doubleClickZoomStep`). On a grid's cell the context also says `cell` and the unit down y (`atY`): the focus
  zooms a step about the cell on both axes (below, `navigate`). Every point of a plot's data box is a cell's: a gap
  between blocks resolves the cell's binding and zooms about that point, never fits (`empty`'s). On a grid whose y
  follows x (one window) the step keeps the point under the pointer on x, y following.
- **Side buttons**: a mouse's back and forward buttons are the `back-button` and `forward-button` gestures
  (`sideButton`), taken only when the command can act (a step to go): then the mounted UI keeps the page from going back
  on their press and release; else they are the page's.
- **Keys**: the commands' shortcuts, run on the section under the pointer (else the first): the first whose shortcut it
  is (a command `view.keys` lists answers its chords there, a printable key whatever Shift it needs) and whose `when`
  allows it (the history's keys, Alt+Left and Alt+Right, are the page's when there is no step to go), a preview's
  command before the rest (Esc cancels a gesture first, a drag-select of any mode giving back the selection it began
  with, then clears the selection); none: the key is the page's. A Space tap (`spaceUp` with no drag begun while it was
  held) is the Space key's command (the cursor's toggle); a Space that panned is no tap. The `@molstar/ui` keymap
  replaces this when the commands join a command manager.
- **Mounted**: a focusable container with the three canvases, listeners on the container only (`click` among them; a
  drag ends on `pointerup`, `pointercancel` and `lostpointercapture`; Space, held for a drag that pans on data, does not
  scroll the page while the canvas has focus), a `ResizeObserver` for the width, a media query for the device pixel
  ratio now (made again after each change, a frame asked for), a web font arriving measures text again; the function
  `mountCanvas` returns takes away every listener, the observer and the nodes. A mount that fails (a canvas with no 2D
  context) throws at its backend, made before anything listens or observes: the container is taken away and nothing is
  left behind. The theme observer reads nothing for a container out of the page. Why: a failed mount's leftover observer
  woke on a later document's theme switch (the shared test document) and read a stubbed style.
- **A layer's summary** (`layer-aria.ts`, `layerAria`, `setLayerAria`): each layer whose type gives `summary` (core's
  `LayerType`) a visually hidden `role="group"` beside the canvas, labelled by its track's label (a section layer: its
  key), its text the summary, set when a frame settles. A lazy chunk: the mount loads it the first time a layer type
  summarizes, so a viewer without one bundles none of it. Why: ribbons are not focusable one by one; their counts are.
- **Announcements** (`announcer.ts`, `Announcer`, DOM-free; the mount says `announcer.message` through `@molstar/ui`'s
  announcer, from its container (while a modal is open, heard in it), owned by the mount's life (words waiting when the
  viewer retires are not said), and has no region of its own; each message a token the announcer writes as a new node,
  so the same words twice are heard twice; the rate limit stays the model's). The words are `describe.ts`'s
  (`Describer`), the hover card's too: a place goes through the description's sections in order (a pair: its label, its
  two ends, its kind; an item: its label, extent and category; a rows layer's row: its label and the column cell named;
  a grid cell: its two positions, by their blocks' labels over a complex, and its value; a cell: the section, the system
  and the position, its labels in every declared numbering of the system (the section's shown one first:
  `kabat, h 13 (kabat 82B, imgt 107)`), the letter, each value track's value, the items there; last a block's chain and
  copy), each adding a row and its words. The sections are internal (chrome parts behind internal interfaces until a
  host needs one); the viewer has one describer (`describerFor`, by its spec model), the announcer's and the card's. A
  declared numbering with no label at the place (absent, or its labels not arrived) says `–`. A value says the unit its
  layer's theme declares (a `field` form's or a scale's `unit`: `9 Å`). What is said: the keyboard cursor's place after
  each move of its own (section, system, 1-based position, the letter a letters layer shows there, the items under it by
  their labels and extents: the same words as the exported SVG's titles, `accessibility.ts`; on rows first its row's
  label, a summary row's as drawn, `HBA +1`, a lazy row not yet read `pending`; on the header the row alone; on a grid
  the cell's two positions and value: `Describer.describe({ cursor })`); the hover's when it rests (`restMs`, 500 ms: a
  pointer crossing the picture says nothing; the item's label and extent, else the cell's place, with its label in the
  numbering the section's layers show, the first naming one: `kabat, h 13 (kabat 82B), letter Q`); a selection's change
  once (`Selected 6 positions, p 3–8`, `Selection cleared`; the same selection again says nothing; a click's when it
  rests, `restMs`, so a double click, whose second click takes back the first's, says neither). One rate limit for all
  (`minGapMs`, 700 ms): a message never follows another sooner, the latest one waiting its turn (a held arrow key says
  where it is each gap, not each key). A message is a token (a counter and its text), so equal words are said again: a
  cursor key that leaves the cursor in place (the end of its axis) is announced (`viewer.commandRan` moves after every
  command, with its message when it ran at once); another command that moved the keyboard cursor says its own message
  (an extension's walk, `rondo:partner`'s: where, and why there); a part's state is said through `viewer.notify(text)`
  (`viewer.notice`, a token too), at a priority of its own over the hover's (a hover never replaces it, the pointer
  leaving never drops it; a ring's "Loading links…", once: the part decides when). A message waiting its turn is
  replaced only by one of the same or a higher priority (selection over cursor over a notice over hover), and the
  pointer leaving drops a waiting hover. While a gesture is dragged the cursor and the hover say nothing and the
  selection says its end once, after the drag. Why one region and a limit: a live region queues what it is given and a
  reader hears the queue after the cursor moved on. A navigator slider's value is its own (`aria-valuetext`), never this
  region's. The highlight legend's Clear buttons and the legend's entries are real buttons and options in the page's tab
  order, so they need nothing here. **The search's words** (Search; `viewer.notify`, a notice, the commands' messages
  the same): a run's end ("14 hits for GAATTC on 2 sequences", "No hits for GAATTC", "10,000 of 182,331 hits held for
  GAATTC"), a step ("Hit 2 of 14: pUC19 396 to 401, minus strand": the system's label, its ordinal numbering, the hover
  card's words for a place; ", wrapped to the first hit" when it wraps), stale results once; progress once, after a
  second; a cancelled run says nothing. Why once: a count read out per chunk drowns the reader.
- **Forced colors** (`forced-colors: active`, whatever the `theme.source`: the root's CSS tokens through `themeTables`,
  a configured theme's table through `forcedColorTokens` over `readSystemColors`; `theme-tokens.ts`): `themeTables`
  reads the system colors (`Canvas`, `CanvasText`, `Highlight`, `GrayText`, resolved by a probe element's computed
  `color`; the platform's defaults where none resolves) into the chrome and emphasis tokens: the page and tracks
  `Canvas`; ink, the sequence, lines, breaks, the ruler, the window's grips and a letter cell's hairline `CanvasText`;
  muted text, missing and pending `GrayText`; the accent, the hover and the window `Highlight` (the wash and the muted
  accent a translucent `Highlight`). The data's colors stay (the meaning is in them: a residue class, a category, a
  ramp), and the legend's swatches opt out of forcing (`forced-color-adjust: none`) to match. The table is read again as
  the query changes (the theme's watch; the mount's own query under a configured theme); the table keeps its theme
  (`light` or `dark`: schemes pick by it), only its colors and version differ. An export never uses forced colors: the
  viewer keeps its own table beside the one shown (`setTokens(shown, own)`).
- **Toolbar** (`toolbar.ts`, `toolbarButtons(viewer, commands)`, DOM-free; `mount-toolbar.ts` mounts `@molstar/ui`'s
  toolbar over it, above the canvas): a part the host places (`ui.toolbar: mountToolbar`; the default spec lists none:
  `@molstar/ui`'s toolbar with its icons and menus is about 85 kB, the default viewer 508 kB without it), one button a
  command, `view.back` and `view.forward` known (`DefaultToolbar`). Its title is the label and the first chord of the
  command's `view.keys` as the platform writes it (`Back (Alt+←)`; no key when the application removed them), also its
  accessible name; it is disabled, with the reason as its tooltip, while its side of `view.history` is empty (the state
  is reactive: the bar follows jumps, back and forward, and edits that clear the history). A click runs the command on
  the first leading section. Why a model apart: the twin of the mounted bar reads the same states in Node. `help.keys`
  is known too and in `DefaultToolbar` (the keyboard icon, "Keys and gestures (?)": where to find the keys, said once,
  quietly), shown only when the viewer has the command (the `keysPanel` behavior).

- **The placement is the input's inverse** (`offsetAt(section, x, y)`, `viewer.placementOf(section)`): the unit under a
  point, a section's targets (a window with its part, a text gutter's `row`), never the input's own arithmetic.

## Behaviors

Small policies over the models (`behaviors/`), each reading the bindings. `rows` (an alignment's rows: Commands, the
rows' commands) reads the last frame's rows layers through the behavior context's `layout()`.

- **Groups** (`behaviors/groups.ts`, `GroupsProvider`, in the default spec): a section's track groups folded and opened,
  the clade folds' model. The commands are listed eagerly; their bodies (`groups-body.ts`) load the first time a spec
  holds a section with a group (core's `withViewKind`, as render's groups chunk); before that a groups command is
  refused ("No group there"); `layer.lanes`'s `when` is eager and its run loads them. What a reveal reads of the folded
  groups (`models/view-folds-reveal.ts`) loads the same way (`models/groups-door.ts`). Why: groups are rare.
  `groups.toggle { address }` (a group's) is a hand's move, no step, its new state said by the announcer (`notify`:
  "group Variants, collapsed, 3 tracks"); `groups.collapseAll` and `groups.expandAll` (`{ section? }`: the section's
  groups, else every section's) are one jump, so Alt+Left restores the folds and the window together ("Already so" when
  nothing moves); `groups.keep { section }` writes the folds shown into its groups' `collapsed` (one patch: `set` true,
  `unset` when open). A patch or an undo that changes a group's `collapsed`, or adds a group with `collapsed: true`,
  resets its section's set to the spec's (an edit of the opening state is meant to show), unless the set already is what
  the spec now opens with (`groups.keep`'s own patch: no session change); a group removed leaves the set, and one
  renamed (one gone and one new in a section, one edit) keeps its fold; other edits keep it. A folded group's summary
  mark is its member's item (hit, hover, selection), its card naming the member ("R248Q, in ClinVar"). A click on a
  group's header (`group-header`) runs its bound command (`groups.toggle`), never a selection's.
  `section.fold { section, folded? }` (session, a hand's move; `folded` absent: the other of what it is; "Already so"
  when it is) folds a tracks or text section with no blocks to its line or opens it (else "No section to fold there"),
  its `when` eager, its run the body's after render's groups chunk (`loadGroups`: a spec with no group and no `folded`
  has loaded neither), its new state said by the section's name, the one its line shows (core's `sectionName`: "section
  Alpha, folded"). A click on a section's chevron (`section-fold`: a folded line's ▸, an open header line's ▾) runs its
  bound command (`section.fold`, `folded` the other of what it is: the ▸ opens, the ▾ folds), never a selection's; the
  section's menu has Fold, Open on a folded one (`seq:fold`, `HeaderFacts.fold`, a tracks or text section's own header).
  `layer.lanes { address, lanes }` sets a ranges layer's `lanes` (`one`: `set`; `packed`: `unset`), one patch: the
  figure's look is the spec's, the fold the session's. Why a behavior beside `headers`: the commands stand without the
  headers' parts (a host's own header, a key).

- **A section of blocks on several systems** (its axis on no system): a hit names its `block`, and its positions are
  read on that block's axis from its `offset`: a drag-select stays in the block it began on (clamped at its ends), a
  double-click and a focus move to the block's offsets, a bookmark of the view names none. **The keyboard cursor crosses
  blocks** (EC-154, amended): a step goes along its block in display order, past the block's last position onto the next
  block's first (before its first, the previous block's last; a block with no positions skipped), at the section's ends
  it stays; the step's message names the block and the position (`Moved, chr18, 1`); revealed at its block's place. The
  cursor stays on the copy it is on (a position two blocks show: the block a step left it on, kept by the cursor), its
  next step, reveal and message too. A run of small blocks hits as `run` (its band with no strip: the block under the
  point, the run's count; under the ruler rail the rail's place carries its `count` and `state`), its card
  "chrUn_KI270302v1 · Run: one of 2,841 · not read at this zoom". A grid over two sections of blocks steps its y the
  same way (↑ ↓ cross from a block's last row onto the next block's first, Cmd/Ctrl+↑ ↓ the first and last blocks' ends,
  entering from a section above or below the first or last block's row); rows and lazy rows are one system's positions,
  with no gap to cross.
- **`navigate.acrossBlocks`** (`ViewModel`, a row of blocks): `cross` (the default) one viewport over the blocks end to
  end; `stop` keeps the window in one block: after each move it is clamped to the block it was kept in (its width at
  most the block's), a range set (a jump, a story step, a click on the navigator) moves to the block holding its centre,
  a fit is the block's. The kept block is remembered by its copy key (system, range, form) per section, so a block list
  changed under it (`section.include`, a reverse) keeps the same chromosome, never whichever block takes its index. Why:
  a position on the section's units is no system's (core `_spec` "Resolved view", Blocks).

- `hover`: a move over a hit whose hover gesture is bound to `hover` sets the hover for its owner token; a move over
  nothing or a leave clears what that owner holds only. A host's other hover sources use their own tokens.
- `navigate` on a grid whose y moves (`movesY`): a wheel's dy pans y and its dx x (Shift: as elsewhere), a zoom and a
  pinch zoom y about the pointer's y too (`atY`, from the placement's `strip.y`: `Input.offsetYAt`).
- `navigate`: a drag (`pan`), a wheel (`pan` by the larger delta, so Shift with a vertical wheel pans sideways; `zoom`
  about the pointer) and a pinch (`zoom`) through the bindings; wheel deltas within one frame are applied once at the
  frame (`navigate.coalesceWheel`, through a frame callback that `dispose` cancels); a section gone by the frame is
  dropped; `dispose` drops what is pending and later frames do nothing; a drag passes both deltas (a text scrolls its
  lines by Space+drag). The view's moves are commands (`view.fit`, `view.focus`, `view.back`, `view.forward`,
  `view.zoom-in`, `view.zoom-out`, `view.pan-left`, `view.pan-right`, `view.pan-up`, `view.pan-down`: a line in a layout
  of lines, Shift+Alt+↑↓) with their keys from `view.keys` (the first the shortcut), single keys scoped to the viewer
  (`scope: 'canvas'`); `when` says why one cannot run (no section, a follower that does not move, nothing to focus, no
  step back) instead of a throw. A fit and a focus are jumps; a focus on what the view already shows focused goes back
  (`view.backOnFocused`). A focus on a grid's cell (`cell`) is a step zoom about it on both axes instead (`at`, `atY`,
  by `step`), their ratio kept, a jump of its own (a step of the history: again zooms further, back undoes each); why: a
  jump to the cell's two positions re-centred each axis on its residue, so a second double-click shifted the view
  instead of zooming. A step zoom (the keys, Shift+double-click) is about the context's offset (the pointer's), else the
  keyboard cursor's cell on that section when in view, else the centre, by the context's `step` or
  `navigate.wheelZoomStep`.

- `select` on a grid: a hit with a `ySystem` that is no rows axis, no element and no extent is a cell of two axes, and
  the same commands and drag modes act on its rect (`selectCell`, the rect drag): click a one-cell rect, Shift+click the
  rect from the anchor, Cmd/Ctrl+click toggles, a drag the rect, Cmd/Ctrl+drag adds, Alt+drag subtracts. A matrix cell's
  hit carries its item's extent (a bin's at a coarse level): its y is the states, no second axis, so a click selects the
  item's range as a ranges click does.
- **A rect over blocks** (`select` on a grid over a section of blocks, a grid over a complex): the drag is the
  behavior's own (`behaviors/blocks-rect.ts`, internal: not re-exported): each cell's display units on the hit strip's
  own blocks (`Hit.block`, `Hit.yBlock`: a copy split is told from its twin), the span between the two cells on each
  axis split at the blocks' boundaries, a rect a pair of parts (one per pair of systems), set on the selection by the
  drag's mode from the selection as it began (`set`, `add`, `subtract`), Esc giving that back. The model's rect drag is
  unchanged. Why units: a drag across a chain boundary is one gesture over the plot, its selection a part a chain.
- `select`: clicks and drags to the selection through the bindings (`selection.set`, `selection.extend`,
  `selection.toggle` with the context's `hit`, `selection.clear` with Esc; a drag bound to `drag-select`, `drag-add`,
  `drag-subtract` or `drag-extend` drags in that mode), so a key, a menu and a test select alike; `selection.add` and
  `selection.subtract` take a `range` (`{ system, start, end }`), an `address` (its positions, elements by their
  extents) or the `hit`'s positions, so the keyboard and a host reach what the drags do. `when` says why one cannot run
  (nothing hit, nothing selected, nothing given). A click with a position moves the cursor there. **A host's clicks**
  (its param `clicks: 'pick'`; `select`, the default, applies them): a click bound to `selection.set`, `.extend` or
  `.toggle` changes nothing and is told on the selection's `picked` (`pick`: what it picks as drawn, `pickOf(hit)`: a
  group's label its members' union, an item its extent, else its positions, a grid's cell its rect; the modifiers held,
  `PickModifiers`; its `count`, 2 for a double-click's second click, which the input tells only then); a hit that picks
  nothing is nothing, never the grammar's own set; a click on nothing is told with an empty place. Drags and keys stay
  the grammar's. Why: a host whose selection the viewer mirrors (a structure viewer's, through the link) decides a click
  as it decides its own surfaces' (one click model, its double-click too), and Seq\*'s own value would only race the
  host's coming back. **Copy** (`selection.copy-letters`, `selection.copyLetters` in the design; Cmd/Ctrl+C in
  `view.keys`, scoped to the canvas): the selection's letters as a section shows them: the cursor's section, else the
  first the selection projects onto with a `letters` layer; in its reading order (display order, a reversed section's
  too), complemented as drawn, only the positions shown (a collapsed stretch's are not), a run of consecutive units a
  line, a section of several letters rows as FASTA lines (`>label`, then the row's letters); `stored: true` copies the
  stored letters of the selection's span on that system instead. Letters not held are loaded first (three rounds at
  most). The text goes through the behavior's `write` (`SelectProvider`'s param; the platform's clipboard when there is
  one); the message is a count ("Copied 393 letters"): a message is shown and announced, never a sequence. Why what is
  shown: what a reader selected is what they saw (the author's decision).
- **The cursor on track headers** (the `headers` behavior's, `behaviors/header-cursor.ts`: it takes the `cursor`
  behavior's moves over once composed, so a viewer without it carries none of it): `cursor.prev` at a section's first
  position goes onto its first track's header (`part: 'header'`, `track` its address; the section's line its section's
  address), drawn with its actions (`Emphasis.cursor.track`); ↑ ↓ step between the section's headers (its line first),
  then on to the next section's; → back to the data where it left; Space and the extends do nothing there; Enter opens
  its menu. After a layout that hid the cursor's track the cursor goes to the next track's header, else the previous
  one's, else the section's line. A rows track has no header line: its rows' header is the rows' own.
- **Groups at the header cursor** (`header-cursor.ts`): a group's header is a stop between the section's line and its
  tracks' (`headersOf` reads the layout's `groups`; a folded group one stop, its bands skipped); Space there runs
  `groups.toggle` (on a track's header it does nothing: no conflict); Enter opens the menu as on a track's header. A
  cursor on a track's header whose group folds moves to the group's header. A section folded to its line is one stop,
  its line (`cursor.prev` at its first position goes onto it); Enter there opens the section (`section.fold`), the focus
  kept on the view.
- `cursor`: the keyboard cursor's commands, on the cursor's section (else the context's, else the first; the first key
  places the cursor at the section's first position shown): `cursor.prev`, `cursor.next` (a cell in display order,
  whatever the direction, clamped to the axis, across breaks: a step over one says what it crossed, "crossed a break,
  1,240 positions hidden", in its message), `cursor.up`, `cursor.down` (a line up or down in a layout of lines, the
  layout's `step`, the same column or a shorter line's last; past the first or the last line, and on a window, the
  section above or below, the position carried along the view's link, else its first shown), `cursor.extend-prev`,
  `cursor.extend-next`, `cursor.extend-up`, `cursor.extend-down` (Shift: extends the range the anchor is in, from the
  cursor's cell when there is no anchor on its system; up and down by a line), `cursor.add-prev`, `cursor.add-next`
  (Cmd/Ctrl+Shift: a new range at the cursor's cell, the others kept, which Shift then extends), `cursor.toggle`
  (Space), `cursor.focus` (Enter: the selection, else the cursor's cell, focused as an address is,
  `AddressModel.focusLocation`: the leading sections move, so a cursor on a follower focuses its leader). The keys are
  `cursor.keys`; a cursor moved out of view brings its section to it by the layout's least move (`reveal.cursor`). **On
  rows** (a section with a rows layer; the cursor's row a data row): the first key places it on the first row shown too,
  and ↓ from the section's other tracks (a cursor with no row: a click on its ruler) enters its rows there; `cursor.up`,
  `cursor.down` step display rows (the pinned band, then the scrolled rows, where a pinned row is in its place too; ↓
  from the band's last row lands on the first scrolled row shown, the band keeping its scroll; a folded clade's summary
  row one stop, the cursor on its first shown row), past the first or the last to the section above or below (entering
  rows from above on the first row shown, from below on the last shown); `cursor.prev` on the first column goes onto the
  row's header, `cursor.next` back to the column it left; `cursor.page-down`, `cursor.page-up` (PageDown, PageUp, in
  `view.keys`) move a cursor shown on rows a page of rows and the band a page with it (`rows.page-*`'s page), and with
  none shown scroll the band a page as `rows.page-*` do (those take no key: one key, one command); at the band's end the
  key is the page's; `cursor.first-row`, `cursor.last-row` (Mod+ArrowUp, Mod+ArrowDown in `view.keys`; the page's keys
  when there is no cursor on rows) the first and the last display row. The cursor stands on the copy of a pinned row a
  step or a click left it on (the rows' last hit, `RowsLay.hitRow`), kept by the cursor; with none, its row's own
  (`RowsLay.cursorRow`: a folded row's summary row, a hidden or filtered row's nearest row shown, drawn, said and carded
  there). Shift with an arrow on a cell extends the block: the rect from the cell the extend began on (a selection
  changed since begins another) to the cursor's, the rows shown between them in display order as data rows (sliced from
  the rows' axis, `RowsLay.rowsAxis`: a million rows cost what ten do); Cmd/Ctrl+Shift with an arrow (`cursor.add-*`,
  `cursor.add-up` and `cursor.add-down` among them) starts a new block at the cursor's cell, the others kept, which
  Shift then grows. The block is the behavior's, not the model's cell anchor (rows in display order, the others kept).
  On the header Shift with ↑ ↓ extends the run of rows from the anchor, and with ← → does nothing (the column it left is
  not shown). Space on a cell toggles it (`SelectionModel.selectCell`; a summary row's: its rows added, or taken out
  when all are in), on the header folds or unfolds the row's clade (a summary row's, else the leaf's parent; no tree:
  the row toggled). Enter on a summary row opens it; on a row's header it focuses the row's extent (its first to its
  last letter, held or read from its tile; a lazy row not read yet, every column; with a selection, the selection as
  before). Moves are arithmetic on display rows: a row never loaded is stepped over by its index. Each move scrolls the
  band to show the row by the least move (`reveal.cursor`). **On a grid** `cursor.up`, `cursor.down` step its y in
  display order (past its ends to the section above or below), `cursor.first-row`, `cursor.last-row` go to its ends,
  Shift and Cmd/Ctrl+Shift with an arrow grow and start a block (`cellsRect`); its y is shown by the least move (a y of
  its own, or one following a section, pans by the px the cell is past the plot, `ViewModel.panPx`; a y showing x's
  window reveals as x does). The moves are in `behaviors/cursor-moves.ts` (internal: the provider gives them the last
  frame's layout); the exported `cursorBehavior` has no frame, so it moves on one axis.
- `window` (`WindowProvider`, in the default spec; a host may leave it out): a window's drags and its slider, one for
  every window (a ring's, a navigator's), over its section's viewport: a drag on its `body` pans it, on its `start` or
  `end` resizes it about the other end, never narrower than its floor (`viewport.maxPxPerPosition` px a position, an
  inward drag on a floored window keeping its far end); the pointer comes in as the unit the placement has under it, so
  the behavior knows no layout; on a cyclic axis a drag unwraps it against its last place, a grip's from its own turn (a
  step over the origin is a short one on, not a lap back: a ring's grip dragged over its origin); Esc puts the view back
  where the press found it. As a slider: `window.pan-back`, `window.pan-on` (a `navigate.keyPanFraction` step),
  `window.grow`, `window.shrink` (by `navigate.wheelZoomStep` about its middle), the focused window's arrows and
  Shift+arrows once a mounted slider binds them; its `value` (`aria-valuetext`: "21 to 30 of 100") is said when the
  window settles (a drag's end, a step), never a frame.
- `navigator` (`NavigatorProvider`, in the default spec; a host may leave it out, its navigators and rails then drawn
  with no targets): a navigator's gestures on a `window` behavior of its own, in the bound section's display units. A
  drag on the body pans by hand and an end zooms about the other (a floored window's end dragged inward keeps the view,
  outward zooms out from the drawn end: `begin`'s `drawn`); a press outside the window that does not move is a click
  that centres there (`navigator.center`, a jump: animated), dragged it sweeps a region and zooms to it on release
  (`navigator.zoom-to`; `navigator.dragOutside: pan` centres and then pans); a double-click fits, or fitted zooms so the
  window is `navigator.zoomPx` navigator px wide (`navigator.doubleClick`); Esc cancels, the view back where the press
  found it. One gesture is one step: a click centres with its own step (a jump), and the double-click it begins (the
  platform's, by the click's count: its second click does nothing, its `dblclick` follows; on a square with a switch,
  over a set or two sections, every click switches, the second too, and the double-click adds no zoom) moves within that
  step, as input's first click defers a clear (no timer: the platform knows a double-click); a drag pushes the viewports
  at its press on release when the view went farther than one window width (`navigator.dragStep: far`; `never`,
  `always`). A window bound to a follower moves its leader (`follow.followerMoves`). The ruler rails take the same
  gestures at the rail's scale (Input).
- **A linked selection is revealed** (`reveal.linked`, the viewer's): a selection made elsewhere (another section, a
  link, a structure) scrolls each text section (`all`: each section; `none`) that shows none of its projection to its
  first part, the layout's least move, as a move by hand (no history step); never the section it is being made in (a
  drag's or a click's, else the cursor's).
- `addressing`: the actions on addresses as commands (`address.focus`, `address.reveal`, `address.select`,
  `address.highlight` with a `channel`, `highlight.clear` (one channel, or all: `address.highlight`'s inverse, session
  state, no default key), `address.hover`, `address.unhover`, `address.copy-link` whose message is the link, `refs.add`
  with a `ref`, **`selection.bookmark`**: a ref to the selection's address, labeled by it unless a `label` is given,
  under the `id` given or the next free `bookmark-<n>`, one patch and one undo step; its key is `view.keys`'
  `selection.bookmark`, `Mod+d`, scoped to the canvas, and the viewer's even with nothing selected), so a link, a key, a
  menu, an agent and a test drive the view the same way; `when` says why one cannot run (no address, no ref, nothing to
  link). `runLink` runs a link.
- `hoverCard` (`HoverCardProvider`, in the default spec; `hover.card` false turns it off; the port is its `port` param,
  Ports, Hover card): the card shows `restMs` (the announcer's 500) after the hover last changed, beside the pointer,
  for a pointer over the canvas (a host's hover through `address.hover` shows none); one timer waits for the rest
  however many moves come, the card made then, never per move (the input tells it the pointer in a reused array: a move
  allocates nothing). Hidden at a press, a wheel, Esc, while a drag runs, on leave and at the next hover's change (a
  re-hit of the same element, cell or target under a resting pointer, a zoom's or a pan's, is no change: a cursor's card
  stays; the same place of another model is one, its data in the same frame or not); a press, a wheel, Esc and a leave
  also clear the rest waiting (no card follows them). A key that moves the keyboard cursor shows the card at its cell
  (on rows its row's cell or header, on a grid its cell) after the next frame (`framed`, the viewer's, each frame: the
  one that drew the cursor, a reveal's scroll included). No card outlives what it describes: a frame laid out again (a
  zoom, a pan, an edit, a load, data or a source's labels arriving) places the cursor's card again at its cell and sends
  a hover's away until the hover rests again. A rectangle dragged on a grid shows its summary while it is dragged
  (`gridSummary`: the cells counted, their mean, least and greatest value), at most once a 50 ms. **The enterable card**
  (EC-166's bridge): a card with a link (a tooltip's `!seq-…`) waits `BridgeMs` (300) after the hover leaves its anchor
  or the pointer leaves the canvas, so the pointer can cross the gap to it; entered (the adapter's `enter`), it stays
  while the pointer is over it, the hover frozen; its `leave` hides it and arms the next rest; the grace ended without
  an entry, it goes. Esc, a press and a drag hide it at once. Why: a link a reader cannot reach is no link; a card with
  none never takes the pointer. A lens is drawn in the card's surface (`lens(…)`, composition.md, A lens), with
  `hover.card` false too. `hover.card` is read at composition (the configuration is read-only after it): off, no card is
  shown and no port made. **A transcript's card** (core's `canonical` field, GFF3 and GTF): an item whose source row has
  a `canonical` value has a `Transcript` row, `Canonical` or `MANE Select` (`canonicalOf`), and its sentence ends
  `, canonical` or `, mane select`; none says nothing. **A variant allele's card** (the genome formats' matrix row "a
  variant allele"): an item whose source row holds `ref` and `alt` (a VCF's, core's Data, VCF) is titled by its id
  `pos:ref>alt` (an allele past 32 letters, hashed in the id, as its first letters and its length:
  `7674964:GAGGCT… 469 bp>G`, `alleleTitle`), never its record's ID, with its Category, its record's `ID`, `QUAL` and
  `FILTER`, and its INFO fields with a value (every field not in core's VCF `FixedFields`, the source's order, the first
  8, then `INFO: +k more`; a value past 40 characters cut with an ellipsis; an integer written as it is: an id is never
  grouped). Its words are read once a hover (`alleleOf` keeps a list's last, a weak map: 0 B a held hover, the
  storybook's `allele-card.quick.ts`). A behavior's part over the canvas is `BehaviorHandle.attach(container, viewer)`
  (`viewer-spec.ts`): `mountCanvas` calls it for every behavior that has one, and the function it returns takes the part
  away.
- `keysPanel` (`KeysPanelProvider`, in the default spec): `help.keys` (`?` in `view.keys`; the toolbar's button) opens
  `@molstar/ui`'s card (`FloatingCard`: its head, fold, Close and scroll area) in the canvas's corner, with the
  library's list of bindings (`BindingGroups`) of what the view answers to: `keyBindings(viewer)`, the library's form of
  `describeKeys(viewer)` (`keys.ts`, DOM-free, so a host draws its own). Generated from the viewer's commands with their
  keys (`view.keys`, else the shortcut, as the input reads them) and from the binding table's gestures, grouped (move,
  zoom, select, edit, view), an entry a command or a method once with every key and gesture that runs it (`ways`: a
  gesture on several targets once, with all of them, "on data, an item"; one that works anywhere says no place).
  `help.keys` again or Esc closes it (on the canvas a running drag's Esc cancels the drag first; then an open panel's
  Esc closes it and does nothing else). Open or closed is the reader's (`none`: nothing in the models changes).
  Non-modal: opened, the card itself takes the focus (none of its buttons: no tip opens with it, and Enter closes
  nothing, as a layer of the shell); closed, it gives the focus back to what opened it (the canvas, a toolbar's button),
  else to the canvas; the focus may leave it (no trap). No pointer event or key in it reaches the canvas (an overlay's
  event is not the view's, above), and Esc on it closes it wherever the focus came from. Its height is the page's (420
  px, 80 % of the window), not the canvas's, which may be two rows high. Its DOM is a lazy chunk (`keys-panel-dom.ts`)
  asked for at the first open (`loaded`, which `settle` waits for). Why: a reader opens it rarely, and the default
  viewer's size has no room for what it does not draw.
- `linkedPairs` (`LinkedPairsProvider`, in the default spec, removed to opt out; `linked-pairs.ts`): on a hovered or
  selected range element (a feature, a CDR), the pairs with an end in its extent, on every pairs layer of the view
  (`layers`: those named by address, all when absent), written to its own highlight channel (`linked-pairs`, element
  keys alone): drawn in the highlight pass in the channel's color, never the selection's (related to the selection, not
  in it: a copy of the selection leaves them out); cleared when the hover or selection goes; `on` says which lights them
  (`hover`, `selection`, both by default). Built on the public API alone: the query language
  (`<pairs>/(items :overlapping <extent>)`, pairs answering `items`; the extent a hit's, else `(extent :of <element>)`;
  a selection of range elements alone by its `shown`), the highlight channel, the hover and selection models. The
  hover's query is cached per hovered element key while the view and the model hold (an element read from a source whose
  address still waits is asked again), and the channel's value per set of keys: a hover allocates nothing a frame past
  its first. A pair or a position hovered is the pairs layer's own rule (its partners light), never the channel. Why a
  behavior: a host chooses an analysis, and the same query serves the selection.
- `search` (`SearchProvider`, `behaviors/search.ts`, in the default spec; left out: no `viewer.search`, no commands):
  the search model (Search) and its commands, `search.run` (`pattern`, `matcher`, `strands`, `within`), `search.next`
  and `search.previous` (`focus`), `search.go` (`index`, `focus`), `search.clear`, `search.save` (`id`, `label`), the
  stepping keys (Bindings); no chrome: the box is the application's. Its words go through `viewer.notify`.
- `headers` (`HeadersProvider`, `behaviors/headers.ts`, in the default spec; left out: states only, no slots, no menu):
  the track headers' entries and gestures (core's Track headers draws and hits them). Its eager part holds the entries
  (their checks and `register`), the menu's state, the ports and a click's way in; its late parts (`header-extras.ts`, a
  lazy chunk asked for once composed: the facts and the layout's parts, the menu's data, its opening and the runs, the
  geometry and the parts' state, the secondary click and the menu key, the words, the cursor on headers) work once they
  land. Until then the headers draw core's built-in states, a click on a header part is kept and run once they land
  (one, the last: never lost), and nothing is published. Its lazy chunks (the late parts, the icons, the gestures, the
  ports' DOM) are its handle's `loaded()`, which `settle` waits for; one landing after the viewer is retired is ignored.
  Why: a settled picture is the whole one, and no import outlives a test's viewer. A header part's click runs its
  entry's command (one path, `Input`): through the behavior, or without it for a state listed as an entry with the
  layers it is about. Internal (`@internal`, no entry exports them): the late parts, the DOM ports' modules, the icons'
  reader, `headersBehavior` (the provider is the way in), and the handle's `partsOf`, `framed`, `click`, `context`,
  `loaded` and `preview`.
  - **Entries** (`header-entries.ts`): `HeaderEntry` (`name` namespaced `<id>:<name>`, `on` `track`, `section` or
    `element`, `kind` `action` or `state`, `icon` `@molstar/ui`'s, `label`, `when`, `command`, `args`, `text`,
    `pressed`, `order`, `slot`, `items` a submenu of other commands or args: a layer's checkboxes, a chip's list, an
    item's own `items` a flyout of the flyout; on `element` only: `alone`, its element's menu its entries without the
    track's and the section's, and `atCursor(viewer)`, the element at the keyboard cursor the menu key opens: Gestures,
    and `title`, its menu's title), listed in the registry as `{ kind: 'header-action', entry }`
    (`SeqViewerRegistryEntry`) or registered at run time (`register(...entries)`, returning its undo). Registration is
    atomic: every problem in one error before anything changes (a name twice, no namespace, a command the viewer lacks,
    `seq.viewer.header.command`); the registry's are checked once every behavior is made (`BehaviorHandle.composed`).
    The label and icon default to the command's. **A command whose one param is a select field is a submenu** of its
    options (an entry with no `items`): each item the entry's args with the choice under the param's name, the param's
    default checked, previewed while hovered through the command's `preview`; a command reads the choice from its args
    (a palette's) or its context (`viewer.execute`'s). Why: the command owns its choices, so the menu, a palette and an
    agent offer the same. Why entries: one list for a slot, a menu item, a DOM part, a key and an agent; the registry's
    rules (atomic, undoable, namespaced) for free. **`pressed`** (an action that is on now: the track the structure is
    colored by) makes its item `pressed` and a DOM part's `aria-pressed`; a pressed part is drawn where it is also when
    the other slots go with the hover (a canvas header's too: the part's `pressed`, its icon in the accent over an
    underline, hit at rest by a finger), and the parts are made again after a run, so one at a time follows the source
    (its label says what it is: the tooltip). Why: a host's state is told where the reader looks for the action, not in
    a line of its own. The state is read when the parts are made (a layout, a change of the hovered header, a run of a
    header entry): a host whose coloring changes outside a command is not seen until the next of those, and no call asks
    the headers to refresh (a followup, not API yet).
  - **Built-ins** (`BuiltInHeaderEntries`, in the default spec's registry; a host leaves one out to remove it):
    `seq:hide` (`eye-off`, `track.hide`), `seq:color` (menu only, "Color ▸": one place, never also a slot; the first
    shown layer with more than one fitting scheme: `layer.channel`'s choices a submenu, previewed while focused or
    hovered; its arrow at the row's end, the menu's), `seq:layers` (more than one addressable layer: a checked item a
    layer, `layer.hide` or `layer.show`, then a separator and "Show all" and "Hide all": `layer.hide` and `layer.show`
    take `addresses`, one patch; a `HeaderSubEntry`'s `disabled` is the reason an entry that changes nothing gives),
    `seq:move-up`, `seq:move-down` (`track.move`, a sibling there), `seq:every-lane` (menu only, "Show every lane": a
    track whose lanes scroll inside, its content past its cap, `HeaderFacts.lanes.scrolls` from the layout's
    `HeaderInputFacts.scrolls`; `track.height` with `height: 'content'`) and `seq:cap-lanes` ("Cap the lanes": a track
    at `height: 'content'`; `track.height` with `height: null`, the `height` removed); neither on a ring's track; one
    patch each, one undo step), the states `seq:filtered` (its count the track's, every thinned layer's rows;
    `layer.filter` clears every thinned layer's filter, one patch), `seq:hidden-layers` (`layer.show` of every hidden
    layer, one patch; its list each; it `yields` to its label: a chip or a mark only where the label stays whole) and
    the section's `seq:hidden-tracks` (menu only, "Show hidden ▸": a flyout of each hidden track, then "Show all",
    `track.show` of every hidden track in one patch), the section's `seq:reverse` and `seq:collapse`. `seq:pending` is
    not built (the TODO).
  - **`HeaderFacts`**: plain data from the resolved view, the spec and the last layout (the address, label (a section's
    its name, core's `sectionName`, the one its line shows: never its id), section, system, linear, the section's track
    ids, the track's layers with type, label, hidden, filtered rows, color and fitting schemes, the hidden tracks, the
    element, and the viewer whose header it is: an entry is one object shared by every viewer composed with it, so it
    reads what that viewer shows, never module state). Entries' functions are pure over them, run once a layout a shown
    header (`partsOf`, the frame's `headers`, a new function when the entries change: a new layout) and when a menu
    opens.
  - **Shown or enabled**: an entry's `when` decides whether it shows, its command's `when` whether it runs (a disabled
    item muted, its reason its `why`). An action with `items` opens them (its slot opens the menu at it); a state's
    click runs it, its secondary click lists its items, then itself (the `hiddenChip: menu` param: the click lists
    them).
  - **Slots** are the applying actions with an icon (or `slot: true`), by `order` then name, the first
    `actionColumns(…).n`; every entry is in the menu. A slot's icon (the entry's `iconMarkup`, else a built-in's by
    name: `@molstar/ui`'s per-icon modules, never its map of every icon) is read once into path data (`header-icons.ts`:
    the Lucide markup's `path`, `line`, `circle`, `ellipse`, `polyline`, `polygon`, `rect`; arcs and quadratics as
    cubics), a lazy chunk, loaded once an entry has an icon: until it lands, and for an icon no path reads, the slot
    draws its label's first letter; then the headers are laid out again.
  - **Gestures**: a click on a slot runs it (the "⋯" opens the menu), on a chip runs its state, on a label nothing (on
    touch it shows the slots, as a hover there, so a second tap on a slot runs it); never a selection's. A secondary
    click (`contextmenu` on the mounted canvas) opens the menu under `contextClick` (`everywhere`, the default spec's:
    at what it hits, an element's entries first, then its track's and its section's, or the element's alone when an
    applying entry is `alone` (a ring's stem: "Move up" is the track's, not the stem's); the element's facts carry its
    layer's type, `element.type`, so an extension's `on: 'element'` entries are scoped to its own type's hits: a section
    layer's hit, an extension's ribbons, is found on the track that holds it; `header`, the label column only; `none`,
    the browser's); Shift+secondary click is always the browser's. On a ring whose hole a section layer draws (the
    genome ring's ribbons) a point that hits nothing (the hole between ribbons, the corners) opens no menu: the
    browser's; a ring of tracks alone, which has no header line, keeps its tracks' menu anywhere on it. A long press
    (touch, the `longPressMs` param, 500) opens it. The gestures are a lazy chunk loaded at the mount
    (`header-gestures.ts`). The menu key and Shift+F10 (`headers.menu`, `view.keys`) and Enter on a header open it at
    the cursor's header (its section's first track's on data), once per ask: the browser's secondary click that follows
    within a second is taken and opens nothing (EC-156). Before the header, an `element` entry's `atCursor(viewer)`
    (`HeaderElementAt`: a target with its element and a canvas point) names the element the cursor stands on (a ring's
    stem): its menu opens there. A submenu's item may hold its own (`HeaderSubEntry.items`: a flyout of the flyout).
  - **The cursor off what was hidden**: a frame whose layout no longer has the cursor's track moves it to the next
    track's header, else the previous one's, else the section's line.
  - **Published on change** (by name from the frame, `framed()`: no listener; a frame that kept its layout reads one
    field and makes nothing): `geometry` (`viewer.headers`, `HeaderGeometry[]`: target, line, label, slot and chip boxes
    with their names, the well, `shown`), compared structurally; `parts` (`HeaderPartsState`) only with a parts port,
    again when the header whose actions show changes.
  - **Words** (`describe.ts`, the describer's `headers`): a slot its label and key ("Hide track", why when disabled), a
    chip its text and what a click does ("12 filtered: click to clear"; the filter chip names what its layers' filters
    leave out, `HeaderLayerFacts.filter`: "1 filtered: category ≠ Human, click to clear"), a label its track's label and
    states (its layers for the card), the cursor on a header "…, Enter for actions". The card of a header part is a
    title alone. A header's hover lights none of the track's items (EC-146: refused by default).
- `links.hover` (`LinksHoverProvider`, `links-hover.ts`; not in the default spec: how events from different parts
  compose is the application's, the examples list it): hovering a molecule (a chip, a residue, an atom) lights the
  positions its links reach (a complex's `pairs` children, each end on its row's unit); hovering a linked site lights
  the molecule's whole unit (a link between two polymers, a disulfide: the other end). Written to its own highlight
  channel (`linked`), cleared when the hover goes; a merged block's hover is each of its copies', and an end on a merged
  copy is lit on the block it is merged into, a residue on an atoms-form block as its atoms (the atoms entry's offsets).
  A link is never a map: nothing is projected across it. Contacts get no such behavior (a layer the host adds).
- `editing`: edits of the spec as commands, each one patch made against the revision read (`SpecModel.patch`, one step):
  `layer.hide`, `layer.show` (the `hidden` key set or unset), `layer.color` (the layer's theme), `track.hide` and
  `track.show` (the track's own `hidden`: its layers keep theirs, so hide then show is a round trip; `layer.show` and
  `track.show` take `addresses` too, every one in one patch: a chip's "show all"), `track.move` (among its siblings,
  `after`), `track.height` (the track's `height` set to `content` or removed: every lane, or the cap again), `track.add`
  (a `node` inserted under the section `address`, after `after`, last without it; the id taken is refused),
  `refs.remove`, `refs.label` (a bookmark's `label` param set, or removed with `''`); `step.enter` and `step.leave`
  (navigation); `preview.cancel` (Esc). A gesture's preview is a method, never a command (it runs per pointer move):
  `preview(patch)` replaces the last, `endPreview(label)` ends it in one step, `cancelPreview()` in nothing. `when` says
  why one cannot run (no such node, no step shown, nothing to cancel).

### Molecules: the interaction matrix's cells

The cells the molecules design names, each built or not and why (the core's "Resolved view", Blocks; "Render", Blocks):

- **A section of a source's complex** after an update: reflows (the view resolved again over the new overlay); no
  history entry, because it is data, not an edit of the spec.
- **A section of a complex**: zoom and pan as its layout; hidden by its tracks; `classes`, `copies`, `arrange` by a
  patch (`SpecModel.patch`): no `section.set` command yet, because nothing but a host's own menu would run it.
- **A chip** (`form: whole`): a click selects its block's every residue (its hit's `extent`), Shift+click and
  Cmd/Ctrl+click as an element; double-click focuses that extent. Not built: a sibling section zooming to the chip's
  residues or atoms through the atoms map, because the viewer's focus carries a location along static paths only and the
  atoms map is applied at a path's ends by the model's projection, not by the focus. Zoom and pan: no, a chip is fixed
  in px and the window skips it (one unit). Hidden: no, by `classes` or the blocks by patch. Its form: the `block.form`
  command (Commands), no context menu yet.
- **A modified residue**, **a molecule's residue or atom**: as an element; a modified residue's mark hidden by
  `modified: none` on the layer (by patch). Atoms collapse onto residues for other sections where the model's projection
  does it.
- **A link** (an arc, or a site's mark on a `ranges` layer over links): a click selects the link, both ends lit, each on
  its row's unit; Shift and Cmd/Ctrl as elements; double-click its extent, two parts on two systems; hidden by its
  layer's items (`layer.filter`).
- **A range over blocks with chips**: no drag across a chip in reading order, because a drag on a section of blocks
  stays in the block it began on (Behaviors, a section of blocks on several systems): a position on the section's units
  is no system's. Enter focuses the selection.
- **The selection**: `(filter :test (= (prop modified) true))` and the other forms through the query command; a bookmark
  by `selection.bookmark`. **The view**: 0 fits, chips keep their px. **A track or layer**: `track.hide`; `modified` by
  patch. **A bookmark**: `refs.add`, its action run. **A follower**: never a section of several systems
  (`seq.render.follow.blocks`). **A navigator**: chips skipped as the window skips them.

## Bindings

`bindings.ts`: the interaction grammar as data, `{ gesture, modifiers, target, action }`.

- **Pointer gestures** (`hover`, `click`, `double-click`, `drag`, `wheel`, `pinch`, `back-button`, `forward-button`);
  keys go through `@molstar/ui`'s keymap, and a `key` binding here is reported. Modifiers are `shift`, `mod` (Cmd on
  macOS, Ctrl elsewhere, `modifiersOf`, which fills a reused record), `alt`, `space`; exact, or `'*'` for whatever is
  held, tried after the exact ones. Why: a modifier held for something else must not kill the hover.
- **Scoped to a layer type** (`layer`, an extension's type name): the binding holds on that type's hits only and wins
  over the grammar's binding of the same gesture there (`BindingTable.resolveIn`, `changeKind` given the type); a click
  or a double-click runs its command with `{ section, hit }` (a copy of the hit), never the selection or the focus. Only
  those two are scoped: the table refuses a scoped hover, drag, wheel, pinch or button (`seq.viewer.binding.scope`),
  which drive model methods over the view or the history and would never run. Why: an extension's element opens what it
  names (the genome ring's `opens`) without taking the gesture from every other layer.
- **Targets** are a hit's kind or `any`; a binding for the kind beats `any`'s. A collapsed break is its own target
  (`break`, the render hit's `target`): no default binding but the hover, so a double-click on it does nothing (the
  pointer aimed at the break; showing its stretch is `section.collapse`, a spec change). A header's parts are targets
  too (`header-slot`, `header-state`, `header-label`, `section-header`: core's Track headers): never a selection's (a
  click there selects and clears nothing; with the `headers` behavior a slot or a chip runs its entry; without it a
  state listed as a `header-action` entry runs that entry's command over the layers it is about (core's state
  `addresses`: the "n filtered" chip, `FilteredHeaderEntry` in `filter-chip.ts`, clears every filtered layer in one
  patch, the minimal composition lists it), the other states are facts a click does nothing on. Why: the chip has
  cleared its filter since the third slice, with or without the menu's behavior; one command, the entry's, either way.
  Not the select behavior's: a viewer without it still takes a header's click), and a drag on a track's label line pans
  as its track (`header-label`, in `default`). A slot is hit only while its header's actions show.
- **A track's row keeps its header's actions shown** (`Emphasis.row`, `ViewerInput.row`: the track whose row the pointer
  is in, the nearest track's in the section's gaps, the rail under a ruler included): anywhere in the row, a gap between
  blocks too, they stay; they go when the pointer leaves the row. Why: a hover that hits nothing in a gap made them
  blink (the author, 2026-11-21).
- **An open menu keeps its header's actions shown** (`Emphasis.menu`: the address of the header whose menu or submenu is
  open), canvas and DOM parts alike, wherever the pointer is. Why: the pointer leaves the line on its way to the menu,
  and the menu's anchor must not go with the hover. It closes as the menu does (Esc, a press outside, a choice).
- **Actions must exist**: a model method (`hover`, `pan`, `zoom`, `drag-select`, `drag-add`, `drag-subtract`,
  `drag-extend`) or a command the viewer defines (`DefaultActions`, or the `actions` given). A binding to another is
  reported (`seq.viewer.binding.action`) and left out, so the gesture does nothing.
- **Presets**: `default` (hover with any modifiers; drag on an axis, empty space or with Space pans; wheel and
  Shift+wheel pan, Cmd/Ctrl+wheel and pinch zoom; double-click focuses an element (on the one focused: back), fits on
  empty space; Shift+double-click zooms out about the pointer; the side buttons go back and forward; the selection's
  part, `SelectionBindings`: click sets, Shift+click extends the anchor's range, Cmd/Ctrl+click toggles, a click on
  empty space clears; `SelectionDrags` on data: a drag selects a range, Cmd/Ctrl+drag adds it, Alt/Option+drag removes
  it, Shift+drag extends the anchor's range; Alt+wheel is unbound on purpose, left to the platform and the host) and
  `genome-browser` (a drag on data pans instead; the selection's clicks kept, its drags dropped).
- **A tree's nodes** (`CladeBindings`, in `default`): a click on a `tree-node` toggles its clade's fold
  (`clades.toggle`: decided, a node is chrome, as a group's chevron; a preset may bind it to select), Cmd/Ctrl+click
  toggles its rows in the selection; a `summary-row` is an element (a click selects the clade's rows, Shift+click on a
  row extends in display order), its double-click opens the clade (`clades.toggle`, again folds it).
- `bindingTable(preset, overrides, { actions, kinds, keys })`: each override layer replaces bindings of the same
  gesture, modifiers and target (`action: null` removes one); two of one key within a layer conflict. Resolving is map
  lookups, no allocation. **The keys check** (`keyConflicts`, the viewer passes `view.keys`): two commands whose chords
  one key event matches conflict (`seq.viewer.binding.conflict`): a printable chord without Shift matches whatever Shift
  types it, so a `Shift+=` chord is the `+` of `view.zoom-in`'s (Shift as the common layouts type it).
- **The search's keys** (`view.keys`, the canvas's scope, so typing in a host's box is never taken): `search.next` Mod+g
  and F3, `search.previous` Mod+Shift+G and Shift+F3 (EC-155). None for `search.run` (it needs text: the host's box, the
  palette's argument) and none for Mod+f, the browser's find, which a host binds to its own box. With no hits the steps'
  keys are the page's (Mod+g is the browser's find next), as the history's are with no step. Esc keeps its meaning (a
  gesture, then the selection); the search is cleared by `search.clear`, the legend or the host's box.
