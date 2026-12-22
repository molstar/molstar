# Mol\* UI stage: the specification

`@molstar/ui/stage/*` (`packages/ui/core/src/stage/`): the app's main area as a stage. The app draws its canvas (a WebGL
canvas, an SVG, a document); the stage lays the chrome over it (a band on top, a lead, the bottom bar, the hover label,
the empty mark) in the canvas's ink. Its sizes follow the foundations (`styles §8`); the shell places it as its `main`.
An app with tools and their options puts them in the toolbar line over its content (§2, §3.2). Code comments cite this
spec's sections (`stage §2`). The code is the truth for how.

| File                                                 | What                                                                                                            |
| ---------------------------------------------------- | --------------------------------------------------------------------------------------------------------------- |
| `canvas-ink.ts`                                      | `luminance`, `themeForColor`, `parseColorAlpha`, `inkForColor`: the chrome's theme by color (§2)                |
| `stage-model.ts`                                     | `StageModel`, the hover label's types (§1)                                                                      |
| `stage.tsx`                                          | `Stage`: the layers and slots, what it measures, the pointer rules (§2); `ToolChip` (§3.3)                      |
| `hover-label.tsx`                                    | `HoverLabel`, `HoverFollower` (§3.1); `relayHover` (§2, The relay)                                              |
| `toolbar.tsx`                                        | `StageToolbar`, `collapsedRows`, `toolRow` (§3.2)                                                               |
| `toolbar-line.tsx`                                   | `ToolbarLine`: the toolbar line's view (§3.2)                                                                   |
| `toolbar-line-types.ts`                              | the line's types as an app gives them (`ToolbarLineProps`, `LineActivity` …), `DefaultToolbarLineLabels` (§3.2) |
| `stage-card.tsx`, `stage-block.tsx`                  | `StageCard`, the lead's card; `StageBlock`, a block as the line's (§2)                                          |
| `stage-tools.ts`                                     | `stageTools`: a tool's claim on a press, kept from the canvas (§3.4)                                            |
| `toolbar-line-subject.tsx`                           | `LineSubject`, `LineSubjectMinWidth`, `subjectPart`: the subject the line draws from its prop (§3.2)            |
| `toolbar-line-parts.ts`                              | the line's parts: what a fit shows and hides, the focus handed on, the items' plan, `lineButtonWidth` (§3.2)    |
| `toolbar-line-model.ts`                              | `lineFit`, `ToolbarLineModel`: the line's fit, DOM-free (§3.2)                                                  |
| `corner-stack.tsx`                                   | `CornerStack`: a corner's contributed parts, "N more" (§2, Corner stacks)                                       |
| `stage-labels.ts`                                    | `StageLabels`, `DefaultStageLabels`: the stage's words, without the stage (§2)                                  |
| `empty-stage.tsx`, `../components/splash/splash.tsx` | `EmptyStage`, `GlassSplash` (§4)                                                                                |
| `glass-empty-mark.tsx`                               | `GlassEmptyMark`: the Mol\* glass as an empty mark, opt in (§4)                                                 |
| `../components/logo/theme-change.ts`                 | `onThemeChange`: a theme switch around an element (§2 Ink, §4)                                                  |
| `placeholders.tsx`                                   | `StagePlaceholder` (a stand-in scene), `BandPlaceholder`: stand-ins for stories and tests, unpublished (§6)     |

## 1. The model

- **Every state is the model's, DOM-free** (`StageModel`): the background and its ink, `empty`, `busy`, the hover lines
  and their placement, the band (`band`, `topInset`), the size (`compact`), the empty mark's phase and `quiet`, `idle`.
  Every change is a method (`setBackground`, `setEmpty`, `setBusy`, `setHover`, `showBand`, …). Why: an app, a script or
  an agent drives the stage with no document (headless: `src/_test/headless.test.ts`).
- **What the view measures is an input with a default**: `setTopInset` and `setSize` are written by the view's
  observers; headless, `topInset` is 0 and the size unknown (0: not compact). Nothing waits on a measurement.
- **The size is the room the chrome has**: the view writes the stage's box, its width less its left and right `insets`
  (§2), at each resize and each change of the insets; with none, the box. So a stage under a column docked over it is
  compact (and its `auto` hover label narrow) by the room its slots have (a shell's `stageInsets`: the free rectangle,
  less a pane placed beside the content, shell §2.1), not its whole width. Why: the toolbar line and the corners lay out
  in that room; a wide stage with a narrow free area would keep the desktop layout where it does not fit.
- **Its sizes are options**: `compactWidth` (`StageCompactWidth`, 480) and `shortHeight` (`StageShortHeight`, 360);
  `compact` and `hoverAt` read them, and the view's compact layout follows `compact` (`data-compact`), not a fixed
  container query. Why: what is narrow is the app's (a dense toolbar folds sooner).
- **One way to clear the label**: `setHover([])` (an equal list set anew changes nothing).
- **The mark's wait is the model's**, on injectable timers (`timers`, the globals by default, read at each call): empty
  and idle `emptyDelayMs` (700) brings the mark up (`mark: 'in'`) and quiets the canvas; any `busy` restarts the wait (a
  load never flashes it); work alone never takes a mark down; something drawn takes it out (`'out'`, `markFadeOutMs`
  250, `markFadeOutMs`: the view's transition takes it), only if it showed (else straight to `'gone'`). A fade out
  always ends in `'gone'`, whatever comes meanwhile (emptied again, busy): the view sees the mark go, so a mark that
  plays as it shows (the splash) plays again; the next wait starts then. Why in the model: headless, the same states
  follow (with fake timers in tests).
- **`quiet`**: the canvas is faded out while the mark is up, and from the start until something is drawn (nothing of an
  empty canvas shows before the mark). A stage made with `mark: false` is never quiet.

## 2. The stage

- **Layers**: the app's canvas box (`data-msui-stage-canvas`, `data-quiet` while quiet), then one chrome layer in the
  canvas's ink: the marks (`marks`), the band (`top`), the toolbar line (`toolbar`), the empty mark, the hover label,
  the lead's line (`lead` and the top-right column, `topRight`), the bottom bar (`status` | `chips` | `corner`),
  `overlays`. The stage's background is the canvas's color.
- **The slots, one line each**: `toolbar` (the toolbar line, §3.2: `--msui-stage-edge` in from the insets' top, left and
  right, 36 high, `--msui-stage-line`), `top` (the band, under the line), the lead's line (`lead` and the top-right
  column, under the band), the bottom row (`status`, the `row` slots, `corner`), `overlays`. A line's items sit side by
  side and never wrap nor overlap: what does not fit is cut (`overflow: clip` with a margin for shadows and rings, in
  plain px: Chrome drops one with a `calc()`, its text with an ellipsis, whole on hover: the stage marks an item
  `data-tip-overflow` as the pointer comes to it unless it names itself, `data-tip`, `title`; the tip of an item's own
  text wraps, never cut by its own line: a cut pill read whole), the first item first (the bottom row: the status, then
  the oldest row slot; the lead's column before the top-right column). The corner, the chip and the hover label never
  yield; the top-right column never cuts (it scrolls in its column, which ends above the bottom row: its height measured
  once a resize, `--msui-stage-bottom-height`); the band is cut at the content's width. While the line draws anything
  the chrome under it starts past it (`--msui-stage-toolbar-room`, by `:has`). Why one line each: slots on different
  lines never compete for one width, and a slot that wrapped ran under the next.
- **The lead stacks** (`lead`): its items one over another (a playback deck over a frames bar), each one line cut on its
  own to the column (an ellipsis, whole on hover, marked as a line's are), the column yielding to the top-right column
  beside it. Why: an app's lead holds several bars at once, and side by side the first was cut to nothing.
- **The card** (`StageCard`, `stage-card.tsx`): the last item of the lead, under the toolbar line and any deck. Why: the
  top left has one owner, so nothing is placed by hand over something else.
  - A title (its region's name), a body, an optional `footer` (a step's arrows), Fold and Close (`onClose`; none, no
    Close). The body wraps and scrolls: the lead's one exception to a line cut. Why: a caption is read whole.
  - Its width is a share of the stage (40%, 220 to 320 px: the lead's line is a size container), its height the room the
    lead has left above the bottom row: the lead is as high as that room, and the card alone shrinks in it. The header
    and the footer are the line's 36, their buttons 28.
  - Folded it is its title alone, as high as the line's blocks. Until the person says, it is folded while the stage is
    compact (`folded`, a state the app may keep, so a card made anew for each step stays as it was left). Why: at 420 px
    the open card covers half the stage.
  - What scrolls is a Tab stop, what does not is none; another title is read from its start. Closed with the focus in
    it, the focus goes to the canvas that takes keys. Escape is not the card's: the app's ladder closes it or not.
- **A block beside or under the line** (`StageBlock`, `StageBlockWords`, `stage-block.tsx`; a deck, a pane's label): the
  line's block (§3.2), its buttons and a toolbar in it bare. Why one part: the app draws no surface of its own over the
  stage.
- **Idle** (`StageModel.idle`, `stage-idle.ts`): one state for the whole chrome, read by the line, the lead, the corner
  and the bottom row (`data-idle` on the stage), so they fade together. Why one: chrome that hides piece by piece reads
  as broken.
  - It comes after `idleMs` (3 s, at most a quarter more: the wait runs in ticks, a move writes a flag and reads no
    clock) with no pointer move, press, key or focus over the stage, and only while the app lets it (`setMayIdle`: a
    playback, a presentation). Why: chrome hiding by itself while a person works surprises.
  - Any of them ends it at once. A held press, the mouse resting on the chrome, a menu open anywhere in the stage's
    document or shadow root (one opened from the canvas lies outside the chrome), the keyboard's focus in the chrome
    (`:focus-visible`) and a notice with an action (`data-msui-stage-awake`, the status line's) keep it awake; never
    under reduced motion (followed as it changes). Why the whole document for menus: the view sees a menu by its role,
    wherever it is mounted, with nothing for the app to say.
  - The view listens only while the app lets it idle: off, no listener, observer or guard of idle's; on, a move reads
    its event's own fields (no `composedPath`) and writes a flag (`_test/toolbar-line.quick.ts`). What keeps it awake is
    the view's, given to the model (`setAwake`) and taken back with the view: the model is the app's and outlives it.
  - Opacity and no pointer, never `visibility`, `display` or `inert`: all stays in the tab order and the accessibility
    tree, and Tab coming to it ends idle. A touch that ends idle does only that (its press is kept from what is under
    it, as a tool's, §3.4); a mouse press goes on. Why: a tap to see the chrome must not press what was hidden there.
  - An item that stays (`data-msui-stage-stays`; the card by default, `stays`) keeps its place, and so do the faded
    ones: nothing moves as idle comes or goes.
- **The top-right column** (`topRight`, `data-msui-stage-top-right`): below the band and the edge, one column at the
  right edge of the lead's line: the hover label first while it is at the top right, then the app's (legends), each its
  own width. Stacked, never overlapping: what is under the label moves down while it shows, and up once it has faded (it
  leaves the flow after the fade). Why: two things in one corner, each placed on its own, would cover each other.
- **Corner stacks** (`CornerStack`): a corner's contributed parts (a legend, a folded band's button) after its own
  chrome (`own`), at most `max` (a value or a state, default 2: the app gives 1 while compact), the rest behind a ghost
  "N more" at the stack's end and back with "Fewer" (`StageLabels.more(n)`, `fewer`); a part's own `when` decides
  whether it counts; a part is made when it shows and disposed when it goes (one keyed list: a change of the parts
  around it keeps its view); "N more" and "Fewer" are one button while anything is left out, its label following (the
  focus on it stays), and the stack does not stay open once nothing is left out; its `corner` puts its own chrome on the
  corner's edge (a bottom corner stacks upward). Why: a corner never covers the content, however many parts an app
  contributes.
- **The relay** (`relayHover(from, stage)`): pointer moves over an element outside the stage (a band above it, a pane of
  its own) drive the stage's hover label as a hover source inside it does (§3.1): the last move once a frame
  (`requestFrameCallback`), dispatched on a hidden `data-msui-hover-source` it puts in the stage at the first move, the
  leaving at once; its disposer (also its scope's, when made in one) removes the listeners, relays a leave and takes the
  source out. Why: a band in a pane of its own is outside the stage's element, and its hover is the canvas's.
- **The bottom row's slots** (`row`, `StageModel.row`, `showInRow(id, shown)`): what the person works on that shares the
  bottom row (a selection bar, a playback chip), one slot each, side by side before the corner's toolbar, in the order
  they came (the newest nearest the toolbar; shown again, last). Why: what comes never moves what is there, and the
  newest is nearest the tools that act on it.
- **Ink** (`inkForColor`): the chrome's theme is the canvas's, by its color's WCAG luminance at 0.179 (where black and
  white text contrast equally): `dark` chrome on a dark canvas. Why: the UI theme says nothing about what the app draws;
  a light toolbar on a black canvas is lost. The app's color is kept as given (`--msui-stage-color`), and shared with
  the shell's main area the stage sits in, which paints it: what shows past the stage (a closed panel's room before the
  canvas follows, the panes beside it, a band's) is the canvas, never the shell's gray (the author: "the main part of
  the shell should have the same background as the canvas"); written once placed and at each measure (a move), taken
  back when the stage goes; the model parses hex, `rgb()`/`hsl()` (numbers or percentages, an alpha), the CSS names and
  `transparent`. What it cannot read (`oklch()`, `var()`) or a color not opaque (alpha below 1) is `resolved: false`
  (light, headless); the view then asks the CSS engine: the stage's computed background (drawn on a 1 px
  `OffscreenCanvas` where it is in another syntax) composited over each background behind it up to the first opaque one
  (source over in sRGB, as CSS blends; past the last, white). Why: never a white stage for a color the app meant, and a
  nearly transparent black is the page's color, not black. It resolves once per color, and again only on a theme switch
  around the stage (`onThemeChange`: `data-msui-theme` on it or an ancestor, `prefers-color-scheme`; not its own ink's),
  while the color is unresolved: a `var()` follows the theme, and a few style reads at a switch cost nothing between
  them.
- **The canvas's keys** (`canvasLabel`, `canvasScope`, `canvasKeys`, `canvasRole`): an app whose canvas takes keys names
  it, and the canvas box is then a `group` in the tab order (`aria-roledescription` "3D view" by default, its name the
  label, a state followed: what is loaded), `data-msui-scope` the keymap's scope of its keys (so a key pressed with the
  focus on it runs the canvas's commands, as with the pointer over it) and `aria-keyshortcuts` those keys; its focus
  ring is inside the stage, from the keyboard only. Unlabelled, the box takes no focus (an app whose canvas names
  itself). Why: without it a keyboard never reached the canvas's keys (they ran only with the pointer over it).
- **Marked for the shell's guides**: each slot carries `data-stage-chrome`; the docking drag reads what a slot holds
  (`[data-stage-chrome] > *`) as boxes its guides keep clear of (shell §3.10).
- **The chrome takes no pointer; its content does** (`:where(.slot) > *`, no specificity: a component's own
  `pointer-events`, the hover label's, the status line's, wins whatever the order the styles load in): the canvas under
  it stays the app's everywhere the chrome draws nothing.
- **The band** is a slot over the canvas (`top`, the app's own): its backdrop is the canvas color, fading out below its
  content over `--msui-stage-band-fade` (24), the faded part letting the pointer through. The chrome below it starts at
  `--msui-stage-top-inset`, the band's content height measured by one `ResizeObserver` into `topInset` (the app frames
  its scene below it). Hidden (`showBand(false)`): paused and inert (`activity`), `topInset` 0.
- **The shell's bands** (shell §2.1, Bands) are not in this slot: a layer of the shell's main area over the region (z 1,
  under the windows), outside the stage's element. Over the content a band's backdrop is the stage's color at 70 %
  (`--msui-stage-color`, the one the main area paints), fading past its inner edge over `--msui-stage-band-fade` (where
  the app sets it on the main area or above; else 8, `--msui-space-2`), the faded part taking no pointer; pushing it,
  the band is opaque in that color, a hairline on its inner edge. The content's pane insets carry the bands over it
  (shell §2.1), so a stage given them (`insets`) keeps its chrome past them. Their hover drives this stage's label
  through the relay (below); a folded band's button is a part of a `CornerStack` (below) the shell places at the
  content's share's corner, `--msui-stage-edge` in. Why: a band at any edge, over or pushing, is the layout's; the stage
  keeps its chrome and its colour the same.
- **Sizes** (`styles §8`): the chrome keeps `--msui-stage-edge` (8) from the stage's edges; the bottom bar's columns a
  unit pair apart; compact (`StageModel.compact`, `data-compact`), while the corner's row shows a bar (the selection
  bar: `:has`), or short of room on one row (`data-stacked`, Who yields below), the status takes a row of its own above
  the chips and the corner. Why: at a narrow pane a toast's text and its Undo went under the bar.
- **Pointer**: a pinch (ctrl + wheel) is held (non-passive, `preventDefault`) only over the canvas box and the bottom
  bar, so the page does not zoom there and a wheel elsewhere (the band, a panel) stays passive; Safari's `gesture*` are
  held on the root.

- **Who yields in the bottom row**: the chips first (each cut in place, whole on hover), down to their least, then the
  status, never the corner; no column ever lies over another, and with room for all the chips are in the middle. **A
  chip is cut to its least and no further** (its own `min-width`, the children of `data-msui-chips`: the app's chips,
  each with room for its ✕ and a few characters that read), never a sliver. Where one row cannot hold the corner, the
  chips at their least (or the `reserve`, the wider) and a least status (192, 48 units), the status takes a row of its
  own above (`data-stacked`), as compact; where the corner's row still cannot hold the chips at their least, whole chips
  are hidden (out of the tab order), the first first, the focus of one that goes to one that stays. All from measured
  widths (`--msui-stage-corner-width`, `--msui-stage-chips-least`; once a resize, and as chips or bars come and go),
  whether a message shows or not, so one coming moves no chip. Why: a message is read once and goes, a chip is still
  there after it; a corner that gave way moved the tools under the hand; a chip of a few pixels says nothing and its ✕
  still took the focus. Why measured: no grid track is "as wide as its content, at most what another leaves".
- **The bottom row stays down** (the status and its notices, the row's slots, the corner's toolbar): on the stage's
  bottom edge at every width, whatever shows or goes in it; nothing lifts it, and the corner's toolbar never moves when
  a row slot, a notice or a toast comes. What the app draws at the canvas's bottom (a scale line) may be covered at a
  narrow stage; `reserve` keeps its width clear where there is room. Why: the authors: a toolbar that jumped as a bar or
  a toast came read as broken, a scale line covered now and then does not.
- **`reserve`** (px, a value or a state; default 0): the bottom centre's width kept clear (`--msui-stage-reserve`): with
  it the `chips` column is never narrower (nor than the chips' least), and the status stops at its side of the middle or
  where the corner and that column leave it no more, the less of the two, so it never runs under what the canvas draws
  at the middle of its bottom edge (a scale line), and a wide corner never pushes the row past its edge. A corner wider
  than its side moves the clear width towards the status. Not while the status has a row of its own (compact, a bar in
  the row, `data-stacked`: one too narrow for a least status beside it): the corner's row is then the chips' up to the
  corner. Why: the stage does not know what is drawn.
- **`insets`** (a value or a state, `StageInsets`, px, each 0 when not given): what covers the stage: its four edges
  (`top`, `right`, `bottom`, `left`: docked parts over it, the content's rectangle, shell §2.1) and its bottom edge from
  each corner (`bottomLeft`, `bottomRight`: a shell's shared chrome over this pane, its port's insets). Every slot keeps
  clear (`--msui-stage-inset-*`, `--msui-stage-cover-*`): the band and the overlays inside the four, the line and the
  lead's line an edge in from them, the bottom row past the corners' covers too. The stage does not know what covers it:
  the app passes the shell's rectangle.
- **A marks layer** (`marks`, `data-msui-stage-marks`): a slot over the canvas and under every chrome slot (first in the
  ink: the line, the band, the lead, the bottom row and `overlays` paint over it), the content's rectangle wide (the
  insets apply); no `data-stage-chrome` (the docking guides keep clear of chrome, not of marks); it takes no pointer,
  nor do its marks, unless a mark sets `data-msui-hit` (it and what is in it take it). For what an act draws on the
  picture (a crop frame, a scale bar, labels at points); its children and where they lie are the app's. Why not
  `overlays`: it lies over the line and takes the pointer by its children.
- **A press keeps the key context**: the shell's rule, not the stage's (shell §2.1, The press focuses the content:
  `focusOnPress` focuses the canvas's group when it is labelled).
- **What its chrome takes** (`onStageChrome`, `StageChrome`): the line's height and the bottom row's, each with the edge
  it keeps (0 while it draws nothing), measured once a resize and told when it changed; an app gives it to its shell
  (`setStageChrome`), which keeps the content's rectangle clear of them (shell §2.1, The content share's insets). Why: a
  camera centring and a card lying over the content need the rectangle the chrome leaves, and only the stage measures
  it.
- **`toolbarShown`** (a value or a state; default shown): whether the corner's toolbar shows is the app's, from what it
  knows: a pane's status from its layout (shell §2.1: active, hovered, focused), so several stages show one toolbar. The
  stage reads no layout. Hidden, it fades out and takes no pointer; it stays in the tab order, and the focus in it shows
  it (`:focus-within`, whatever the app does: a keyboard user never works in an invisible toolbar).

## 3. Over the canvas

### 3.1 The hover label

- Lines of text or runs (`code`, `sub`, `sup`, `small`, `em`, `strong`, a link's look), written by `textContent` only: a
  label never parses markup. **The first line is the title**, plain or runs (one way: no role on a line); a line of runs
  may be an `item` (indented).
- **No `role="tooltip"`**: nothing it describes is focused (a tooltip is referenced by `aria-describedby`; the canvas
  under the pointer has no element to reference it). It is plain text while shown, out of the accessibility tree while
  hidden, and not live (it changes at pointer rate). What is hovered is said the app's way (a status `announce`).
- **Auto** (default, `hoverAt`): the corner on a roomy stage, beside the pointer on a narrow (`compactWidth`) or short
  (`shortHeight`) one: a small pane or a window, where a corner label would cover the middle of the canvas or be
  squeezed. The corner while the size is unknown (headless). **Corner**: the stage's bottom right, above the corner's
  toolbar (`--msui-hover-label-*` on the corner), its own width (the cell is as narrow as a folded toolbar); it does not
  move. **Top right** (`top-right`): the first of the top-right column (§2), below the band (`--msui-stage-top-inset`)
  and the edge, its own width; it does not move. **Cursor**: beside the pointer (`besidePointer`: right of and below it,
  on its other side on an axis that would cross the stage's edge, then kept inside the stage; never under it while it
  fits), one read (the layer's box, the label's size) and one write (two offsets as custom properties, from cached `px`
  strings) a frame, on `frames`; the layer and its box are cached, read again after the stage resizes (`observeResize`),
  anything scrolls (a capture listener on the document) or the pointer comes in; 0 B a move and its frame
  (`_test/hover-label.quick.ts`).
- It appears at once; an emptied label stays one frame (a fast move from one item to the next swaps its text in place,
  no blink), then fades out with its last text; a held button (a drag, a rotation) hides it at once; out of the
  accessibility tree while hidden. It shows only over the canvas and `data-msui-hover-source` (the band). Its listeners
  are attached once, scoped.

### 3.3 The active tool's chip

`ToolChip` (`stage.tsx`), in a stage's `overlays` (or on the toolbar line after its options, `placement: 'line'`: in the
line's flow at its height, its Done the line's 28, one line and never cut, the line's other segments yielding to it),
one for every tool (measure, clip, move): while a tool is on, its modes as a strip when it has them (the measure tool's
kinds; `onMode`), its name, what to click ("Click two points for a distance") and what it has so far ("1 of 2 picked",
live), the Escape key named as a key cap and Done (the tool's end, what it made kept), as a raised pill at the top
centre below the band, in the canvas's ink, its text whole (it wraps, never cut); its words alone a polite live region
(never the strip nor Done: controls are not read out on a change). Why over the canvas: the chip is about the clicks
there, and the bottom row's slots are what the person works on. Why one chip: a tool's state is one pattern, so every
tool says it the same way.

### 3.2 The toolbar

- `StageToolbar` is `components/toolbar` in the `corner`: its menus open **upward**, as tall as the room above (the
  stage's top to the button, less the menu's gap and the edge: `--msui-stage-menu-room`), measured once as a menu is
  about to open (a capture listener on the bar, no layout read per frame); a row wider than the corner scrolls across
  (`ScrollArea`). Only while no menu of it is open, and never for a target inside a menu (a submenu's row is a menu
  button too, and the popover the bar's descendant): measuring from a row would shrink the open menu.
- **Folded** (`collapsed`: `auto` by `StageModel.compact`, or fixed, or a state): one button whose menu lists the rows
  (`collapsedRows`): `leadRows`, then each block's shown items, a hairline between blocks; a toggle is checkable, an
  action a row, a menu a submenu led by the item's own action (`withOwnAction`, `components/toolbar`'s, also its tap
  menu's: unless a row of the menu is it by id, never by label: two actions may read the same). The rows are built as
  the menu opens (the items' current faces and states), never while it is open (rebuilt under the pointer, its submenus
  never open). The row stays mounted, hidden, inert and paused (`activity`). `auto` without `stage`: folded while the
  element it is placed in (the closest `[data-msui-stage]`, else its parent) is narrower than `StageCompactWidth` (that
  element's width, not its own: its own changes as it folds).
- **Text and icon are the app's**: `labels` (`StageToolbarLabels`, `DefaultStageToolbarLabels` English; the row's name
  is `labels.tools`, no `aria-label` beside it), `foldedIcon` (`wrench`).
- On touch a tap opens a button's menu with its own action first (`components/toolbar`'s rule).
- Its menus are the one menu level (context-menu §1, §2): a folded toolbar's submenu stays while the pointer heads into
  it across the rows between (menu aim), and opens on the side with room.

**The toolbar line** (`ToolbarLine`, in the stage's `toolbar` slot): one line over the content for an app with tools and
their options; the corner toolbar stays (an app picks the line, the corner or both, and repeats no action in each).

- **Segments in one order**, each a raised block 36 high (its buttons 28): the tool group (`tools`, a toggle group in
  groups: `tool` the active one, pressed; a `refused` one greyed with its reason, still in the arrows' order; `onTool`),
  the activity (while it holds something), the options (the subject first, then `options`: fields, each its declared
  `width`, and its row for a menu), the chip (§3.3, while a tool is on), the view at the end (`view`:
  `components/toolbar`'s items with their priority and forms; `viewRows`: rows of its View menu alone). An empty segment
  is not drawn; nothing at all with no items (the chrome under it takes its room back).
- **The chip after the options**, before the view; the one menu in the tools' place. Why: before the tools it moves them
  right as one is picked, under the pointer that picked it.
- **Every block over the stage is the line's block**: what is drawn beside or under the line uses its height, its pad,
  its edge, radius and shadow, and no surface of its own; a button inside a block is bare, never a block in a block;
  nothing that holds one cuts its edge or its shadow (`_test/toolbar-line.browser.ts` measures them). Why: blocks of
  different heights and cut edges beside each other read as a fault. So the chip's modes are bare there (no well), the
  one on drawn as a pressed tool.
- **A tool may have a menu** (`ToolbarLineTool.menu`, `badge`, `caption`, `face`: the toolbar item's own): what it works
  at (a level a click picks), under its corner mark; a press on the tool still chooses it. By default the tool is its
  icon alone, a square button as its neighbors are, the choice its `badge` (inside the button, clear of the icon: styles
  §4.1) and in its title (`face`); with a `caption`, the choice is in words, their width in the fit and followed as they
  change. Folded into the one menu (or compact's), it is the tool's submenu, led by the tool itself (`withOwnAction`).
  Why the icon by default: words widen as the choice changes, and move the tools after them.
- **The fits** (`lineFit`'s result, `data-fit` on the line): `full`; `view-menu` while some of the view is in its "View"
  menu (below `viewMenuBelow`, 800 px of free width, every view item without a priority of its own); `one-menu` once the
  tools are folded (a view item that outlasts them stays on the line beside the one menu, out of its rows), or where not
  even every item's last form fits: one menu whose face is the active tool's icon, the tools as a choice (the refused
  greyed), then the options' rows, then the view's rows; `compact` (Compact keeps four, below). The menus' rows are
  built as a menu is about to open (the items' faces now), never while one is open. A fit swaps what shows, never
  rebuilds it: every part (the tools, the options and their ⋯, the view's buttons and its menu, the one menu, the
  activity's and the subject's forms) stays mounted, shown or hidden (and inert) in one write; a focus in a part that
  goes, or on a button its toolbar hid, moves to what replaces it (its segment's other part, else the one menu, the View
  menu, the tools; the one menu's to the tools), and the ⋯ keeps its button as its count changes. Why: a refit under the
  focus dropped it on the page's body.
- **Items yield by priority, never a second line** (`lineFit`, pure, over `LineItem`s: `segment`, `priority`, `forms`,
  `widths`; `plainItems` for plain tools, fields and view buttons): each item has a ladder of forms (`full`, `icon`,
  `narrow`, `min`, `menu`: a row of its segment's ⋯, the View menu or the one menu), each form's width declared or
  measured once and kept. While the line does not fit, the item with the lowest priority that has a next form takes it,
  ties to the later item; a line that still does not fit is one menu. The defaults keep the line's order
  (`LinePriority`: fields 10 under ⋯, last first; view 20 to `icon`, then the View menu; subject 25; tools 30 to the one
  menu; activity 40): a line of plain tools, fields and view lays out as before items had priorities (a test at 13
  widths); `viewMenuBelow` still sends the view items without a priority of their own (`byWidth`) to its menu below its
  width, as built, and the fit alone places an item with its own; the chip never yields. The fit is written into a
  scratch and copied out only when it changed: a resize within a fit allocates nothing (`_test/toolbar-line.quick.ts`).
  Why by item: an app keeps its most used items longest at every width, across segments; why a copy: a batch compares a
  value set back with the one it started from.
- **Tool groups** (`tools` takes `LineToolGroup`s, `{ id, label, tools }`, as well as tools; a run of loose tools is a
  group under `labels.tools`): drawn with the toolbar's separators (`grouping: 'separators'`, one raised surface), each
  separator counted in the fit (`LineSizes.separator`); folded into the one menu, the groups are its sections (a heading
  over each, none for one group). Why: a dense app's tools read in kinds, and a menu of them keeps the kinds.
- **An activity after the tools** (`activity?: LineActivity`: `when`, `items`, `narrow`, `label`, `priority`, `keep`):
  what a tool left the person in, drawn after the tool segment only while `when` holds, its buttons with their words
  (`caption`, measured by `measureText`); it yields only to its `narrow` form (its icons; by default its items without
  their words), a step of the fit at its priority (`LinePriority.activity`, 40: after the tools fold). Its width is
  taken from the subject, which stretches (the options' block grows, the view stays at the line's end): the tools and
  the view keep their places and forms as it comes and goes while the subject has room. Ended with the focus in it (its
  own Done from the keyboard), the focus goes to the line's first button. Why after the tools: it is what a tool left
  the person in, read beside it; before them, the tools would move as it comes and goes.
- **The subject** (`subject?: LineSubject`, the line's plain prop: `count`, `label`, `focus`, `clear`, `actions`,
  `onMore`, `labels`, `minWidth` (`LineSubjectMinWidth`, 120), `icon`, `priority`, `keep`): one item at the start of the
  options segment while something is selected, the selection bar's content (`SelectionSummary`, status §2: no surface of
  its own, its buttons the line's 28, its words cut in their middle keeping their count); it stretches over the room the
  other items' forms leave, from `minWidth`, with no maximum. Inside, the bar's fit (actions drop their words, then the
  words cut). Its widths are measured as its words change (`measureText`: its words, its actions' with theirs, its ✕ and
  ⋯), never read from the page; its priority (`LinePriority.subject`, 25) decides when it falls to `minWidth`, then to
  its `icon` form: one button, the count its badge (`formatCount`, short), its menu the actions then Clear, and its ⋯.
  Cleared with the focus in it, the focus goes to the line's first button. The line draws it from the prop (its part,
  `subjectPart`, in `toolbar-line-subject.tsx`): an app gives the selection's content, never builds the item. Why one
  part: the bar and the line say a selection one way.
- **The subject's empty form** (`LineSubject.empty`: `view`, `width`, `minWidth`, `icon`): what is drawn while nothing
  is selected (a path of what is worked in), in the subject's place, under its priority and in its forms: its `width` (a
  value or a state), down to `minWidth`, then `icon`, a toolbar item whose menu holds the rest. It is its declared width
  at most: only a selection stretches. Its content is bare in the options' block, its buttons the line's 28
  (`--msui-button-height`). The focus in the form that goes is handed on in the segment. Why declared: the fit never
  reads the page. Why one place: the line says what a click acts on, selected or not.
- **Compact keeps four** (`StageModel.compact`, fit `compact`): the items kept (`keep: 'compact'`, the default of the
  activity and the subject) stay in their last form on the line (the activity narrow, the subject's icon with its ⋯),
  with the active tool alone of the tools, and the rest goes to the view's one menu (the tools as a choice, in their
  sections, then the options, then the view's rows: drawn whenever a tool or a field is not on the line); with neither
  activity nor subject kept, the line is one menu whose face is the active tool's icon, as without kept items. A focus
  on a tool it hides goes to the active one. Why: a narrow stage keeps what the person is doing and what it acts on, one
  press from the rest.
- **Contributions that come and go** (`Contributions<T>` and `Items<T>`, `contribution-list.ts`, the package's: the
  shell's points take the same shape): `register(...items): () => void`, `items` the reactive list of every
  registration's, in order; the undo takes away exactly the entries it added (once; again is nothing; the same item
  registered twice stays for the other). Each of the line's lists (`tools` and their groups, `options`, `view`,
  `viewRows`: the View menu's rows alone) takes `Items<T>`, a list, a reactive list or a `Contributions`. A module that
  registers nothing draws nothing (never a greyed control); a line whose points hold nothing draws nothing. Each of the
  line's toolbars draws a block an item, made once for it and kept while it stays (a separator only before a group's
  first, named block): an item that stays keeps its button and the focus on it as others come and go; a focused item
  that goes (its undo, the activity ended, the subject cleared) hands the focus to its neighbour in its segment (the
  button now at its place, else the one before), else the line's first button. The activity and the subject are one item
  each, given by the app; their states (`when`, `count`) make them come and go. Why: a module adds its controls only
  when it loads, and the person's place survives it.
- **Measured where it is drawn**: the line's and the subject's words are measured in the line's theme
  (`measureText(…, at)`, at the line), the fonts read again once a layout write (`forgetFonts`). Nothing is measured or
  fitted before the line is in the page (it is told by the flush after it is drawn, before the first paint; appended by
  its host later, by its first resize), so a mount's and a remount's first fit is its theme's. Why: a part made per
  mount that measured before it knew its theme fitted its first frame by the page's tokens
  (`_test/toolbar-line-fonts.test.tsx`).
- **Measured once a write or a resize, never per frame** (`ToolbarLineModel`): the free width (the line's own plus its
  edges, by one `ResizeObserver`, or the app's `width`: the shell's rectangle) and the chip's width (measured as it
  resizes); the fields' widths are declared. A pointer frame over the stage allocates nothing and refits nothing
  (`_test/toolbar-line.quick.ts`). Why: a line that measured its items per frame would cost on the hot path, and one
  that measured what it draws would fold back and forth.
- **Idle**: the stage's (§2, Idle); the line has no wait of its own.
- **Text**: `labels` (`ToolbarLineLabels`, `DefaultToolbarLineLabels` English: `tools`, `options`, `view`, `more(n)`,
  `menu`).

### 3.4 The tools

`stageTools({ tool, mode, hit })` (`stage-tools.ts`), a stage's `tools`: the tool on (`StagePressTool`) answers each
press on the canvas. Its modes, hint and status are its chip's (§3.3).

- **A claim** (`StageClaim`): `down(press, mode)` returns what it takes (`move`, `up`, `cancel`), or nothing, and the
  canvas has the press. Generic over what a press hits, the app's, in its own terms; nothing here knows a camera or a
  document. Why: a tool of the app and the canvas under it both drag, and only the tool knows which press is whose.
- **The press** (`StagePress`): its point (px from the stage's corner, not clamped: a drag leaves the stage), button,
  modifiers, pointer type, `hit()` (asked once; may be a promise: a claim never waits for it) and `signal`, aborted as
  the claim is cancelled. Why: a pick on the GPU answers later, and what comes after a cancel must change nothing.
- **Offered first**: in the capture phase on the canvas's box. Claimed, the canvas gets none of its pointer, mouse,
  touch, click or context menu events until its release, a cancelled one's too (on the window also, where a canvas
  follows its drags); a canvas that takes keys takes the focus. Why: a Mol\* canvas listens to mouse and touch events,
  so a claim by pointer events alone would turn its camera, and a cancelled drag's release would read as a click. The
  guard (`press-guard.ts`) listens only while a press is kept, so a move costs nothing otherwise; a mouse release lost
  outside the window ends it at the first move with no button, or the page would never hear a mouse move again.
- **`move` begins past the slop** (4 px; a finger 10) and `up` says whether it was a click; a modifier pressed or let go
  during the drag repeats the last `move` with it.
- **A move's samples** (`StageMove`: the pointer with `time`, the event's `timeStamp`, and `samples`, `StageSample` x, y
  and time): every position the pointer passed through since the last move told, oldest first, the last the move's own
  point: the event's coalesced ones (`getCoalescedEvents`; none, the event itself), and with the first move the ones the
  slop held back (a click has none). A position the one before was is no sample again (a release where the last move
  was), and a modifier's repeat has none. Why: a browser lands a frame's moves as one event, so a tool that lays a
  stroke (paint, a lasso, a freehand path) drawn from the moves alone cuts its curves into chords, and starts it 4 px
  from the press; it lands each move's samples as one batch. A tool that reads the point sees what it saw.
- **The canvas keeps** the other buttons (`buttons`, default the main one) and the wheel, during a claim too. A second
  finger cancels the claim and the canvas has both. Why: a pinch is the camera's.
- **Outside a drag**: `hover(at)` once a frame, ended (`undefined`) as the pointer leaves or a drag begins; `cursor`, a
  value or a state, over the canvas's own.
- **Space held, the canvas has the press**, whatever the tool (`passing`): held only with the pointer or the focus on
  the canvas, never from a field or a control, and only while a tool takes presses. A tap is the app's key, told again
  at its release; a hold with a press in it runs nothing; a blur ends it. Why: an app may play or pause with it.
- **What cancels**: Escape (the drag's alone, `dragEscape`, dom §6; the next one is the app's ladder's, whose rung ends
  the tool), another tool or mode, the stage's end, `cancel()`. A cancelled drag leaves nothing behind: that is the
  tool's part.
- **`keyboard` is required**: the tool's path from the keyboard, or what does the same when it has none; the canvas's
  description while it is on (§2, The canvas's keys). Why: a drag alone shuts the keyboard out, and unsaid nobody
  notices.
- A tool that works by clicks needs none of it: with no `down` every press is the canvas's.

## 4. The empty stage and the splash

- `EmptyStage` shows while `StageModel.mark` is not `gone`: the app's mark (`Stage`'s `emptyMark`, given whether the
  stage is compact, rendered again when that changes). **None by default**: the stage is a base and names no brand
  (nothing shows; the wait and `quiet` still run). The Mol\* glass is opt in, `GlassEmptyMark` in a module the stage
  does not import (an app without it does not bundle the glass). It fades in slowly and out over `markFadeOutMs`
  (`--msui-stage-mark-out`, `data-phase`). Only the mark takes the pointer.
- `GlassSplash` is the glass wordmark large (`components/logo/glass.ts`, travel 1, the splash's gathering;
  `data-msui-splash`): one canvas sized for its pieces; it assembles each time it shows (its scope becomes active),
  leans under the pointer, shatters on a press and gathers again. It asks for frames only while something moves, never
  at rest, never while hidden (scope paused) or off screen (`IntersectionObserver`: what was to come is asked for when
  it is back). Reduced motion (followed as it changes: on, the word whole and still at once) or no 2D canvas: one still
  frame. Glass only: other fields come with their own spec.
- **The glass reads the page only at changes**: its colors (CSS probes) and pixel ratio as it shows and again on a theme
  switch (`onThemeChange`) or a ratio change (a `resolution` query for the ratio now), one frame drawn then; the
  pointer's box as numbers, read as the pointer comes in and again after a scroll or a resize. A move or a frame
  allocates nothing. Its name is `labels.mark` (`WordmarkLabels`: the word it draws).

## 5. Several stages

A stage is one canvas; several stages are the shell's (shell §2.1): stage views in the main area's region, each with its
own `StageModel` and slots, so nothing here changes for a split. The pane a person works in is the shell's `activePane`;
whether a toolbar is per stage or shared over the main area is the app's. The stage draws no grid of panes of its own; a
pane's label goes in its lead (`PaneLabel`, shell §2.1), as the line's block.

## 6. Placeholders

- `StagePlaceholder` (a stand-in scene: three clusters of shaded spheres, SVG) and `BandPlaceholder` (lettered boxes
  under a ruler, a selection, the hovered column written once a frame) stand in for a canvas and a band in stories and
  tests; they feed the model's hover lines in generic words (`standInLines`: "Item 12 · Group B"; `bandLines`). The
  stories never load a real canvas. Stand-ins are not the library's: not published (`exports` null, left out of
  `files`); stories and tests import them by relative path.

## API

| Part                      | Props and members                                                                                                                                                                                                                                                                                             |
| ------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Stage`                   | `toolbar`, `top`, `lead`, `topRight`, `status`, `row`, `corner`, `overlays`; `insets` (`StageInsets`)                                                                                                                                                                                                         |
| `stageTools`              | `tool`, `mode`, `hit`; `StageTools`: `claimed`, `passing`, `cancel()`; `StagePressTool`, `StagePress`, `StageClaim`, `StagePointer`                                                                                                                                                                           |
| `ToolbarLine`             | `stage`, `tools` (tools or `LineToolGroup`s), `tool`, `onTool`, `toolsPriority`, `activity` (`LineActivity`), `subject` (`LineSubject`), `options`, `view`, `viewRows`, `chip`, `viewMenuBelow`, `idleHideMs`, `width`, `labels`; a list point takes `Items<T>` (a list, a reactive list, `Contributions<T>`) |
| `ToolbarLineModel`        | `layout`, `fits`; `setFree`, `setChip`, `setItems`, `dispose`                                                                                                                                                                                                                                                 |
| `LineSubject`             | `ToolbarLine.subject`'s content (above); `empty` (`LineSubjectEmpty`); `LineSubjectMinWidth` (120); `toolbar-line-subject.tsx`, re-exported by `toolbar-line.tsx`                                                                                                                                             |
| `Contributions<T>`        | `contribution-list.ts`: `register(...items)` returns its undo; `items`; `Items<T>`, `itemsOf`                                                                                                                                                                                                                 |
| `lineFit`                 | `LineWidths` (`items`: `LineItem`s) in, `LineLayout` (`fit`, `shown`, `steps`) out; `LinePriority`, `plainItems`, `LineSizes`, `ToolbarLineViewMenuBelow` (800)                                                                                                                                               |
| `CornerStack`             | `parts` (`CornerPart`: `id`, `view`, `when`), `own`, `max` (`CornerStackMax`, 2), `corner`, `labels`                                                                                                                                                                                                          |
| `relayHover(from, stage)` | returns its disposer                                                                                                                                                                                                                                                                                          |
| `StageLabels`             | `more(n)` ("N more"), `fewer` ("Fewer"), `fold`, `unfold`, `close` (a card's); `DefaultStageLabels`                                                                                                                                                                                                           |
| `ToolbarLineLabels`       | `tools`, `options`, `view`, `more(n)` ("N more options"), `menu` ("Tools and options"), `activity` ("Activity")                                                                                                                                                                                               |

## Tests

`_test/`: the model and the ink in plain Node (`stage-model.test.ts`, fake timers), the line's fit and idle hide
(`toolbar-line-model.test.ts`), a line without priorities pinned at 13 widths (`toolbar-line-pinned.test.ts`), items by
priority (`toolbar-line-priority.test.ts`, a seeded property: no width at which an item yielded while one before it had
a next form); the views in jsdom (`stage`, `stage-slots` (the insets, the lines at a narrow width, the Slots story),
`hover-label`, `relay-hover` (frames faked), `toolbar`, `toolbar-line` (the fits, the story's width through the keymap),
`toolbar-line-items` (tool groups, the activity, the subject, compact keeps four, contributions, the By priority story),
`corner-stack`, `placeholders`; `components/splash/_test`, `components/logo/_test`), axe over the stage's states (empty
with the mark, loaded with the toolbar, a dark band, the label at the cursor); the CSS rules a test cannot see in jsdom
read from the generated module. `test:perf`: `hover-label.quick.ts` (a cursor move and its frame, with the layer
invalidated now and then; a corner move with holds: 0 B); `toolbar-line.quick.ts` (a pointer frame over the stage with
the stage's idle wait told: 0 B, no refit; a resize within a fit: 0 B).
