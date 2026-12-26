# Mol\* UI stage: the specification

`@molstar/ui/stage/*` (`packages/ui/core/src/stage/`): the app's main area as a stage. The app draws its canvas (a WebGL
canvas, an SVG, a document); the stage lays the chrome over it (a band on top, a lead, the bottom bar, the hover label,
the empty mark) in the canvas's ink. Its sizes follow the foundations (`styles §8`); the shell places it as its `main`.
An app with tools and their options puts them in the toolbar line over its content (§2, §3.2). Code comments cite this
spec's sections (`stage §2`). The code is the truth for how.

| File                        | What                                                                                                        |
| --------------------------- | ----------------------------------------------------------------------------------------------------------- |
| `canvas-ink.ts`             | `luminance`, `themeForColor`, `inkIn`, `inkForColor`: the chrome's theme by color (§2)                      |
| `stage-model.ts`            | `StageModel` (§1)                                                                                           |
| `stage.tsx`                 | `Stage`: the layers and slots, what it measures, the pointer rules (§2); `ToolChip` (§3.3)                  |
| `toolbar.tsx`               | `StageToolbar`, `collapsedRows` (§3.2)                                                                      |
| `toolbar-line.tsx`          | `ToolbarLine`: a line of items (item-line) on a stage (§3.2)                                                |
| `line-items.tsx`            | `subjectItem`, `chipItem`: the selection and the tool's chip as its items (§3.2)                            |
| `stage-drawn.ts`            | `raiseDrawn`, `StageDrawn`, `DrawnRaise`: what the canvas draws at its bottom edge, clear of the row (§2)   |
| `stage-canvas.ts`           | `stageCanvas`: the canvas box of an element's stage, to focus (§2); `StageCanvas`: its selector             |
| `stage-tools.ts`            | `stageTools`: a tool's claim on a press, kept from the canvas (§3.4)                                        |
| `stage-labels.ts`           | `StageLabels`, `DefaultStageLabels`: the stage's words, without the stage (§2)                              |
| `empty-stage.tsx`           | `EmptyStage` (§4)                                                                                           |
| `../styles/theme-change.ts` | `onThemeChange`: a theme switch around an element (§2 Ink, §4)                                              |
| `_stories/placeholders.tsx` | `StagePlaceholder` (a stand-in scene), `BandPlaceholder`: stand-ins for stories and tests, unpublished (§6) |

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
  plays as it shows plays again; the next wait starts then. Why in the model: headless, the same states follow (with
  fake timers in tests).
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
  text wraps, never cut by its own line: a cut pill read whole; a status message wraps upwards, status §2), the first
  item first (the bottom row: the status, then the oldest row slot; the lead's column before the top-right column). The
  corner, the chip and the hover label never yield; the top-right column never cuts (it scrolls, a `ScrollArea`, in its
  column, which ends above the bottom row: its height measured once a resize, `--msui-stage-bottom-height`); the band is
  cut at the content's width. While the line draws anything the chrome under it starts past it
  (`--msui-stage-toolbar-room`, by `:has`). Why one line each: slots on different lines never compete for one width, and
  a slot that wrapped ran under the next.
- **The lead stacks** (`lead`): its items one over another (a playback deck over a frames bar), each one line cut on its
  own to the column (an ellipsis, whole on hover, marked as a line's are), the column yielding to the top-right column
  beside it. Why: an app's lead holds several bars at once, and side by side the first was cut to nothing.
- **A card** (`FloatingCard`, card §1) is the last item of the lead, under the toolbar line and any deck. Why: the top
  left has one owner, so nothing is placed by hand over something else.
  - The lead's line is a size container (the card's width is a share of the stage) and the lead is as high as the room
    above the bottom row: the card alone shrinks in it, its body the lead's one exception to a line cut.
  - The app gives it the stage's: `startsFolded={stage.compact}` (at 420 px the open card covers half the stage),
    `refocus={stageCanvas}`, and `ref={staysWhileIdle}` while it is read, not worked.
- **A block beside or under the line** (`StageBlock`, `StageBlockWords`, `components/stage-block`; a deck, a pane's
  label): the line's block (§3.2), its buttons and a toolbar in it bare. Why one part: the app draws no surface of its
  own over the stage.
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
  - An item that stays (`data-msui-stage-stays`, `staysWhileIdle`: a caption's card) keeps its place, and so do the
    faded ones: nothing moves as idle comes or goes.
- **The top-right column** (`topRight`, `data-msui-stage-top-right`): below the band and the edge, one column at the
  right edge of the lead's line: the hover label first while it is at the top right, then the app's (legends), each its
  own width. Stacked, never overlapping: what is under the label moves down while it shows, and up once it has faded (it
  leaves the flow after the fade). Why: two things in one corner, each placed on its own, would cover each other.
- **A corner's contributed parts** (a legend, a folded band's button) are a `CornerStack` (`components/corner-stack`),
  its words `StageLabels.more(n)` and `fewer`; the app gives `max` 1 while compact.
- **An element outside the stage** (a band above it, a pane of its own) drives the stage's hover label by `relayHover`
  (`components/hover-label`, hover-label §2).
- **The bottom line** (`--msui-stage-bottom-line`, a toolbar block's height, 40): the row's slots, the selection's bar
  (as high as it) and a part in `chips` that is no list of chips are centred on it, level with the toolbar. Why: set on
  one bottom edge, parts of three heights have three middles.
- **The bottom row's slots** (`row`, `StageModel.row`, `showInRow(id, shown)`): what the person works on that shares the
  bottom row (a selection bar, a playback chip), one slot each, side by side before the corner's toolbar, in the order
  they came (the newest nearest the toolbar; shown again, last). Why: what comes never moves what is there, and the
  newest is nearest the tools that act on it.
- **Ink** (`inkForColor`): the chrome's theme is the canvas's, by its color's WCAG luminance at 0.179 (where black and
  white text contrast equally): `dark` chrome on a dark canvas, `contrast` there while the UI around the stage is in
  high contrast (`setUiTheme`, told by the view once placed, at each measure and at each switch). Why high contrast too:
  a person who asks for it needs it over the canvas as much as beside it, and its accent is one; why not on a light
  canvas: its colors are for a dark one. Why the canvas's and not the UI's: the UI theme says nothing about what the app
  draws; a light toolbar on a black canvas is lost. The app's color is kept as given (`--msui-stage-color`), and shared
  with the shell's main area the stage sits in, which paints it: what shows past the stage (a closed panel's room before
  the canvas follows, the panes beside it, a band's) is the canvas, never the shell's gray (the author: "the main part
  of the shell should have the same background as the canvas"); written once placed and at each measure (a move), taken
  back when the stage goes; the model parses hex, `rgb()`/`hsl()` (numbers or percentages, an alpha), the CSS names and
  `transparent`. What it cannot read (`oklch()`, `var()`) or a color not opaque (alpha below 1) is `resolved: false`
  (light, headless); the view then asks the CSS engine: the stage's computed background (`resolveColors`, styles §1.1)
  composited over each background behind it up to the first opaque one (source over in sRGB, as CSS blends; past the
  last, white). Why: never a white stage for a color the app meant, and a nearly transparent black is the page's color,
  not black. It resolves once per color, and again only on a theme switch around the stage (`onThemeChange`:
  `data-msui-theme` on it or an ancestor, `prefers-color-scheme`; not its own ink's), while the color is unresolved: a
  `var()` follows the theme, and a few style reads at a switch cost nothing between them.
- **The canvas's keys** (`canvasLabel`, `canvasScope`, `canvasKeys`, `canvasRole`): an app whose canvas takes keys names
  it, and the canvas box is then a `group` in the tab order (`aria-roledescription` "Canvas" by default; an app names
  its own, "3D view", its name the label, a state followed: what is loaded), `data-msui-scope` the keymap's scope of its
  keys (so a key pressed with the focus on it runs the canvas's commands, as with the pointer over it) and
  `aria-keyshortcuts` those keys; its focus ring is inside the stage, from the keyboard only. Unlabelled, the box takes
  no focus (an app whose canvas names itself). Why: without it a keyboard never reached the canvas's keys (they ran only
  with the pointer over it).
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
  a row slot, a notice or a toast comes. What the canvas draws at its bottom goes out of the row's way, never the row
  out of its (`drawn`, below). Why: the authors: a toolbar that jumped as a bar or a toast came read as broken.
- **What the canvas draws at the bottom** (`drawn`: a size at the `left`, the `middle`, the `right` of its bottom edge:
  a camera's axes, a scale line; `onDrawnRaise`): the status starts past what is at the left
  (`--msui-stage-drawn-left`), and the stage tells how far up each goes so that nothing of the row lies over it
  (`raiseDrawn`, pure: the lowest free place), at once and as that changes, measured once a resize, never a frame. The
  app draws it there. The hover label raises nothing. Why the status beside and not under: a message comes and goes, and
  the axes would jump with each; a bar stays while the person works on it.
- **`reserve`** (px, a value or a state; default 0): the bottom centre's width kept (`--msui-stage-reserve`): with it
  the `chips` column is never narrower (nor than the chips' least), and the status stops at its side of the middle or
  where the corner and that column leave it no more, the less of the two, so no message moves what is at the middle, and
  a wide corner never pushes the row past its edge. A corner wider than its side moves the middle towards the status.
  While the status has a row of its own (compact, a bar in the row, `data-stacked`: one too narrow for a least status
  beside it) the corner's row is the chips' up to the corner; a part there that is no list of chips (a `ScaleBar`, as
  wide as `reserve`) stays at the row's middle, or as near it as the corner leaves, past what the canvas draws at the
  left. Why: a selection's bar comes and goes in the corner, and the scale would jump to the row's start with each.
- **What is read over the canvas has a surface or a halo**: a message and a task the toolbar's surface, centred on the
  bottom line (`--msui-status-*`, status §2); a `ScaleBar`, which has no surface of its own, a halo of the canvas's
  color (`--msui-scale-bar-edge`, scale-bar §2). Why: the picture has any color, the text's own included.
- **`insets`** (a value or a state, `StageInsets`, px, each 0 when not given): what covers the stage: its four edges
  (`top`, `right`, `bottom`, `left`: docked parts over it, the content's rectangle, shell §2.1) and its bottom edge from
  each corner (`bottomLeft`, `bottomRight`: a shell's shared chrome over this pane, its port's insets), its top from the
  right one (`topRight`: the shell's corner; the toolbar line and the lead's line end before it). Every slot keeps clear
  (`--msui-stage-inset-*`, `--msui-stage-cover-*`): the band and the overlays inside the four, the line and the lead's
  line an edge in from them, the bottom row past the corners' covers too. The stage does not know what covers it: the
  app passes the shell's rectangle.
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

The stage draws the hover label (`components/hover-label`, hover-label §1) of its model's lines (`setHover`) and says
where it is (`hoverPlacement`).

- **Auto** (default, `hoverAt`): the corner on a roomy stage, beside the pointer on a narrow (`compactWidth`) or short
  (`shortHeight`) one: a small pane or a window, where a corner label would cover the middle of the canvas or be
  squeezed. The corner while the size is unknown (headless). **Corner**: the stage's bottom right, above the bottom bar,
  a message on a row of its own too (`--msui-hover-label-*` on the corner; its offset parent is the bar), so the label
  never covers the status line's buttons; its own width (the cell is as narrow as a folded toolbar). **Top right**
  (`top-right`): the first of the top-right column (§2), below the band (`--msui-stage-top-inset`) and the edge, its own
  width; it does not move. **Cursor**: beside the pointer (hover-label §1).
- **The app's own** (`hoverLabel`): drawn in the stage's place for it, given the model; at the pointer it stands in the
  corner (following the pointer is the label's own code). `null`: none.

### 3.3 The active tool's chip

`ToolChip` (`stage.tsx`), in a stage's `overlays` (or on the toolbar line after its options, `placement: 'line'`: in the
line's flow at its height, its Done the line's 28, one line and never cut, the line's other segments yielding to it),
one for every tool (measure, clip, move): while a tool is on, its modes as a strip when it has them (the measure tool's
kinds; `onMode`), its name, what to click ("Click two points for a distance") and what it has so far ("1 of 2 picked",
live), the Escape key named as a key cap and Done (the tool's end, what it made kept), as a raised pill at the top
centre below the band, in the canvas's ink, its text whole (it wraps, never cut); its words alone a polite live region
(never the strip nor Done: controls are not read out on a change). It stays while a tool is on, what it says followed in
place (only another list of modes is another strip). Why: built again at a change of mode, it dropped the focus of who
chose it by an arrow key. **One surface, one row of buttons**: the modes are a bare strip (styles §5), Done as high
(28), as round and padded as they are, concentric with the chip, whose pad is the same all round (`--msui-surface-pad`);
the words start 12 in, and 16 from the modes. On a line only its place differs, never its look. Why: a well in the pill,
a raised segment in the well and a smaller Done were three nested boxes, with other insets at each end. Why over the
canvas: the chip is about the clicks there, and the bottom row's slots are what the person works on. Why one chip: a
tool's state is one pattern, so every tool says it the same way.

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
  is `labels.tools`, no `aria-label` beside it), `foldedIcon` (`wrench`) and `foldedLabel` (`labels.folded`), each a
  state: what is on in the toolbar the button holds.
- On touch a tap opens a button's menu with its own action first (`components/toolbar`'s rule).
- Its menus are the one menu level (context-menu §1, §2): a folded toolbar's submenu stays while the pointer heads into
  it across the rows between (menu aim), and opens on the side with room.

**The toolbar line** (`ToolbarLine`, in the stage's `toolbar` slot): a line of items (item-line), compact while the
stage is, for an app with tools and their options; the corner toolbar stays (an app picks the line, the corner or both,
and repeats no action in each). What stands on it, in what order and what yields first is the app's list; the stories'
app (`_stories/drawing-line.tsx`) has tools, what a tool left the person in, the selection, the tool's fields, its chip
and a view.

- **What is drawn beside or under the line** uses its height (36, its buttons 28), its pad, its edge, radius and shadow,
  and no surface of its own; nothing that holds a block cuts its edge or its shadow (`_test/toolbar-line.browser.ts`
  measures them). So the chip's modes are bare there (no well), the one on drawn as a pressed tool.
- **The chip** (`chipItem`: §3.3's, while a tool is on) never yields and draws its own surface. It stands after the
  tools and what they act on: before them it would move them as one is picked, under the pointer that picked it.
- **A tool with a choice** has it in its menu and on its icon (`badge`), so it stays as square as its neighbors; in
  words (`caption`) it moves the tools after it as it changes.
- **The selection** (`subjectItem(LineSubject)`: `count`, `label`, `focus`, `clear`, `actions`, `onMore`, `labels`,
  `minWidth` (`LineSubjectMinWidth`, 120), `icon`): the selection bar's content (`SelectionSummary`, status §2) as an
  item: it stretches over the room the others leave, its words cut in their middle keeping their count, down to
  `minWidth`; then its icon, the count beside it (`formatCount`, short), its menu the actions then Clear, and its ⋯. It
  is kept on a compact line and never leaves it. Why one part: the bar and the line say a selection one way.
- **With nothing selected, its `empty`** (`view`, `width`, `minWidth`, `icon`: a path of what is worked in) stands in
  its place in the same forms, its told width at most. Why one place: the line says what a click acts on, selected or
  not.
- **Idle**: the stage's (§2, Idle); the line has no wait of its own.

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
- **A move's samples** (`StageMove`: the pointer with `time`, the event's `timeStamp`, `pressure`, and `samples`, each a
  `StageSample`: x, y, time and pressure; the press is one too, a stroke's first): every position the pointer passed
  through since the last move told, oldest first, the last the move's own point: the event's coalesced ones
  (`getCoalescedEvents`; none, the event itself), and with the first move the ones the slop held back (a click has
  none). The one before again (its place and its pressure: a release where the last move was) is no sample, and a
  modifier's repeat has none. Why: a browser lands a frame's moves as one event, so a tool that lays a stroke (paint, a
  lasso, a freehand path) drawn from the moves alone cuts its curves into chords, and starts it 4 px from the press; it
  lands each move's samples as one batch. A tool that reads the point sees what it saw.
- **`pressure`** is the event's, 0 to 1: a pen's own, 0.5 from what measures none; harder in place is a sample; a
  release's sample keeps the last one's. Why: a stroke as wide as its pen presses, whose end is not a point.
- **What a tool draws** (`draw`): SVG content in the stage's points, in the canvas's ink, over the whole canvas and
  under the marks and every slot, while the tool is on; no pointer, hidden from a reader. Why the tool's: a lasso is one
  value an app gives, its press and its line together (the story `Lasso`).
- **A finger and a pen draw as a mouse does**: while a tool takes presses the canvas has `touch-action: none`. Why: the
  browser reads it as the press starts, and would pan the page and cancel the drag.
- **The canvas keeps** the other buttons (`buttons`, default the main one), and the wheel between claims. During one it
  gets neither a wheel nor a trackpad's pinch: the camera holds still. Why: the tool's points are the canvas's, read at
  the release (a clip's two corners); a zoom between them would cut elsewhere than what was drawn. A second finger
  cancels the claim and the canvas has both. Why: a pinch is the camera's.
- **Outside a drag**: `hover(at)` once a frame, ended (`undefined`) as the pointer leaves or a drag begins; `cursor`, a
  value or a state, over the canvas's own.
- **Space held, the canvas has the press**, whatever the tool (`passing`): held only with the pointer or the focus on
  the canvas, and only while a tool takes presses; never from a field, a menu or a control the keyboard focused. A
  control a press left the focus on (the button that armed the tool) does not have it, nor is it pressed. A tap is the
  app's key, told again at its release; a hold with a press in it runs nothing; a blur ends it. Why: an app may play or
  pause with it.
- **What cancels**: Escape (the drag's alone, `dragEscape`, dom §6; the next one is the app's ladder's, whose rung ends
  the tool), another tool or mode, the stage's end, `cancel()`. A cancelled drag leaves nothing behind: that is the
  tool's part.
- **`keyboard` is required**: the tool's path from the keyboard, or what does the same when it has none; the canvas's
  description while it is on (§2, The canvas's keys). Why: a drag alone shuts the keyboard out, and unsaid nobody
  notices.
- A tool that works by clicks needs none of it: with no `down` every press is the canvas's.

## 4. The empty stage

- `EmptyStage` shows while `StageModel.mark` is not `gone`: the app's mark (`Stage`'s `emptyMark`, given whether the
  stage is compact, rendered again when that changes). **None by default**: the stage is a base and names no brand
  (nothing shows; the wait and `quiet` still run). It fades in slowly and out over `markFadeOutMs`
  (`--msui-stage-mark-out`, `data-phase`). Only the mark takes the pointer.

## 5. Several stages

A stage is one canvas; several stages are the shell's (shell §2.1): stage views in the main area's region, each with its
own `StageModel` and slots, so nothing here changes for a split. The pane a person works in is the shell's `activePane`;
whether a toolbar is per stage or shared over the main area is the app's. The stage draws no grid of panes of its own; a
pane's label goes in its lead (`PaneLabel`, shell §2.1), as the line's block.

## 6. Placeholders

- `StagePlaceholder` (a stand-in scene: three clusters of shaded spheres, SVG) and `BandPlaceholder` (lettered boxes
  under a ruler, a selection, the hovered column written once a frame) stand in for a canvas and a band in stories and
  tests; they feed the model's hover lines in generic words (`standInLines`: "Item 12 · Group B"; `bandLines`). The
  stories never load a real canvas. Stand-ins are not the library's: they live with the stories, unpublished.

## API

| Part               | Props and members                                                                                                                                            |
| ------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `Stage`            | `toolbar`, `top`, `lead`, `topRight`, `status`, `row`, `corner`, `overlays`; `insets` (`StageInsets`); `drawn` (`StageDrawn`), `onDrawnRaise` (`DrawnRaise`) |
| `stageTools`       | `tool`, `mode`, `hit`; `StageTools`: `claimed`, `passing`, `cancel()`; `StagePressTool`, `StagePress`, `StageClaim`, `StagePointer`, `StageSample`           |
| `ToolbarLine`      | `stage`, then `ItemLine`'s (item-line §1); `chipItem`, `subjectItem` make items of it                                                                        |
| `LineSubject`      | `subjectItem`'s content (above); `empty` (`LineSubjectEmpty`); `LineSubjectMinWidth` (120)                                                                   |
| `Contributions<T>` | `contribution-list.ts`: `register(...items)` returns its undo; `items`; `Items<T>`, `itemsOf`                                                                |
| `StageLabels`      | `CornerStackLabels`' `more(n)` and `fewer`; `DefaultStageLabels`                                                                                             |

## Tests

`_test/`: the model and the ink in plain Node (`stage-model.test.ts`, fake timers); the views in jsdom (`stage`,
`stage-slots` (the insets, the lines at a narrow width, the Slots story), `relay-hover` (frames faked), `toolbar`,
`toolbar-line` (the fits, the story's width through the keymap), `toolbar-line-items` (the drawing app's line: tool
groups, the activity, the subject, what compact keeps, contributions, the By priority story), `placeholders`), axe over
the stage's states (empty with the mark, loaded with the toolbar, a dark band, the label at the cursor); the CSS rules a
test cannot see in jsdom read from the generated module. `test:perf`: `hover-label.quick.ts` (a cursor move and its
frame, with the layer invalidated now and then; a corner move with holds: 0 B). The line's fit has its own (item-line).
