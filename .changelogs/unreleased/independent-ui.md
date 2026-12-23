## Core

- Integer ids past 2^53 stay exact in `@molstar/core/repr`: bare digits read as a bigint in text, addresses and JSON (a
  whole float past 2^53 is written with an exponent, `{ "$number": "1e+20" }` in JSON). An `integer` param refuses one,
  `long: true` takes ids, and a union picks the member that keeps them exact
- A column of 64-bit ids (`uint64`) in the tree's typed columns, read and written by every codec
- `round` lies in `util/number` and `NumericSlider` in `util/numeric-slider` too, for a page that takes them alone

## IO

- [Breaking] `parseCryoEtDataPortalNdjson` returns an error with the line's number for a line that is not JSON, where it
  threw a `SyntaxError`

### Migration

Code that caught the throw of `parseCryoEtDataPortalNdjson` checks the result's `isError`.

## Model

- Particle lists of an mmCIF or PetWorld assembly read without their targets skip the targets' sites (1M atoms: 113 → 79
  ms)

## Engine

- [5.x] Fix an error when a focused structure changes in a plugin without a canvas

## Workspace and tooling

- `version:check` refuses a dependency cycle of any kind, dev dependencies included, but those it names with a reason
  (the headless engine's WebGPU tests)

## Seq\*

- Long integer ids are compared, filtered, ordered and shown by their digits
- `(item :id 7)` finds a row whose id is 7 or `"7"`, also in a list that holds longer ids
- The navigator's window and the rail take the theme's or the host's accent
- A ring's ruler labels stand clear of its ticks and of the rings; where a ring is too small for them, the data has the
  room
- A ligand's name on the ruler stays in its pill
- The canvas follows the blue and high contrast themes, and a host's own colors; an export is never drawn in forced
  colors
- Panning and zooming a sequence on its gene, and hovering the rail, allocate less
- A sequence that came from a source is said by its name, in what is read aloud, on cards and in exports, not by its id
- A header's menu is titled with what it is about
- A whole number on a ribbon's card is shown whole
- The keys panel lists keys and gestures as caps in the shared card; a header's buttons take Home and End and keep the
  focus as they are redrawn; a legend's layers menu has a title
- Legends come at once and wait for no other layer's slow source; the hover card stays under an open menu

## Struct\*

- A background color picked in Settings is kept, black in a light theme included: undone, redone and saved with the
  session; a session saved with a background color of its own opens with it, instead of the theme's
- Settings shows the canvas's true background color
- Stop pressed while an animation is starting stops it; the state tree's Cancel says why it cannot run while a cell is
  being added
- The log's line about a slow undo names the step undone
- Escape gives a dragged crop back, a crop can be begun by keys, and an image too large for WebP or JPEG is refused
  before it renders
- Long messages wrap, their buttons keep their words, and they open their log entry; a running task's pill opens History
  at its row
- A key changed in Help shows in every tip and menu; camera buttons say why they are grey
- M (measure) is a key like the others: it can be changed, works over the canvas and says why it cannot start; hints on
  buttons show the changed keys; Escape in the command menu closes only the menu
- The axes and the scale line stand clear of the selection bar, and messages start beside the axes; exported images are
  as before
- While a clip is drawn, the wheel, a pinch and the right button work the view between strokes; Space moves the camera
- The measure bar's modes and Done are one even row of buttons, and the focus stays on the mode chosen by an arrow key
- A volume alone is framed where it is drawn, moved or instanced; a view's header buttons are one size
- The sequence strip's Fold no longer covers the end of the ruler; on a narrow screen the names of the tabs are apart
- In high contrast the controls over the canvas are in high contrast too
- The command search finds a representation by its type ("spacefill"); commands that are on are checked; one that cannot
  run says why; an extension's command asks for what it needs at its first pick too
- A drag on any field is one undo step; Escape in mid-drag gives the value back, in the scene and the selection too. The
  model, a symmetry's radius, the density's radius, component options and a membrane's opacity follow the drag; a
  transfer function follows when it rests
- A drag through models says one line in the log, at its end
- A command cancelled while its code loads ends at once and changes nothing
- A production build writes the UI's styles compactly

## UI

- `mountUi` (`elements/mount`) puts content in an element of a page with the styles, a theme and tips, and takes it off
  again; the README starts with an example. Tokens set on that element restyle all of it, what floats from it too
- `Table` tells the row under the pointer or the focus (`onOver`); `FloatingCard` takes `folds`; a menu's `danger` row
  looks it; `CommandManager` needs no `formats`; a table, a card and the status line load no icon set
- `react`: `UiPart` shows any part in a React page, `useValueState` gives it a value React holds, `useScopeEffect`
  installs keys and tooltips; `UiElementHost` keeps its class. Example: `examples/ui-react`
- Buttons, menus, toolbars, status actions, footers and the rail take one `Action`: words and a `run`, or a command by
  name, which shows the command's title, icon, key, state and reason, kept current (`whenChanged` names what a command's
  `when` reads). A press waits for what runs; the same one pressed again is refused, and a refused Undo closes no form
- `TextInput` takes a `gesture`: what is typed is one undo step; `ListSelection`: a disabled row is taken by no press,
  toggle or range; `UiPart` takes React children as a part's content
- `picture/` (sizes by name, print size, formats, a crop's box; no DOM) and `Crop`, a crop over any picture by mouse,
  touch and keys
- Nothing opens under a pointer that did not move: toolbar menus, submenus, tips, a message's hold (`input/rest`)
- `rootKeys` (`commands/root-keys`): an app's keys and the order of Escape in one function; of several apps on a page
  only the one in use answers; a letter key works from a focused row or tab
- Commands say what they take as plain fields (`commands/fields`); for `ParamDefinition`, a manager gets
  `readParam: paramField` (`forms/param-fields`)
- `Glyph` draws one icon (`components/icon/lucide/<name>`) without the set; the package declares its `sideEffects`, so a
  page loads the parts it takes
- Themes: `@molstar/ui/styles/theme` has the list, the names, which are dark and a kept choice (`themeStore`);
  `watchTheme` and `watchTokens` tell when an element's theme changed, a host's own colors included, with one watcher a
  page; `styles/drawing` reads tokens as colors for a canvas
- Muted text holds 4.5:1 on every fill, in every theme
- Commands: a run gets the same arguments from a menu, a key, a button, a host or a script; a search ranks whole words
  first and shows scattered letters only when nothing fits better; `on` says whether a toggle is on; `catalogue()` lists
  every command as data (what it takes, what is required, why it cannot run); a person's refused run is said once;
  `manager.load(id)` loads a command's part; undo and redo take the app's own ids
- Fields: `Slider`, `Interval`, `ChoiceRow`, `FactList` and `FactRow`; a unit and "several values" on number and color
  fields; one edit (`fieldEdit`) for everything a drag changes: one step, taken back by Escape or a lost pointer, right
  with an app that applies values late. Escape gives back a half-typed number
- Compact layout: the first tap on a tab opens its sheet
- A hidden view placed at its own place shows
- A command preset's values reach commands without a form
- Command search puts whole words first, then a word's start, letters together, scattered letters
- Find shows "Nothing found." and a group's true count
- Menus, tips, popovers, lists and the command menu under its button follow what they open from and close with it, one
  menu a button, with mouse, touch, pen and keys; a greyed menu row says why on itself
- Command menu: one search box for commands and things found, which says only what answered the typed text, a slow or
  failed source too; `FindSource.listed`, `findMode` as a state, `labels` for every word; `LazyMenu` shows a field while
  the menu's code loads; the list ends at a whole row, inside its stage
- Status: `taskWaitMs`, `onTask` and `showTask`: a task shown after a while, its pill leads to its row; the log's
  entries are read whole (`LogModel.read`), arrow keys go between rows; Escape gives the focus back
- Text that does not fit ends after a whole word, then "…", and what trails a name goes first (`CutText`, `CutLine`,
  `CutMiddle`, `wholeWords`); the whole is shown by hover, keyboard focus or a held press
- A combination of keys reads left to right in right-to-left pages: key help, menus, captions, tips
- Right to left, columns docked `over` leave the free room on the correct side
- A button, a tree, a select or the command menu brings no icon set: it loads when a name needs it, or an app imports
  `components/icon/set`. `registerIcons`: an app's glyph under a name of the set is drawn for it
- `ScrollArea`: everything that scrolls has one bar, never over text, right to left too
- `ShellOptions.parts`: a shell loads and draws only the parts it takes (`standardParts()` for all) or an app's own
  (`ShellPart`, with its view and styles); what a missing part would do is refused with that reason, and a stored layout
  keeps what it had of it. Hidden views can be put back without a rail
- `ShellModel.hold`: a change of the layout for a while (a tour, a focus): released, it gives back what it changed but
  what someone moved since; several at once, never saved, no undo step
- `ShellModel.onChange` tells each change of the layout once, and who made it; `ShellModel.act` joins several in one
- A narrow shell's bar: names never run together, every button is wide enough for a finger, the rest are under More
- A view reopens where it was left (docked or floating, its rectangle, a band's edge, mode, order and size) until the
  layout is reset (`ShellLayout.places`)
- Pushing bands lie around every pane of the main area, which fit inside them, and `ShellModel.paneRects` gives each
  pane's rectangle; `band.bare` is a band without the shell's look; `ShellOptions.windowCorners` opens windows in free
  corners
- A count stands beside a tab's name; what the shell draws to press is at least 24 px
- A band's Fold and menu lie over no content of a band
- `ItemLine`: one line of items by priority, each with its forms (full, icon, in the menu), on a stage or anywhere
- `stageTools`: a tool that draws on the canvas, with a pen's pressure; Space gives the camera back, also right after a
  click on the tool's button; the camera holds still while a stroke is down
- `CornerStack`: what stands in a corner of the stage, stacked by one rule; `Stage` tells what its bottom row covers
  (`onDrawnRaise`)
- A tool's bar over the canvas (`ToolChip`) is one row of equal buttons; a segmented strip can stand without its well
  (`bare`)
- `BindingGroups` lists keys and gestures by what they do
- `FloatingCard`: a card with a title, Fold and Close over any content, without the shell
- An action footer's second action works while the first is busy
- Screen readers get the right names of shortcuts with plus and Escape
- Text is measured in its own font inside a shadow root

## Extensions: Video Export

- `@molstar/video-export-extension/frames` encodes an app's own frames (a canvas, an `ImageBitmap`, a `VideoFrame`,
  bytes) as a video with no viewer (`encodeFrames`, `openVideo`); it says which settings it could not use (`unused`) and
  closes the frames given to it when asked (`closeFrames`)
- Every peer but `@molstar/core` is optional; the README lists what each entry needs
