# Review: slice-5's second round

The author's review of the merged slice (the author, 2026-12-01: "collecting review feedback again, there will be more
stuff. maybe collect in a "review.md" file for this slice and then we categorize the fixes and decide if to fix them
here or in the next slice?"). Collected first; once the review is done, every entry gets a category and a decision:
**here** (slice-5, a fix lane) or **next** (slice-6's input).

Entries as `feedback.md` › How to add an entry:
`- <where> — saw: <what> — expected: <what> — <blocker | major | minor | polish> [— <screenshot>] — decision: <here | next | open>`

## Entries

### Scene

- Scene › Extras, a row's eye (Density, Unit cell) — saw: the eye sits where ⋯ would be on a row without a ⋯ menu, not
  in the eye's column of the other rows (Cartoon's eye) — expected: the eye always in the same column, whether or not
  the row has ⋯ — minor — shots/review-scene-extras-eye.png — decision: open
- Scene › Extras › Unit cell — saw: no properties (the inspector has nothing to set) — expected: v5's properties:
  Opacity, Quality, Ref (Model), Attachment (Corner), Advanced Options — major — shots/review-unit-cell-v5-params.png —
  decision: open
- Scene, the tree's section — saw: the last row (Unit cell) flush against the divider above the inspector — expected:
  padding at the bottom of the tree — polish — shots/review-scene-extras-eye.png — decision: open
- Scene, the tree's height (1CBS, a short tree) — saw: the tree hugs its rows and the inspector ("Pick a row to see it
  here.") takes the rest of the panel — expected: the tree has a minimum height (the author: "the scene tree should have
  a minimal height"); revisits SHELL's "Scene's tree hugs its rows" (decided at Gate 1) — minor —
  shots/review-scene-tree-min-height.png — decision: open

### Selection

- Selection › Measure, the kind icons (distance, angle, dihedral, label, orientation, plane) — saw: small glyphs in
  their buttons — expected: larger icons, the size of Clipping's Cut shapes (the author: "maybe same size as in
  clipping?"; one shared icon-strip size) — shots/review-clipping-cut-icons.png as the reference — minor —
  shots/review-measure-icons.png — decision: open

### Scene: the representation's form

- Scene › a representation › the form's Type (1TQN, Polymer) — saw: Molecular surface picked in the type strip, but the
  Type menu lists only Cartoon, Ball & Stick, Spacefill, Non-covalent Interactions; v5's other types (Putty, Backbone,
  Gaussian surface, Point, Line, Carbohydrate, Ellipsoid, Label, Orientation, Plane, Gaussian volume) are absent —
  expected: v5's list, the current type always in it — major — shots/review-repr-type-menu.png — decision: open
- Scene › a representation › the form's Color theme — saw: Atom Property, Chain Property (Chain Id, Entity Id),
  Miscellaneous, Symmetry — expected: v5's whole list (Chain Instance, Entity Source, Model Index, Polymer Chain Id,
  Residue Property, …) — major — shots/review-color-theme-v6.png, shots/review-color-theme-v5.png — decision: open. The
  author: "is the registry set up correctly?"
  - **Diagnosis (the orchestrator, 2026-12-01; read, not yet proven by a test)**: the registries are set up as designed.
    Representation types and color themes load on first use, to keep the bundle small: `LazyRepresentations`,
    `LazyThemes` and `engine-themes.ts` (plugin › Themes › On demand). But the form is built from the transform cell's
    own `definition` (`scene.read-node`), which is the engine's param definition. That definition lists only what is
    registered at that moment, so a type or theme that hasn't loaded yet never appears. Molecular surface is likely
    missing for a second reason: the inspector makes its form once, from the first inspection's definition
    (`scene-inspector.ts` ~168), and keeps it after the type changes. The swatches and the Styles view are right because
    they read the themes catalog (`themes.choices`, with `look.load-themes` for the engine's others); the full form
    never does. The engine composition also has no on-demand entry for most of v5's types (Putty, Backbone, Point, …),
    so they can't be reached at all.
  - **Fix direction**: the form's `type` and `colorTheme` options come from the plugin's catalog: every type and theme,
    lazy ones listed by name. Picking one registers it first (`ensureLookNames`), then updates. The inspector rebuilds
    its form when the definition changes. v5's missing types get on-demand entries. Per `fixes-fit-architecture`:
    through the themes model and the look registry, never a list kept in the view.

- The grouped select menu (the form's Color theme; ui's select with categories) — saw: the category headers (Atom
  Property, Chain Property, Miscellaneous, Symmetry) look like the options: the same size and weight, only greyer, no
  rule or inset between them, so "the categories merge with the options" and the menu is hard to navigate — expected:
  categories clearly apart from options (a small uppercase or muted header, the options indented under it, a rule or gap
  between groups); a long list searchable — minor — shots/review-grouped-select-menu.png — decision: open. One shared
  pattern in `@molstar/ui`'s select, used by every grouped menu (`ui-fixes-as-common-patterns`).

### State tree

- State tree › the picked node's inspector (1TQN, Molecular Surface) — saw: the Parameters well starts right under the
  node's header ("Molecular Surface representation"), with no gap between them — expected: the header's spacing as in
  Scene's inspector, a gap before the well — polish — shots/review-state-tree-inspector-gap.png — decision: open. Its
  Type menu does list Molecular Surface: this form reads the cell as it is now, unlike Scene's (see the entry above).
- State tree, the first open after the app starts (1TQN loaded) — saw: the panel empty; after a page reload it shows the
  tree — expected: the tree on the first open — major — decision: open. The author: "do we have a problem with lazy
  loading things?" Lead (not yet reproduced): the panel is a lazy chunk (`loadStateTreePage`, `state-tree-view.ts:14`).
  If it only listens for changes and never reads the tree as it is when it mounts, it shows nothing until something
  changes. After a reload the chunk is cached and loads before the structure, so it catches the load's events. To be
  checked together with the form above: both read state that something else filled before they existed.

### The sequence band

- The sequence band, unobserved residues (1TQN, ~261–268, the dashed loop in the canvas) — saw: their columns are bare
  black, which reads as a gap in the band rather than as residues — expected: a grey background on unobserved residues
  (the author: "unobserved residues should have gray background maybe?"), so the range stays readable and selectable —
  minor, question — shots/review-band-unobserved.webp — decision: open

- Scene › Sequence › Style (Tracks, Text, Compact) — saw: Compact is a third style beside Text — expected: Compact is an
  option of Text (Text chosen, then a Compact toggle or row height under it), two styles: Tracks and Text (the author:
  "the compact version should be option of "text", not a separate category") — minor —
  shots/review-sequence-style-compact.png — decision: open

- The sequence band, the chain names on the ruler (a many-chain entry: A, B, C … O) — saw: the names sit higher than the
  residue numbers (not on their baseline) and in a larger font — expected: aligned with the numbers vertically, a
  smaller bold font (the author: "maybe smaller and bold instead?") — minor — shots/review-band-chain-labels.png —
  decision: open

### The selection's mark

- The selection's color (1TQN amber, 1JJ2 violet) — the author: "what determines selection color? why is it yellow for
  1tqn and purple for 1jj2?"; then: "the selection and highlight color should be configurable options (this is a
  property on canvas), why are we changing them like this?" — **major, an unrecorded design choice** —
  shots/review-mark-color-116.webp, -117.webp — decision: **an option** (the author, 2026-12-01: "for the adaptive
  marking color: maybe make this an option again then?").
  - **The cause**: `selection/mark.ts` (lane SELECT-3, `2a6fae3e0`, 2026-11-27) samples the colors the selected atoms
    are drawn in and, when the canvas's select color's hue is within 60° of any of them, draws the mark in amber, sky
    blue, orange red or violet instead, over the canvas's props (`models.canvas.shownMark`, never saved). 1TQN's
    teal-green cartoon fails green, so amber; 1JJ2's many chain colors fail all four, so violet, the farthest apart. The
    motive in its comments ("green on green") is in no walk entry or author decision: an agent's choice, never put to
    the author.
  - **What is wrong**: the select color is the canvas's property (Settings › Marking), and the mark silently replaces
    it; a person who sets it doesn't get it. The edge color too (darkened from the replacement), and the tint is dropped
    on a colored selection.
  - **Decided: an option.** Adaptive marking becomes a setting beside the colors (Settings › Marking, e.g. "Adapt the
    selection color to contrast"); off, the mark is the canvas's `selectColor`, `selectEdgeColor` and `highlightColor`
    exactly as set. Default: off, so a set color is what is drawn (the author, 2026-12-01: "Yes, off by default").
    Through the look's props, never beside them (`fixes-fit-architecture`); the spec's Marks section says so.

### The sequence band and the model: unobserved residues

- The band, hovering an unobserved residue (1TQN's dashed loop; 1JJ2) — saw: no label — expected: a hover label (the
  residue's name and number, "unobserved") — major, design — decision: open. The author: "we might have to introduce
  "Sequence loci" for this, which would be a change in "model". maybe we have enough info to design this based on what
  Seq* has to make the translations seamless?" What is there now: Seq*'s translation (`structure-syncing.mdx`,
  `seq/core/src/structure/units.ts`) cuts unobserved positions ("Unobserved residues are never sent"; EC-118, nothing to
  light), and the model's loci are atoms, so an unobserved residue has no loci to hover. A design (model's `_spec`): a
  sequence loci (entity, chain, operator, sequence positions; the label from the entity's sequence), made by the band
  and by Seq*'s translation, read by the hover label and the selection (an unobserved residue selectable as a position,
  lighting nothing in 3D). Decided: a separate PR, not slice-6 (the author, 2026-12-01: "let's wait for this. will make this as a fully separate PR. this is a big change and need careful review.").

- The sequence band, clicking a selected range (1TQN ~115–125) — saw: it takes two clicks to deselect it — expected: one
  click toggles it, as a click on the structure does — major — shots/review-band-click-toggle.png — decision: open
- The sequence band, a click on an unselected residue — saw: it replaces the selection — expected: additive by default,
  as on the structure (a click adds, a click on a selected one removes) (the author: "the sequence selection should also
  be "additive by default" so it behaves the same way as on the strucutre") — major — decision: open. One gesture model
  for the canvas and the band, through the selection model (`fixes-fit-architecture`).

- The sequence panel, resized taller — saw: below the band the panel shows a different background (a grey area in dark,
  beige in light) than the band's — expected: one background for the whole panel — minor —
  shots/review-band-resize-bg-dark.webp, shots/review-band-light.webp — decision: open
- The sequence band's wells in dark mode — saw: the wells (the ruler, the tracks) hardly stand apart from the
  background; light mode is better — expected: dark wells with the contrast light has (a token, `@molstar/ui`'s
  surfaces) — minor — shots/review-band-wells-dark.png — decision: open
- The sequence band's chain name on the ruler ("A") in light mode — saw: badly placed, off the numbers' line (the entry
  above on the chain names, seen in both themes) — minor — shots/review-band-light.webp — decision: open, with the chain
  names entry
- The sequence panel's resize bar — expected: a double-click auto-sizes the panel to its content (the author: "maybe
  also allow "double click" on the resize bar to auto-size?"); one shared pattern for every resize bar (the side panel's
  too) — minor — decision: open

### The camera's transitions

- The camera, Reset and Orient (1TQN) — saw: right after the load, Reset then Orient snaps; after a few more moves,
  alternating Reset and Orient, it starts animating (the author: "sometimes the camera should animate, but just snaps";
  "quite common") — expected: every command's move animates (`config.camera.transition`), from the first — **major** —
  decision: open. Repro: load 1TQN; Reset the camera; Orient (snaps); move the camera, alternate Reset and Orient a few
  times (it animates). Likely the same cause as Snapshots' Play ("the camera's transition only sometimes", above): one
  investigation for both. What the command path does (`features/camera/index.ts`): every move goes through `duration()`
  (the config's, 0 only under the device's reduced motion) into the engine's camera manager; so the snap is decided
  below, in the engine (`Canvas3D`'s transitions, `requestCameraReset`), or by a state after the load (a first view
  attached, `takePending` at 0 ms; the scene's bounds settling). Not reproduced yet; first a failing test that runs
  Reset then Orient on a fresh load and checks a transition ran.

### Snapshots and Story

- Snapshots, a row (1CBS, three snapshots) — saw: clicking a row doesn't select it, and ⋯ More can't be reached by
  selecting the row ("it's still not possible to click on a row in the snapshots panel and select ... FFS!") — expected:
  a click selects the row (the inspector below shows it) and ⋯ works — **blocker, a failed fix**: SHELL's item 5 ("a
  snapshot selectable, ⋯ More working") was reported done and merged (`03d38dde9`); neither the lane's look nor mine
  clicked a real row — shots/review-snapshots-row-select.png — decision: open
- Snapshots, Play — saw: playback still jumps from snapshot to snapshot, the camera's transition only sometimes —
  expected: every step animated (the camera's transition, as v5) — **major, a failed fix**: SHELL's item 5 ("the
  camera's transition on play") — decision: open
- Story, the counter "3 / 48" — saw: plain text; the only way to reach the nth snapshot is stepping — expected: the
  counter opens a popover to go straight to any snapshot (a list or a number) — major — shots/review-story-counter.png —
  decision: open
- Snapshots, the thumbnail view with no thumbnails (an MVS story, 48 snapshots) — saw: an empty column where the
  thumbnails go, the text pushed right — expected: a placeholder tile (the snapshot's number or an icon) — minor —
  shots/review-snapshots-thumbnail-view.png — decision: open

### The status toast

- The status toast ("Loaded 1TQN", "Polymer shown as Molecular Surface", with Undo) — saw: the countdown bar under the
  message runs right up to the Undo button, with no gap; it reads as an underline, out of step with the button —
  expected: a better-styled section (the author: "wonder if there is a way to style this section better?") — minor,
  question — shots/review-toast-bar-loaded.png, shots/review-toast-bar-shown-as.png — decision: **(b), decided**
  (below). Options that were weigh: (a) message and Undo as one pill, the bar along the pill's bottom edge, under both;
  (b) no bar, the countdown as a thin ring or fill on the Undo button; (c) no countdown shown, the toast fading at its
  end. A shared `@molstar/ui` toast pattern, mocked before it is built.
  - **Decided (the author, 2026-12-01)**: "i am thinking the bar is too disruptive. maybe do this as a border around
    undo? and make it subtle?": no bar under the message; the countdown is a subtle border running around the Undo
    button. — shots/review-toast-bar-symmetry.png
- The status toast's duration — saw: 5 s for every action — expected: shorter for most actions (the author: "5s is
  prolly too much for most actions") — minor — decision: open. Proposed: about 3 s by default, longer where the message
  is long or the step is costly to redo (a load, a removal); hovering the toast holds it.

### Scene › Extras: Assembly symmetry

- Scene › Extras › Assembly symmetry (an icosahedral entry, I) — saw: three states and three clicks: the row "From RCSB
  PDB" with a Fetch line under it; picking it opens an inspector that says "show the axes, or fetch them now" with a
  second Fetch; after fetching, "1 symmetry" with a Symmetry picker, still hidden; then the eye shows "I axes". Fetch is
  misplaced (a line of its own under the row) and "too many states for this one" — expected: one action: the eye (or
  "Show") fetches the data and shows the axes in one click, its description saying it will fetch; the Symmetry picker
  once there is more than one — major — shots/review-assembly-symmetry-120.png, -121.png, -122.png — decision: open.
  Revisits SHELL's item 9 ("PAE's compact body: the action alone") as applied here.

### Export and Snapshots: the state server

- Export › Upload to the state server (and Snapshots' Share) — saw: a card with two unlabelled fields and Upload —
  expected: not offered in the Struct* viewer for now (the author, 2026-12-01: "i am thinking we don't support the
  "state server" for struct viewer for now.") — **decided: remove from the viewer** —
  shots/review-state-server-upload.png. Where it is: the plugin's `session.upload` command (`features/export/files.ts`,
  `config.session.stateServer`), the Export card, Snapshots' Share (`snapshots-model.ts` ~401). The viewer drops the
  card and Share; whether the plugin's command goes too (or stays, unused, for another app) is to settle at sorting. A
  v5-fidelity exception, by the author's decision: recorded in the viewer's `_spec`.

### The command menu: Preset

- Command menu › Preset, the live preview (moving through the list previews the preset on the canvas, the menu dimmed
  over it) — the author: "i still think this is a very confusing UX. i think we should disable the preview mode for now
  and just keep the command bar normal." — **decided: preview off** (the menu stays a plain command bar: pick and run,
  no canvas preview); revisits COMMANDS' item 6 ("Preset's preview only after a move") — major —
  shots/review-preset-preview.png. Whether the preview code stays behind a flag or goes is to settle at sorting.
- Command menu › Preset, the items' icons — saw: small colored thumbnails of each preset, which tell nothing at this
  size — expected: "standard" icons, monochrome glyphs as the other commands use (the author: "these colored ones don't
  give any info at this size anyway") — **decided** — minor — shots/review-preset-menu.png

### Menus: submenus

- Every menu with a submenu (the view menu › Controls) — saw: moving the pointer toward the open submenu along a
  diagonal crosses the items between, which switches or closes it; only a move exactly along the opened item's row
  reaches it — expected: the submenu kept open while the pointer heads toward it: a hidden triangle from the pointer to
  the submenu's near corners ("menu aim", as Linear does), the switch to another item only once the pointer stops or
  leaves that triangle — major — shots/review-submenu-aim.png — decision: open. One shared pattern in `@molstar/ui`'s
  menu, so every submenu gets it.

### Interaction patterns (Linear's UX tricks)

The author asked for "other linear UX tricks we could use"; picked (the author, 2026-12-01: "yes, add them with those
four picks"). Each one shared pattern in `@molstar/ui`, used by every view (`ui-fixes-as-common-patterns`).

- **Picked**, decision: open (here or next):
  - Menus open on press: menus and ⋯ open on `pointerdown`; drag onto an item and release runs it (one gesture, not two
    clicks).
  - Tooltips instant after the first: once one has shown, the next ones in a toolbar appear with no delay (the stage
    tools, Measure, the rail).
  - Arrow keys in lists: ↑/↓ through Scene, State tree and Snapshots rows; Enter opens a row, Space shows or hides it
    (with Snapshots' row selection, above).
  - Right-click = ⋯: right-clicking a row (Scene, State tree, Snapshots) opens the same menu as its ⋯.
- **Not picked, kept for later** (decision: next or never):
  - Type to jump in an open menu (long lists such as Color theme).
  - A row's shortcut shown in every menu item and tooltip (ours do in places).
  - Two-key shortcuts (`G` then `S` Scene, `G` then `T` State tree).
  - Focus rings for the keyboard only (`:focus-visible`).
  - The command menu scoped to the selection (its actions first).
  - Shift-click ranges and ⌘-click in lists.
  - Peek: hold Space on a snapshot or preset to preview it, release to go back.
  - The change shown before it settles (the eye, renames, reorders; the Entities eye that rebuilds).

### Settings

- Settings › Search settings — saw: the search field scrolls away with the content — expected: sticky at the top of the
  panel while the settings scroll (the author: "search settings should be sticky?"); Scene's and the State tree's
  filters likewise, one shared panel pattern — minor — shots/review-settings-search.png,
  shots/review-settings-search-scrolled.png — decision: open

### PyMOL / VMD console

- Console, `set transparency, 1.0, sele` and `set cartoon_transparency, 1, sele` (1TQN) — saw: "Made 164 atoms 0%
  transparent" (0.5 gives 50 %) — expected: 1 is fully transparent (PyMOL's scale), "100% transparent" — major —
  decision: open (found at the item-8 look, 2026-12-01)

### Marking

- (done) A hidden residue's outline — configurable: `marking.markInvisible` (`d2a7702d2`), Settings › Marking.

### The test suites

- The struct viewer's and Seq*'s tests (unit and layout) — the author, 2026-12-01: "we should reconcile the test suite …
  a lot of the tests are temporary dev scaffold … we should really be able to test everything under a minute (or even
  faster) on the quick lane … perf and memory … should be "dev time" tests when we touch the code related to the
  viewer." — major, process — decision: open.
  - **Measured (2026-12-01, this laptop, 8 workers)**: Struct* quick lane 2,243 tests in 238 files, 29 s wall (126 s of
    file time: viewer 80 s, plugin 45 s); the slowest files are the viewer's DOM tests (`scene-view` 11 s, `home-view`,
    `selection-view`, `sequence-view` 5 s each); 61 tests over 300 ms, 10 over 1 s. Seq* quick lane 8.6k tests, 36 s
    wall; but `packages/seq` as a filter also matches the old Seq* (`packages/sequences`, ~3.7k tests, ~78 s of file
    time), which the struct viewer doesn't use (it depends on `@molstar/seqx-viewer` only). The layout check, not a
    lane: 915 pages, ~21 min a full run. The merge checks ran all of it at every lane.
  - **Proposed**: (1) the quick lane's budget: Struct* and Seq* (next) under 30 s wall together, one package's own under
    10 s; (2) every test file classified: a contract (cites its spec section; kept), a fixed bug's regression (folded
    into its contract test, or deleted where covered), a lane's scaffold (deleted, with `dbg.tmp.mjs`), slow by waste
    (fixed: a fixture once per file, no remount per test), slow by nature (medium, a quick representative kept); (3) the
    layout check as a quick smoke (a few pages per view, under a minute) on the quick lane, the full sweep a dev-time
    tool run at a slice's close; (4) perf and heap stay opt-in dev-time tiers (`test:perf`, `test:heap`), run when the
    hot paths are touched; (5) the merge checks filter `packages/seq/` exactly, the old Seq* only when it is touched.

  - **The deeper point (the author, 2026-12-01)**: "what i am alluding to too are the 30m-1h test runs we had during the
    development of this … we always end up in this place where we just keep accumulating tests and then the development
    slows to a crawl." Why the runs were 30–60 min: the merge checks (`merge-checks-3.sh`) ran every package's tests
    (core, plugin, io, ui, extensions, struct, the app), the medium lane, both tsc passes, the build and the full layout
    sweep (~21 min), once in each lane and again at the merge, with three lanes contending; and every lane added tests,
    none removed any. Proposed loop rules (to `loop.md` once decided): **scoped checks** (a lane runs the touched
    packages and `--filter`s the touched views; the merge reruns what the lane's diff touches; the wide run once, at a
    slice's close); **a time budget** (the quick lane's wall time recorded at each merge, as the sizes are; a breach is
    a finding); **tests replace, not pile up** (a one-bug test extends the behaviour's contract test, or is deleted at
    the merge's review); **a prune at every slice's close**.

## How the review checks a fix

The failed fixes above were checked by reading or by a scripted look; a look in the app now clicks every control the
entry names, in a fresh tab, as the author would.

## Categories

(After the review: entries grouped by the lane that would fix them, each with here / next.)
