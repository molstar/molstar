# Draft: views over and in place of the content, the grid, marks on the canvas, strips with a header (amends shell D4–D7, D10)

Amends [shell](../../../design/shell.md) D4 (views placed on the stage), D5 (homes), D6 (the stage's chrome slots),
D7 (views registered after mount) and D10 (bands). Needs U4, U6, U9, U14, U23, U24, U25, U29, U31, U39
([inventory](inventory.md)).

## Intent

An app with one picture in its main area keeps one line over whatever is shown there: a view laid over the content
without a frame, a view put in the content's place, two or four stages side by side under docked parts. Its strips
along the content's edges are few, each with a header that opens, switches and closes the strips of its edge. Marks an
act draws on the picture lie under the chrome. Parts that come with what is open come back where they were.

## Precedents

- Maps apps' layers over the map: taken, an overlay has no frame; its control lives on the map's bar.
- Photoshop's and Figma's contextual bars: taken, the thing in focus puts its name and close on the shared bar.
- VS Code's editor groups and a 2 × 2 layout: taken, a grid made in one act over the area the side bars leave.
- IGV's and genome browsers' track headers: taken, a strip's name and its own controls on one line at its top; the
  strips of an edge listed in one menu.
- Browser tab strips on narrow screens: taken, few open at once; opening one more puts the oldest away, not off.

## Decision

- **S1. A frameless over** (`ShellViewDef.placements.overFrame?: 'frame' | 'none'`, default `frame`). With `none` the
  over host draws the view's body alone in the content's rectangle (`contentRect`, inset by `--msui-stage-edge`): no
  raised frame, no header, no ✕ (`KeptFrame` with `head: 'none'`), the content not dimmed (`--msui-stage-over-dim`
  applies to framed views). Escape removes it (keys K2's rung), as `place(ref, 'off')` does. A property of the view,
  not of a `place` call: how a view is drawn over the content does not change between two placements.
- **S2. The over view's item on the line** (`overItem(shell, labels?)`, `shell/placement-items.ts`): one `ToolbarItem`
  for the view that is over (absent with none): its face the view's icon and title (cut by its form, toolbar line L1);
  a press opens the view's menu (the placements by `placementRows`, the view's own rows by its `menu`); a trailing ✕
  places it off ("Close <title>", `ShellLabels.closeOver`). Offered for a framed view too; the app puts it where it
  wants, as it does `placementItem`.
- **S3. A replace that keeps the content's chrome** (`ShellViewDef.placements.replaceKeeps?: 'none' | 'chrome'`,
  default `none`). With `chrome`, `place(ref, 'replace')` draws the view in the content's share over the content's
  ground, and the stage's line, its status row and its bands stay over it (the content's picture paused under it, its
  chrome live); the content pane is not maximized away. Escape and `off` give the content back.
- **S4. The content share's insets** (`ShellModel.contentInsets: ReadonlyState<StageInsets>`): the distances from the
  main area's edges to the content's rectangle, merged with the content port's covers (the bands over it, the two
  bottom covers): one value for the stage's `insets`. Under `beside` it is the content port's insets; under `over` the
  docked parts and the panes beside the content are in it; under S3 it is the replacing view's.
- **S5. A grid over the free rectangle** (`arrangeGrid` and `grid(refs, shape)`): under `docking: 'over'` the cells are
  even over the free rectangle (the docked parts' share left out), not the main area; `grid(refs, '2x1' | '1x2' |
  '2x2')` places the views as the cells in one call and one undo step, the content first. Each cell a stage of its
  own: the app composes a stage per cell.
- **S6. A marks layer** (`Stage.marks`): a slot over the canvas and under every chrome slot, the content's rectangle
  wide (the stage's insets apply), taking no pointer (`pointer-events: none`) unless a mark sets `data-msui-hit`; for
  what an act draws on the picture (a crop frame, a scale bar, labels at points). Its children are the app's; where a
  mark lies on the picture (a projection) is the app's.
- **S7. A placed view's size by side** (`region.size?: number | Partial<Record<StageSide, number>>`): a side's size
  where given, else the one number, else 40 % of the free rectangle along that side.
- **S8. A cap on open bands per edge** (`ShellOptions.band.maxOpen?: MaybeReactive<Partial<Record<Edge, number>>>`,
  default none): opening a band at an edge that shows `maxOpen` folds the one at that edge opened first (by the
  session's order of opening). `place`'s result says it: `{ ok: true, changed, folded?: ViewRef[] }`. A lower cap folds
  the oldest at once.
- **S9. A band's header** (`ShellViewDef.band.header?: BandHeader`, default none: the little chrome as built): one line
  at the band's top: the view's icon and name, the words it adds (`header.subtitle`, a state); the band's own controls
  (`header.controls(): Child`, the view's); then at the right the edge's bands as one icon menu (every band that may lie
  at that edge, ticked while open: a row opens or folds it), the band's fold (to the header line, its body away) and
  its close (hidden in place, docking L2). With a header, the end chrome's fold is not drawn and the band's folded form
  is its header line, not a corner button.
- **S10. Order by state** (`ShellViewDef.order?: MaybeReactive<number>`): a change moves the view's tab and rail button
  among its group's and nothing else (the active view, the fold, the sizes stay). A view whose `visible` turns false
  leaves its group closed over its gap and comes back at its place, its fold, size and body (its scroll) kept: a test
  pins each.
- **S11. A press keeps the key context**: a press on the canvas focuses the canvas's group when the app names it
  (`canvasLabel`), so its scope's keys run at once; a press elsewhere in the stage leaves the focus where it is.

## Defaults

- A frameless over view: its body edge to edge of the content's rectangle inset by the stage edge, the content under it
  undimmed; its line item "<icon> <title> ▾ ✕" at full form, "<icon> ▾ ✕" at icon form, one row with a submenu in the
  line's menu.
- A replace that keeps chrome: the view on the content's ground, the line, the status row and the bands over it.
- A 2 × 2 grid under `over`: four equal cells of the free rectangle, hairlines between them.
- A band header: 28 px, the name at the body type, the subtitle muted, controls the view's, the edge menu, fold and
  close as 24 px icon buttons at the right; folded, the header line alone.

**Mocks**: `Design/Mocks/Over and in place` (a fake content of dots; a view "Map" over it framed and frameless; the
same view in place with the line and two bands kept; the docking toggled with two docked panes to show the insets; a
2 × 2 grid) and `Design/Mocks/Strips with headers` (three bands at the top with headers, a cap of two, the edge menu),
played at GATE 1, deleted by each lane's merge. **Precedent**: a maps app's overlay layer; a genome browser's track
headers.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `placements.overFrame` | `frame` | the over view as built | a `place` option (rejected) |
| `placements.replaceKeeps` | `none` | the replace as built | |
| `band.maxOpen` | none | | 2 at the top and bottom on a short screen (an app's) |
| `band.header` | none | the little chrome as built | |
| `region.size` | one number | | by side |

## Rejected alternatives

- `frame: false` as a `place` option: two calls could draw one view two ways.
- The over view's controls inside its body: the body would draw the shell's rows.
- A cap that refuses the band asked for: the person asked for it; folding the oldest keeps both one press away.
- Marks in `overlays`: `overlays` lies over the line and takes the pointer by its children; marks lie under the chrome.

## Consequences

- `OverHost` reads `overFrame`; `data-dimmed` only when framed. The region's replace has a second form (S3).
- `PlaceResult` gains `folded`; `ShellLabels` gains `closeOver(title)`, the band header's labels.
- `arrangeGrid` reads the free rectangle under `over` (a fault fixed: a 2 × 2 under `over` came out unequal).
- Struct\*'s viewer: none of these unless asked (its placements, bands and grid unchanged; a test of its grid under
  `beside` stays).

## Tensions

- A replace that keeps the chrome against a maximize: the chrome is the content's, so the view is drawn in the
  content's share, not the region's whole.
- A frameless view's edge against the content: its body draws its own edge.

## In the specs

| Decision | Where |
|---|---|
| S1–S3, S5, S7 | shell › 2.1 Placements |
| S4 | shell › 2.1 Docking; stage › 2 The stage |
| S6, S11 | stage › 2 The stage |
| S8, S9 | shell › 2.1 Bands |
| S10 | shell › 2 Visible flags |
