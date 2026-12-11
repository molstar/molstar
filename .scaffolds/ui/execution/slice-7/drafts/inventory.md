# Inventory: what an app composing the toolbar line, the shell, the stage and the components lays out itself

Needs found by composing `@molstar/ui` into a dense app (a canvas under docked parts, one line over the canvas, strips
along its edges, a timeline, a graph drawing), each restated as the package's own need and read against `master`'s
code (2026-12-10). Verdict: **there** (nothing to build), **partly** (what exists, what is missing), **missing**, or
**not the package's** (why). "Asked by" is the arrangement the need comes from, in the package's words. "In" says
whether this slice builds it (Gate 0, question 1). Seq\*'s needs are in Seq\*'s scaffold (its seventh slice), `repr`'s in
core's (its slice-4); a count formatter in `@molstar/core`'s `util` is here, since this package's parts compose it.

## The line over the content

| # | Need | Asked by | On master | Verdict | In |
|---|---|---|---|---|---|
| U1 | An **item after the tool segment** that never yields but to its narrow form (its icons), drawn only while it holds something, taking its width from the stretching item, so the tools and the view keep the line's edges; **tool groups with a divider** | a line whose tools are followed by a held activity and its way out (a mode the person stays in until they leave it) | `ToolbarLine` segments chip, tools, options, view (`stage/toolbar-line.tsx:285-415`); the tools always one `Toolbar` group (`:328`); `Toolbar` has groups and `grouping: 'separators'` (`components/toolbar/toolbar.tsx:142-153`), not passed by the line | partly | yes |
| U2 | A **stretching subject item**: a minimum and no maximum width, its words cut in the middle keeping the head and the count, the whole in the tip, a press, a clear, actions that drop their words before the words cut | the line's middle saying what the next act applies to (the selection in words, its count) | `ToolbarLineOption {id, width, view, row}` at fixed widths (`:46-54`); `SelectionBar` has the content model and its fit (`status/selection-bar.tsx:39-68, 221-233`), in the bottom row only; the cut-text rule cuts at the end (styles › 10) | partly | yes |
| U3 | **Yielding by item across segments**: each item a priority and its forms (words and icon, icon, in a menu); compact keeps four items (the held activity, the tool, the subject with its ⋯, the view's menu) | a line that keeps its most used items longest at every width | `lineFit` (`stage/toolbar-line-model.ts:76-110`): options under ⋯, the view as one menu below `viewMenuBelow`, then one menu; widths counted as buttons × 28 | partly | yes |
| U15 | **A text measure** for a fit that reads no layout: a string's width at a type token, cached | U2's middle cut | none (`components/segmented/fits.ts:35` counts characters) | missing | yes, inside U2 |
| U22 | **The selection summary without a surface of its own**, its buttons the line's (28 px on a 36 px line), so it fills a segment the line draws | U2's subject in the line | `SelectionBar`'s `.bar`: its own raised surface, shadow and 32 px height; its buttons 24 px (`status/selection-bar.module.css`) | partly | yes, inside U2 |

## The stage, the over view, the strips

| # | Need | Asked by | On master | Verdict | In |
|---|---|---|---|---|---|
| U4 | A view **placed over the content with no frame**, its name, menu and close offered to the line as one item | a picture laid over the content that reads as part of it, one line over both | `OverHost` (`shell/region-view.tsx:160-188`) always draws `KeptFrame` with `head="header"` and its ✕; `placementItem` and `paneToggle` (`shell/placement-items.ts`) offer a view's placement and visibility, nothing its name and close | partly | yes |
| U14 | **The content share's insets as one state**: with `docking: 'over'`, the distances from the main area's edges to the content's rectangle, merged with the content port's covers | the line spanning the free rectangle the parts leave; the camera centred on it | `freeInsets`, `contentRect`, `paneInsets('content')` (bands and two bottom covers, `shell/pane-state.ts:253-286`); merged by hand (`shell/_stories/placements.tsx:92,100`) | partly | yes |
| U23 | **A `replace` that keeps the content's chrome**: a view in the content's place with the stage's line, its status row and its bands kept over it | a view put in the canvas's place, the line and the strips staying | `place(ref, 'replace')` is the pane's maximize (`shell/placements.ts:333-345`): the content, its stage and its bands away (`shell/free-rect.ts:267-288`, `band-view.tsx:106,134`) | missing | yes |
| U25 | **A grid of stages over the free rectangle in one call**: `arrangeGrid` evening the cells over the free rectangle under `docking: 'over'`, and a call making the cells from a list of views (2 × 1, 1 × 2, 2 × 2) | two or four stages side by side under docked parts | `arrangeGrid(columns?)` evens the region's existing panes over the whole main area (`shell/layout-ops.ts:356-393`, `region-sizing.ts:90-97`): under `over` the cells come out unequal | partly (a fault under `over`) | yes |
| U29 | **A layer for an app's marks over the canvas that are not views** (a crop frame, a scale bar, labels at points): under the chrome, over the canvas, taking no pointer unless a mark asks | marks drawn on the picture by an act (an export's crop, a measurement's label) | `Stage` slots `toolbar`, `top`, `lead`, `topRight`, `status`, `chips`, `row`, `corner`, `overlays` (`stage/stage.tsx:60-129`); `overlays` is drawn over the line, its children taking the pointer | partly | yes |
| U31 | **A placed view's size by side** (short below, wide at the right) | a plot placed below at its own height | `region?: { side?; size?: number }` (`shell/shell-types.ts:189`): one size | partly | yes |
| U6 | **A cap on open bands per edge**: opening one more folds the one opened first, said in `place`'s result | at most two strips open along an edge | `band.maxShare` caps a band's size only (`shell/bands.ts:90-131`) | missing | yes |
| U24 | **A band's own header**, one line: its icon and name, the band's own controls (the view's), the edge's bands as one menu (those that may lie there, ticked while open), its fold and its close; the end chrome's fold then not drawn | strips each with a header that opens, switches and closes the strips of its edge | `BandEnd` (`shell/band-view.tsx:384-439`): no header by design, a ⋯ and a fold on hover; `ShellViewDef.band` `{ mode?, end? }` | missing | yes |
| U9 | **A view's contributions by state**: `order` a state as `visible` is; a view hidden and shown keeps its fold, size and scroll, its tab in its place | parts that come and go with what is open, closing over their gap and coming back in the same slot | `visible?: ReadonlyState<boolean>` (`shell-types.ts:166`), the view kept in the layout while absent (`give-way.ts`); `order?: number` (`:162`); the body kept while its ref is in the layout (the scroll unproven) | partly | yes |
| U39 | **A press on the stage keeps the key context**: a press on the canvas focuses the canvas's group, so its keys run without a second press | keys working on the canvas after a press on it | the canvas box is a focusable group with its scope when the app names it (`stage/stage.tsx:345-353`); a press does not focus it | partly | yes |

## Components

| # | Need | Asked by | On master | Verdict | In |
|---|---|---|---|---|---|
| U5 | **Tabs inside a view**: icon-only or worded tabs (the name in the tip), the ARIA tab pattern, one panel shown, a tab hidden by a state without moving the others, overflow to a menu or to one select, the open tab the caller's | a part's tabs of attributes; a drawing's layouts as tabs where the row has room, else one select | the shell's `Tabs` bound to views (`shell/dock-tree.tsx:713-765`); `Segmented` a radio group with `iconOnly` and a fallback to a select (`components/segmented/strip.tsx`) | missing as a component | yes |
| U8 | **A bounded table**: virtualised rows, a pinned header, sortable columns, column widths, a row a selectable item of the selection grammar, a header saying "first N of M" | a bounded window on a query's rows | `VirtualList`, `RecycledList`: rows only | missing | yes |
| U10 | **Rows of a tree moved by drag**: before, after or into a row, a refusal's reason at the target, a keyboard Move to…, the drop one command | a thing dragged onto a row of a tree to be drawn there | `reorderRows`, `ReorderGrip` (`components/reorder/`): a flat, unvirtualised list; `Tree` none | missing for trees | yes, last (cuttable) |
| U11 | **A toggle column painted by a drag**, one step, Escape cancels | a tree at scale, many rows' visibility set at once | `cascadeShown` (`components/tree/cascade.ts:35`): one press a row | missing | yes |
| U38 | **A tree row that can hold children and holds none**: its chevron's slot kept, the chevron dimmed and inert | empty sections and empty groups aligned with their siblings | `row.tsx:70`: expandable draws a live chevron; else the kind's icon in the slot | missing | yes |
| U12 | **A meter's mark and over-range**: a tick at a target, a value past `max` drawn as such | a budget read against its target | `Meter` (`components/meter/meter.tsx:14-29`): past `max` the fill clamps | partly | yes |
| U13 | **A legend entry's count**: a muted figure on the trailing column | a legend saying how many each entry colours | `LegendItem` (`components/legend/legend.tsx:26-37`) | missing | yes |
| U21 | **`SwitchRow`'s `onChange` as `(on: boolean) => void`** | every switch | intersected with the element's `onChange` (`shell/view-frame.tsx:548-559`); callers write `on === true` | partly (a type fault) | yes |
| U40, U26, U27, U36 | **A timed row for several clocks**: marks on its track (a time, words, a glyph; a press seeks), event lanes under it aligned with the scrubber (spans and instants, grouped as a foldable tree, a folded group one lane with a count, one playhead), a readout the host's state switches, the row laid on the host's columns | one track for every clock's events | `TimelineRow` (`components/playback/timeline-row.tsx:32-49`): one flex line, a range input, `format` read once | missing | yes, its own lane (cuttable to marks and the readout) |
| U28 | **A clock glyph** in the icon set | a clock button | Lucide's curated list has `history`, `hourglass`, no clock (`scripts/icons.mjs`) | missing | yes |
| U33 | **A history step for a change already made**: the caller gives the checkpoint taken before an edit it made at once | an app whose edits are plain state writes, one undo | `HistoryModel.run` takes the checkpoint itself (`history/history-model.ts:496-518`); no `record` | missing | yes |
| U37 | **A zoomable drawing**: an SVG in a pane whose view it owns (drag pans, wheel and pinch zoom about the pointer within a range, Fit at open and on demand, a press under a slop stays a click, a grabbable part keeps its drag), its scale given to the drawing, its controls in a corner; the view box's math DOM-free | a graph and a packing map drawn in panes | none in `@molstar/ui` (Seq\*'s section navigation is its own) | missing | yes |
| U41 | **A command that takes a value listed as one row per value** in the command menu ("Place · Beside · below") | finding a placement or a layout by name | params with selects offered in the command's sentence (`commands/sentence.ts`); not as rows | partly | yes |
| U42 | **A form row whose control sits beside its label while both fit, and under it when not** | narrow forms in a column | `ParamsForm` rows beside; `Segmented`'s label moves above below its width (components C8) | partly | yes |
| U43 | **Menus and popovers opened from a root scaled by a CSS transform** drawn at that root's scale and on their anchor | an app shown scaled to fit a preview frame | the popover layer is placed in page pixels (not read in this pass) | to verify | asked (question 2) |

## @molstar/core's util

| # | Need | Asked by | On master | Verdict | In |
|---|---|---|---|---|---|
| C1 | **Counts in words**: exact with separators, short ("1.2 M") with the exact apart, an estimate mark ("≈"), "N of M", by locale | a tree, a status line, a legend and a table saying counts alike | `formatValue`, `formatGenomic`, `formatBytes` (`util/number.ts`, `util/string-format.ts`); inline `toLocaleString` in Seq\*; plurals in the status line | missing | yes |

## Dropped, and why

- **A kept layout per named layout** (U7): the arrangement keeps one stored layout for the app; `keepLayout`
  as built answers it.
- **A row of folded bands' buttons along an edge** (U6's second half): a folded strip comes back from its edge's menu
  in a band header (U24), never from a button row.
- **A find source's reading of the query under the box** (U20): the reading line sits under a view's own query field,
  the app's view; the command menu's find is not asked.
- **A card home at a side, a card over the content beside a docked column** (U30, U32): the parts a person works in are
  rail tabs.
- **A list reordered by drag with a keyboard path** (flat lists): there (`reorderRows`, `ReorderGrip`).
- **A grid of result cards**: an app's content (what a card says is its own); composed from rows and the app's tiles.
- **A force layout of nested circles, a node-and-edge graph, a tether from a mark to a box**: an app's pictures (the
  geometry under the first two is core's, below).

## Not in this slice

- **Two layouts as algorithms** (nested circles packed with a relax step; a layered layout of a directed acyclic
  graph): `@molstar/core`'s geometry, with no caller in the shared packages; proposed to core when a package draws one
  (Gate 0, question 1).

## Re-plan 2026-12-11: needs added and widened

| # | Need | Asked by | On the base | Verdict | Lane |
|---|---|---|---|---|---|
| U44 | **A view's handle starts the shell's drag**: an element the app marks as a view's handle; the content's compass offers **Over** and **In place** beside its sides, for a view whose placements allow them; each drop one `place`; a press without a drag opens the same places as a menu | a view moved between over, beside and in place by its grip or its chip on the line | the drag starts only from a frame the shell draws; the content's centre floats a window (docking L2) | missing | DOCK |
| U45 | **A placed view's docked home**: closing it (`off`, or `home`) returns it to its tab at its `order`; while away, its group shows the next view | a part that lives in a column and is taken out over or beside the content | `place(ref, 'off')` hides it; its group's place not kept for a placement | missing | DOCK |
| U46 | **A tree filter** beside `flattenTree`: each match's ancestors kept, every kept parent its kept/total count | a tree filtered by name, its groups saying how many remain | `flattenTree` flattens open rows only | missing | MOVE |
| U47 | **A view's first placement** (`placements.first`), in place of `pressTarget`'s fixed order (beside, over, replace) | a view whose first place is over | `pressTargets`' fixed order (`shell/placements.ts`) | missing | DOCK |
| U48 | **Contributions that come and go**: every point (line items and tool groups, View-menu rows, bands, views, rail items) takes a register-with-undo or a reactive list, so a module not loaded draws nothing, never something greyed | runtime modules adding their controls only when they load | `registerViews` adds; line items and menu rows are given once | partly | LINE (the line's), STRIPS (views, bands, rail) |
| S1+ | **Over without a frame is a card**: raised, no header, no ✕, the content dimmed to 60 %, a maximum size, inset by the line and the status row | a drawing over the content whose marks never mix with the content's | — | widened | STAGE |
| S4+ | `contentInsets` includes the line's and the status row's heights | the camera centred clear of the chrome | — | widened | STAGE |
| S7+ | `region.size` also a share of the free rectangle | a view at a share, not px | — | widened | STAGE |
| S9+ | A band with a header keeps the surface's tone and ink over a dark stage | strips over a dark ground | — | widened | STRIPS |
| S2+ | The over item's face is also a drag handle | the chip on the line moved like the view | — | widened | DOCK |
| C17+ | The transform readable as a state by a drawing redrawn every frame; a double-click on the ground fits; the range the caller's | a live simulated drawing | — | widened | ZOOM |
| C20+ | The eye drag over plain row lists (`ViewRow`) as well as trees and legends | lists of switchable rows | — | widened | MOVE |

## Re-plan 2026-12-11: not upstream

- **One panel with switchable looks** (a tree, a map, a graph of the same rows): a composition of `TabStrip` or a
  select over the app's own bodies.
- **A force-layout map and a node-link graph**: the app draws them on `ZoomView`; their algorithms stay with core's C2
  (no caller in the shared packages).
- **Group by**: an app's choice of its rows' grouping; the tree draws what it is given.
- **A planes and slices control**: specific to volumes.
- **Picking per region**: the app's renderer.
