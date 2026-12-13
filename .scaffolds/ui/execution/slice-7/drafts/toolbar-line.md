# Draft: the toolbar line as items that yield by priority (amends shell D3)

Amends [shell](../../../design/shell.md) D3 and the stage spec's §3.2: D3's "Overflow by rule" bullet is replaced, and
bullets are added after it. Needs U1, U2, U3, U15, U22 ([inventory](inventory.md)).

## Intent

An app with a dense line keeps one line over its content at every width and says what gives way first, without
laying the line out itself. The line holds the chip, the tools in groups, an activity the person holds and its way
out, what is selected in the middle, and the view's actions at the end. The order of yielding is the app's to set, by
item, across segments; the widths are the items' own.

## Precedents

- Office's ribbon (group reduction): taken, each group has an order of reduction (large, small, icon, a menu) and the
  ribbon reduces groups by priority; not taken, the multi-row group shapes.
- Figma's and Photoshop's top bars: taken, the tools keep the line's left edge and the view its right; the contextual
  middle stretches and cuts.
- macOS window titles and VS Code's breadcrumbs: taken, a long name cut in the middle so both ends stay readable.
- `SelectionBar` (this package): taken whole, its content model and its fit (actions drop their words, then the words
  cut); it gains a second home.

## Decision

- **L1. Items, not segments, yield.** Each item of the line has a `priority` (a number, higher yields later) and a
  ladder of `forms`: `full` (icon and words, or a field at its width), `icon` (icon only, its words the tip), `menu` (a
  row of its segment's ⋯ or of the line's one menu). The fit is one pure loop (`lineFit`): while the line does not fit,
  the item with the lowest priority that has a next form takes it; ties go to the later item. The segments stay as the
  order and grouping of the line (chip, tools, activity, options, view). The defaults give the order the line keeps
  without priorities: option fields (10) under ⋯ first, view items (20) to `icon` then to the View menu, tools (30) to
  one menu; the chip never yields. Widths are the items' measures (one `ResizeObserver` an item, read once a layout
  write or a resize); an item measures each of its forms once and keeps the figures.
- **L2. An activity after the tools** (`ToolbarLine.activity?: LineActivity`): one item the app owns, drawn after the
  tool segment only while it holds something (`when`, a state), its width taken from the subject (L4), so the tools and
  the view keep the line's edges as it comes and goes. It never yields but to its `narrow` form (its icons; a
  `ToolbarItem[]`), taken as a step of the fit at its priority (default 40: after the tools fold). Why after the tools:
  the activity is what a tool left the person in, read beside it.
- **L3. Tool groups** (`tools` takes `ToolbarLineToolGroup[]`, a group `{ id, label, tools }`): drawn with the toolbar's
  separators (`grouping: 'separators'`); folded to one menu, the groups are its sections.
- **L4. The subject** (`ToolbarLine.subject?: LineSubject`): one item at the start of the options segment, before its
  fields, with a `minWidth` (default 120 px) and no maximum: it takes the line's width left after the other items'
  current forms. Its content is the selection bar's (`count`, `label`, `focus`, `clear`, `actions`, `onMore`): the two
  render one part (`SelectionSummary`, `status/`), which has no surface of its own (no background, shadow or height:
  the bar's frame is `SelectionBar`'s, the line's segment is the line's) and takes its host's button size (the line's
  28 px, the bar's 24 px, by `--msui-button-height`). Inside, its own fit as the bar's: actions drop their words, then
  the label cuts in the middle (L5) keeping its head and the count; its priority (default 25) decides when it falls to
  `minWidth`, then to an `icon` form (the count as a badge on one button, its menu the actions).
- **L5. A middle cut** (`CutText`, `components/cut-text/`): `cut: 'end' | 'middle'`. The end cut is CSS's ellipsis; the
  middle cut is measured: the text's width at its type token by `measureText(text, token)` (`styles/measure.ts`: one
  canvas 2D context, widths cached per token and string, at most 2,000 entries; headless, a per-token average advance),
  then the longest head and tail that fit around "…", the head kept whole up to a `keep` count of characters. The tip is
  the whole text (`data-tip-overflow`, styles › 10).
- **L6. Compact keeps four.** Under `StageModel.compact`, the items with `keep: 'compact'` stay (by default the
  activity in its narrow form, the active tool, the subject in its icon form with its ⋯) and the rest go to the view's
  one menu. With neither activity nor subject, the line is one menu.

## Defaults

A line with only `tools`, `options` and `view` lays out as the line does without priorities (a test pins it: the same
`shown` and `fit` at 13 widths). With an activity and a subject: the tools at the left edge, the activity after them
while held, the subject stretching between them and the fields, the view at the right edge. Narrowing, the fields go
under ⋯, the view's words drop, the view folds to its menu, the subject falls to 120 px, the tools fold, the activity
narrows to its icons; compact, four controls. 36 px high, 28 px buttons. Dark and light as the line.

**Mock**: `Design/Mocks/Toolbar line by priority` (a width slider from 360 to 1600 px; tools in two groups; an
activity toggled on and off; a subject over a fake selection of 1 to 40,000 items with three actions; a view of five
items), played at GATE 1 and deleted by LINE's merge. **Precedent**: the ribbon's group reduction.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `LineItem.priority` | fields 10, view 20, subject 25, tools 30, activity 40 | the line's order without priorities | segment order only (rejected) |
| `LineItem.forms` | fields `full, menu`; view `full, icon, menu`; tools `full, menu`; activity `full, narrow` | each kind's own steps | |
| `ToolbarLine.activity` | none | | |
| `subject.minWidth` | 120 px | a count and a few characters each side of a middle cut | |
| `measureText`'s cache | 2,000 entries | a line, a breadcrumb, a legend | unbounded |

## Rejected alternatives

- The app's own line: every dense app writes the fit and its measures again.
- A flex layout with `flex-shrink` per item: CSS cannot move an item into a menu or change its form; the fit decides
  forms.
- A middle cut by CSS: `text-overflow` has no middle; the measure is needed.
- An activity before the tools: the tools would move as it comes and goes.

## Consequences

- `lineFit` reads items (`LineItemWidths[]`); `LineSizes` keeps the paddings.
- `SelectionBar` renders `SelectionSummary` in its frame; its behaviour and tests unchanged.
- `CutText` and `measureText` are parts of their own. The stage view grows (the plan's Measurements).
- `ToolbarLine` is composed by the package's stories and its size measure only; Struct\*'s and Seq\*'s viewers are
  untouched.

## Tensions

- Measured widths against a pure fit: the fit stays pure over measured numbers; a measure is read once a layout write,
  never a frame (stage › 3.2's rule).

## In the specs

| Decision | Where |
|---|---|
| L1–L4, L6 | stage › 3.2 The toolbar |
| L4's shared summary | status › 2 The views |
| L5 | styles › 10 Shared patterns |
