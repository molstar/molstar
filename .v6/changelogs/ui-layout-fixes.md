## Mol\* UI v-next, phase 1

- Tooltips open in the top layer (a manual popover), so a transformed, filtered or contained ancestor (a host's dialog,
  an animated panel, a docs page's story frame) no longer offsets them.
- A `ViewStack` inside another takes its content's height: only the outermost fills the view's body, so a section header
  under a closed fold no longer jumps when the fold opens.
- A params form's label column is at most 40% of a narrow form (the form is a size container), so the values keep room
  in a docked group at its least width.
- `Segmented` has an `lg` size: 32px segments with 20px icons, for a strip of primary choices.
- `Expandable` has a `footer`: the well's last row (an `ActionFooter`: set defaults, an info line, the section's
  action), inside the well under its body.
- `Swatches`: a strip of painted choices (a color theme, a palette): 32 × 24 tiles in the controls' shape, the picked
  one ringed concentrically, a single color to set dotted, a radio group, wrapping by whole tiles.
- `Caption`: a control's name muted and its value strong over a strip; `Segmented` and `Swatches` draw it from their
  `label` (the value now strong), and `valueLabel` names a value the strip has no shortcut for.
- Tokens `--msui-picked-ring` and `--msui-picked-offset`: the ring of a picked tile.
- `ParamsForm` has `units` (by param name): a number's unit after its field, read with a slider's value.
- The narrow params form: under about 120 px of value column the labels go over their values, and a slider narrower
  than about 120 px drops its track and keeps its number.
- `Toolbar`: a `badge` (a 12px icon on a button's corner, following a state: the picking level); a press held or a
  press on the corner mark opens a button's menu (`MenuHoldMs`).
- A view's `kind`: a muted word after the title in its header ("Representation"); a narrow header drops it before the
  title fades.
- A floating menu or list whose anchor scrolls out of the window hides until the anchor is back, instead of staying
  pinned to the window's edge over other content.
- `.msui-block`: a block with no label of its own (a strip, a caption, a plot) on a view's or a well's text column.
- Molecular icons drawn to one optical size: Lucide's, so a row or a strip of them (the representation types, the
  scene tree's kinds) reads even beside Lucide icons; the cartoon is one helix, spacefill a sphere in front of another.
- The command menu pads a command's own form as its Options fold does, so the form lands on the menu's column.
- A `volume-slice` molecular icon (a cube cut by a plane): the slice type of a volume.
- A view that fills its body (`fill`: a virtual list, a plot) is padded as a scrolling body is, so its rows sit on every view's column.
- A section's header (`Expandable`) is the UI's size, 12 strong, a step under its view's 14 px title.
- A multiline text field in `ParamsForm` is a block: its label over it, full width, six lines tall by default.
- `reorderRows` lists get `.msui-reorder`, whose marks (the row moved dimmed, the drop line) the foundations draw.
- `StepCard` `bare` in a view's body: its text on the view's column and its last button on the header's trailing column.
- A tree row (`ViewRow` `level`) indents 12 px a level (`--msui-tree-indent`), not a 20 px icon slot.
- A field in `ViewToolbar` stretches to the room the tools leave, so it needs no wrapper (a wrapper put its box on the text column).
- `Tree` (`@molstar/ui/components/tree/tree`): a virtualized tree of `ViewRow`s over a flattened row list, with one turning chevron per node, the tree keyboard, a picked row and a menu; opening or closing a node by hand folds its rows as one block (in at enter, out at exit), nothing else animates.
- `TimelineRow` takes `lead={false}` to leave out its leading icon where the host row already shows one (a tree row).
- A row's buttons (`ViewRow`, tree rows) show on hover or keyboard focus; a button with `data-row-state` (an eye showing "hidden") always shows.
- A fill view that holds frames pads nothing (each frame pads once and its scrollbar sits in the side padding); a labelled button at a `ViewToolbar`'s start puts its icon on the text column.
- `ViewRow` takes `plain` (no icon slot: a list of facts on the text column) and `content` (a row of the host's own filling the text column); the tree passes `content` through.
- The status line's messages take `actions` (`StatusModel.post(text, kind, { detail, actions })`: Retry, Show): quiet buttons after the message, before its ✕; a press runs one and dismisses the message unless the run posts again. The detail is shown muted after the text. A failed command posts its error there, with its hint and actions, instead of a line in the form.
- A list row that is an item (`ViewRow` with `role="option"`, a check, a `tabindex`) hovers and shows its picked state (`aria-selected`) as a tree row does: the selected fill only.
- `ColorTile` (`@molstar/ui/components/swatches/swatches`): one color in a row's slot or trailing it, sized as an icon there; a button opening its picker, or a mark.
- A list that fills a view (`Tree`, `ScrollArea` with `edge`) reaches through the view's padding: its scrollbar sits at the frame's edge.
- A popover over a view's column pads as the view does (its title and form on the view's columns); one with no column is at least 280 px wide, so a form in it is not squeezed to its button's width.
- `TimelineRow` in a narrow row (`ViewRow` `content`, a 180 px panel) shrinks its scrubber, then drops its name and position before its play button is cut.
- `ViewRow` takes `size` (`md`, the default, or `lg`; a state switches it in place): `lg` is a list's expanded view, two rows high, a 64 × 44 picture in a media slot (kept when empty) and the label over the description.
- A `Caption` is one line at any width: its value fades where cut, whole in its tooltip, so a long value ("Secondary structure" at 180 px) no longer pushes the strip under it down.
- A slider in `ParamsForm` keeps its track wherever its row is side by side: under 280 px a label is capped at 40% of the form, so the value column keeps 120 px down to the stacked form (220); a slider drops its track only under 100 px.
- A drag grip (`data-grip`) in a `reorderRows` list shows on its row's hover or keyboard focus and while it is dragged, its slot kept; always on touch.
- `Swatches` takes `color`: the `dot` option's tile (Uniform) is painted with that color, and a press on it opens `ColorPicker` in a `Popover` from the tile, so the color is set in place.
- The icon set gains Lucide's `layout-list` (a list with pictures: an expanded list view's switch).
- The glass wordmark can be made where there are no canvas paths (Node, jsdom): nothing is cut or drawn there.
- A `fill` view's parts (its toolbar, the list under it) are two units apart, as a `ViewStack`'s blocks; so are `HistoryView`'s and `LogView`'s toolbar and their list: a hovered or picked row no longer touches the control above it.
- A `ViewToolbar` takes a multi-line field as it takes an `input`: at its start its text is on the text column, it fills the room the tools leave, and the tools stay at its last line on the trailing column.
