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
