# Struct\* viewer: the layer row

The section Layer row. `parts/layer-row/`: `LayerList` and `LayerRow` (`layer-row.tsx`) over `LayerListModel`
(`layer-list-model.ts`): the applied style layers of a target (a color, a transparency, a glow, a material) as rows that
edit in place. The rules the code relies on and why.

## Layer row

### 1. The model

- **Headless, DOM-free**: `LayerListModel` holds what the view needs (the rows' items, Clear all's offer, the gesture,
  the order moves) and runs nothing itself: every change is one of the host's `LayerActions` (`update`, `move`,
  `remove`, `clear`), each a command. Why: the list is tested in Node, and an agent or a script does what a press does.
- **An item** (`LayerItem`): `ref` (what every action takes), `kind`, `value`, `where` (the target in words), `group`
  (what orders it: an item). A value is a color (`0xRRGGBB`), an amount (0 to 1), a material (`metalness`, `roughness`,
  `bumpiness`) or `'clear'` (a reset).
- **Editors by kind and value** (`layerEditor`): `color` for a color, `amount` for transparency and glow (`emissive`),
  `material` for a material; none for a reset and for a kind the list does not know (shown in words only). Why: a reset
  has no value to set, and an unknown kind must still be listed and removable.
- **Order is per group**: `move(ref, index)` takes a drop's index in the list without the row (what a drag gives) and
  runs `move` with the place among its group's layers; a drop in its own place runs nothing; `moveBy(ref, ±1)` (the
  arrows) moves among its group's, false at an end.

### 2. A row

- **The value as a picture**: a color is `ColorTile` in the icon slot, a button that opens `ColorPicker` in a `Popover`
  (`aria-haspopup="dialog"`, shown whether or not the row is hovered); the other kinds show their kind's icon. Why: a
  layer's color is what a person looks for, and the one swatch (`swatches/`) is the library's, never a second copy.
- **The words** under the label: `#edc948`, `transparency 40 %`, `glow 25 %`, `material`, `color reset` (`layerWords`).
  The label is the target (with its item), cut and shown whole by `ViewRow`'s tooltip card.
- **Inline controls**: an amount is a quiet slider (the params form's `range`, whole percents) in the row's trailing; a
  material is a button (`Edit material`) whose popover holds a slider per part. A change runs `update` with the new
  value; the row follows the item by `ref` in place (the list keys by `ref`, never by item: an item that changed value
  would be made again, closing its picker and dropping the focus).
- **Remove is always visible**, a ghost icon button (`Remove`), never hover-only: it is the row's one common action.
- **Reorder**: the row carries `data-id`; the grip (`ReorderGrip`, `data-grip`: styles §5, reordering) is the handle of
  `reorderRows` (drag, the marks and the pointer capture are `reorder/`'s) and its ArrowUp / ArrowDown move the row one
  place, the focus kept on the grip. The grip shows on hover and focus (styles §8.5).
- **Clear all** under more than one layer.

### 3. Gestures

- A press on a slider or in a picker begins a **gesture** (`beginGesture`) that ends at the release anywhere (a
  `pointerup` or `pointercancel` on the window, captured). The updates of one gesture carry one text; the host passes it
  to the command run (`gesture`), and a command that coalesces makes them one undo step. Outside a gesture (a keyboard
  step of a slider, a typed color) an update is a step of its own. Why: a drag is one decision.
- A slider drag publishes once a frame (`frameInput`), as the params form does: an input event comes several a frame.
