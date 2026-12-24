## MVS

- [5.x] MolViewSpec files with a camera load in a plugin without a canvas (they threw); their snapshots keep the camera
  and the canvas settings

## Apps

- [5.x] The Viewer's service worker no longer deletes the caches of other apps on the same origin

## Struct\*

- A failed load says what failed and why, also at the field that names it on Home, until it is typed over or loads
- Escape in the sequence band ends the focus before it clears the selection, as on the canvas; also in a band mounted
  alone (`mountSequenceBand`)
- Back to the earlier camera, Add to selection, and Include, Subtract and Intersect with the selection are greyed with
  the reason while they cannot apply
- Scene: the eye in a density channel's inspector shows and hides the channel (it failed); every inspector's eye is
  named after what it hides ("Cartoon, Polymer")
- Scene: a right-click or Shift+F10 on a row in Extras opens the menu its "…" opens; menu rows an extension adds to its
  own nodes are reachable from "…"
- Scene: shapes can be removed
- Scene: no internal words in the inspector
- An undo while a slower run is under way is no longer reported as that run's change (`struct.command.effect`)

## UI

- Status line: a message's actions (Undo, Retry) stand on its first line's middle, level with its text and its ✕
