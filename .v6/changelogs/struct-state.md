## Struct\*: every edit on transactions

- Every slider and live form in the Struct\* viewer edits through optimistic transactions (Clipping, Move, Scene's
  inspector, the volume representation, the canvas card, Settings, Measure, the particle forms): a drag is one History
  step and one Undo, and the control keeps its place.
- A moved structure keeps its streamed density.
- History's steps show their first three actions, "+N more", and merge repeats as "×N".
- A second click on a picked Scene row unpicks it; a double-click keeps it picked.
- The selection bar's Hide says what it hid, with Undo; a drag and a hide each log one line.
- Export's preview follows the Axes and Legend toggles without flicker; the Legend is drawn into images and video
  (gradients as ramps, mirrored right to left).
