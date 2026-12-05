## Struct\*: the selection's actions

- Color: Reset replaced by a ✕ per entry, Clear all in the footer (greyed with its reason when there is nothing to
  clear), and "Clear color on the selection".
- Show as and Make a component are one card (Type, Action, Name), opened from the selection bar; the Name follows the
  selection until typed. The Focus card is gone (the header's Focus, Scene's Focus row).
- Clipping: the shape is chosen once in Cut, then Through the middle, Around the selection (any closed shape) or Draw a
  cut on the canvas (at the depth under the pointer; one step, its handles after).
- Move: a selected ligand moves its own component, not the structure (`component.transform`); one compact picker for
  many models.
- Shift: with Shift held, the hover lights what a Shift+click would add, on the canvas and the sequence band;
  Shift+click on the band extends the selection.
