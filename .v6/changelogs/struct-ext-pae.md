## Struct\*: PAE look and debug helpers

- The PAE plot's second tone reads red in the app (the engine's brown read olive over pLDDT's bands); the diagonal
  segments of the box's two ranges are cased in a dark and a light outline, so they read on any cell, in both themes.
- The PAE toolbar button is pressed while the plot is shown: Settings opened over the docked plot leaves the plot open on
  the rail with its box, and the button brings it back instead of closing it.
- The sequence band's legend names the PAE's box ranges "Aligned range" and "Scored range" (`highlight.mark` takes an
  optional `name`).
- v5's debug helpers (bounding spheres, clip objects, mesh normals, image and direct-volume edges) as a lazy extension:
  a "Debug helpers" section in Settings with the eight options (`debug-helpers.set`), off by default.
