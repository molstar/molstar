# Assembly symmetry: open items

- **The preset in Struct\*'s catalog**: v5's "Assembly Symmetry" representation preset (axes, cluster colors,
  `ApplyColors`) is registered with the engine but a lazy part's presets are read at creation only (plugin ›
  Extensions): reachable as its effects (the eye, Color by cluster). Ask the author: declare it in the stub, or drop it.
- **The axes' node**: a root shape row in Scene ("Global Symmetry", beside the structure), where its params are edited.
  An extension's scene kind could put it under the structure's Other group, or hide it behind the row; ask the author.
- **The story** `Viewer/Extensions/Assembly symmetry` (each state of the row) needs this package as a dependency of
  `@molstar/struct-storybook`.
