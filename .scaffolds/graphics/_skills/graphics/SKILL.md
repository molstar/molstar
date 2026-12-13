---
name: graphics
description: "Load first in any session working on packages/graphics (@molstar/graphics, Mol*'s drawing layer: canvas, passes, WebGL and WebGPU, renderables, representations): what it is, where its instance of the principles keeps things. Then read the principles and principles-router skills."
---

# graphics

`@molstar/graphics` (`packages/graphics`) is Mol\*'s drawing layer: the canvas and its passes, the GL layer under them
(WebGL and WebGPU), geometries, renderables and representations.

It is an instance of the principles package: the package is `.scaffolds/principles/` (shared with the other scaffolds);
this package's designs, sources, records and work folders are in `.scaffolds/graphics/`, partial: the areas its works
touch ([status](../../status.md)).

1. **Read the manifest**, `.scaffolds/graphics/principles/README.md`: the folder map, the modules and the adaptations.
2. **Read `principles`** (`.scaffolds/principles/_skills/principles/SKILL.md`, how work is run), then
   **`principles-router`** (`.scaffolds/principles/_skills/principles-router/SKILL.md`), which picks modules from that
   manifest.
3. Before you start:
   - Invariant from its hosts: every change a general improvement with its own tests; no host named anywhere.
   - `.scaffolds/graphics/` is kept, never cited: code, tests and specs never cite it.
   - What must be drawn is shown on Dawn or native GL, in the fewest cases; the rest in the quick lane.
   - A leak's fix counts the device's creations and destructions; a per-interaction cost is proven by a doubling.
   - The checks are in `.scaffolds/graphics/AGENTS.md` (Checks); the repository's in the root `AGENTS.md` (Commands).
   - Decisions on principles, sources, designs and the public API are the author's.
