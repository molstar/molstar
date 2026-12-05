---
name: struct
description: "Load first in any session working on packages/struct (Struct*, the structure viewer and its plugin) or apps/struct-viewer: what it is, where its instance of the principles keeps things. Then read the principles and principles-router skills."
---

# struct

Struct\* is the structure module of Mol\* v6 (`packages/struct/*`, `@molstar/struct-*`). Its first part is the
viewer: a headless plugin (`@molstar/struct-plugin`), its default UI (`@molstar/struct-viewer`) and the default
composition (`apps/struct-viewer`).

It is an instance of the principles package: the package is `.scaffolds/principles/` (shared with the other scaffolds);
this project's designs, sources, records and work folders are in `.scaffolds/struct/`.

1. **Read the manifest**, `.scaffolds/struct/principles/README.md`: the folder map, the modules and the adaptations.
2. **Read `principles`** (`.scaffolds/principles/_skills/principles/SKILL.md`, how work is run), then
   **`principles-router`** (`.scaffolds/principles/_skills/principles-router/SKILL.md`), which picks modules from that
   manifest.
3. Before you start:
   - `.scaffolds/struct/` is kept, never cited: code and specs never cite it. The viewers Struct\* replaces may be read
     while drafting, never named in the designs, the packages' code or specs; features are written as invariants.
   - The checks are in `.scaffolds/struct/AGENTS.md` (Checks); the repository's are in the root `AGENTS.md` (Commands).
   - The author is David Sehnal; decisions on principles, sources and designs are his.
