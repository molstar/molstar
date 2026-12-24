---
name: io
description: "Load first in any session working on packages/io (@molstar/io, Mol*'s file formats as plain data: readers, writers, byte access): what it is, where its instance of the principles keeps things. Then read the principles and principles-router skills."
---

# io

`@molstar/io` (`packages/io`) parses and writes file formats as plain data: a parsed file, never a model.

It is an instance of the principles package: the package is `.scaffolds/principles/` (shared with the other scaffolds);
this package's designs, sources, records and work folders are in `.scaffolds/io/`, partial: the areas its works
touch ([status](../../status.md)).

1. **Read the manifest**, `.scaffolds/io/principles/README.md`: the folder map, the modules and the adaptations.
2. **Read `principles`** (`.scaffolds/principles/_skills/principles/SKILL.md`, how work is run), then
   **`principles-router`** (`.scaffolds/principles/_skills/principles-router/SKILL.md`), which picks modules from that
   manifest.
3. Before you start:
   - Invariant from its hosts, and plain data: a reader gives what the file says.
   - `.scaffolds/io/` is kept, never cited: code, tests and specs never cite it.
   - What a reader does not read, it says.
   - The checks are in `.scaffolds/io/AGENTS.md` (Checks); the repository's in the root `AGENTS.md` (Commands).
   - Decisions on principles, sources, designs, dependencies and the public API are the author's.
