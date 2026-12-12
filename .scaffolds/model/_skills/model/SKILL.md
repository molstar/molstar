---
name: model
description: "Load first in any session working on packages/model (@molstar/model, Mol*'s molecular data without graphics: models, structures, volumes, particle lists): what it is, where its instance of the principles keeps things. Then read the principles and principles-router skills."
---

# model

`@molstar/model` (`packages/model`) is Mol\*'s molecular data without graphics: models, structures, selections,
volumes, particle lists, sequences and custom properties.

It is an instance of the principles package: the package is `.scaffolds/principles/` (shared with the other scaffolds);
this package's designs, sources, records and work folders are in `.scaffolds/model/`, partial: the areas its works
touch ([status](../../status.md)).

1. **Read the manifest**, `.scaffolds/model/principles/README.md`: the folder map, the modules and the adaptations.
2. **Read `principles`** (`.scaffolds/principles/_skills/principles/SKILL.md`, how work is run), then
   **`principles-router`** (`.scaffolds/principles/_skills/principles-router/SKILL.md`), which picks modules from that
   manifest.
3. Before you start:
   - Invariant from its hosts, and without graphics: a consumer's need enters as what the data says.
   - `.scaffolds/model/` is kept, never cited: code, tests and specs never cite it.
   - A list's change between versions is classified by the model, once.
   - The checks are in `.scaffolds/model/AGENTS.md` (Checks); the repository's in the root `AGENTS.md` (Commands).
   - Decisions on principles, sources, designs and the public API are the author's.
