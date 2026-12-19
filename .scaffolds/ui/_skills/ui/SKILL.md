---
name: ui
description: "Load first in any session working on packages/ui/core (@molstar/ui, Mol*'s shared UI runtime, shell, stage and components): what it is, where its instance of the principles keeps things. Then read the principles and principles-router skills."
---

# ui

`@molstar/ui` (`packages/ui/core`) is Mol\*'s shared UI runtime and shell: the JSX DOM runtime, the shell, the stage, the
command layer, the status line and the components every v6 app composes.

It is an instance of the principles package: the package is `.scaffolds/principles/` (shared with the other scaffolds);
this project's designs, sources, records and work folders are in `.scaffolds/ui/`.

1. **Read the manifest**, `.scaffolds/ui/principles/README.md`: the folder map, the modules and the adaptations.
2. **Read `principles`** (`.scaffolds/principles/_skills/principles/SKILL.md`, how work is run), then
   **`principles-router`** (`.scaffolds/principles/_skills/principles-router/SKILL.md`), which picks modules from that
   manifest.
3. Before you start:
   - Invariant from the app layer: no app's concepts, words, defaults or modes in the package; a name must read right
     in a third app with a different domain.
   - `.scaffolds/ui/` is kept, never cited: code, stories, tests and specs never cite it. Sources that inspired an idea
     are described in words in its sources table, never by another project's path or design name.
   - Struct\*'s and Seq\*'s viewers compose the package: keep their tests, stories and apps green after every step.
   - The checks are in `.scaffolds/ui/AGENTS.md` (Checks); the repository's are in the root `AGENTS.md` (Commands).
   - The author is David Sehnal; decisions on principles, sources, designs and the public API are his.
