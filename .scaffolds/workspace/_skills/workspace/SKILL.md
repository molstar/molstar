---
name: workspace
description: "Load first in any session working on the v6 workspace as a whole (scripts/workspace, the builds, the test lanes, smoke checks, releases): what it is, where its instance of the principles keeps things. Then read the principles and principles-router skills."
---

# workspace

The scaffold of the v6 workspace as a whole: the package layout and its checks (`scripts/workspace/`), the builds (`scripts/esbuild/`, `scripts/distribution.mjs`), the test lanes (`vitest.config.ts`, `test-harness/`), the consumer smoke checks (`smoke/`) and the release: how the repository is built, tested, checked, packed and released.

It is an instance of the principles package: the package is `.scaffolds/principles/` (shared with the other scaffolds);
its plans, designs, sources, records and work folders are in `.scaffolds/workspace/`, partial ([status](../../status.md)).

1. **Read the manifest**, `.scaffolds/workspace/principles/README.md`: the folder map, the modules and the adaptations.
2. **Read `principles`** (`.scaffolds/principles/_skills/principles/SKILL.md`, how work is run), then
   **`principles-router`** (`.scaffolds/principles/_skills/principles-router/SKILL.md`), which picks modules from that
   manifest.
3. Before you start:
   - `.scaffolds/workspace/` is kept, never cited: code, tests and specs never cite it.
   - The plans in `plans/` say where each v6 effort stands; read the one of the area you touch.
   - The checks are in `.scaffolds/workspace/AGENTS.md` (Checks); the repository's in the root `AGENTS.md` (Commands).
   - Decisions on principles, sources, designs, dependencies and the public API are the author's.
