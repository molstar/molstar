---
name: engine
description: "Load first in any session working on packages/engine or packages/plugin-v5 (@molstar/engine, the plugin runtime: PluginContext, registries and composition, state transforms, builders, behaviors): what it is, where its instance of the principles keeps things. Then read the principles and principles-router skills."
---

# engine

The scaffold of `@molstar/engine` (`packages/engine/core`), with `@molstar/plugin-ui-v5` and `@molstar/engine-headless` (`packages/plugin-v5/ui`, `packages/engine/headless`): the plugin runtime: `PluginContext`, its registries and composition, state transforms, builders and behaviors.

It is an instance of the principles package: the package is `.scaffolds/principles/` (shared with the other scaffolds);
its plans, designs, sources, records and work folders are in `.scaffolds/engine/`, partial ([status](../../status.md)).

1. **Read the manifest**, `.scaffolds/engine/principles/README.md`: the folder map, the modules and the adaptations.
2. **Read `principles`** (`.scaffolds/principles/_skills/principles/SKILL.md`, how work is run), then
   **`principles-router`** (`.scaffolds/principles/_skills/principles-router/SKILL.md`), which picks modules from that
   manifest.
3. Before you start:
   - `.scaffolds/engine/` is kept, never cited: code, tests and specs never cite it.
   - The plans in `plans/` say where each v6 effort stands; read the one of the area you touch.
   - The checks are in `.scaffolds/engine/AGENTS.md` (Checks); the repository's in the root `AGENTS.md` (Commands).
   - Decisions on principles, sources, designs, dependencies and the public API are the author's.
