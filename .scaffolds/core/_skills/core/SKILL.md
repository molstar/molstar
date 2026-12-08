---
name: core
description: "Load first in any session working on packages/core (@molstar/core, Mol*'s base layer; first its repr tree core: values, identity, addresses, spellings, patches, merge): what it is, where its instance of the principles keeps things. Then read the principles and principles-router skills."
---

# core

`@molstar/core` (`packages/core`) is Mol\*'s base layer. Its `repr` folder is the codec-independent tree core every
language on it is described and written in: the node, values and columns, the structural hash, addresses, the codecs,
patches, diff and merge.

It is an instance of the principles package: the package is `.scaffolds/principles/` (shared with the other scaffolds);
this project's designs, sources, records and work folders are in `.scaffolds/core/`.

1. **Read the manifest**, `.scaffolds/core/principles/README.md`: the folder map, the modules and the adaptations.
2. **Read `principles`** (`.scaffolds/principles/_skills/principles/SKILL.md`, how work is run), then
   **`principles-router`** (`.scaffolds/principles/_skills/principles-router/SKILL.md`), which picks modules from that
   manifest.
3. Before you start:
   - Invariant from the language layer: no language's heads, words, namespaces or defaults in `repr`; a name must read
     right in a third language with a different domain.
   - `.scaffolds/core/` is kept, never cited: code, tests and specs never cite it. Sources that inspired an idea are
     described in words in its sources table, never by another project's path or design name.
   - Identity is pinned: a tree using none of a change's values keeps its hash; the conformance suites (codecs,
     patches) gain a case for every value and op added.
   - `repr`'s composers (Seq\*, Struct\*'s plugin, `@molstar/io`, `cli/seq-render`) stay green after every step.
   - The checks are in `.scaffolds/core/AGENTS.md` (Checks); the repository's are in the root `AGENTS.md` (Commands).
   - The author is David Sehnal; decisions on principles, sources, designs and the public API are his.
