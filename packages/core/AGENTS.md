# Core: packages/core

`@molstar/core` is Mol\*'s base layer, imported by the other packages and importing none of them: data structures, math,
reactive states, tasks, the state tree and `repr`, the codec-independent tree core that languages are described and
written on. Each folder is an entry of the package (`@molstar/core/<folder>`, `./repr/*` per `repr` folder).

| Folder        | What                                                                                                              |
| ------------- | ----------------------------------------------------------------------------------------------------------------- |
| `algorithms/` | sequence alignment                                                                                                |
| `data/`       | databases and tables, integer sets and intervals, immutable collections, MessagePack, hashes, sorting             |
| `math/`       | linear algebra, geometry, graphs, interpolation                                                                   |
| `reactive/`   | reactive states, subjects and operators ([_spec](src/reactive/_spec/README.md))                                   |
| `repr/`       | the tree core: nodes, values, identity, languages, addresses, codecs, patches ([_spec](src/repr/_spec/README.md)) |
| `state/`      | the state tree: transforms, cells, updates ([_spec](src/state/_spec/README.md))                                   |
| `task/`       | cancellable, progress-reporting tasks                                                                             |
| `util/`       | generic helpers: arrays, strings, numbers, assets, UTF-8 ([_spec](src/util/_spec/README.md))                      |

- **Specs**: what each area is and its rules are its `_spec/` (also `data/immutable/_spec`); code comments cite their
  sections. Where code and spec disagree, fix whichever is wrong in the same commit. Open items are [TODO.md](TODO.md).
- **Reuse here first**: a generic routine another package needs (hashing, sorting, sets, vector math) belongs here, with
  a test.
- **The development scaffold** is [.scaffolds/core](../../.scaffolds/core/AGENTS.md) (its designs, plans and records):
  agent context, never cited by code, tests or specs, which cite the `_spec/` section that holds a decision.
