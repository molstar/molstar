# Plans

The model layer's v6 plans: particle lists (slots, nesting, tiles, the pack format), mesoscale models at scale and their load time, bond providers.

Written before the method, kept as written: each says where it stands in its own Status. They are not work folders;
work that resumes one opens a work folder in `execution/` from the [method](../../_method/README.md) and carries the
open items over. Designs here (`design-*.md`) are the v6 designs as agreed then; what the code follows is in the
package's `_spec/`.

| Plan | What | Status |
|---|---|---|
| [bond-providers.md](bond-providers.md) | Bond providers: design and plan | implemented on `v6-bond-providers` (2026-10-20), steps 1–6 |
| [mesoscale-load.md](mesoscale-load.md) | Plan: mesoscale load time | Done. |
| [mesoscale-scale.md](mesoscale-scale.md) | Plan: mesoscale models at scale | In progress |
| [particle-nesting.md](particle-nesting.md) | Plan: Nested particle lists (instances of instances) | Done for grids (steps 1 to 9) |
| [particle-pack.md](particle-pack.md) | Plan: a particle pack file (mmCIF models, transforms and sites as views) | In progress |
| [particle-slots.md](particle-slots.md) | Plan: Particle lists in slot pages | Steps 1 to 5, 6a–6c and 6d1–6d4 done; 6d5 in progress, 6e and 7 open |
| [particle-tiles.md](particle-tiles.md) | Plan: Tiles of a particle list (a mesoscale model subdivided, loaded on demand) | Step 1 done |
