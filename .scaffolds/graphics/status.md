# @molstar/graphics: status

`@molstar/graphics` is Mol\*'s drawing layer, specified in `packages/graphics/_spec/` (today its README and
`effects.md`). This scaffold is partial and new: its designs describe the areas the first works touch, as they stand on
`master`; five works are planned and none has started. Each starts at its Gate 0, where the author answers the plan's
questions (the public API ones among them).

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | the code read, three precedents, 13 needs restated and placed (G1–G11, M1 here; C1, C2, U1 placed in core's and ui's scaffolds) | [sources/README.md](sources/README.md) |
| designs | the page store and its paged object, the sphere-raster pass, marking, text, the trackball, interaction picks: each as it stands | [design/README.md](design/README.md) |

## Covered and not covered

Covered: the areas above. Not covered yet, each to join when a work builds in it: the GL layer as a whole (contexts,
resources, the WebGL and WebGPU backends beyond the shaders named), the renderer and the scene, the other passes
(draw, post-processing, effects), geometries other than text, the representations other than particles,
`packages/graphics/_spec/` beyond `effects.md` (the spec files the designs name are written by the lanes that build
them), the package's `AGENTS.md` (none exists; the scaffold's pointer is the root table's alone).

## Open

| Work | Items | Folder |
|---|---|---|
| `slice-1` | a page store's reset releases what the sphere raster bound (G1) | `execution/slice-1/` |
| `slice-2` | a mark without a pass over every slot (G2); the first members and merged renderable paced (G3) | `execution/slice-2/` |
| `slice-3` | a target's geometry replaced in place (G4, with M1 in `@molstar/model`); text sized in screen pixels (G5) | `execution/slice-3/` |
| `slice-4` | the store's own transform (G6); interaction picks optional (G7); zoom about the pointer (G9); a value written each frame drawn that frame (G11) | `execution/slice-4/` |
| `slice-5` | marking's edges per object and through what is in front (G10): design first | `execution/slice-5/` |

Placed in other scaffolds, by their `status.md`: `@molstar/core`'s `slice-5` (C1 a Ritter mode of the boundary helper, C2 bytes across
realms, G8 the input observer's wheel and pinch: `InputObserver` is core's), `../core/execution/slice-5/`;
`@molstar/ui`'s `slice-8` (U1 the status's words, the stage's compact area, the cut-text tip),
`../ui/execution/slice-8/`.

## Next

`slice-1`'s Gate 0, then its one lane. `slice-2` after `slice-1`'s merge (both touch `target/paged.ts`); core's
`slice-5` and ui's `slice-8` may run beside any of these (no shared file). `slice-4`'s zoom reads the wheel as it is and gains from core's G8 when both land; neither waits.
