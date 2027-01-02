# @molstar/graphics: status

`@molstar/graphics` is Mol\*'s drawing layer, specified in `packages/graphics/_spec/` (today its README and
`effects.md`). This scaffold is partial and new: its designs describe the areas the first works touch, as they stand on
`master`. Closed: `slice-1` (the page store's leak), `slice-9` (levels of detail), `slice-10` (a copy's visual effects),
`slice-11` (levels of color), `slice-12` (ball & stick targets), `slice-13` (ambient occlusion without artefacts),
`slice-14` (levels of structures' ball & stick), `slice-15` (less memory for a list's layers), `slice-17` (illumination
that lights right, views of part of a canvas), `slice-18` (each light by its own rays), `slice-19` (an emitter's light
counted once), `slice-20` (light from an environment), `slice-21` (what a particle pack opens with), `slice-22` (a
faster cull for a list's layers), `slice-23` (a cartoon from control points as the built mesh), `slice-25` (large packs open faster), `slice-26` (illumination
close to the spheres of a large model), `slice-27` (tests that wait for the thing, cheaper without a GPU), `slice-28`
(shaders compile less, and sooner), `slice-29` (volumes drawn by their size on screen), `slice-30` (the color themes of structures, faster, each model by its
own values). `slice-2` to `slice-5` built,
reviewed and merged on the integration branch, each at its last gate: the author's end review. Each starts at its Gate
0, where the author answers the plan's questions (the public API ones among them).

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | the code read, four precedents, 21 needs restated and placed (G1–G43, M1 here; C1, C2, U1 placed in core's and ui's scaffolds) | [sources/README.md](sources/README.md) |
| the page store's leak | a store disposes what it drops; its object's state its own; the raster's debug report (`slice-1`) | `_spec/particle-store.md`, section 3, `_spec/sphere-raster.md`, section 2 |
| levels of detail | each stage at its own distance: strides by dimension, a boundary spread by copy, bands and fades, far levels inside each kind's own objects (an octahedron of a surface's or cartoon's target), GPU geometry resident off the store, switches without a missing copy, coarse surfaces of sparse targets kept (`slice-9`) | `_spec/levels-of-detail.md`, `_spec/particle-store.md`, `_spec/sphere-raster.md`; open items in `packages/graphics/TODO.md` |
| a copy's visual effects | a list's representations as layers handing over by distance, faded by the copy; the page store with the cost and features of a list drawn off it (`slice-10`) | `_spec/levels-of-detail.md`, sections 1 and 9, `_spec/particle-store.md`, `_spec/canvas.md`; open items in `packages/graphics/TODO.md` |
| levels of color | a copy colored by element, residue or its list's themes over ranges of the size on screen, which its layers hand over by too; residue names and secondary structure in packs; caps at the cost of what is drawn; structures' cartoons from control points (`slice-11`) | `_spec/levels-of-detail.md`, sections 1 and 10, `_spec/geometry.md`, section 5; open items in `packages/graphics/TODO.md` |
| ball & stick targets | a target's balls and sticks over one cull on the store, sticks made as views come near, to a distance and then spacefill's levels; bonds in packs, unpacked on the GPU; cylinder impostors as quads; the largest cell without stalls, in less memory (`slice-12`) | `_spec/levels-of-detail.md`, section 8, `_spec/particle-store.md`, section 2, `_spec/geometry.md`, section 6; open items in `packages/graphics/TODO.md` |
| ball & stick of structures | sticks to a distance and then spacefill's levels, on by default for large structures; a least width of sticks on screen, for targets too (`slice-14`) | `_spec/levels-of-detail.md`, section 8; open items in `packages/graphics/TODO.md` |
| less memory | what a list's layers have in common held once, on the page store and off it: poses, values, members, cells; marks as something is marked; very large surfaces in bricks; what is made for a view kept by the view's number (`slice-15`) | `_spec/particle-store.md`, sections 1, 2 and 5, `_spec/canvas.md`, section 1; open items in `packages/graphics/TODO.md` |
| what a pack opens with | Automatic Detail: a surface, a cartoon, ball & stick over it by distance, a function and an action of the engine; what a layer draws in place of what it can't shows only where no other layer draws the molecule (`slice-21`) | `_spec/levels-of-detail.md`, section 1; open items in `packages/graphics/TODO.md` |
| a faster cull | copies looked at by group, by the view and the layer's distances, on the page store and off it; each layer its own cull; a list's cartoons culled on the GPU at any count; the store's CPU time a frame halved (`slice-22`) | `_spec/particle-store.md`, section 2; open items in `packages/graphics/TODO.md` |
| large packs open faster | without WebGPU a list's surfaces and cartoon meshes made as a view nears, in short turns, the nearest first, a cartoon's coarsest grid standing in; a tube's mesh by typed arrays; a list's first layers shown one before the others (`slice-25`) | `_spec/levels-of-detail.md`, sections 1, 5, 6 and 9; open items in `packages/graphics/TODO.md` |
| cartoons from control points | as the built mesh by residue, at every end and change of kind: tubular helices, cyclic chains, varying sizes, coarse units, missing backbone, a part of a chain; one bounding sphere that holds it (`slice-23`) | `_spec/geometry.md`, section 5; open items in `packages/graphics/TODO.md` |
| ambient occlusion | no contour at the near plane, the packed texel's view z at 24 bits, a flat surface not occluding itself, the normal from adjacent pixels, only the depth levels in reach built, a kernel a multi-sample (`slice-13`) | `_spec/effects.md`, section 3; open items in `packages/graphics/TODO.md` |
| illumination | surfaces not occluding themselves, reflected light in the color of what it falls on, evenly spread rays, a denoise on the light alone (`slice-17`); each light by its own rays, on by default, rays that find thin things, reflected light not too dark (`slice-18`); an emitter's own light once (`slice-19`) | `_spec/effects.md`, section 4; open items in `packages/graphics/TODO.md` |
| illumination of large models | the sphere raster draws what is traced and its thickness, that culled from behind; rays dimmed by the density grid behind what is in front; rays and steps by the GPU's time, the canvas waiting for it, one pixel in four in a turn on a small GPU; marks by the traced depth (`slice-26`) | `_spec/effects.md`, section 4, `_spec/sphere-raster.md`, section 4, `_spec/canvas.md`, section 1, `_spec/marking.md`, section 3; open items in `packages/graphics/TODO.md` |
| views of part of a target | illumination, ambient occlusion and outlines as on a canvas of the view's size, stereo's eyes among them (`slice-17`) | `_spec/effects.md`, section 5; open items in `packages/graphics/TODO.md` |
| environment light | the ambient light from a room built in, the skybox or panorama shown, or an image, by direction, mirrored by metal and gloss, on every lit material, with illumination and without; a panorama as the background (`slice-20`) | `_spec/environment.md`; open items in `packages/graphics/TODO.md` |
| the package's tests | levels, picks and pipelines waited for, not slept for; a stepped clock where time is the subject; one sample an image unless asked; the WebGPU tests' full-size versions in a heavy job of their own; run without a GPU by `--software`; a view told late as quiet pending work (`slice-27`) | the root `AGENTS.md`, "Tests", `_spec/canvas.md`, section 1; open items in `packages/graphics/TODO.md` |
| shaders | no define in a WebGPU variant's program that it does not use; the sphere raster in four kernels, the trace without the density grid where none is drawn; the likely toggles compiled at rest (`idlePrecompile`); illumination drawn once it is compiled, the view without it till then; every program compiled by a sweep, two scripts that count and time them (`slice-28`) | `_spec/canvas.md`, sections 1 and 5, `_spec/sphere-raster.md`, `_spec/effects.md`, section 4; [shader-compile-time.md](plans/gl/shader-compile-time.md); open items in `packages/graphics/TODO.md` |
| volumes | isosurfaces and dots of particle lists, direct volumes and, where asked for, isosurfaces alone by their size on screen, their grids one chain made on the GPU; a placeholder in each one's own geometry; a volume's own dots cover as much far away as near (`slice-29`) | `_spec/levels-of-detail.md`, sections 1, 6, 7, 11 and 12, `_spec/particle-store.md` |
| themes of structures | a value of a chain or a residue looked up once for it, not for every atom, in the extensions' themes too; coarse elements by their own values or by none; reports, scores and charges of each model of a structure, its frames by the model they move (`slice-30`) | `packages/model/_spec/properties.md`; open items in `packages/graphics/TODO.md` |
| designs | the page store and its paged object, the sphere-raster pass, marking, text, the trackball, interaction picks: each as it stands | [design/README.md](design/README.md) |

## Covered and not covered

Covered: the areas above. Not covered yet, each to join when a work builds in it: the GL layer as a whole (contexts,
resources, the WebGL and WebGPU backends beyond the shaders named), the renderer and the scene, the other passes
(draw, post-processing and effects but for the rules of ambient occlusion, illumination and views of part of a target, `_spec/effects.md` sections 3 to 5: no design yet), geometries other than text, the representations other than particles,
`packages/graphics/_spec/` beyond `effects.md` (the spec files the designs name are written by the lanes that build
them), the package's `AGENTS.md` (none exists; the scaffold's pointer is the root table's alone).

## Open

| Work | Items | Folder |
|---|---|---|
| `slice-2` (built; last gate) | a mark without a pass over every slot (G2); the first members and merged renderable paced (G3) | `execution/slice-2/` |
| `slice-3` (built; last gate) | a target's geometry replaced in place (G4, after the model scaffold's `slice-1`, M1); text sized in screen pixels (G5) | `execution/slice-3/` |
| `slice-4` (built; last gate) | the store's own transform (G6); interaction picks optional (G7); zoom about the pointer (G9); a value written each frame drawn that frame (G11) | `execution/slice-4/` |
| `slice-5` (built; last gate) | marking's edges per object and through what is in front (G10): design first | `execution/slice-5/` |
| `slice-6` (parked before Gate 0: notes) | the object's transform in named parts; a marker layer that counts its own writes; the store's update decided apart; a note on the boundary helper's `'ritter'` mode (core's): design first | `execution/slice-6/` |
| `slice-7` (at Gate 0) | the canvas and its images as their settings say (G12–G17) | `execution/slice-7/` |

Placed in other scaffolds, by their `status.md`: `@molstar/core`'s `slice-5` (C1 a Ritter mode of the boundary helper, C2 bytes across
realms, G8 the input observer's wheel and pinch: `InputObserver` is core's), `../core/execution/slice-5/`;
`@molstar/ui`'s `slice-8` (U1 the status's words, the stage's compact area, the cut-text tip),
`../ui/execution/slice-8/`.

## Next

The author's end review of `slice-2` to `slice-5` (each `state.md`: its open questions, departures and looks); then
each closes.

`slice-7`'s Gate 0. After it, each a work of its own with a design first: the volumes' (G22–G24), the clips' (G25, G26),
the page store's (G18, G27–G35, after `slice-6`'s Gate 0) ([sources](sources/README.md)).
