# Designs

One file per area. A design says what is true and why: intent, precedents, the decision, rejected alternatives,
consequences, tensions (§design-first), from the method's [template](../../_method/design.md). No status field: what is
here is agreed; drafts live in `execution/<work-id>/drafts/` until the author agrees them, and are folded in here then.

The scaffold is partial: these are the areas its works touch, each written as it stands on `master`. A design that adds
something drawn has a `## Defaults` section (what a reader sees with no setting).

| Design | Covers |
|---|---|
| [page-store](page-store.md) | the particle page store and the paged target object: pages, members, the pool, resets and changes, marking by store index |
| [sphere-raster](sphere-raster.md) | the sphere-raster pass: the objects it draws, the kernels and buffers it binds, when it releases them |
| [marking](marking.md) | the marking pass: markers, averages and status, edges and ghost edges |
| [text](text.md) | text geometry and its sizes on both backends; what screen-constant sizes exist elsewhere |
| [trackball](trackball.md) | the trackball's wheel and pinch: the input it reads (core's input observer), zoom, its clamp |
| [interaction-picks](interaction-picks.md) | the canvas's hover and click picks, synchronous and asynchronous, and their events |
| [levels-of-detail](levels-of-detail.md) | levels of detail as one ladder of distances: a target's stages by error with size corrections, of any kind in one cull; the spread, fades and the fallback |
