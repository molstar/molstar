# Sphere raster: opaque spheres rasterized by compute, the kernels bound to their objects

## Intent

Far, small spheres cost an impostor's quad each for a few pixels. The sphere-raster pass
(`gl/compute/sphere-raster-pass.ts`, `sphere-raster.ts`, WebGPU) draws the opaque spheres of eligible objects into a
visibility buffer by compute, and their impostors skip what it drew, so a scene of millions of particles draws at the
cost of its pixels.

## Precedents

- Software rasterization of small primitives in compute (visibility-buffer renderers, compute rasterizers for points):
  taken, a visibility buffer resolved by a fullscreen pass; not taken, transparency (it draws opaque spheres only).

## Decision

- **Eligible objects**: visible, opaque, not disposed, with `dSphereResolve` and a fullscreen resolve
  (`isSphereRasterEligible`); others drawn by their impostors alone.
- **The passes it is resolved in**: the opaque pass, illumination's input and its back depth, one resolve by the
  variant of the pass; prepared after the cull, finished before the next one. The kernels are the same, a uniform keeps
  the farthest far hit for the back depth, culled without occlusion. No setting of its own: what `sphereRaster` says
  holds for all three, and an object the frame leaves to the CPU is drawn by the raster in none of them.
- **Kernels by object**: per object a set of buffers and kernels (`ObjectKernels`: chunk, args, the raster kernels,
  transforms and instances where not culled, clip objects, the region blocks, block firsts and dispatch), keyed by the
  render item's id, made when the object is first drawn, grown in place.
- **Bound objects**: an object the pass wrote its buffers into is in `bound`. At each `prepare` the pass releases the
  kernels of a bound object whose `state.disposed` is set (`raster.release`). `destroy` clears what is bound and frees
  every kernel.
- **Released by the owner's flag alone**: a renderable missing from one `prepare` may be drawn by another view of the
  same canvas, so the pass never releases by absence. In debug mode, a bound object that no view listed for 60
  prepares and that is not disposed is logged with its id, so an owner that forgets the flag is found.
- **Held objects**: merged objects culled on the GPU keep their values while drawn by the last views (`held`),
  released when no longer drawn (`release`: the impostors draw all their spheres again).

## Rejected alternatives

- Released by the scene's removal alone: the pass sees renderables, not the scene's changes.

## Consequences

- An object that leaves the scene without being marked disposed keeps its kernels until the pass is destroyed: the
  owners of render objects mark them disposed (`Visual.destroy` does, a page store for what it drops).

## Tensions

- Release by a flag another part sets, against release by what the pass no longer sees: the flag is cheap and explicit,
  and its omission leaks silently.

## Self-check

The claim: an object's kernels live while the object does. Negated: kernels outlive their object. That world explains
the buffers left after a page store drops its object without marking it.

## In the specs

| Decision | Where |
|---|---|
| Eligible objects | sphere-raster › 1. Eligible objects |
| The passes it is resolved in | sphere-raster › 4. The passes it is resolved in |
| Kernels by object; bound objects; released by the owner's flag; held objects | sphere-raster › 2. Kernels |
