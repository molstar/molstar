# Graphics plans

Plans of the graphics layer (`packages/graphics/src/gl`, `canvas3d`): the backend split, the WebGPU backend and the work
around it. Each plan's Status section has the details; this index lists where each stands. Rules for all of them:
[minimum-capabilities.md](minimum-capabilities.md) (targets and minimum specs) and
[neutral-conventions.md](neutral-conventions.md) (the neutral API follows WebGPU, WebGL adapts).

Follow-ups from the review of the WebGPU branch (correctness, memory, one decision), all fixed or decided:
[../webgpu-followup.md](../webgpu-followup.md).

## Done

- [backend-split.md](backend-split.md): backend-neutral interfaces, so that WebGL and WebGPU backends sit side by side.
- [backend-narrowing.md](backend-narrowing.md): no WebGL specifics outside the backends; neutral readback, picking, Hi-Z
  and context loss.
- [uniform-buffers.md](uniform-buffers.md), [texture-bindings.md](texture-bindings.md),
  [attribute-bindings.md](attribute-bindings.md), [compute-shader-declarations.md](compute-shader-declarations.md):
  uniform, texture and attribute declarations and layouts from the schemas.
- [glsl-in-webgl.md](glsl-in-webgl.md): GLSL inside the WebGL backend, programs as descriptors, the bundle check
  (`pnpm check:backend-bundles`).
- [wgsl-strategy.md](wgsl-strategy.md): hand-written WGSL with a shared preprocessor; every program ported, reversed-Z
  (step 8) with [depth-conventions.md](depth-conventions.md).
- [webgpu-viewer.md](webgpu-viewer.md): the Viewer on WebGPU with every feature WebGL renders.
- [webgpu-compute-shaders.md](webgpu-compute-shaders.md), [webgpu-compute.md](webgpu-compute.md),
  [indirect-draws.md](indirect-draws.md): compute kernels and the GPU surface paths on WebGPU, at parity with WebGL or
  faster for Gaussian surface representations.
- [webgpu-device-limits.md](webgpu-device-limits.md): devices with the adapter's limits, a core-limits test profile.
- [webgpu-draw-overhead.md](webgpu-draw-overhead.md): per-draw CPU work of WebGPU render items reduced.
- [gpu-timer.md](gpu-timer.md): GPU timing per pass on both backends.
- [neutral-conventions.md](neutral-conventions.md): the neutral API follows WebGPU, WebGL adapts; reversed depth and the
  top-left rect origin in [depth-conventions.md](depth-conventions.md).
- [marching-cubes-benchmark.md](marching-cubes-benchmark.md): `pnpm benchmark`, including the render cases.
- [program-switch-frames.md](program-switch-frames.md): adaptive tracing compiles nothing (A); WebGPU frames held while
  a props change's pipelines compile, at most 1 s (B, through pipeline-readiness); new representations and define
  changes appear when their pipelines are ready (kept).
- [marking-performance.md](marking-performance.md): done: marking's depth read from the scene's, the mask over the
  marked instances alone (counted per instance with the markers), the redraw keeping the frame's GPU culling.
- [ssao-performance.md](ssao-performance.md): SSAO at half resolution by default with depth-aware upsampling, reading
  the full-resolution depth (occlusion independent of the resolution), 4x4 ordered kernel rotation; 32 samples kept.
- [gpu-surface-buffers.md](gpu-surface-buffers.md): WebGPU isosurfaces in 4 K vertex chunks of a vertex arena,
  allocated on the GPU without readback (atomic emission), scratch resources kept; multi-draw indirect (step 4)
  postponed.
- [resource-readiness.md](resource-readiness.md): pending work for images, backgrounds, WebGL links and WebGPU
  pipelines, collect mode and the marking warm-up; `ImagePass` rendering once continues in
  [pipeline-readiness.md](pipeline-readiness.md); optional step 5 (asset-backed resources beyond images) not done.
- [depth-conventions.md](depth-conventions.md): reversed-Z on both backends (WebGL with `EXT_clip_control` at WebGPU's
  precision, reversed without the gain otherwise) and the top-left neutral origin; the remaining SSAO banding (far from
  the camera) accepted ([ssao-blur-depth.md](ssao-blur-depth.md) dropped).
- [geometry-preparation.md](geometry-preparation.md): `GeometryUtils.prepare` (GPU surface vertices read back for the
  position iterator, for color and size themes) and one update path in the visuals, replacing
  `TextureMesh.withVertexData`.
- [backend-switch-followups.md](backend-switch-followups.md): geometry that depends on capabilities, the tunnels'
  context in params, fallback to the next backend when a context is lost for good (without loops), and restore as a
  rebuild on a new context (`GraphicsContext.recreate`, in-place resets removed).
- [pass-targets.md](pass-targets.md): pass targets allocated on use (review item M5): lazy storage, released
  when the props and scene don't draw into them, fewer and smaller targets (a default frame 77 MiB opaque, 132 MiB
  transparent instead of 932 MiB at 1872×1536); sharing intermediates between passes measured, not needed for now.

- [shared-textures.md](shared-textures.md): render items share one texture per image object for specs that opt in
  (`tFont`): one GPU copy of a font atlas per context, uploaded once per change.
- [screen-space-lod.md](screen-space-lod.md): sphere levels of detail by their size on screen (`lodPixelSize`, CSS
  pixels, coarser strides 1, 10, 100, 1000), the mesoscale preset's and the particle representations' default.
- [viewport-outside-target.md](viewport-outside-target.md): a Canvas3D frame extending past the canvas cropped by
  Canvas3D (the passes draw the part inside, the camera projects that part of the frame's frustum through a crop
  separate from the jitter's view offset), so no viewport outside the target reaches the backend; the WebGPU backend
  clips one where the device rejects it (Safari 26 on iOS loses the pass) or beyond the spec's bounds, behind a probe;
  checked on iOS.
- [clip-culling.md](clip-culling.md): objects, cells, instances and primitives that clip objects remove entirely culled
  (CPU, GPU culler, vertex stage), primitives they don't touch without per-fragment clip tests: the sphere raster's
  classification by distance bounds made general.
- [shader-compile-time.md](shader-compile-time.md): done: what compiles slowly with an empty cache, inlining avoided
  where one branch runs anyway (solid-interior cylinders 2-3 times faster); no pipeline slow enough to matter now.

- [illumination-performance.md](illumination-performance.md): done: on the mesoscale models the inputs are 85-95% of
  a moving frame's GPU time (the back depth 39-47% of them); the tracing input culled on the GPU in two phases (WebGPU;
  the back depth not by occlusion: MG zoomed at 2560x1440 72.7 -> 51.0 ms); a fixed thickness of 256 Å looks as auto on
  the mesoscale models (23.8 ms, no back depth), auto stays the default (too thick on other models); the back depth at
  half resolution shelved, the rest dropped.

- [graphics-review.md](graphics-review.md): done: the graphics layer review triaged against this branch: late
  callbacks, buffer reclaim, Dawn and visual smoke tests in CI, the multi-sample savings, the large closures split
  (`Renderer.create`, `Canvas3D.create`), the backend folders internal, layering, render pass attachments
  (framebuffers internal to the backends); its follow-ups (geo-split, core GPU compute) deferred.

- [overlay-review-followups.md](overlay-review-followups.md): done: from testing the overlay layer, the scale line an
  export option of its own (a breaking-changes entry), widgets picked at any opacity and `occludedAlpha` in
  `Representation.State` (not hidden geometry params), lit gizmo meshes as an opt-in (`GizmoPart.lit`).
- [gpu-isosurface-lines.md](gpu-isosurface-lines.md): done: isosurface wireframes on WebGPU from the compute marching
  cubes (the CPU's contour lines per cell, written into the vertex arena), drawn by a GPU mode of `Lines`: the
  molecular surface, Gaussian surface and volume isosurface wireframes (7qpd at 0.5 Å: 1.3 s on the CPU, 12 ms), their
  ends read back on request for per-vertex themes.
- [arena-geometry.md](arena-geometry.md): done: geometries in the vertex arena as one concept: an `ArenaSurface` the
  texture mesh and the lines hold (the page table and buffers, the surface kept for reuse, the lifecycle state, one
  readback) instead of the mode bolted onto each, one visual flag (`arena: true`) for its signature and merging.

- [sphere-raster-workgroups.md](sphere-raster-workgroups.md): the sphere raster's work shared in workgroups: measured by
  stage, chunks packed (the yeast cell's raster 5.9 -> 3.5 ms), pixels shared over the workgroup (zoomed 8-15 %);
  subgroup atomics, persistent workgroups and kernel variants measured and dropped.

## In progress or paused

- [ssao-scales.md](ssao-scales.md): done but for review: multi-scale SSAO as a lattice of radii in a window that
  slides with the pixel size (CSS pixels): occlusion at any distance, levels faded in and out (no jumps); the window
  from the kernel's resolution to `reach` viewport heights; its blur and depth-copy picking by size on screen; the JBU
  range kernel for the upsampling measured no better and dropped.
- [hdr-chain.md](hdr-chain.md): steps 1 to 10 and 12 done: half-float colour targets on demand up to an output step in
  core (tone mapping or a clamp), the linear colour space, the extended range on HDR screens, the light modes (Classic,
  Natural, HDR); of the HDR exports the gain-map JPEG done, OpenEXR, video and Display P3 deferred.
- [load-time.md](load-time.md): the yeast cell's load, 14.2 s of CPU to the first frame, now first drawn 2.47 s after
  navigation in Prism (the GPU-side structures built on the GPU or not at all, uploads of runs and colors cut, the
  precompile complete); stopped, what is left of the 1.7 s from the data listed in its Status.
- [instance-index.md](instance-index.md): the instance grid split: steps 1 to 4 done (the grids pending, built at the
  first CPU cull; pose changes without a layout); adds and removals after a plan for editable particle lists; the
  WebGL steps 5 and 6 deferred.

- [stereo-gpu-culling.md](stereo-gpu-culling.md): every view of a frame culled on the GPU: one cull for stereo's eyes
  (both by the sphere raster), a scaled camera culled in the unscaled world (XR), occlusion against one pyramid of both
  eyes (the yeast cell in stereo 8.1 ms a still frame, 60 before); multiview on WebGL and view instancing on WebGPU (a
  proposal) deferred.
- [backend-selection.md](backend-selection.md): the Viewer and the plugin default to `auto` (WebGPU where capable);
  backend sets, the bundle check, Viewer variants with one backend and runtime switching
  keeping the scene done.
- [webgpu-draw-submission.md](webgpu-draw-submission.md): render bundles as draw lists for every pass but illumination's
  inputs, data changes replayed, layers A and caps done; changing chunks drawn directly, `drawLists` on by default
  (no slower than without in the measured cases); step 8 open
  (upper bound: `render/boxes-1000` CPU 5.5 to 0.1 ms per frame).
- [draw-table.md](draw-table.md): objects as flat rows (scene facts, renderer pass masks and per-view loops) replacing
  per-object planning, done (steps 1-5); its GPU side superseded by GPU culling per merged object (its unused row
  buffer removed).
- [shared-draw-resources.md](shared-draw-resources.md): geometry sub-allocated in shared buffers, theme layers in
  storage pages updated by range, shared object groups done (WebGPU replay of 10k draws 37 to about 1 ms per frame
  measured); the CPU geometry store deferred (measured: little to gain).
- [merged-smoothed-layers-gpu.md](merged-smoothed-layers-gpu.md): smoothed layers on CPU meshes splatted and, merged,
  sampled per vertex by compute kernels on WebGPU, done (all 420 units of 60 copies of 7qpd 2.75 s to 33 ms a frame
  merged, 20 ms per group), the grids sampled at their cells' corners in every shader; WebGL stays on the CPU splat.
- [smoothed-arena-colors.md](smoothed-arena-colors.md): smoothed colors and layers of GPU surfaces per vertex, through
  a page's index in its surface (the CPU meshes' path reused), so that they merge, in progress (steps 1 to 4 done: a
  page's index, the sampling of arena vertices, the smoothing per vertex, merged; the grids dropped in a step of their
  own, then measured).
- [merged-render-objects.md](merged-render-objects.md): CPU-side merging the main path for units representations
  (always, `renderMerged` removed), update costs, geometry and layers without copies, the costs per member, GPU
  culling with occlusion (`gpuCulling: 'auto'`, from 20k instances) done; left: the visuals' own update work (the GPU
  culling's instance copy on weak GPUs measured, about 2% to gain, not taken up).
- [shader-f16.md](shader-f16.md): paused after measuring: the impostor lighting in half precision 6-11% faster on an
  integrated AMD GPU, 4-12% slower on NVIDIA (the conversions); per-GPU choice not worth it now.
- [pipeline-readiness.md](pipeline-readiness.md): `prepare` from params without rendering (pipeline requests, renderer
  collect, passes as plans, `Canvas3D.prepare`, frames held after props changes, prepared compute kernels) done;
  snapshot replay without compile hitches (step 6): precompile lists (object signatures, recorded and prepared) and
  their derivation from a state's params, prepared when a state or story is loaded, done and measured (WebGPU stories play
  without compiling); fewer variants per signature done (kinase story: 24 signatures, 1.6 s on WebGPU); WebGL's first draws into several
  targets (an ANGLE compile once per browser) accepted; representations prepared with their data while they build (step
  7, particle targets included): an added representation's wait after its commit 0 where the build outlasts the compile.
- [fewer-defines.md](fewer-defines.md): paused, good enough for now: the color, size and instance-granularity types
  as runtime selectors (kinase story 24 to 18 precompiled signatures), the clip object count on WebGL (WebGPU keeps it
  a pipeline constant); the shading switches measured, not converted (a frame cost for programs rarely saved); the
  layers' presence open.
- [storage-buffers.md](storage-buffers.md): done, in part by other work: the theme layers read from shared storage pages
  on WebGPU ([shared-draw-resources.md](shared-draw-resources.md)), an item's layers beyond the binding limit across up
  to 4 pages; the layers `DataSpec`s with accessors in GLSL and WGSL, WebGL laying them out.
- [sphere-impostors.md](sphere-impostors.md): indexed quads done (18-28% with many small spheres, one shared index
  buffer per context); before: analysed, paused: sphere impostors are fragment-bound and get no early-Z
  (depth writes); conservative depth without gain on NVIDIA; WebGPU's WGSL shading costs 3.8 ms more at 2560x1440
  (generated code).

- [direct-volume-performance.md](direct-volume-performance.md): done but for step 9 (a compute marcher: not worth it on
  the numbers): box clipping, transparent samples skipped, jitter, empty-space skipping, half resolution,
  pre-integration, value-only grids (a quarter of the memory); the volume pass 0.4-1.2 ms at 2560x1440 (from 6-34 ms).

- [direct-volume-quality.md](direct-volume-quality.md): pre-integration and normals from the values done; shading by the gradient's magnitude
  and ambient occlusion built and removed (not good on our data); shadows and volumes in illumination not for now.
- [gizmo-layer.md](gizmo-layer.md): overlay layers replacing `HandleHelper` and `CameraHelper` (gizmos above the
  scene, scene depth as occluded alpha, screen-constant size; the corner axes on a screen-anchored layer); steps 1 to 9
  done (the overlay layer, drawn and picked above the scene, out of its bounds; the scene's depth per object by
  occluded alpha; meshes and lines of constant size on screen; `HandleHelper` removed; the screen layer with the
  corner axes and a scale line; the gizmo library and Prism on the overlay, with facing fade, drag
  dimming, hit areas (the clipping gizmos' too), billboards and unlit handles with a rim; DOF before the overlay).

- [gaussian-splats.md](gaussian-splats.md): steps 1 to 10 of 10 done: Gaussian splats (3DGS) as a geometry kind on WebGL2
  and WebGPU: rotation, scales and opacity per splat (`tSplat`, `rgba16i`) beside `tPositionGroup`, EWA projection, a
  back-to-front order (`tSplatOrder`, a counting sort when the view turns, on the GPU on WebGPU), one blended pass after
  the other transparency; PLY (3DGS and the compressed layout), `.splat`, `.spz` and `.sog` files, picking, marking,
  layers, view-dependent color; data-layer pages by the schema's layers; WebGL1 by float pages; SOG read in place on
  the GPU (its images as textures, decoded by the shaders), upright as the shape's transform. Next: depth for
  post-processing (proposed), [gaussian-splats-lod.md](gaussian-splats-lod.md).

- [gaussian-splats-lod.md](gaussian-splats-lod.md): planned: PlayCanvas's streamed SOG (`lod-meta.json` over chunk
  files, levels of detail by distance within a splat budget): the loaded files' images as layers of texture arrays read
  in place, the selected ranges drawn and sorted as one object; the folder SOG, the manifest, layers, streaming.

- [gizmo-controls.md](gizmo-controls.md): proposed: z-fighting of solid-interior caps with clip visuals; gizmo rings at a
  constant rate, free rotation as the trackball; the clip gizmos' turn handle, the slide arrow's fade an option.

- [shader-analysis.md](shader-analysis.md): done: every reachable variant compiled on every backend, GLSL and WGSL
  reviewed side by side for parity and numerical hazards, the costliest passes measured and analysed.

- [shared-markers.md](shared-markers.md): proposed: one marker layer for the visuals of a structure group with the
  same location iterator (element, polymer, …) and marker actions, a mark applied once, the data-page range shared;
  gated on measuring how often groups are shown twice.
- [primitive-expansion.md](primitive-expansion.md): per-item data expanded in the renderer; done for spheres and
  points (one position-group array, shared quad indices, levels of detail), cylinders (`tCylinder`, shared box
  indices: 48 instead of about 360 bytes a cylinder), lines (`tLine`, strips included: 32 instead of about 170
  bytes) and text (`tText`: 64 instead of about 170 bytes an item); counts explicit (data vertices); open: shared index blocks.
- [vertex-inputs-and-varyings.md](vertex-inputs-and-varyings.md): done: per-instance data (the transform as 3 vec4,
  merged segment data by member), per-primitive varyings flat and packed, layer scalars packed, mesh normals
  oct-encoded.
- [modular-passes.md](modular-passes.md): in progress (steps 0–10, 12–16 and 20 done): screen effects as public
  modules in a list per canvas (props built from it; groups, classes and a user priority ordering them) and one chain
  for every output path, the effects and optional passes optional to bundle and created on first use; views drawn into
  outside targets, a composition interface of WebGL or WebGPU handles (layer points, frame events, depth and id
  queries), video export without its per-frame CPU round trip. Deferred: transmission (step 18), screen-space
  reflections (step 17), shadow maps; material layers in their own plan.
- [merged-segment-caps.md](merged-segment-caps.md): done: merged objects' solid-interior caps only for the segments
  the near plane or a clip object cuts (4V6X merged near cut: WebGPU 1.19 → 0.96 ms GPU, as unmerged).
- [webgl-compile-on-link.md](webgl-compile-on-link.md): done: WebGL shaders compiled when a program links, not when a
  render item creates its variants (4V6X ball-and-stick add and commit 92 → 70 ms; open: the reporting GTX 980).
- [draw-table-observing.md](draw-table-observing.md): paused: the draw table observing only the cells drawing and
  marking read; observing all costs 23 MB of 550 MB for 2888 unmerged objects (36ZA), not worth the complexity for now;
  merged objects observe their members' marks only (done).
- [many-units.md](many-units.md): proposed: 100k small units merged within a tab's heap, the memory per member from
  about 41 KB to under 10 KB (never more sphere extrema than points, absent layers shared, no instance grid for one
  instance, hashed merge keys).
- [merged-from-units.md](merged-from-units.md): done: merged objects built from the symmetry groups by one visual,
  without a visual, render values and render object per member (7.9 KB a unit at 100k units).
- [merged-units-core.md](merged-units-core.md): proposed: every units representation merged on one segment core (what
  does not merge today given the segment data it lacks; GPU surfaces on WebGL the only plain objects), one table of a
  segment's keys, parts owning their shared values, updates by the builders' update state and transactional, one
  merged object form, culling not tied to merging.
- [merged-segment-draws.md](merged-segment-draws.md): merged objects of many single-instance segments: the cull view
  by one version done (70 → 50 ms a moving frame of the NPC capsid); item-range draws (GPU 1.31 → 0.23 ms) and
  flattening rejected (complexity, clipping by the original unit); culling by batches open.
- [chunked-impostor-draws.md](chunked-impostor-draws.md): paused (its reason an uncapped benchmark's): sphere impostors of merged objects culled on the GPU
  drawn from chunks of culled instances, one indirect draw an object and phase, not a record a member, level and phase
  (the yeast inside: about 11,000 records a frame, Chrome's GPU process busy, every write waiting).

- [sphere-compute-raster.md](sphere-compute-raster.md): small opaque spheres rasterized by compute kernels into a
  visibility buffer (64-bit `atomicStoreMax` of depth and id, `atomic-vec2u-min-max`), shaded once per pixel by a
  resolve in the opaque pass: through the renderer with draw lists, the split per instance of merged objects culled on
  the GPU, occlusion, instance and pixel clipping (clipping layers too), prepared ahead; `sphereRaster` 'auto' (objects
  culled on the GPU) the default, to be revisited. Up to 7× faster zoomed into PetWorld; large spheres, transparency,
  the other variants and devices without the feature keep the impostors.

## Dropped

- [sphere-occlusion.md](sphere-occlusion.md): occlusion per sphere in the impostors' vertex stage against the depth
  pyramid: measured, it occludes none of the overdrawing spheres (neighbors at about the same depth; the pyramid's
  coarse texels see the background through gaps).
- [batched-draws.md](batched-draws.md): many objects of separate representations per draw (merged geometry, object and
  material blocks by index, solo and merged programs); built, then removed: Mol* has at most about 1k such objects,
  many units of a representation are served better by merging (`units-1000-spacefill` merged 0.43 ms, batched
  2.43 ms per frame).
- [ssao-blur-depth.md](ssao-blur-depth.md): linear depth in the SSAO target is good enough; reading the scene depth in
  the blur (slower) only for banding beyond about 400 Å from the camera.
- [sphere-depth-prepass.md](sphere-depth-prepass.md): a depth pre-pass for sphere impostors; dropped after measuring,
  the depth-only pass costs about as much as the impostors without lighting; its read-only depth passes kept.
- [webgpu-sync-readback.md](webgpu-sync-readback.md): synchronous picking reads on WebGPU through a canvas copy; worked
  in Chrome and Firefox, dropped because clicks already wait for the asynchronous read (API callers await
  `Canvas3D.asyncIdentify(…).wait()`).

## Not started

- [glow.md](glow.md): done but to review in use: bloom whose reach follows the image's size, the glow light (emitted
  light on the scene, screen space, transparent objects too), tone mapping as an extension effect; shadows open.
- [video-export-speed.md](video-export-speed.md): planned: the video export's settings by what they cost and show (the
  sample level, the encoder's latency, hardware and codec), a WebGL2 slowdown checked, rendering overlapped with
  encoding measured again.
- [shader-backgrounds.md](shader-backgrounds.md): steps 1 to 6 done: a background drawn by a fragment shader of a
  preset (an app adds its own), as an extension on the screen-effect API (time, pointer and camera inputs; GLSL on
  WebGL, WGSL on WebGPU), with generic additions in graphics: underlay effects, the pointer in `EffectView`, runtime
  programs with a compile status, and output-only frames that keep the scene's image and accumulation.
- [idle-shader-precompile.md](idle-shader-precompile.md): planned: the likely next programs, pipelines and kernels
  (the current props' toggles, layers of the drawn objects, representations not drawn yet, GPU surface kernels)
  compiled in idle time, bounded, in a background lane that never holds a frame and yields to what frames need.
- [gpu-surfaces-review.md](gpu-surfaces-review.md): done: follow-ups from the review of the GPU surfaces (a
  molecular surface too large for the GPU left empty, the blob bounding sphere by smoothness, the blob GPU buffers and
  limits, incomplete fields reported, NaN blobs, a destroyed visual's pending geometry, CPU time and memory).
- [material-layers.md](material-layers.md): planned (from modular-passes): material layers as registered kinds (a
  `LayerKind` descriptor, the schema cells, accessors and `Visual.setLayer` generated from it) replacing the per-layer
  API across graphics, repr, the plugin, MVS and Prism; then transmission per group as a kind.
- [merged-arena-surfaces.md](merged-arena-surfaces.md): proposed: surfaces in the vertex arena as members of merged
  objects (per-segment draws, page tables in one buffer) and the fields of an update's units computed together (one
  set of dispatches by segment): the GPU's fixed cost per unit (1000 chains: 296 ms of a 350 ms frame) and a render
  object per unit; measured first.

- [sparse-band-grid.md](sparse-band-grid.md): in progress: the molecular surface's WebGPU field and marching cubes in
  8³ bricks of the band the surface can cross (7qpd: a quarter of the cells at 0.5 Å, a sixth at 0.25 Å), marked from
  the candidates' distance ranges, no dense texture or buffers; then the CPU SES and the Gaussian surface.
- [gpu-molecular-surface.md](gpu-molecular-surface.md): in progress (the exact SES field on the CPU done, replacing the sampled one): the SES as an exact field on the GPU (Quan & Stamm: the distance to the SAS's complement from faces, edges and vertices; SAS circles and vertices built by compute kernels as in Plateau-Holleville et al. 2024) into the compute marching cubes; the molecular skin surface by a per-voxel convex QP without a Delaunay complex; an exact CPU field as fallback and reference.

- [gpu-blob-surface.md](gpu-blob-surface.md): done: blob surfaces on WebGPU: the grouping (grid seeds, Lloyd passes,
  `emeans`), the ellipsoid and spherical-harmonics fits (up to the device's degree: 6 to 10), the field in bricks and the compute marching
  cubes, nothing read back; units batched, the grid kept across changes of the props. 3j3q a unit each: 205 ms against
  0.55 s on the CPU, spherical harmonics of degree 6 0.37 s against 2.92 s (the CPU's own 4.15 s to 2.92 s, the NPC's
  21.8 s to 10.1 s); the NPC's small units stay on the CPU.

- [mesoscale-lod.md](mesoscale-lod.md): proposed: levels of detail for mesoscale scenes: one metric (error on screen
  in CSS pixels), bands (several representations of a target over one instance source, chosen by the cull), exact
  dithered crossfades (nested sphere levels by a geomorph), fades in time for loads, proxies a particle, instance
  overrides (a few posed, pinned or hidden; the nearest promoted), moving instances (bounds by reach or law, a
  spatial index for free motion), motion evaluated on the GPU, mesh levels by index ranges, aggregates a region
  far away; how it fits meso\*'s render IR and runtimes.
- [lod-ladder.md](lod-ladder.md): proposed: one ladder of levels by a rule (any count, the same distances for every
  target) and stages a target (what it draws at a level, any kind), a member's map between them; sphere strides by the
  data's dimension, a size correction a stage (sphere scale, a surface's normal offset, a tube's width), far spheres for
  meshes and tubes, a member's stages in several objects over one cull.
- [copy-visuals.md](copy-visuals.md): proposed: a store an instance source, every visual of its representations a
  member over one cull (overlapping and concurrent visuals, size corrections coupled within a selection, one stage of
  the copy far out).

- [clip-drag.md](clip-drag.md): a clip object's drag on the yeast cell was about 74 ms a mousemove, all CPU (every
  particle target updated in full, every merged group checked); the merge check cheap and a clip-only path done
  (PetWorld's update a frame 1.59 -> 0.22 ms); next: the yeast cell measured.

- [object-transforms.md](object-transforms.md): built (steps 1-4; next: one transform per merged object): a transient transform for transient visualization only (a
  drag before its release), a per-object matrix the vertex stages and the culling apply (`previewTransform`,
  `uObjectTransform`, merged members' in their segment data); placements stay baked: a drag frame writes a uniform and
  a sphere, not the instances, grid and culler layout.
- [many-culled-objects.md](many-culled-objects.md): analysed: the mesoscale explorer's PetWorld (150 objects, one per
  model) with the sphere raster 7.5 times slower a moving frame (4.0 -> 30.3 ms): `auto` culls objects of 100k spheres
  on the GPU where the device has the raster, each with passes and dispatches of its own; one pass per culling phase
  and cached kernel bind groups done; dispatches over all objects (a culling pool) built and measured (4-6 ms), then
  removed (memory and coupling costs); a budget done: objects culled on the GPU for the raster only culled there where
  the raster takes them, the 8 largest with `auto` (whole rotating 26 -> 4.2 ms); next: visibility per instance in
  render objects and the explorer on fewer representations, merging across representations if needed.

- [multi-draw-indirect.md](multi-draw-indirect.md): multi-draw indirect not used (no gain measured); many objects' passes
  replayed while the camera moves (solid interiors no longer view dependent, rows unculled while the visible set
  changes) done, GPU culling's threshold 20k -> 50k instances; immediates measured, no gain (dropped).

- [clip-ghosts.md](clip-ghosts.md): built (the inverted clip test, the pass, the composite, the CPU and GPU culling, the raster, Prism, illumination):
  what clip objects remove drawn as a faint ghost (a tint and its edges, the
  front-most removed surface) by a pass of its own: the clip test inverted (the clip culling's classes serve both
  lists), a coarser sphere level, a low-resolution target, composited as the marking pass's ghost edges.
- [cull-workgroup-limit.md](cull-workgroup-limit.md): built: the merged culler's kernels dispatched over two
  dimensions, past WebGPU's 65,535 workgroups per dimension (about 4.2 M instances or cells); open: its region buffers
  past 2 GiB a buffer.
- [culled-instance-indices.md](culled-instance-indices.md): built and measured (the opaque pass the same or less, +13% zoomed into impostors moving): the culler's regions as 4-byte instance indices
  instead of copied attributes (12× smaller), read through a culled program variant; past 2 GiB a buffer.
- [webgpu-xr.md](webgpu-xr.md): XR on WebGPU through `XRGPUBinding` behind the neutral `GraphicsXR`.
- [core-gpu-compute.md](core-gpu-compute.md): a neutral map-kernel tier and GPU algorithms in core.
- [geo-split.md](geo-split.md): the non-GL part of geo into core (the marching cubes done; primitives, array math, then
  geometry data split from rendering).
- [attribute-color-size.md](attribute-color-size.md): per-vertex color and size attributes, to be considered.
- [dual-source-blending.md](dual-source-blending.md): dual-source blending where available, for features (colored
  transmission in blended transparency, per-pixel accumulation weights); not for performance, and not for the passes
  with multiple render targets (WBOIT, DPOIT).
- [geometry-residency.md](geometry-residency.md): proposed, deferred for now: CPU copies of geometry released as soon
  as the purpose they were created for is served (drawn: after upload; exported: after writing), configurable;
  recomputed or read back on demand (the lost-context path widened); playback without allocations (geometry buffers
  with slack handed out as views, a scratch arena per thread for intermediates); CPU bytes accounted; measured: most of
  what CPU meshes hold (89 % of 3j3q's cartoon at `medium`).
- [two-phase-culling.md](two-phase-culling.md): built, on by default: what the previous frame's pyramid left out of GPU-culled
  objects tested against a pyramid of the frame's depth so far and drawn in the same frame, by the sphere raster too:
  exact while the camera moves and when it stops, 0.4-1.0 ms a moving frame at 1280×720, still frames unchanged.
