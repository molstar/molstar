# Change Log

All notable changes to this project will be documented in this file, following the suggestions of
[Keep a CHANGELOG](http://keepachangelog.com/). This project adheres to [Semantic Versioning](http://semver.org/) for
its most widely used - and defacto - public interfaces.

Note that since we don't clearly distinguish between a public and private interfaces there will be changes in non-major
versions that are potentially breaking. If we make breaking changes to less used interfaces we will highlight it in
here.

## [Unreleased]

## [6.0.0-dev.1] - not released yet

In preparation: the packages are versioned and checked for publishing, but nothing is on npm yet. It will be the first
publish of Mol\* v6: the `@molstar/*` packages and the `molstar` browser distribution, at one version. A development
release: v6 APIs may still change before 6.0.0. The full notes are in
[.changelogs/releases/6.0.0-dev.1.md](.changelogs/releases/6.0.0-dev.1.md); everything that changed from 5.x is in
[.changelogs/v6/changes.md](.changelogs/v6/changes.md), the migration notes in
[.changelogs/v6/migration.md](.changelogs/v6/migration.md), the 5.x history in [.changelogs/v5.md](.changelogs/v5.md).

### Packages

- ESM packages instead of `molstar/lib/...`, no CommonJS build, Node 22.13 or later: `@molstar/core` (`mol-util`,
  `mol-math`, `mol-data`, `mol-task`, `mol-state`), `@molstar/io`, `@molstar/model` (`mol-model*`), `@molstar/graphics`
  (`mol-gl`, `mol-geo`, `mol-repr`, `mol-theme`, `mol-canvas3d`), `@molstar/struct-query-language` (`mol-script`'s languages),
  `@molstar/engine`, `@molstar/plugin-ui-v5`, `@molstar/engine-headless`, `@molstar/mvs`, `@molstar/mvs-builder`,
  `@molstar/<name>-extension`, `@molstar/viewer-v5` (the classic Viewer), the servers (each runnable with `npx`) and
  CLIs
- `molstar` carries only the browser distributions
- `@molstar/engine` is the plugin engine (v5's `mol-plugin`: `PluginContext`, the state tree, transforms), shared by
  Struct\* and the classic UI; the classic UI and Viewer are `@molstar/plugin-ui-v5` and `@molstar/viewer-v5`. v7
  reconciles which parts are engine and which the v5 plugin.
- New: Struct\* (`@molstar/struct-plugin`, `@molstar/struct-viewer`; beta), Seq\* (`@molstar/seq-core`,
  `@molstar/seq-viewer`), `@molstar/ui`, and the bond orders, command language, screen effects and shader backgrounds
  extensions

### Highlights

- Graphics: a WebGPU backend, the default where capable; effects and passes composed per canvas; tiled images and HDR;
  GPU culling, levels of detail and surfaces computed on WebGPU; an exact molecular surface; faster direct volumes
- Plugin: explicit composition from registries (#1961); downloads as Response Data held once as bytes; faster snapshot
  transitions, trajectory frames and scenes of many structures
- Core and IO: downloads by `fetch` with range reads and limits; parsing from bytes; hardened zip, gzip and MessagePack;
  the `repr` tree and reactive states
- Model: pluggable bonds and bond-order perception; molecules whole across periodic boxes; particle packs and tiles
- MVS: selectors through model indices; faster animated stories; standalone MolQL in `@molstar/struct-query-language`
- Video export (was MP4 export) on Mediabunny; ModelServer memory leak fixed and request handling bounded

### Breaking

- [Breaking] Plugin registries start empty (`DefaultRegistry`); `PluginSpec.actions`, `animations` and `customFormats`
  are registry entries; `StateTransforms` is removed; default specs move to `default-spec` modules (#1961)
- [Breaking] Script languages other than MolScript are enabled by importing their transpilers; particles by
  `ParticlesRegistry`
- [Breaking] `GraphicsContext` replaces `Canvas3D.webgl`; `Canvas3D.identify` may return `'pending'`; a canvas draws
  only the effects and passes it lists
- [Breaking] Downloads give Response Data; `AssetManager` is an interface; `Column.__array` is `storage()`; CSV follows
  RFC 4180
- [Breaking] Geometry data and params: per-item data arrays, integer ids, `renderMerged`, `lodLevels`, `probePositions`,
  `jumpLength` and `preferWebGl1` removed; sizes in heights of the image
- [Breaking] `@molstar/mp4-export-extension` is `@molstar/video-export-extension`; MVS's `UpdateTarget` builds a
  serialized tree

### Fixes also released in 5.x

- Fix a `static-frame` viewport at a fractional pixel ratio: rounded to whole device pixels
- Fix the trackball's drag after a pixel ratio change under a held drag
- Fix a pick right after a pixel ratio change reading past its targets
- Fix `waitForGpuCommandsComplete` never settling after a WebGL context loss
- Fix a key pressed on the page and released in a field that took the focus staying down for the trackball
- Fix cubic interpolation of images (volume slices) on the edge between two texels
- Fix volume slices: half a cell off their grid points, outer cells cut, uneven cells, picking, periodic placement
- Fix highlighting and selecting a volume or isosurface by instance
- Fix the unit cells of periodic volumes with an origin or a skewed cell
- Fix WebGL2 3D textures repeating along their third axis (`TEXTURE_WRAP_R` left at REPEAT)
- Fix the bounding sphere of a skewed box (`Sphere3D.fromDimensionsAndTransform`) too small
- Fix a CIF core file's space group `P-1` without its number read as `P 1` (thanks @Addey34)
- Fix an image (`ImagePass`) with multi-sampling in mode `temporal` drawing none of its samples
- Keep molecular files selectable in the mobile Safari file picker
- Fix auto quality's resolution of sparse structures (an NPC of 525 k beads: 20 Å → 3 Å)
- ModelServer and VolumeServer: `idNormalization` config prop (`pdb-extended`, `pdb-legacy`) (#2085)
- Fix `SimpleBuffer.fromUint8Array` and `FileHandle.fromBuffer` ignoring the `byteOffset` of a `Uint8Array` view
- Fix blob surfaces' `clustering` not taking the nearest cluster centre; its default is 1 iteration (#2081)
- Fix generated distinct color palettes repeating colors from about 30 colors on (#2081)
- `cameraClipping.near` (`Camera.Snapshot.clipNear`): off, the clipping radius moves only the far plane (#2067)
- Fix unit transforms (Unwind Assembly, Explode) not moving representations of other symmetry groups
- Fix clearing unit transforms (`unitTransforms: null`) leaving the units at their last transforms
- Fix `Structure.instances` giving units of one id where a transform is the identity
- Fix smoothed colors and layers of surfaces being sampled half a grid cell off in x and y
- Fix reading a `file://` URL in Node.js: its path decoded, a Windows drive's leading slash dropped, no query or
  fragment
- Fix bloom drawing nothing on a canvas drawn at the size it was created with
- Fix side-by-side stereo: post-processing reading the other eye's half along the seam between the eyes
- Fix the multi-sampling level's description: 2^level samples, not level²
- Fix the marching cubes giving a vertex the id of its edge's lower end instead of the nearer one
- Direct volume `renderMode`: `composite` (as before) and `maximum`, a maximum intensity projection (#2066)
- Direct volume `renderMode` `attenuated` and `additive`, with `attenuation`; the projection presets (#2066)
- Fix the direct-volume transfer function going nearly transparent right past a control point of opacity 1 (#2066)

## Earlier versions

The 5.x history (v2.0.0 to v5.13.1) is in [.changelogs/v5.md](.changelogs/v5.md).
