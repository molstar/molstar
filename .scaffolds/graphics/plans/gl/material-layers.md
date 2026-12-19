# Plan: Material layers as kinds

## Status

Not started: planned (moved out of [modular-passes.md](modular-passes.md), its §7 and step 19). Goal: the per-group
and per-object material properties generalized, so that a new layer (transmission per group) is a kind registered,
not a 30–40 file change. Transmission per object, the first user of a new material property, is deferred there (its
step 18): this plan does not wait for it, transmission per group follows both.

## Today

Per-group layers (marker, overpaint, transparency, emissive, substance, clipping, wiggle) are each written out by
hand; nothing describes them as data. Adding one, with emissive as the template, touches:

- data: a `geo/geometry/<x>-data.ts`, a schema in `renderable/schema.ts` spread into `BaseSchema`, the WebGPU
  `DataLayers` list (`webgpu/data-layers.ts`, appended to keep the page bits), `createEmpty<X>` in the nine
  geometries' `createValues`, merged objects (`renderable/merged.ts` `BaseTexSpecs` and type checks, `repr/merged.ts`
  `MergeTypeKeys`);
- shaders: GLSL `color-vert/frag-params`, `assign-color-varying`, `assign-material-color`/`apply-light-color`, the
  image and direct-volume programs; WGSL `varyings.wgsl.ts` (an inter-stage location: 0–8, 14, 15 are taken of 16),
  `material.wgsl.ts`, `output.wgsl.ts`; `ignoreDefine` per variant (`shader-code.ts`) and the WGSL type list;
- repr: `repr/signatures.ts` layers, a near-copy `set<X>` in `repr/visual.ts` (setOverpaint … setWiggle are six
  copies), smoothing per layer, `theme/<x>.ts` (Loci layer: remap, merge, filter, script, bundle),
  `Representation.State`, and the setters and remaps of units, complex, volume, particles and shape representations;
- plugin: an effects transform with `registerTransformLayer`, a helper, the catalog, the default registry, the
  component manager, theme strength; Prism's style layers and the geo exporters.

Generic already: WebGL data textures from any `DataSpec` (generated `read_<name>` accessors), the WebGPU accessors
from the `DataLayers` list, and the plugin's state sync (`SyncStructureRepresentation3DState`, any field of the
state).

Per-object material: `Material { metalness, roughness, bumpiness }` (`core/util/material.ts`) as material uniforms;
the shading switches are per-geometry params and defines (`dXrayShaded`, `dCelShaded`, …). The substance layer's rgba8
is full (three channels and the weight). No transmission or IOR exists anywhere.

## Design

- A `LayerKind` descriptor in graphics: name, data format (`r8`, `rgba8`), channels and their encoding, which
  layer types it supports (texture, vertex-instance, volume-instance), whether it is smoothed, which variants read
  it, its draw facts (as transparency and emissive select passes). Generated from the registered kinds: the
  schema cells (`t<X>`, `d<X>`, `d<X>Type`, the grid cells, `u<X>Strength`) spread into `BaseSchema`, `createEmpty`
  in every geometry, the WebGPU `DataLayers` (built-in kinds in today's order, then new ones: the page bits stay),
  merged specs and `MergeTypeKeys`, signature layers, and one `Visual.setLayer(kind, layer)` replacing the six
  `set<X>` copies.
- Kinds are a public registry like effects: the built-in kinds always registered (they are small and read by the
  core programs), new kinds registered before the representations that use them are created; a kind brings its
  shader code for the programs it supports.
- The per-kind API goes (breaking changes allowed): `theme/<x>.ts` become one `Layer<T>` with a value codec per kind;
  `Representation.State` holds `layers` keyed by kind instead of the named fields (`overpaint`, `transparency`, …,
  `themeStrength` by kind too); `Visual` has `setLayer` only; the plugin has one layer transform and one helper taking
  a kind, replacing the six effects transforms, their helpers and the component manager's per-kind code. Snapshots
  with the old transforms are mapped to the new one when loaded; MVS, Prism's style layers and the geo exporters move
  to the kinds.
- Shaders stay written by hand per kind (what a layer does to shading is not generic), reading through generated
  accessors. Inter-stage locations are the constraint on WebGPU (two left): a texture-type layer can be read in the
  fragment shader by the flat group index instead of a varying (measure:
  [vertex-inputs-and-varyings.md](vertex-inputs-and-varyings.md) packs varyings too).
- Transmission per group: a kind of its own (`rgba8`: transmission, thickness, IOR, weight), not a wider substance.
- Layer presence stays a define ([fewer-defines.md](fewer-defines.md) leaves it open): it keeps a kind's code and
  bindings out of programs that don't use it, which is what "optional to compile" means for layers.

## Steps

1. Layer kinds with their registry and the per-kind API replaced (graphics, repr, the plugin, MVS, Prism's style
   layers, the geo exporters; snapshots with the old transforms mapped when loaded).
2. Transmission per group, after transmission per object ([modular-passes.md](modular-passes.md) step 18, deferred).

Breaking changes (the per-kind layer API) go into [../breaking-v6-changes.md](../../../../.changelogs/v6/migration.md) as they land.

## Decided

- Layer kinds may change the public API as needed.
- Layer kinds can be written outside the workspace: their interface is public API.
- Transmission per group a kind of its own, not a wider substance.

## Decisions open

- Per-view layers (marks, overpaint differing between views of one scene) in scope for layer kinds, or left out.
