/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { StateSelection, type StateTransform } from '@molstar/core/state';
import type { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { VisualBands } from '@molstar/graphics/repr/visual-bands';
import type { PluginContext } from '@molstar/engine/context';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';

/** A particle list's representation as a layer: its targets' look; its band is the spec's */
export interface ParticleLayer {
  /** the targets' structure params (`structure`): their type, and any others */
  readonly structure: { readonly type: string } & Readonly<Record<string, unknown>>;
  /** the target representation's other params (not `lod` or `pageStore`: the spec's) */
  readonly params?: Readonly<Record<string, unknown>>;
  readonly colorTheme?: { readonly name: string; readonly params: object };
  readonly sizeTheme?: { readonly name: string; readonly params: object };
}

/**
 * Which layers of a list show together and how they overlap: a hand-over of layers by distance, near to far
 * (`VisualBands.handOver`: one layer more than boundaries, every pixel by one of them), and layers over them, each in
 * its own band or at every distance
 */
export interface ParticleLayersSpec {
  readonly handOver?: {
    readonly layers: readonly ParticleLayer[];
    readonly boundaries: readonly number[];
    readonly overlap: number;
    /** where the last layer ends, faded out before it; none: at any distance */
    readonly until?: number;
  };
  readonly overlays?: readonly { readonly layer: ParticleLayer; readonly lod?: Readonly<Vec3> }[];
  /** the page store for all of them (`pageStore`) */
  readonly pageStore?: 'auto' | 'on';
}

/** The tag of the representations `setParticleLayers` makes, by default */
export const ParticleLayersTag = 'particle-layers';

/**
 * The layers of `spec` in order, each with its band (`lod`): the hand-over's near to far, then the overlays. What a
 * frame shows by distance is `VisualBands.coverage` of their bands
 */
export function getParticleLayerBands(spec: ParticleLayersSpec): { layer: ParticleLayer; lod: Vec3 }[] {
  const out: { layer: ParticleLayer; lod: Vec3 }[] = [];
  const h = spec.handOver;
  if (h) {
    if (h.layers.length !== h.boundaries.length + 1) {
      throw new Error(`${h.layers.length} layers for ${h.boundaries.length} boundaries: one more layer expected`);
    }
    const bands = VisualBands.handOver(h.boundaries, h.overlap, h.until);
    h.layers.forEach((layer, i) => out.push({ layer, lod: bands[i] }));
  }
  for (const { layer, lod } of spec.overlays ?? []) {
    out.push({ layer, lod: [...(lod ?? VisualBands.Always)] as Vec3 });
  }
  return out;
}

function representationParams(layer: ParticleLayer, lod: Vec3, pageStore: 'auto' | 'on') {
  return {
    type: { name: 'target', params: { ...layer.params, lod, pageStore, structure: { ...layer.structure } } },
    ...(layer.colorTheme ? { colorTheme: layer.colorTheme } : {}),
    ...(layer.sizeTheme ? { sizeTheme: layer.sizeTheme } : {}),
  };
}

/**
 * The representations of `parent` tagged `tag`: its children alone, not its subtree's (a list's tile view keeps its
 * own layers)
 */
export function getParticleLayerCells(plugin: PluginContext, parent: StateTransform.Ref, tag = ParticleLayersTag) {
  return plugin.state.data
    .select(StateSelection.Generators.ofTransformer(ParticlesRepresentation3D, parent).withTag(tag))
    .filter((cell) => cell.transform.parent === parent);
}

/**
 * Shows a particle list (`parent`: the list, or its tile view) as the layers of `spec`: its representations tagged
 * `tag` made one a layer, in one update: the first ones it has updated in place, the rest removed or added. Returns
 * their refs, in `getParticleLayerBands`' order. Why in place: a representation updated draws its copies until its new
 * objects are made, one removed and another added leave the scene without them meanwhile (seconds a first build on a
 * page store), and a scene emptied resets the camera. A layer updated keeps its cell's state and children (hidden by
 * hand, a transform under it)
 */
export async function setParticleLayers(
  plugin: PluginContext,
  parent: StateTransform.Ref,
  spec: ParticleLayersSpec,
  tag = ParticleLayersTag,
): Promise<StateTransform.Ref[]> {
  const layers = getParticleLayerBands(spec);
  const pageStore = spec.pageStore ?? 'auto';
  const update = plugin.build();
  const kept = getParticleLayerCells(plugin, parent, tag);
  for (let i = layers.length; i < kept.length; ++i) update.delete(kept[i].transform.ref);
  const refs = layers.map(({ layer, lod }, i) => {
    const params = representationParams(layer, lod, pageStore) as never;
    if (i < kept.length) {
      update.to(kept[i].transform.ref).update(params);
      return kept[i].transform.ref;
    }
    return update.to(parent).apply(ParticlesRepresentation3D, params, { tags: [tag] }).ref;
  });
  await update.commit();
  return refs;
}

/** Removes the representations `setParticleLayers` made under `parent` */
export async function clearParticleLayers(plugin: PluginContext, parent: StateTransform.Ref, tag = ParticleLayersTag) {
  const update = plugin.build();
  for (const cell of getParticleLayerCells(plugin, parent, tag)) update.delete(cell.transform.ref);
  await update.commit();
}
