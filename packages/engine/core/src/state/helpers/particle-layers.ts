/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type StateBuilder, StateSelection, StateTree, type StateTransform } from '@molstar/core/state';
import { smoothstep } from '@molstar/core/math/interpolate';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { LodUnit } from '@molstar/graphics/gl/lod-range';
import { MaxSiteColorLevels } from '@molstar/graphics/gl/renderable/site-color';
import {
  type ColorLevel,
  type ColorLevelsProps,
  ColorLevelsParams,
  type LevelColoring,
  getColorLevelParts,
} from '@molstar/graphics/repr/particles/representation/target/color-levels';
import { VisualBands } from '@molstar/graphics/repr/visual-bands';
import type { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { PluginContext } from '@molstar/engine/context';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';

/** A particle list's representation as a layer: its targets' look; its band is the spec's */
export interface ParticleLayer {
  /**
   * the targets' structure params (`structure`): their type, and any others; `fallbackLod` the spec's where not given
   * (`ParticleLayerBand`)
   */
  readonly structure: { readonly type: string } & Readonly<Record<string, unknown>>;
  /** the target representation's other params (not `lod`, `lodUnit` or `pageStore`: the spec's) */
  readonly params?: Readonly<Record<string, unknown>>;
  readonly colorTheme?: { readonly name: string; readonly params: object };
  readonly sizeTheme?: { readonly name: string; readonly params: object };
}

/** A level of color of layers (`colorLevels` of a target's structure params) */
export interface ParticleColorLevel {
  readonly coloring: LevelColoring;
  /** the size on screen it colors up to: Å a CSS pixel covers */
  readonly until: number;
  /** a carbon's color of an element level: the next level's (none given), its particle's own or its element's */
  readonly carbonColor?: ColorLevel['carbonColor'];
}

/**
 * Which layers of a list show together and how they overlap: a hand-over of layers by distance, near to far
 * (`VisualBands.handOver`: one layer more than boundaries, every pixel by one of them), and layers over them, each in
 * its own band or at every distance
 */
export interface ParticleLayersSpec {
  readonly handOver?: {
    readonly layers: readonly ParticleLayer[];
    /** in `unit`: Å from the camera plane, or by size on screen Å a CSS pixel (`VisualBands.toScreen`) */
    readonly boundaries: readonly number[];
    /** Å, or by size on screen a share of each boundary (`VisualBands.handOverScreen`) */
    readonly overlap: number;
    /** what the boundaries, the overlap and the end count in; none: distances */
    readonly unit?: LodUnit;
    /** where the last layer ends, faded out before it; none: at any distance */
    readonly until?: number;
  };
  readonly overlays?: readonly {
    readonly layer: ParticleLayer;
    readonly lod?: Readonly<Vec3>;
    /** what `lod` counts in; none: distances */
    readonly unit?: LodUnit;
  }[];
  /**
   * The colors of all layers near the camera, by their targets' atoms or residues, or by what the list tells of each copy
   * (its entity, its compartment: `ListColoring`, the same in every layer), then each layer's `colorTheme`; a
   * layer's own (`structure.colorLevels`) in their place. Why once: a level is by the size on screen, whatever the layer
   */
  readonly colorLevels?: {
    /** in any order, up to four; `until` always by size on screen (Å a CSS pixel, `VisualBands.toScreen`) */
    readonly levels: readonly ParticleColorLevel[];
    /** the share of a level's end over which it mixes into the next; none: 0.25, the params' default */
    readonly overlap?: number;
  };
  /** the page store for all of them (`pageStore`) */
  readonly pageStore?: 'auto' | 'on';
  /**
   * The layer shown before the others are made, where the list has none yet: its index in `getParticleLayerBands`' order
   * (the hand-over's near to far, then the overlays). None: all at once. Why: a large list is seen sooner, a surface
   * from afar; layers there already are always set together, their bands meet only so
   */
  readonly first?: number;
}

/** The tag of the representations `setParticleLayers` makes, by default */
export const ParticleLayersTag = 'particle-layers';

/** A layer with its band, `lod` in `unit` */
export interface ParticleLayerBand {
  readonly layer: ParticleLayer;
  readonly lod: Vec3;
  readonly unit: LodUnit;
  /**
   * where its fallbacks show, of a type that has them (`FallbackRanks`): its band without what other layers draw
   * themselves
   */
  readonly fallbackLod?: Vec3;
}

/**
 * The types that draw some targets as another in their place: a cartoon those without a trace, ball & stick those
 * without atoms (shapes and volumes both). The more a type draws itself the lower: one of a lower rank draws all that
 * one of a higher rank has a fallback for, or is the one to fall back (but for a target of a trace and no atoms: beads
 * in ball & stick over its own cartoon)
 */
const FallbackRanks: { readonly [type: string]: number | undefined } = { 'ball-and-stick': 1, cartoon: 2 };

/** Whether one sees through a layer: what it covers is to be seen in it (a ligand's fallback in a clear surface) */
function isSeeThrough({ params, structure }: ParticleLayer) {
  return ((params?.alpha as number | undefined) ?? 1) < 1 || !!structure.xrayShaded;
}

/**
 * The band of the fallbacks of layer `i` of `bands`: a target a layer has no picture of shows by its fallback only
 * where no other layer draws the target itself (one of two that both fall back). Why: a cartoon that stays on under
 * ball & stick would hide a lipid's sticks in its spheres. By the bands given: a layer hidden by hand counts still, one
 * in another unit does not
 */
function getFallbackBand(bands: readonly ParticleLayerBand[], i: number) {
  const { layer, lod, unit } = bands[i];
  const rank = FallbackRanks[layer.structure.type];
  if (rank === undefined) return;
  const others = bands.filter((b, j) => {
    const other = FallbackRanks[b.layer.structure.type] ?? 0;
    if (j === i || !(other < rank || (other === rank && j < i)) || isSeeThrough(b.layer)) return false;
    return b.unit === unit || Vec3.isZero(b.lod);
  });
  return VisualBands.without(
    lod,
    others.map((b) => b.lod),
    unit,
  );
}

/**
 * The layers of `spec` in order, each with its band (`lod`): the hand-over's near to far, then the overlays, and where
 * its fallbacks show. What a frame shows by distance is `VisualBands.coverage` of their bands
 */
export function getParticleLayerBands(spec: ParticleLayersSpec): ParticleLayerBand[] {
  const out: ParticleLayerBand[] = [];
  const h = spec.handOver;
  if (h) {
    if (h.layers.length !== h.boundaries.length + 1) {
      throw new Error(`${h.layers.length} layers for ${h.boundaries.length} boundaries: one more layer expected`);
    }
    const unit = h.unit ?? 'distance';
    const handOver = unit === 'screen' ? VisualBands.handOverScreen : VisualBands.handOver;
    const bands = handOver(h.boundaries, h.overlap, h.until);
    h.layers.forEach((layer, i) => out.push({ layer, lod: bands[i], unit }));
  }
  for (const { layer, lod, unit } of spec.overlays ?? []) {
    out.push({ layer, lod: [...(lod ?? VisualBands.Always)] as Vec3, unit: unit ?? 'distance' });
  }
  // a layer at every distance has no unit of its own: in the others', as its fallbacks' band is (`getFallbackBand`)
  const unit = out.find((b) => !VisualBands.isEndlessBand(b.lod))?.unit;
  const bands = out.map((b) => (unit && VisualBands.isEndlessBand(b.lod) ? { ...b, unit } : b));
  return bands.map((b, i) => {
    const fallbackLod = getFallbackBand(bands, i);
    return fallbackLod ? { ...b, fallbackLod } : b;
  });
}

/** The colors by group of `spec`'s layer `layer`, near to far: its own, else those of all; none: undefined */
function getLayerColorLevels(spec: ParticleLayersSpec, layer: ParticleLayer): ColorLevelsProps | undefined {
  const own = layer.structure as Partial<ColorLevelsProps>;
  const levels: readonly ParticleColorLevel[] = own.colorLevels ?? spec.colorLevels?.levels ?? [];
  if (levels.length === 0) return undefined;
  const overlap =
    own.colorLevelOverlap ?? spec.colorLevels?.overlap ?? ColorLevelsParams.colorLevelOverlap.defaultValue;
  if (!(overlap >= 0 && overlap <= 1)) throw new Error(`an overlap of color levels (${overlap}) not a share`);
  if (levels.length > MaxSiteColorLevels) {
    throw new Error(`${levels.length} color levels: ${MaxSiteColorLevels} at most`);
  }
  for (const l of levels) {
    if (!(l.until > 0 && Number.isFinite(l.until))) throw new Error(`a color level's end (${l.until}) not a size`);
  }
  const colorLevels = levels
    .map((l): ColorLevel => ({ coloring: l.coloring, until: l.until, carbonColor: l.carbonColor ?? 'next' }))
    .sort((a, b) => a.until - b.until);
  return { colorLevels, colorLevelOverlap: overlap };
}

/** A color of a layer at a size on screen: its coloring, or the layer's `colorTheme`, and its share of the mix */
export interface ParticleLayerColor {
  readonly coloring: LevelColoring | 'theme';
  readonly share: number;
}

/** A layer's colors by size: by the parts of its targets its levels color, asked once */
function getLayerColorsBySize(spec: ParticleLayersSpec, layer: ParticleLayer, targets?: Iterable<ParticleTarget>) {
  const props = getLayerColorLevels(spec, layer);
  if (!props) return (): ParticleLayerColor[] => [{ coloring: 'theme', share: 1 }];
  const { colorLevels, colorLevelOverlap } = props;
  const parts = targets
    ? getColorLevelParts(targets, layer.structure.type, colorLevels)
    : [{ has: colorLevels.map(() => true), weight: 1, own: undefined }];
  const ends = colorLevels.map((l) => l.until);
  return (size: number): ParticleLayerColor[] => {
    const shares = new Array<number>(ends.length + 1).fill(0);
    for (const { has, own, weight } of parts) {
      const of = VisualBands.colorShares(ends, colorLevelOverlap, size, has);
      // one of its particle's own color shows the theme's there
      for (let i = 0; i < of.length; ++i) shares[i === own ? ends.length : i] += of[i] * weight;
    }
    return shares.map((share, i) => ({ coloring: colorLevels[i]?.coloring ?? 'theme', share }));
  };
}

/**
 * The colors `layer` of `spec` shows at `size` (Å a CSS pixel), near to far, their shares summing to 1. By `targets` (a
 * list's `targetMapping`'s) over all their atoms or residues, each target alike: where a level has no color for one
 * (elements in a pack's cartoon, a carbon that is the next level's) the next one's counts, where it is
 * its particle's own the theme's. Without, as if every level
 * had a color for all
 */
export function getParticleLayerColors(
  spec: ParticleLayersSpec,
  layer: ParticleLayer,
  size: number,
  targets?: Iterable<ParticleTarget>,
): ParticleLayerColor[] {
  return getLayerColorsBySize(spec, layer, targets)(size);
}

/** A hand-over of layers whose colors differ */
export interface ParticleLayerColorJump {
  /** the boundary's index in the hand-over */
  readonly boundary: number;
  /** the size on screen (Å a CSS pixel) in the hand-over's overlap where it shows most */
  readonly size: number;
  /** the colors of the layer before the boundary and of the one after it, at `size` */
  readonly near: ParticleLayerColor[];
  readonly far: ParticleLayerColor[];
  /**
   * how much color changes with the layer, 0 to 1: the share of the colors that differ, by how evenly both layers show
   * (whole where each draws half the pixels, none where one is alone)
   */
  readonly change: number;
}

/** the share of the colors `a` and `b` (a layer's, `getParticleLayerColors`) that differ */
function getColorDifference(a: readonly ParticleLayerColor[], b: readonly ParticleLayerColor[]) {
  const byColoring = new Map<string, number>();
  for (const c of a) byColoring.set(c.coloring, (byColoring.get(c.coloring) ?? 0) + c.share);
  for (const c of b) byColoring.set(c.coloring, (byColoring.get(c.coloring) ?? 0) - c.share);
  let sum = 0;
  for (const d of byColoring.values()) sum += Math.abs(d);
  return sum / 2;
}

/** The steps over a hand-over's overlap its colors are compared at */
const JumpSteps = 32;

/**
 * Where a hand-over of `spec` changes the color with the layer, not by the levels' own mix: the one after has no color
 * of a level the one before shows, or the other way, anywhere both are drawn. An app may want it (a cartoon's secondary
 * structure), or end the level before the overlap begins. The layers' `colorTheme`s are taken as alike. A boundary by
 * distance needs the view's scale, the Å a pixel covers per Å from the camera (`VisualBands.toScreen(1, fov, height)`)
 */
export function getParticleLayerColorJumps(
  spec: ParticleLayersSpec,
  targets?: Iterable<ParticleTarget>,
  scale?: number,
): ParticleLayerColorJump[] {
  const { handOver: h } = spec;
  if (!h) return [];
  // refuses what cannot be shown
  getParticleLayerBands(spec);
  const isScreen = h.unit === 'screen';
  if (!isScreen && !(scale! > 0)) throw new Error("boundaries by distance: the view's scale needed");
  const of = targets && [...targets];
  const colors = h.layers.map((layer) => getLayerColorsBySize(spec, layer, of));
  const out: ParticleLayerColorJump[] = [];
  h.boundaries.forEach((b, boundary) => {
    const half = (Math.max(h.overlap, 0) / 2) * (isScreen ? b : 1);
    let most: ParticleLayerColorJump | undefined;
    for (let i = 0; i <= JumpSteps; ++i) {
      const at = b + half * ((2 * i) / JumpSteps - 1);
      const share = half > 0 ? smoothstep(b - half, b + half, at) : 0.5;
      const size = isScreen ? at : at * scale!;
      const near = colors[boundary](size);
      const far = colors[boundary + 1](size);
      const change = getColorDifference(near, far) * 2 * Math.min(share, 1 - share);
      if (change > (most?.change ?? 1e-3)) most = { boundary, size, near, far, change };
      if (half === 0) break;
    }
    if (most) out.push(most);
  });
  return out;
}

function representationParams(
  { layer, lod, unit, fallbackLod }: ParticleLayerBand,
  pageStore: 'auto' | 'on',
  levels: ColorLevelsProps | undefined,
) {
  const structure = { ...(fallbackLod ? { fallbackLod } : {}), ...layer.structure, ...levels };
  return {
    type: { name: 'target', params: { ...layer.params, lod, lodUnit: unit, pageStore, structure } },
    ...(layer.colorTheme ? { colorTheme: layer.colorTheme } : {}),
    ...(layer.sizeTheme ? { sizeTheme: layer.sizeTheme } : {}),
  };
}

/**
 * The representations of `parent`, those tagged `tag` where given: its children alone, not its subtree's (a list's tile
 * view keeps its own layers). A list with decorators has its last one's (where `apply` puts them)
 */
export function getParticleRepresentationCells(plugin: PluginContext, parent: StateTransform.Ref, tag?: string) {
  const { data } = plugin.state;
  const root = StateTree.getDecoratorRoot(data.tree, parent);
  const all = StateSelection.Generators.ofTransformer(ParticlesRepresentation3D, root);
  return data.select(tag === undefined ? all : all.withTag(tag)).filter((cell) => cell.transform.parent === root);
}

/** The tag of layer `index`'s representation, beside the layers' `tag`: the tree's order is that they were made in */
function getLayerTag(tag: string, index: number) {
  return `${tag}-${index}`;
}

/** The representations of `parent` that `setParticleLayers` made, in the layers' order (`getParticleLayerBands`) */
export function getParticleLayerCells(plugin: PluginContext, parent: StateTransform.Ref, tag = ParticleLayersTag) {
  const prefix = getLayerTag(tag, 0).slice(0, -1);
  const indexOf = ({ tags }: StateTransform) => {
    const own = tags?.find((t) => t.startsWith(prefix));
    return own ? Number(own.slice(prefix.length)) : Infinity;
  };
  const cells = getParticleRepresentationCells(plugin, parent, tag).map((cell) => ({
    cell,
    index: indexOf(cell.transform),
  }));
  // (a stable sort: ones without an index last, in the tree's order)
  return cells.sort((a, b) => (a.index === b.index ? 0 : a.index - b.index)).map((c) => c.cell);
}

/** the layers being set, by plugin and what they are of (`setParticleLayers`) */
const settingLayers = new WeakMap<PluginContext, Map<string, Promise<unknown>>>();

/** `run` once those before it of the same `key` are done, failed or not */
async function inTurn<T>(plugin: PluginContext, key: string, run: () => Promise<T>): Promise<T> {
  let setting = settingLayers.get(plugin);
  if (!setting) settingLayers.set(plugin, (setting = new Map()));
  const before = setting.get(key);
  const task = (async () => {
    await before?.catch(() => {});
    return run();
  })();
  setting.set(key, task);
  try {
    return await task;
  } finally {
    if (setting.get(key) === task) setting.delete(key);
  }
}

/**
 * Shows a particle list (`parent`: the list, or its tile view) as the layers of `spec`: its representations tagged
 * `tag` made one a layer, in one update (`ParticleLayersSpec.first` before the others where it has none): each layer's
 * it has updated in place, the rest removed or added. Returns their refs, in `getParticleLayerBands`' order, none where
 * the list was removed meanwhile. Why in place: a representation updated draws its copies until its new
 * objects are made, one removed and another added leave the scene without them meanwhile (seconds a first build on a
 * page store), and a scene emptied resets the camera. A layer updated keeps its cell's state and children (hidden by
 * hand, a transform under it). A call while another of the same layers is under way waits for it: it is to find them
 */
export async function setParticleLayers(
  plugin: PluginContext,
  parent: StateTransform.Ref,
  spec: ParticleLayersSpec,
  tag = ParticleLayersTag,
): Promise<StateTransform.Ref[]> {
  const layers = getParticleLayerBands(spec);
  const pageStore = spec.pageStore ?? 'auto';
  // refuses what cannot be shown before anything is
  const params = layers.map((b) => representationParams(b, pageStore, getLayerColorLevels(spec, b.layer)) as never);
  const { first } = spec;
  if (first !== undefined && !layers[first]) throw new Error(`the layer shown first (${first}) not one of them`);

  const add = (update: StateBuilder.Root, i: number) =>
    update.to(parent).apply(ParticlesRepresentation3D, params[i], { tags: [tag, getLayerTag(tag, i)] }).ref;
  return inTurn(plugin, `${parent} ${tag}`, async () => {
    /** the first one's, made just now: not again with the others, where it failed too */
    let firstRef: StateTransform.Ref | undefined;
    if (first !== undefined && layers.length > 1 && getParticleLayerCells(plugin, parent, tag).length === 0) {
      const update = plugin.build();
      firstRef = add(update, first);
      await update.commit();
      if (!plugin.state.data.cells.has(parent)) return [];
    }
    const update = plugin.build();
    const cells = new Set(getParticleLayerCells(plugin, parent, tag));
    const refs = layers.map((_, i) => {
      for (const cell of cells) {
        if (!cell.transform.tags?.includes(getLayerTag(tag, i))) continue;
        cells.delete(cell);
        const { ref } = cell.transform;
        if (ref !== firstRef) update.to(ref).update(params[i]);
        return ref;
      }
      return i === first && firstRef !== undefined && plugin.state.data.cells.has(firstRef) ? firstRef : add(update, i);
    });
    for (const cell of cells) update.delete(cell.transform.ref);
    await update.commit();
    return refs;
  });
}

/** Removes the representations `setParticleLayers` made under `parent` */
export async function clearParticleLayers(plugin: PluginContext, parent: StateTransform.Ref, tag = ParticleLayersTag) {
  const update = plugin.build();
  for (const cell of getParticleLayerCells(plugin, parent, tag)) update.delete(cell.transform.ref);
  await update.commit();
}
