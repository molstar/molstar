/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type StateTransform, type StateTransformer, StateTree } from '@molstar/core/state';
import { isDebugMode } from '@molstar/core/util/debug';
import { isPlainObject } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type Canvas3DPrecompileProps, DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ObjectSignature, PrecompileList } from '@molstar/graphics/gl/precompile';
import type { GeometryUtils } from '@molstar/graphics/geo/geometry/geometry';
import {
  getColorThemeSignature,
  getColorTypes,
  getGeometrySignatures,
  getSizeThemeSignature,
  NoSignatureLayers,
  type SignatureContext,
  uniqueSignatures,
} from '@molstar/graphics/repr/signatures';
import type {
  Representation,
  RepresentationContext,
  RepresentationProvider,
} from '@molstar/graphics/repr/representation';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import type { Theme, ThemeRegistryContext } from '@molstar/graphics/theme/theme';
import type { PluginContext } from '../context.js';
import { PluginState } from '../state.js';

/** What a transform's signatures are derived in: the plugin (registries), the context and the transform's place */
export interface TransformSignatureContext {
  readonly plugin: PluginContext;
  readonly graphics?: GraphicsContext;
  /** the layers set on the transform's representation by its children (overpaint, transparency, ...) */
  readonly layers: SignatureContext['layers'];
  readonly tree: StateTree;
  readonly transform: StateTransform;
}

/** The signatures of the objects a transform with `params` may create, without its data, see `getGeometrySignatures` */
export type TransformSignatures = (params: any, ctx: TransformSignatureContext) => ObjectSignature[];

type Layer = keyof SignatureContext['layers'];

const Signatures = new Map<string, TransformSignatures>();
const Layers = new Map<string, Layer>();

/** Registers how the signatures of `transformer`'s objects are derived from its params */
export function registerTransformSignatures(transformer: StateTransformer, signatures: TransformSignatures) {
  Signatures.set(transformer.id, signatures);
}

/** Registers `transformer` as one that sets `layer` on its parent representation */
export function registerTransformLayer(transformer: StateTransformer, layer: Layer) {
  Layers.set(transformer.id, layer);
}

function getLayers(tree: StateTree, ref: StateTransform.Ref): SignatureContext['layers'] {
  const children = tree.children.get(ref);
  if (!children || children.size === 0) return NoSignatureLayers;
  const layers = { ...NoSignatureLayers };
  children.forEach((c) => {
    const layer = Layers.get(tree.transforms.get(c!)!.transformer.id);
    if (layer) layers[layer] = true;
  });
  return layers;
}

function getParams(transform: StateTransform, plugin: PluginContext) {
  if (transform.params) return transform.params;
  const { params } = transform.transformer.definition;
  return params ? PD.getDefaultValues(params(undefined, plugin)) : {};
}

/**
 * A number as far as signatures follow from it: none, a part (an opacity), one, more. Where a position, a size or a
 * color goes along an animation nothing else compiles
 */
const numberClass = (x: number) => (x <= 0 ? 0 : x < 1 ? 0.5 : x === 1 ? 1 : 2);

const keyed = (key: string, v: unknown) => {
  if (typeof v === 'number') return numberClass(v);
  // (a position, a mesh's numbers: their count; a level of detail fades or not by whether it has distances)
  return Array.isArray(v) && typeof v[0] === 'number' && key !== 'lod' ? { numbers: v.length } : v;
};

/**
 * What `getTreePrecompileList` derived, by the params it follows from. The frames of a transition share most params and
 * differ in numbers, and deriving a shape's signatures builds it: each params object is made a text once, its numbers by
 * class. A signature told apart by more is a miss: it compiles when first drawn
 */
export class SignatureCache {
  readonly derived = new Map<string, ObjectSignature[]>();
  private readonly texts = new WeakMap<object, string>();

  textOf(value: object | undefined): string {
    if (!value) return '';
    let text = this.texts.get(value);
    if (text === undefined) {
      text = JSON.stringify(value, keyed);
      this.texts.set(value, text);
    }
    return text;
  }
}

/**
 * The signatures of the objects the representations of `tree` may create, from their params alone (no data, nothing
 * built): what `Canvas3D.precompile` prepares before the tree is applied. Transforms without registered signatures
 * (`registerTransformSignatures`) are left out; their objects compile when first drawn
 */
export function getTreePrecompileList(plugin: PluginContext, tree: StateTree, cache?: SignatureCache): PrecompileList {
  const graphics = plugin.canvas3d?.graphics;
  const signatures: ObjectSignature[] = [];
  StateTree.doPreOrder(tree, tree.root, undefined, (transform) => {
    const derive = Signatures.get(transform.transformer.id);
    if (!derive) return;
    try {
      const layers = getLayers(tree, transform.ref);
      const params = getParams(transform, plugin);
      // what the signatures follow from (shapes also from their provider, the parent)
      const parent = tree.transforms.get(transform.parent);
      const key =
        cache &&
        `${transform.transformer.id}|${cache.textOf(params)}|${cache.textOf(layers)}|${parent?.transformer.id}|${cache.textOf(parent?.params)}`;
      let derived = key !== undefined ? cache!.derived.get(key) : undefined;
      if (!derived) {
        derived = derive(params, { plugin, graphics, layers, tree, transform });
        if (key !== undefined) cache!.derived.set(key, derived);
      }
      signatures.push(...derived);
    } catch (e) {
      console.warn(`Deriving the signatures of '${transform.transformer.id}' failed`, e);
    }
  });
  return { objects: uniqueSignatures(signatures) };
}

/**
 * The list of `snapshots` (`getTreePrecompileList` of each state tree, and of the frames of their transitions, e.g. an
 * opacity animated) and the props their frames draw with, for `Canvas3D.precompile`
 */
export function getSnapshotsPrecompileList(plugin: PluginContext, snapshots: readonly PluginState.Snapshot[]) {
  const signatures: ObjectSignature[] = [];
  // snapshots and their frames often share transforms and props: each distinct ones once
  const cache = new SignatureCache();
  const props = new Map<string, Canvas3DPrecompileProps>();
  let last: { canvas3d: PluginState.Snapshot['canvas3d']; transparency?: string } | undefined;
  const add = (
    data: { tree: StateTree.Serialized } | undefined,
    canvas3d: PluginState.Snapshot['canvas3d'],
    transparency?: string,
  ) => {
    if (data) signatures.push(...getTreePrecompileList(plugin, StateTree.fromJSON(data.tree), cache).objects);
    // (most frames draw with their snapshot's)
    if (last && last.canvas3d === canvas3d && last.transparency === transparency) return;
    last = { canvas3d, transparency };
    // normalized as setting the snapshot does (`PluginState`'s): a session's of an older version lacks
    // props added since (the glow light), which planning reads
    const normalized = canvas3d?.props ? { ...PluginState.canvasPropsOf(plugin, canvas3d) } : undefined;
    // planned group by group: what a partial one leaves out is the canvas's, as when it is set
    if (normalized && canvas3d!.isPartial) {
      const live = plugin.canvas3d?.props ?? DefaultCanvas3DParams;
      for (const k of Object.keys(normalized) as (keyof typeof normalized)[])
        if (isPlainObject(normalized[k]))
          Object.assign(normalized, { [k]: { ...(live[k] as object), ...(normalized[k] as object) } });
    }
    const p = { ...normalized, ...(transparency ? { transparency } : {}) } as Canvas3DPrecompileProps;
    props.set(JSON.stringify(p), p);
  };
  for (const snapshot of snapshots) {
    const transparency = snapshot.canvas3dContext?.props?.transparency;
    add(snapshot.data, snapshot.canvas3d, transparency);
    for (const frame of snapshot.transition?.frames ?? []) {
      add(frame.data, frame.canvas3d?.props ? frame.canvas3d : snapshot.canvas3d, transparency);
    }
  }
  return { list: { objects: uniqueSignatures(signatures) } as PrecompileList, props: [...props.values()] };
}

/**
 * Prepares what playing `snapshots` draws (`getSnapshotsPrecompileList`, `Canvas3D.precompile`), e.g. when a state or a
 * story is loaded; meant to run in the background (pending work), resolves when ready
 */
export function precompileSnapshots(plugin: PluginContext, snapshots: readonly PluginState.Snapshot[]): Promise<void> {
  const canvas = plugin.canvas3d;
  if (!canvas || snapshots.length === 0) return Promise.resolve();
  try {
    const { list, props } = getSnapshotsPrecompileList(plugin, snapshots);
    return canvas.precompile(list, props);
  } catch (e) {
    console.warn('Preparing the snapshots failed', e);
    return Promise.resolve();
  }
}

const AnyColorTypes: SignatureContext['color']['types'] = ['uniform', 'instance', 'group', 'groupInstance'];

function getColorSignature(themes: ThemeRegistryContext, theme: { name: string; params: any } | undefined) {
  const provider = theme && themes.colorThemeRegistry.get(theme.name);
  if (!provider) return getColorThemeSignature(ColorTheme.Empty);
  try {
    // without data, as the theme legends are made: themes that need data for their granularity name it
    const props = { ...provider.defaultValues, ...theme.params };
    const signature = getColorThemeSignature(provider.factory({}, props));
    const granularities = provider.getSignatureGranularities?.(props);
    return granularities ? { ...signature, types: granularities.flatMap(getColorTypes) } : signature;
  } catch {
    return { types: AnyColorTypes, palette: false, preferSmoothing: true };
  }
}

function getSizeSignature(themes: ThemeRegistryContext, theme: { name: string; params: any } | undefined) {
  const provider = theme && themes.sizeThemeRegistry.get(theme.name);
  if (!provider) return getSizeThemeSignature(SizeTheme.Empty);
  try {
    return getSizeThemeSignature(provider.factory({}, { ...provider.defaultValues, ...theme.params }));
  } catch {
    return { types: ['uniform', 'instance', 'group', 'groupInstance'] as const };
  }
}

/**
 * The signatures of a representation from a registry with `params` (type, color and size themes, as the representation
 * transforms take them), created without data
 */
export function getRepresentationSignatures(
  provider: RepresentationProvider<any, any, any> | undefined,
  themes: ThemeRegistryContext,
  params: { type: { name: string; params?: any }; colorTheme?: { name: string; params: any }; sizeTheme?: any },
  ctx: TransformSignatureContext,
): ObjectSignature[] {
  if (!provider) return [];
  const repr = provider.factory({ graphics: ctx.graphics, ...themes }, provider.getParams);
  try {
    // an undefined param is the default, as in a state read from JSON (MVS writes `clip: undefined` without clip nodes)
    const props: { [k: string]: unknown } = { ...provider.defaultValues };
    for (const [k, v] of Object.entries(params.type.params ?? {})) if (v !== undefined) props[k] = v;
    return (
      repr.getSignatures?.(props, {
        graphics: ctx.graphics,
        color: getColorSignature(themes, params.colorTheme),
        size: getSizeSignature(themes, params.sizeTheme),
        layers: ctx.layers,
      }) ?? []
    );
  } finally {
    repr.destroy();
  }
}

/**
 * Starts compiling what `repr` draws with `props` and `theme` for `data` while it builds (`Canvas3D.prepareObjects`),
 * so that compiling overlaps building: its signatures with the data, which resolves what params alone take every way
 * (the themes' granularity, 'auto' quality, the visuals' choices, merging); the layers as `repr`'s state has them.
 * Shapes (`theme` 'shape-group') are colored and sized by shape group (see `ShapeRepresentation`)
 */
export function prepareRepresentation(
  plugin: PluginContext,
  repr: Representation<any, any, any>,
  props: object,
  theme: Theme | 'shape-group',
  data: unknown,
) {
  const canvas = plugin.canvas3d;
  // (a canvas without graphics or `prepareObjects`: e.g. tests' stand-ins)
  if (!canvas?.prepareObjects || !repr.getSignatures || !canvas.graphics?.capabilities.parallelCompile) return;
  try {
    const { state } = repr;
    const objects = repr.getSignatures(props, {
      graphics: canvas.graphics,
      color: theme === 'shape-group' ? ShapeGroupColor : getColorThemeSignature(theme.color),
      size: theme === 'shape-group' ? ShapeGroupSize : getSizeThemeSignature(theme.size),
      layers: {
        overpaint: state.overpaint.layers.length > 0,
        transparency: state.transparency.layers.length > 0,
        emissive: state.emissive.layers.length > 0,
        substance: state.substance.layers.length > 0,
        clipping: state.clipping.layers.length > 0,
        wiggle: state.wiggle.layers.length > 0,
      },
      data,
    });
    canvas.prepareObjects(repr, { objects: uniqueSignatures(objects) });
  } catch (e) {
    if (isDebugMode) console.warn('Preparing a representation failed', e);
  }
}

/** The geometries of the shapes a transform provides (`SO.Shape.Provider`) with `params` */
export type ShapeGeometries = (params: any) => GeometryUtils<any>[];

const ShapeGeometry = new Map<string, ShapeGeometries>();

/** Registers the geometries of the shapes `transformer` provides, for the signatures of their representations */
export function registerShapeGeometry(transformer: StateTransformer, geometries: ShapeGeometries) {
  ShapeGeometry.set(transformer.id, geometries);
}

/**
 * The signatures of a shape representation with `params` of the shapes `provider` (its parent transform) gives, colored
 * and sized by shape group (see `ShapeRepresentation`)
 */
export function getShapeSignatures(
  provider: StateTransform | undefined,
  params: any,
  ctx: TransformSignatureContext,
): ObjectSignature[] {
  const geometries = provider && ShapeGeometry.get(provider.transformer.id);
  if (!geometries) return [];
  return geometries(getParams(provider, ctx.plugin)).flatMap((utils) =>
    getGeometrySignatures(utils, { ...PD.getDefaultValues(utils.Params), ...params }, getShapeContext(ctx)),
  );
}

/** Shapes are colored and sized by shape group (see `ShapeRepresentation`) */
const ShapeGroupColor: SignatureContext['color'] = { types: ['groupInstance'], palette: false, preferSmoothing: false };
const ShapeGroupSize: SignatureContext['size'] = { types: ['groupInstance'] };

function getShapeContext(ctx: TransformSignatureContext): SignatureContext {
  return { graphics: ctx.graphics, color: ShapeGroupColor, size: ShapeGroupSize, layers: ctx.layers };
}

/**
 * The signatures of a representation of shapes (e.g. a measurement's) that `create` makes, with `params`, created
 * without data
 */
export function getShapeRepresentationSignatures(
  create: (ctx: RepresentationContext) => Representation<any, any>,
  params: any,
  ctx: TransformSignatureContext,
): ObjectSignature[] {
  const repr = create({ graphics: ctx.graphics, ...ctx.plugin.representation.structure.themes });
  try {
    return repr.getSignatures?.({ ...repr.props, ...params }, getShapeContext(ctx)) ?? [];
  } finally {
    repr.destroy();
  }
}
