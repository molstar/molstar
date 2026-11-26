/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `clipping` feature (plugin › Tools › Clipping): cuts through the representations a target reaches, written into
// those representations' own params (the engine's tree is the record, so a clip set by code or a file shows too), read
// back as cuts. A cut is addressed by its tag. Each run is one step; `clipping.update` coalesces a drag.

import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { StateObjectCell } from '@molstar/core/state';
import { Clip } from '@molstar/core/util/clip';
import { UUID } from '@molstar/core/util/uuid';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import {
  ClipVolumesParams,
  type ClipVolumesProps,
  ClipVolumesShape3D,
  ClipVolumesTag,
  clipVolumeTag,
} from '@molstar/plugin/state/transforms/shape/clip-volumes';
import { ShapeRepresentation3D } from '@molstar/plugin/state/transforms/shape/representation';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { checkArgs } from '@molstar/ui/commands/validate';
import { Changed, optional, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import type { CameraModel } from '../camera/model.js';
import { ClipHandles, ClipTool } from './handles.js';
import {
  type ClipSettings,
  ClippingModel,
  type ClipSettingsPatch,
  getSettingsCommand,
  settingsCommand,
} from './settings.js';
import { isEmptyResolution, notFound, targetRefusal } from '../selection/index.js';
import {
  type Cut,
  type CutObject,
  type CutShape,
  CutShapes,
  clippableCells,
  coneAngle,
  coneScale,
  findCuts,
  nearlyEqual,
  placeCut,
  reshape,
  rotated,
  shapeAxis,
  turnedTo,
  twistOf,
  twisted,
  withObject,
} from './cuts.js';
import {
  afterRemoval,
  hasLayer,
  keptLoci,
  layerOf,
  MaxKeptIndex,
  structureOf,
  withBit,
  withoutKept,
  writeLayer,
} from './kept.js';

export type { ClippingConfig } from './config.js';
export type { ClipSettings, ClipSettingsPatch } from './settings.js';
export { ClippingModel } from './settings.js';
export { applyToCut, ClipTool, cutPose, dragParams } from './handles.js';
export { ClippingConfigDefaults } from './config.js';

/** What a cut is made or changed by; each part optional on `clipping.update` (only what is given changes). */
export interface CutParams {
  shape?: CutShape;
  invert?: boolean;
  /** Where its center (a plane's point) is. */
  position?: readonly number[];
  /** Which way its axis points (a plane's normal, a cylinder's axis, a cone's opening): turned there by the shortest turn. */
  normal?: readonly number[];
  /** `normal`'s older name. */
  direction?: readonly number[];
  /** Its whole rotation: an axis and degrees (`normal` over it). */
  rotation?: { readonly axis: readonly number[]; readonly angle: number };
  /** Degrees about its axis, after `normal`. */
  twist?: number;
  /** Its three sizes (Å): an ellipsoid's diameters, a box's edges, a cylinder's (diameter, height, diameter across). */
  scale?: readonly number[];
  /** Every size at once: a sphere's or box's side, a cylinder's diameters; a plane or a cone has none. */
  size?: number;
  /** A cone's half angle (degrees, 1 to 89). */
  angle?: number;
  /** The representation cells it cuts; default those of the target's structures. */
  representations?: readonly Ref[];
}

/** A representation a cut can be on: its ref, its type, its name ("Cartoon of Polymer"). */
export interface ClippableInfo {
  ref: Ref;
  type: string;
  label: string;
}

/** How a cut is drawn (the engine's clip volumes shape's options, its tags the cut's). */
export type CutDrawing = Partial<Omit<ClipVolumesProps, 'tags'>>;

/** A cut as `clipping.list` answers: its number, shape and place, what it cuts, whether drawn, its atoms kept whole. */
export interface CutInfo {
  ref: Ref;
  /** 1-based, in tree order. */
  index: number;
  label: string;
  shape: CutShape;
  invert: boolean;
  position: readonly number[];
  /** Where its axis points. */
  normal: readonly number[];
  twist: number;
  scale: readonly number[];
  /** A cone's half angle. */
  angle?: number;
  representations: readonly Ref[];
  drawn: boolean;
  /** How it is drawn, while it is. */
  drawing?: Omit<ClipVolumesProps, 'tags'>;
  kept: number;
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /**
     * `node`: the representations under a node (a component, a volume) in place of a target; `everything`: every one;
     * `types`: only those types; `keepWhole`: the target's atoms kept whole against the new cut.
     */
    'clipping.add': Cmd<
      {
        target?: TargetInput;
        node?: Ref;
        everything?: boolean;
        types?: readonly string[];
        keepWhole?: boolean;
        params?: CutParams;
      },
      { ref: Ref }
    >;
    /** The cut on (or off) these representations, one step; never off the last (remove it instead). */
    'clipping.apply': Cmd<{ ref: Ref; representations: readonly Ref[]; on: boolean }>;
    'clipping.settings': Cmd<ClipSettingsPatch, ClipSettings>;
    'clipping.get-settings': Cmd<Record<never, never>, ClipSettings>;
    /** The representations a cut can be on (of the target's structures; none: every one), each its type and name. */
    'clipping.representations': Cmd<{ target?: TargetInput }, readonly ClippableInfo[]>;
    /** The cut whose handles show (the clip tool's start; none: hidden). A view. */
    'clipping.handles': Cmd<{ ref?: Ref }>;
    'clipping.update': Cmd<{ ref: Ref; params: CutParams }>;
    'clipping.remove': Cmd<{ ref: Ref }>;
    'clipping.clear': Cmd<Record<never, never>>;
    'clipping.list': Cmd<Record<never, never>, readonly CutInfo[]>;
    /** `target`: the atoms kept whole (default the selection); `on: false` lets them be cut again. */
    'clipping.keep-whole': Cmd<{ ref: Ref; on: boolean; target?: TargetInput }>;
    'clipping.release': Cmd<{ ref: Ref }>;
    /** `options`: how it is drawn (walls, edges, their colors, opacity, width, extent); given while drawn, they change. */
    'clipping.show-cut': Cmd<{ ref: Ref; on: boolean; options?: CutDrawing }>;
  }
}

const ShapeLabels: Readonly<Record<CutShape, string>> = {
  plane: 'Plane',
  sphere: 'Sphere',
  cube: 'Box',
  cylinder: 'Cylinder',
  infiniteCone: 'Cone',
};

const newTag = () => `clip-${UUID.create22()}`;
const vec = (v: readonly number[]) => Vec3.create(v[0], v[1], v[2]);

/** The representations' bounds, as they are drawn (their render objects); undefined with nothing drawn. */
function drawnSphere(cells: readonly StateObjectCell[]): Sphere3D | undefined {
  let out: Sphere3D | undefined;
  for (const cell of cells) {
    const repr = (cell.obj?.data as { repr?: { renderObjects: readonly { values: any }[] } } | undefined)?.repr;
    for (const ro of repr?.renderObjects ?? []) {
      const s = ro.values.boundingSphere?.ref.value as Sphere3D | undefined;
      if (!s || s.radius <= 0) continue;
      out = out ? Sphere3D.expandBySphere(Sphere3D(), out, s) : Sphere3D.clone(s);
    }
  }
  return out;
}

/** Vectors three finite numbers (a size positive, a direction not of length 0), angles finite: else `bad-params`. */
function checkParams(p: CutParams) {
  const bad = (field: string, message: string) =>
    codedError('struct.clipping.bad-params', message, undefined, undefined, { field });
  const three = (name: string, v: readonly number[] | undefined, kind?: 'size' | 'direction') => {
    if (v === undefined) return;
    if (!Array.isArray(v) || v.length !== 3 || !v.every((x) => Number.isFinite(x)))
      throw bad(name, `${name} takes three numbers`);
    if (kind === 'size' && !v.every((x) => x > 0)) throw bad(name, `${name} takes three sizes above 0`);
    if (kind === 'direction' && Math.hypot(v[0], v[1], v[2]) < 1e-9)
      throw bad(name, `A ${name} of length 0 has no direction`);
  };
  if (p.shape !== undefined && !CutShapes.includes(p.shape)) {
    throw codedError('struct.clipping.no-shape', `No cut shape '${p.shape}'`, undefined, undefined, {
      shapes: CutShapes,
    });
  }
  three('position', p.position);
  three('normal', p.normal, 'direction');
  three('direction', p.direction, 'direction');
  three('rotation.axis', p.rotation?.axis, 'direction');
  three('scale', p.scale, 'size');
  if (p.rotation && !Number.isFinite(p.rotation.angle)) throw bad('rotation.angle', 'rotation.angle takes degrees');
  if (p.twist !== undefined && !Number.isFinite(p.twist)) throw bad('twist', 'twist takes degrees');
  if (p.size !== undefined && !(Number.isFinite(p.size) && p.size > 0)) throw bad('size', 'size takes a size above 0');
  if (p.angle !== undefined && !(p.angle >= 1 && p.angle <= 89)) throw bad('angle', 'angle takes 1 to 89 degrees');
}

/** A drawing's options as the params check them (its tags the cut's). */
const { tags: _tags, ...DrawingParams } = ClipVolumesParams;

/** A cut's drawing under `host`: the engine's clip volumes shape of the cut's objects, by its tag. */
function draw(
  b: ReturnType<StructFeatureContext['engine']['build']>,
  host: Ref,
  tag: string,
  options: CutDrawing = {},
) {
  b.to(host)
    .apply(
      ClipVolumesShape3D,
      { ...PD.getDefaultValues(ClipVolumesParams), ...options, tags: [tag] },
      { tags: [ClipVolumesTag, clipVolumeTag(tag)] },
    )
    .apply(ShapeRepresentation3D, {}, { tags: [ClipVolumesTag] });
}

export function clippingCommands(
  ctx: StructFeatureContext,
  model: ClippingModel = new ClippingModel(),
): StructCommand[] {
  const { engine, targets, config } = ctx;
  const state = () => engine.state.data;
  const placement = () => config.clipping.placement;
  const camera = () => (ctx.models as { camera?: CameraModel }).camera;

  const cuts = (): Cut[] => findCuts(state(), engine.managers.structure.component.state.options.clipObjects.objects);
  const cutOf = (ref: Ref): Cut => {
    const cut = cuts().find((c) => c.ref === ref);
    if (!cut) {
      throw codedError('struct.clipping.not-found', `No cut '${ref}'`, undefined, undefined, {
        cuts: cuts().map((c) => c.ref),
      });
    }
    return cut;
  };
  const cell = (ref: Ref) => state().cells.get(ref)!;

  /** The representation cells a list of refs names; each must be clippable. */
  const clippable = (refs: readonly Ref[]): StateObjectCell[] =>
    refs.map((ref) => {
      const c = state().cells.get(ref);
      if (!c || !RepresentationClip.isClippable(c)) {
        throw codedError('struct.clipping.no-representation', `'${ref}' is not a representation that can be cut`);
      }
      return c;
    });

  /** A representation's type (its params' `type.name`). */
  const typeOf = (c: StateObjectCell) =>
    (c.transform.params as { type?: { name?: string } } | undefined)?.type?.name ?? '';

  /** The clippable representations at or under a node (a component, a volume, a representation). */
  const underNode = (ref: Ref): StateObjectCell[] => {
    if (!state().cells.has(ref)) throw codedError('struct.scene.not-found', `No node '${ref}'`);
    return clippableCells(state()).filter((c) => {
      for (let t = c.transform; ; t = cell(t.parent).transform) {
        if (t.ref === ref) return true;
        if (t.parent === t.ref) return false;
      }
    });
  };

  /**
   * A drawn cut whose host (the representation its drawing hangs from) it left: drawn again under its first one, in
   * the same step (plugin › Tools › Clipping, Drawn: redrawing outside a step would leave two when the step is undone).
   */
  const followDrawing = async (before: Cut) => {
    if (!before.drawing || !before.object.tag) return;
    const host = state().tree.transforms.get(before.drawing)?.parent;
    const now = cuts().find((c) => c.ref === before.ref);
    if (!now || (host && now.targets.includes(host))) return;
    const b = engine.build();
    const kept = state().cells.get(before.drawing)?.transform.params as CutDrawing | undefined;
    if (state().cells.has(before.drawing)) b.delete(before.drawing);
    draw(b, now.targets[0], before.object.tag, kept);
    await b.commit();
  };

  /** The clippable representations under the given structures (by tree ancestry). */
  const underStructures = (structures: ReadonlySet<Ref>): StateObjectCell[] =>
    clippableCells(state()).filter((c) => {
      for (let t = c.transform; t.parent !== t.ref; t = cell(t.parent).transform) {
        if (structures.has(t.parent)) return true;
      }
      return false;
    });

  /** Toward the viewer: the attached camera's, else the configured. */
  const toward = (): Vec3 => {
    const c = camera()?.view().value;
    const v = c ? Vec3.sub(Vec3(), vec(c.position), vec(c.target)) : Vec3.create(...placement().direction);
    return Vec3.magnitude(v) > 0 ? v : Vec3.create(0, 0, 1);
  };

  /** Writes `objects` per representation as one commit: each cell's params and, where bits moved, its layer. */
  const write = async (edits: readonly { repr: StateObjectCell; previous?: CutObject; next?: CutObject }[]) => {
    // the variant is one for the scene (`clipping.settings`): a cut written takes the options'
    const variant = engine.managers.structure.component.state.options.clipObjects.variant;
    const b = engine.build();
    const s = state();
    for (const { repr, previous, next } of edits) {
      const params = withObject(repr.transform.params, previous, next, variant);
      // a removed object's index: the later objects' kept bits move up one (the layer keeps meaning its own cut)
      if (previous && !next && structureOf(repr) && hasLayer(s, repr)) {
        const at = RepresentationClip.get(repr.transform.params)!.objects.findIndex((o) =>
          RepresentationClip.sameCut(o, previous),
        );
        if (at >= 0) writeLayer(s, b, repr, afterRemoval(layerOf(s, repr), at));
      }
      b.to(repr.transform.ref).update(params as never);
    }
    await b.commit();
  };

  /** The object with the changes of `p` over it: another shape first (keeping place, direction, twist, size), then each given value. */
  const changed = (object: CutObject, p: CutParams, sizeFrom: () => number): CutObject => {
    checkParams(p);
    let o = object;
    if (p.shape && p.shape !== o.type) o = reshape(o, p.shape, p.size ?? sizeFrom(), placement());
    const next: CutObject = { ...o, position: Vec3.clone(o.position), scale: Vec3.clone(o.scale) };
    if (p.invert !== undefined) next.invert = p.invert;
    if (p.position) next.position = vec(p.position);
    if (p.rotation) next.rotation = { axis: Vec3.normalize(Vec3(), vec(p.rotation.axis)), angle: p.rotation.angle };
    const normal = p.normal ?? p.direction;
    if (normal) next.rotation = turnedTo(next, vec(normal));
    if (p.twist !== undefined)
      next.rotation = twisted(next.type, rotated(next.rotation, shapeAxis(next.type)), p.twist);
    if (next.type === 'infiniteCone') {
      if (p.angle !== undefined) next.scale = coneScale(p.angle);
    } else if (next.type !== 'plane') {
      if (p.scale) next.scale = vec(p.scale);
      else if (p.size !== undefined)
        next.scale =
          next.type === 'cylinder' ? Vec3.create(p.size, next.scale[1], p.size) : Vec3.create(p.size, p.size, p.size);
    }
    return next;
  };

  type AddArgs = {
    target?: TargetInput;
    node?: Ref;
    everything?: boolean;
    types?: readonly string[];
    keepWhole?: boolean;
    params?: CutParams;
  };
  const add: StructCommand<AddArgs, { ref: Ref }> = {
    id: 'clipping.add',
    needs: ['loaded-structure'],
    title: 'Add a cut',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({
      target: optional(PD.Value<TargetInput>('selection')),
      node: optional(PD.Text('')),
      everything: optional(PD.Boolean(false)),
      types: optional(PD.Value<readonly string[]>([])),
      keepWhole: optional(PD.Boolean(false)),
      params: optional(PD.Value<CutParams>({})),
    }),
    check: (args) => targetRefusal(targets, args.target as TargetInput | undefined),
    async run(args) {
      const p = args.params ?? {};
      let around: Sphere3D | undefined;
      let reprs: StateObjectCell[];
      let loci: ReadonlyMap<Ref, StructureElement.Loci> | undefined;
      if (p.representations) reprs = clippable(p.representations);
      else if (args.node !== undefined) reprs = underNode(args.node);
      else if (args.target !== undefined && !args.everything) {
        const r = targets.resolveLoci(args.target);
        if (isEmptyResolution(r)) notFound(targets, r);
        loci = r.loci;
        reprs = underStructures(new Set(r.loci.keys()));
        for (const l of r.loci.values()) {
          if (StructureElement.Loci.isEmpty(l)) continue;
          const s = StructureElement.Loci.getBoundingSphere(l);
          around = around ? Sphere3D.expandBySphere(Sphere3D(), around, s) : s;
        }
      } else reprs = clippableCells(state());
      if (args.types?.length) reprs = reprs.filter((c) => args.types!.includes(typeOf(c)));
      if (!reprs.length) throw codedError('struct.clipping.no-representation', 'There is nothing to cut');
      const full = reprs.find((c) => RepresentationClip.get(c.transform.params)!.objects.length >= Clip.MaxObjectCount);
      if (full) {
        throw codedError(
          'struct.clipping.full',
          `'${full.transform.ref}' has ${Clip.MaxObjectCount} cuts already: remove one first`,
        );
      }
      // what is drawn; before a first frame, the structures' bounds
      let drawn = drawnSphere(reprs);
      if (!drawn) {
        for (const r of reprs) {
          const s = structureOf(r)?.boundary.sphere;
          if (s) drawn = drawn ? Sphere3D.expandBySphere(Sphere3D(), drawn, s) : Sphere3D.clone(s);
        }
      }
      around ??= drawn;
      if (!around || !drawn) throw codedError('struct.clipping.no-representation', 'There is nothing to cut');
      const shape = p.shape ?? 'plane';
      checkParams(p);
      const object = changed(
        placeCut(shape, around, toward(), drawn, placement()),
        { ...p, shape: undefined },
        () => 0,
      );
      // the same cut again returns the existing
      const same = cuts().find((c) => nearlyEqual(c.object, object, config.clipping.sameWithin));
      if (same)
        return {
          ...Unchanged(`The ${ShapeLabels[shape].toLowerCase()} cut is already there`),
          data: { ref: same.ref },
        };
      const tagged = { ...object, tag: newTag() };
      await write(reprs.map((repr) => ({ repr, next: tagged })));
      let kept = '';
      if (args.keepWhole) {
        const cut = cutOf(tagged.tag);
        if (loci && (await keep(cut, loci, true))) kept = ', the target kept whole';
        else kept = ' (nothing kept whole: a node or everything has no atoms to keep)';
      }
      return {
        ...Changed(
          `Added a ${ShapeLabels[shape].toLowerCase()} cut through ${reprs.length} representation${reprs.length === 1 ? '' : 's'}${kept}`,
        ),
        data: { ref: tagged.tag },
      };
    },
  };

  const apply: StructCommand<{ ref: Ref; representations: readonly Ref[]; on: boolean }> = {
    id: 'clipping.apply',
    needs: ['loaded-structure'],
    title: 'Cut representations or not',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({ ref: PD.Text(''), representations: PD.Value<readonly Ref[]>([]), on: PD.Boolean(true) }),
    async run(args) {
      const cut = cutOf(args.ref);
      // only those it changes
      const cells = clippable([...new Set(args.representations)]).filter(
        (c) => cut.targets.includes(c.transform.ref) !== args.on,
      );
      if (!cells.length) return Unchanged(`The cut is ${args.on ? 'already on them' : 'not on them'}`);
      if (!args.on && cells.length >= cut.targets.length) {
        throw codedError('struct.clipping.last-representation', 'That is all the cut is on: remove the cut instead');
      }
      const full =
        args.on && cells.find((c) => RepresentationClip.get(c.transform.params)!.objects.length >= Clip.MaxObjectCount);
      if (full) {
        throw codedError(
          'struct.clipping.full',
          `'${full.transform.ref}' has ${Clip.MaxObjectCount} cuts already: remove one first`,
        );
      }
      await write(cells.map((repr) => (args.on ? { repr, next: cut.object } : { repr, previous: cut.object })));
      await followDrawing(cut);
      const n = cells.length;
      const what = n === 1 ? 'a representation' : `${n} representations`;
      return Changed(args.on ? `The cut now cuts ${what}` : `The cut leaves ${what} whole`);
    },
  };

  const update: StructCommand<{ ref: Ref; params: CutParams }> = {
    id: 'clipping.update',
    needs: ['loaded-structure'],
    title: 'Change a cut',
    category: 'Clipping',
    effect: 'commit',
    coalesce: 'clipping.update',
    params: () => ({ ref: PD.Text(''), params: PD.Value<CutParams>({}) }),
    async run(args) {
      const cut = cutOf(args.ref);
      const next = changed(
        cut.object,
        args.params,
        () => 2 * Math.max(drawnSphere(cut.targets.map(cell))?.radius ?? 0, placement().minRadius),
      );
      const want = args.params.representations
        ? clippable(args.params.representations).map((c) => c.transform.ref)
        : cut.targets;
      const same =
        RepresentationClip.objectsEqual(next, cut.object) &&
        want.length === cut.targets.length &&
        want.every((r) => cut.targets.includes(r));
      if (same) return Unchanged(`The cut '${args.ref}' is already so`);
      const edits = [
        ...cut.targets.filter((r) => want.includes(r)).map((r) => ({ repr: cell(r), previous: cut.object, next })),
        ...cut.targets.filter((r) => !want.includes(r)).map((r) => ({ repr: cell(r), previous: cut.object })),
        ...want.filter((r) => !cut.targets.includes(r)).map((r) => ({ repr: cell(r), next })),
      ];
      await write(edits);
      await followDrawing(cut);
      return Changed(`Changed the ${ShapeLabels[next.type as CutShape]?.toLowerCase() ?? 'cut'} cut`);
    },
  };

  const removeCut = async (cut: Cut) => {
    // its drawing hangs from one of its representations: gone with the cut
    if (cut.drawing) await engine.build().delete(cut.drawing).commit();
    await write(cut.targets.map((r) => ({ repr: cell(r), previous: cut.object })));
  };

  const remove: StructCommand<{ ref: Ref }> = {
    id: 'clipping.remove',
    needs: ['loaded-structure'],
    title: 'Remove a cut',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      await removeCut(cutOf(args.ref));
      return Changed('Removed the cut');
    },
  };

  const clear: StructCommand = {
    id: 'clipping.clear',
    needs: ['loaded-structure'],
    title: 'Remove every cut',
    category: 'Clipping',
    effect: 'commit',
    async run() {
      const all = cuts();
      if (!all.length) return Unchanged('There are no cuts');
      for (const cut of all) await removeCut(cut);
      return Changed(`Removed ${all.length} cut${all.length === 1 ? '' : 's'}`);
    },
  };

  const drawingOf = (ref: Ref) => {
    const { tags: _, ...options } = cell(ref).transform.params as ClipVolumesProps;
    return options;
  };

  const keptCount = (cut: Cut) => {
    let n = 0;
    for (const r of cut.targets) {
      const repr = cell(r);
      const index = RepresentationClip.get(repr.transform.params)!.objects.findIndex((o) =>
        RepresentationClip.sameCut(o, cut.object),
      );
      const loci =
        index >= 0 && index <= MaxKeptIndex && structureOf(repr)
          ? keptLoci(layerOf(state(), repr), 1 << index)
          : undefined;
      if (loci) n = Math.max(n, StructureElement.Loci.size(loci));
    }
    return n;
  };

  const list: StructCommand<object, readonly CutInfo[]> = {
    id: 'clipping.list',
    title: 'List the cuts',
    category: 'Clipping',
    effect: 'read',
    safe: true,
    async run() {
      const data = cuts().map((c, i): CutInfo => {
        const o = c.object;
        const shape = o.type as CutShape;
        return {
          ref: c.ref,
          index: i + 1,
          label: `${ShapeLabels[shape] ?? o.type}${o.invert ? ' (flipped)' : ''}`,
          shape,
          invert: o.invert,
          position: Array.from(o.position),
          normal: Array.from(rotated(o.rotation, shapeAxis(o.type))),
          twist: twistOf(o),
          scale: Array.from(o.scale),
          ...(shape === 'infiniteCone' ? { angle: coneAngle(o.scale) } : {}),
          representations: c.targets,
          drawn: c.drawing !== undefined,
          ...(c.drawing ? { drawing: drawingOf(c.drawing) } : {}),
          kept: keptCount(c),
        };
      });
      return { data, message: `${data.length} cut${data.length === 1 ? '' : 's'}` };
    },
  };

  const sameLayer = (a: ReturnType<typeof layerOf>, b: ReturnType<typeof layerOf>) =>
    a.layers.length === b.layers.length &&
    a.layers.every(
      (l, i) =>
        l.groups === b.layers[i].groups &&
        StructureElement.Loci.areEqual(l.loci as StructureElement.Loci, b.layers[i].loci as StructureElement.Loci),
    );

  /** Keep atoms whole (or not) against a cut, on each of its structure representations. */
  const keep = async (cut: Cut, loci: ReadonlyMap<Ref, StructureElement.Loci> | undefined, on: boolean) => {
    const s = state();
    const b = engine.build();
    let any = false;
    for (const r of cut.targets) {
      const repr = cell(r);
      const structure = structureOf(repr);
      if (!structure) continue;
      const index = RepresentationClip.get(repr.transform.params)!.objects.findIndex((o) =>
        RepresentationClip.sameCut(o, cut.object),
      );
      if (index > MaxKeptIndex) {
        throw codedError(
          'struct.clipping.cannot-keep',
          `The cut is the ${index + 1}th on its representation: only the first ${MaxKeptIndex + 1} can keep atoms whole`,
        );
      }
      const bit = 1 << index;
      let layer = layerOf(s, repr);
      const before = layer;
      if (!loci) layer = withoutKept(layer, bit);
      else {
        for (const l of loci.values()) {
          if (StructureElement.Loci.isEmpty(l)) continue;
          layer = withBit(layer, StructureElement.Loci.remap(l, structure.root), bit, on);
        }
      }
      if (sameLayer(layer, before)) continue;
      any = true;
      writeLayer(s, b, repr, layer);
    }
    if (any) await b.commit();
    return any;
  };

  const keepWhole: StructCommand<{ ref: Ref; on: boolean; target?: TargetInput }> = {
    id: 'clipping.keep-whole',
    needs: ['loaded-structure'],
    title: 'Keep atoms whole',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({ ref: PD.Text(''), on: PD.Boolean(true), target: optional(PD.Value<TargetInput>('selection')) }),
    check: (args) => targetRefusal(targets, args.target as TargetInput | undefined),
    async run(args) {
      const cut = cutOf(args.ref);
      const r = targets.resolveLoci(args.target ?? 'selection');
      if (isEmptyResolution(r)) notFound(targets, r);
      if (!(await keep(cut, r.loci, args.on))) {
        return Unchanged(args.on ? 'Those atoms are already kept whole' : 'Those atoms are not kept whole');
      }
      return Changed(args.on ? 'Kept the atoms whole against the cut' : 'Let the atoms be cut');
    },
  };

  const release: StructCommand<{ ref: Ref }> = {
    id: 'clipping.release',
    needs: ['loaded-structure'],
    title: 'Release kept atoms',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      if (!(await keep(cutOf(args.ref), undefined, false))) return Unchanged('The cut keeps nothing whole');
      return Changed('Released the atoms the cut kept whole');
    },
  };

  const showCut: StructCommand<{ ref: Ref; on: boolean; options?: CutDrawing }> = {
    id: 'clipping.show-cut',
    needs: ['loaded-structure'],
    title: 'Draw a cut',
    category: 'Clipping',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ ref: PD.Text(''), on: PD.Boolean(true), options: optional(PD.Value<CutDrawing>({})) }),
    async run(args) {
      const cut = cutOf(args.ref);
      const tag = cut.object.tag;
      if (!tag) throw codedError('struct.clipping.not-found', `The cut '${args.ref}' has no tag to draw by`);
      const options = args.options ?? {};
      const problem = checkArgs(DrawingParams, options);
      if (problem) {
        throw codedError('struct.clipping.bad-params', problem.message, undefined, undefined, {
          field: `options.${problem.field}`,
        });
      }
      if (!args.on) {
        if (!cut.drawing) return Unchanged('The cut is not drawn');
        await engine.build().delete(cut.drawing).commit();
        return Changed('Stopped drawing the cut');
      }
      if (cut.drawing) {
        // drawn: its options change (one drawing a cut)
        const now = cell(cut.drawing).transform.params as ClipVolumesProps;
        const next = { ...now, ...options };
        if (sameValue(now, next)) return Unchanged('The cut is already drawn so');
        await engine
          .build()
          .to(cut.drawing)
          .update(next as never)
          .commit();
        return Changed('Changed how the cut is drawn');
      }
      const b = engine.build();
      draw(b, cut.targets[0], tag, options);
      await b.commit();
      return Changed('Drawing the cut');
    },
  };

  const nameOf = (c: StateObjectCell): string => {
    const own = c.obj?.label ?? typeOf(c);
    const parent = state().cells.get(c.transform.parent)?.obj?.label;
    return parent ? `${own} of ${parent}` : own;
  };

  const representations: StructCommand<{ target?: TargetInput }, readonly ClippableInfo[]> = {
    id: 'clipping.representations',
    title: 'List what can be cut',
    category: 'Clipping',
    effect: 'read',
    safe: true,
    params: () => ({ target: optional(PD.Value<TargetInput>('selection')) }),
    check: (args) => targetRefusal(targets, args.target as TargetInput | undefined),
    async run(args) {
      let cells = clippableCells(state());
      if (args.target !== undefined) {
        const r = targets.resolveLoci(args.target);
        cells = isEmptyResolution(r) ? [] : underStructures(new Set(r.loci.keys()));
      }
      const data = cells.map((c) => ({ ref: c.transform.ref, type: typeOf(c), label: nameOf(c) }));
      return { data, message: `${data.length} representation${data.length === 1 ? '' : 's'} can be cut` };
    },
  };

  const handles: StructCommand<{ ref?: Ref }> = {
    id: 'clipping.handles',
    title: 'Show a cut’s handles',
    category: 'Clipping',
    effect: 'view',
    record: false,
    params: () => ({ ref: optional(PD.Text('')) }),
    async run(args) {
      const ref = args.ref || undefined;
      if (ref !== undefined) cutOf(ref);
      if (model.active.value === ref) return Unchanged(ref ? 'Its handles are shown' : 'No handles are shown');
      model.active.set(ref);
      return Changed(ref ? 'Showing the cut’s handles' : 'Hid the handles');
    },
  };

  return [
    add,
    update,
    apply,
    remove,
    clear,
    list,
    keepWhole,
    release,
    showCut,
    settingsCommand(ctx, model),
    getSettingsCommand(ctx, model),
    handles,
    representations,
  ];
}

const Models = new WeakMap<object, ClippingModel>();

declare module '../../commands/types.js' {
  interface StructModels {
    /** The clipping area's own state (plugin › Tools › Clipping, Settings). */
    readonly clipping: ClippingModel;
  }
}

/** A snapshot's clipping state: the engine's custom state key. */
const StateKey = 'struct:clipping';

export const Clipping: StructFeature = {
  id: 'clipping',
  title: 'Clipping',
  depends: ['selection', 'tools'],
  tools: [ClipTool],
  models(ctx) {
    const model = new ClippingModel();
    Models.set(ctx.config, model);
    return { clipping: model };
  },
  commands: (ctx) => clippingCommands(ctx, Models.get(ctx.config)!),
  init(ctx) {
    const model = Models.get(ctx.config)!;
    const engine = ctx.engine;
    const cuts = () =>
      findCuts(engine.state.data, engine.managers.structure.component.state.options.clipObjects.objects);
    const handles = new ClipHandles(
      engine,
      cuts,
      (cut) => drawnSphere(cut.targets.flatMap((r) => engine.state.data.cells.get(r) ?? [])),
      async (ref, params) => (await ctx.commands.run('clipping.update', { ref, params })).ok,
      model.fadeNormal,
    );
    const show = () => handles.update(model.active.value);
    const subs = [
      model.active.subscribe(show),
      model.fadeNormal.subscribe(show),
      ctx.views.subscribe(show),
      ctx.engineData.subscribe(() => {
        // a cut gone takes its handles with it
        if (model.active.value && !cuts().some((c) => c.ref === model.active.value)) model.active.set(undefined);
        else handles.changed(model.active.value);
      }),
    ];
    const offs = [
      () => {
        for (const s of subs) s.unsubscribe();
        handles.hide();
      },
      ctx.checkpoint.add(model.level),
      ctx.engine.state.registerCustomState(StateKey, {
        get: () => model.level.checkpoint(),
        set: (saved) => model.level.restore(saved),
      }),
    ];
    // the scene's variant starts as the config's (the engine's options are pixel)
    const options = ctx.engine.managers.structure.component.state.options;
    if (options.clipObjects.variant !== ctx.config.clipping.variant) {
      void ctx.engine.managers.structure.component.setOptions({
        ...options,
        clipObjects: { ...options.clipObjects, variant: ctx.config.clipping.variant },
      });
    }
    return () => {
      for (const off of offs) off();
      Models.delete(ctx.config);
    };
  },
};
