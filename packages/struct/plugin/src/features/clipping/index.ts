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
import { UUID } from '@molstar/core/util/uuid';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import {
  ClipVolumesParams,
  ClipVolumesShape3D,
  ClipVolumesTag,
  clipVolumeTag,
} from '@molstar/plugin/state/transforms/shape/clip-volumes';
import { ShapeRepresentation3D } from '@molstar/plugin/state/transforms/shape/representation';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { Changed, optional, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import type { CameraModel } from '../camera/model.js';
import { isEmptyResolution, notFound, targetRefusal } from '../selection/index.js';
import {
  type Cut,
  type CutObject,
  type CutShape,
  CutShapes,
  clippableCells,
  findCuts,
  nearlyEqual,
  placeCut,
  reshape,
  rotated,
  shapeAxis,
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
export { ClippingConfigDefaults } from './config.js';

/** What a cut is made or changed by; each part optional on `clipping.update`. */
export interface CutParams {
  shape?: CutShape;
  invert?: boolean;
  /** Where its center (a plane's point) is. */
  position?: readonly number[];
  /** Which way its axis points: a plane's normal, a cylinder's axis, a cone's opening. */
  direction?: readonly number[];
  /** Degrees about its axis. */
  twist?: number;
  /** A sphere's or box's side, a cylinder's radius; a plane or a cone has none. */
  size?: number;
  /** The representation cells it cuts; default those of the target's structures. */
  representations?: readonly Ref[];
}

export interface CutInfo {
  ref: Ref;
  label: string;
  shape: CutShape;
  invert: boolean;
  representations: readonly Ref[];
  drawn: boolean;
  kept: number;
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'clipping.add': Cmd<{ target?: TargetInput; params?: CutParams }, { ref: Ref }>;
    'clipping.update': Cmd<{ ref: Ref; params: CutParams }>;
    'clipping.remove': Cmd<{ ref: Ref }>;
    'clipping.clear': Cmd<Record<never, never>>;
    'clipping.list': Cmd<Record<never, never>, readonly CutInfo[]>;
    /** `target`: the atoms kept whole (default the selection); `on: false` lets them be cut again. */
    'clipping.keep-whole': Cmd<{ ref: Ref; on: boolean; target?: TargetInput }>;
    'clipping.release': Cmd<{ ref: Ref }>;
    'clipping.show-cut': Cmd<{ ref: Ref; on: boolean }>;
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

export function clippingCommands(ctx: StructFeatureContext): StructCommand[] {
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
  const write = async (
    edits: readonly { repr: StateObjectCell; previous?: CutObject; next?: CutObject }[],
    variant?: 'pixel' | 'instance',
  ) => {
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

  /** The object with the changes of `p` over it (a shape change keeps place, direction, twist, size). */
  const changed = (object: CutObject, p: CutParams): CutObject => {
    let o = object;
    if (p.shape && p.shape !== o.type) {
      if (!CutShapes.includes(p.shape)) {
        throw codedError('struct.clipping.no-shape', `No cut shape '${p.shape}'`, undefined, undefined, {
          shapes: CutShapes,
        });
      }
      o = reshape(o, p.shape, p.size ?? Math.max(...o.scale), placement());
    }
    const next: CutObject = { ...o, position: Vec3.clone(o.position), scale: Vec3.clone(o.scale) };
    if (p.invert !== undefined) next.invert = p.invert;
    if (p.position) next.position = vec(p.position);
    if (p.direction || p.twist !== undefined) {
      const axis = p.direction ? vec(p.direction) : rotated(next.rotation, shapeAxis(next.type));
      next.rotation = twisted(next.type, axis, p.twist ?? twistOf(next));
    }
    if (p.size !== undefined && (next.type === 'sphere' || next.type === 'cube')) {
      next.scale = Vec3.create(p.size, p.size, p.size);
    } else if (p.size !== undefined && next.type === 'cylinder') {
      next.scale = Vec3.create(p.size, next.scale[1], p.size);
    }
    return next;
  };

  const add: StructCommand<{ target?: TargetInput; params?: CutParams }, { ref: Ref }> = {
    id: 'clipping.add',
    needs: ['loaded-structure'],
    title: 'Add a cut',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({ target: optional(PD.Value<TargetInput>('selection')), params: optional(PD.Value<CutParams>({})) }),
    check: (args) => targetRefusal(targets, args.target as TargetInput | undefined),
    async run(args) {
      const p = args.params ?? {};
      let around: Sphere3D | undefined;
      let reprs: StateObjectCell[];
      if (args.target !== undefined) {
        const r = targets.resolveLoci(args.target);
        if (isEmptyResolution(r)) notFound(targets, r);
        reprs = p.representations ? clippable(p.representations) : underStructures(new Set(r.loci.keys()));
        for (const l of r.loci.values()) {
          if (StructureElement.Loci.isEmpty(l)) continue;
          const s = StructureElement.Loci.getBoundingSphere(l);
          around = around ? Sphere3D.expandBySphere(Sphere3D(), around, s) : s;
        }
      } else {
        reprs = p.representations ? clippable(p.representations) : clippableCells(state());
      }
      if (!reprs.length) throw codedError('struct.clipping.no-representation', 'There is nothing to cut');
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
      if (!CutShapes.includes(shape)) {
        throw codedError('struct.clipping.no-shape', `No cut shape '${shape}'`, undefined, undefined, {
          shapes: CutShapes,
        });
      }
      const object = changed(placeCut(shape, around, toward(), drawn, placement()), { ...p, shape: undefined });
      // the same cut again returns the existing
      const same = cuts().find((c) => nearlyEqual(c.object, object, config.clipping.sameWithin));
      if (same)
        return {
          ...Unchanged(`The ${ShapeLabels[shape].toLowerCase()} cut is already there`),
          data: { ref: same.ref },
        };
      const tagged = { ...object, tag: newTag() };
      await write(
        reprs.map((repr) => ({ repr, next: tagged })),
        config.clipping.variant,
      );
      return {
        ...Changed(
          `Added a ${ShapeLabels[shape].toLowerCase()} cut through ${reprs.length} representation${reprs.length === 1 ? '' : 's'}`,
        ),
        data: { ref: tagged.tag },
      };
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
      const next = changed(cut.object, args.params);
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
      await write(edits, config.clipping.variant);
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
      const data = cuts().map((c) => ({
        ref: c.ref,
        label: `${ShapeLabels[c.object.type as CutShape] ?? c.object.type}${c.object.invert ? ' (flipped)' : ''}`,
        shape: c.object.type as CutShape,
        invert: c.object.invert,
        representations: c.targets,
        drawn: c.drawing !== undefined,
        kept: keptCount(c),
      }));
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

  const showCut: StructCommand<{ ref: Ref; on: boolean }> = {
    id: 'clipping.show-cut',
    needs: ['loaded-structure'],
    title: 'Draw a cut',
    category: 'Clipping',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ ref: PD.Text(''), on: PD.Boolean(true) }),
    async run(args) {
      const cut = cutOf(args.ref);
      const tag = cut.object.tag;
      if (!tag) throw codedError('struct.clipping.not-found', `The cut '${args.ref}' has no tag to draw by`);
      if (!args.on) {
        if (!cut.drawing) return Unchanged('The cut is not drawn');
        await engine.build().delete(cut.drawing).commit();
        return Changed('Stopped drawing the cut');
      }
      if (cut.drawing) return Unchanged('The cut is already drawn');
      await engine
        .build()
        .to(cut.targets[0])
        .apply(
          ClipVolumesShape3D,
          { ...PD.getDefaultValues(ClipVolumesParams), tags: [tag] },
          { tags: [ClipVolumesTag, clipVolumeTag(tag)] },
        )
        .apply(ShapeRepresentation3D, {}, { tags: [ClipVolumesTag] })
        .commit();
      return Changed('Drawing the cut');
    },
  };

  return [add, update, remove, clear, list, keepWhole, release, showCut];
}

export const Clipping: StructFeature = {
  id: 'clipping',
  title: 'Clipping',
  depends: ['selection'],
  commands: clippingCommands,
};
