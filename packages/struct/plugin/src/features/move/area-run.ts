/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The move area's runs (plugin › Tools › Move), a lazy chunk (plugin › Commands › Lazy): what can be moved and where it
// is, each write the model's own transform command in a group joined by the run's signal (one step).

import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { Grid } from '@molstar/model/model/volume/grid';
import type { Volume as EngineVolume } from '@molstar/model/model/volume/volume';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import type { PluginContext } from '@molstar/engine/context';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { nodeOf, Unchanged } from '../../models/scene-edit.js';
import type { Ref, SceneNode } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import { drawnSphere } from '../clipping/params.js';
import { shapeProviderOf } from '../shape/index.js';
import { streamedFor } from '../volume/streamed.js';
import {
  Kinds,
  MoveCommands,
  type MoveInfo,
  type MoveKind,
  type MoveNudgeArgs,
  type MovePlacement,
  type MoveSetArgs,
} from './area.js';
import { matrixLoaded, matrixNow } from './matrix.js';
import { type Placement, placementPose, readPose, turnOf, withPose } from './pose.js';

export { matrixNow };

/**
 * A model's center as loaded (plugin › Tools › Move, Pose): a structure's boundary, a volume's grid, a list's
 * particles; a shape's known once drawn (its representation's bounds, the matrix taken back). Undefined: not known yet.
 */
export function centerOf(engine: PluginContext, kind: MoveKind, ref: Ref, matrix: Mat4): Vec3 | undefined {
  const cell = engine.state.data.cells.get(ref);
  const data = cell?.obj?.data;
  switch (kind) {
    case 'structure':
    case 'component': {
      const s = data as { boundary?: { sphere: { center: Vec3 } } } | undefined;
      return s?.boundary ? Vec3.clone(s.boundary.sphere.center) : undefined;
    }
    case 'volume': {
      const v = data as EngineVolume | undefined;
      return v?.grid ? Vec3.clone(Grid.getBoundingSphere(v.grid).center) : undefined;
    }
    case 'particles': {
      const l = data as ParticleList | undefined;
      return l?.count ? Vec3.clone(Particle.getBoundary(l).sphere.center) : undefined;
    }
    case 'shape': {
      const drawn = cell && drawnSphere([cell]);
      if (!drawn) return undefined;
      return Vec3.transformMat4(Vec3(), drawn.center, Mat4.invert(Mat4(), matrix));
    }
  }
}

/** The transform command's args for a kind. */
function transformArgs(kind: MoveKind, ref: Ref, matrix: Mat4): object {
  if (kind === 'structure') return { structure: ref, matrix };
  if (kind === 'shape' || kind === 'component') return { ref, matrix };
  return { ref, matrix: Array.from(matrix) };
}

/** The node, its kind and placement; refused when it cannot be moved (said why). */
export function placementOfIn(
  ctx: StructFeatureContext,
  ref: Ref,
): { node: SceneNode; kind: MoveKind; placement: Placement } {
  const { engine } = ctx;
  const has = (id: string) => ctx.commands.commands.value.some((c) => c.id === id);
  const streamed = ctx.models.scene.get(ref);
  if (streamed?.kind === 'density' || streamed?.kind === 'density-channel') {
    // a streamed density's node (its Density, a channel): fetched for the structure in its frame, it moves with it
    // (plugin › Tools › Move, EC-102)
    const structure = streamedFor(engine, ref) ?? '';
    const name = ctx.models.scene.get(structure)?.label ?? structure;
    const reason = `it is streamed for '${name}': move the structure`;
    throw codedError(
      'struct.move.not-movable',
      `'${streamed.label}' cannot be moved: ${reason}`,
      undefined,
      undefined,
      {
        label: streamed.label,
        reason,
        structure,
      },
    );
  }
  const node = nodeOf(ctx.models.scene, ref, Kinds, 'structure, component, shape, volume or particle list');
  const kind = node.kind as MoveKind;
  const notMovable = (reason: string, values: object = {}) =>
    codedError('struct.move.not-movable', `'${node.label}' cannot be moved: ${reason}`, undefined, undefined, {
      label: node.label,
      reason,
      ...values,
    });
  const wanted = MoveCommands[kind].transform;
  if (!has(wanted)) throw notMovable(`there is no '${wanted}'`, { command: wanted });
  if (kind === 'volume') {
    const structure = streamedFor(engine, ref);
    if (structure) {
      // streamed density is fetched for the structure in its frame: it moves with it (plugin › Tools › Move)
      const name = ctx.models.scene.get(structure)?.label ?? structure;
      throw notMovable(`it is streamed for '${name}': move the structure`, { structure });
    }
  }
  if (kind === 'shape' && !shapeProviderOf(engine, ref)) throw notMovable('it has no provider of its own');
  if (kind === 'particles' && (engine.state.data.cells.get(ref)?.obj?.data as { pages?: unknown })?.pages) {
    throw notMovable('its particles are read in tiles as the camera moves');
  }
  const matrix = matrixNow(engine, kind, ref);
  const center = centerOf(engine, kind, ref, matrix);
  if (!center) throw notMovable('it is not drawn yet');
  return { node, kind, placement: { matrix, center } };
}

type RunOptions = { signal?: AbortSignal; origin?: string } | undefined;

/** The move area's runs over a plugin's context (each a command's `run`). */
export function moveRuns(ctx: StructFeatureContext) {
  const placementOf = (ref: Ref) => placementOfIn(ctx, ref);

  /** Writes `matrix` through the kind's transform command: one group joined by this run's signal (one step). */
  const write = async (
    ref: Ref,
    kind: MoveKind,
    label: string,
    matrix: Mat4,
    run: { signal: AbortSignal; origin?: string },
    reset = false,
  ) => {
    const id = reset && kind !== 'volume' ? MoveCommands[kind].reset : MoveCommands[kind].transform;
    const args =
      reset && kind !== 'volume'
        ? kind === 'structure'
          ? { structure: ref }
          : { ref }
        : transformArgs(kind, ref, matrix);
    const r = await ctx.commands.group(
      reset ? `Reset '${label}'` : `Move '${label}'`,
      async (scope) => {
        const o = await (scope as unknown as { run(id: string, a: object): ReturnType<typeof scope.run> }).run(
          id,
          args,
        );
        if (!o.ok) throw codedError(o.detail?.code ?? 'struct.move.not-movable', o.message);
        return o;
      },
      undefined,
      { signal: run.signal, ...(run.origin ? { origin: run.origin as never } : {}) },
    );
    if (!r.ok) throw codedError(r.detail?.code ?? 'struct.move.not-movable', r.message);
  };

  /** A node as listed: a component named with its structure ("Ligand of 1TQN"); none when it cannot be moved. */
  const infoOf = (id: Ref, label: string): MoveInfo | undefined => {
    try {
      const { kind, placement } = placementOf(id);
      return { ref: id, kind, label, pose: readPose(placement) };
    } catch {
      // not movable (streamed, not drawn yet, its command not composed): not listed
      return undefined;
    }
  };
  const componentsOf = (structure: Ref) =>
    ctx.models.scene.children(structure).value.filter((c) => c.kind === 'component');

  /**
   * What can be moved and where each is now: the poses' read model reads them so (`models.move.poses`). The roots, each
   * structure followed by its components (each moves apart from it, v5's transform on any structure node).
   */
  const listNow = (): MoveInfo[] => {
    const data: MoveInfo[] = [];
    for (const n of ctx.models.scene.roots.value) {
      if (!(Kinds as string[]).includes(n.kind)) continue;
      const info = infoOf(n.id, n.label);
      if (!info) continue;
      data.push(info);
      if (n.kind !== 'structure' || !has(MoveCommands.component.transform)) continue;
      for (const c of componentsOf(n.id)) {
        const part = infoOf(c.id, `${c.label} of ${n.label}`);
        if (part) data.push(part);
      }
    }
    return data;
  };
  const has = (id: string) => ctx.commands.commands.value.some((c) => c.id === id);

  /**
   * The closest movable node holding every atom of a target in one structure: the smallest component holding them all
   * (a ligand's: moving it leaves the protein), else the structure; none past one structure or nothing.
   */
  const closestNow = (target: TargetInput): MoveInfo | null => {
    const resolved = ctx.targets.resolve(target);
    if (resolved.byStructure.size !== 1) return null;
    const [[ref, { bundle }]] = [...resolved.byStructure];
    const root = ctx.engine.state.data.cells.get(ref)?.obj?.data as Structure | undefined;
    if (!root) return null;
    const loci = StructureElement.Bundle.toLoci(bundle, root);
    const size = StructureElement.Loci.size(loci);
    if (!size) return null;
    let best: { id: Ref; label: string; count: number } | undefined;
    if (has(MoveCommands.component.transform)) {
      for (const c of componentsOf(ref)) {
        const data = ctx.engine.state.data.cells.get(c.id)?.obj?.data as Structure | undefined;
        if (!data || (best && data.elementCount >= best.count)) continue;
        if (StructureElement.Loci.size(StructureElement.Loci.remap(loci, data)) !== size) continue;
        best = { id: c.id, label: c.label, count: data.elementCount };
      }
    }
    const label = ctx.models.scene.get(ref)?.label ?? ref;
    return (best ? infoOf(best.id, `${best.label} of ${label}`) : infoOf(ref, label)) ?? null;
  };
  const poses = ctx.models.move.read;
  if (!poses.reader) {
    poses.reader = listNow;
    poses.refresh();
  }

  return {
    async closest(args: { target?: TargetInput }) {
      const data = closestNow(args.target ?? 'selection');
      return { data, message: data ? `'${data.label}' moves with it` : 'Nothing moves with it alone' };
    },
    async list() {
      // read now, returned as it composes (committed ⊕ pending)
      poses.refresh();
      const data = ctx.models.move.poses.value;
      return { data, message: data.length === 1 ? '1 model can be moved' : `${data.length} models can be moved` };
    },
    async pose(args: { ref: Ref }) {
      const { node, placement } = placementOf(args.ref);
      const c = placement.center;
      const data: MovePlacement = {
        ...readPose(placement),
        center: [c[0], c[1], c[2]],
        matrix: Array.from(placement.matrix),
      };
      return { data, message: `'${node.label}' at ${data.position.map((x) => x.toFixed(1)).join(', ')}` };
    },
    async set(args: MoveSetArgs, signal: AbortSignal, options: RunOptions) {
      const { node, kind, placement } = placementOf(args.ref);
      let matrix: Mat4;
      if (args.matrix) matrix = Mat4.fromArray(Mat4(), args.matrix as number[], 0);
      else {
        const now = placementPose(placement);
        const position = args.position
          ? Vec3.create(args.position[0], args.position[1], args.position[2])
          : now.position;
        const rotation = args.rotation ? turnOf(args.rotation.axis, args.rotation.angle) : now.rotation;
        matrix = withPose(placement, position, rotation);
      }
      if (Mat4.areEqual(matrix, placement.matrix, 1e-9)) return Unchanged(`'${node.label}' is already there`);
      await write(args.ref, kind, node.label, matrix, { signal: options?.signal ?? signal, origin: options?.origin });
      return { changed: true, undoable: true, message: `Placed '${node.label}'` };
    },
    async nudge(args: MoveNudgeArgs, signal: AbortSignal, options: RunOptions) {
      const { node, kind, placement } = placementOf(args.ref);
      const now = placementPose(placement);
      const position = args.by
        ? Vec3.add(Vec3(), now.position, Vec3.create(args.by[0], args.by[1], args.by[2]))
        : now.position;
      // a turn in the scene's axes, about the center as placed now
      const rotation = args.turn
        ? Quat.multiply(Quat(), turnOf(args.turn.axis, args.turn.angle), now.rotation)
        : now.rotation;
      const matrix = withPose(placement, position, rotation);
      if (Mat4.areEqual(matrix, placement.matrix, 1e-9)) return Unchanged(`'${node.label}' is already there`);
      await write(args.ref, kind, node.label, matrix, { signal: options?.signal ?? signal, origin: options?.origin });
      return { changed: true, undoable: true, message: `Nudged '${node.label}'` };
    },
    async reset(args: { ref: Ref }, signal: AbortSignal, options: RunOptions) {
      const { node, kind, placement } = placementOf(args.ref);
      const loaded = matrixLoaded(ctx.engine, kind, args.ref);
      if (Mat4.areEqual(placement.matrix, loaded, 1e-9)) return Unchanged(`'${node.label}' is where it was loaded`);
      await write(
        args.ref,
        kind,
        node.label,
        loaded,
        { signal: options?.signal ?? signal, origin: options?.origin },
        true,
      );
      return { changed: true, undoable: true, message: `Reset '${node.label}'` };
    },
  };
}
