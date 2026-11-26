/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The move area (plugin › Tools › Move): what can be moved and where it is (`move.list`, `move.pose`), set by a pose or
// v5's matrix (`move.set`), nudged (`move.nudge`), reset to as loaded (`move.reset`). Every write is the model's own
// transform command (`structure.transform`, `shape.transform`, `volume.transform`, `particles.transform`, through its
// decorator), run in a group joined by the run's signal: one step, a drag's gesture coalescing them.

import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Grid } from '@molstar/model/model/volume/grid';
import type { Volume as EngineVolume } from '@molstar/model/model/volume/volume';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import type { PluginContext } from '@molstar/plugin/context';
import { TransformParticleList } from '@molstar/plugin/state/transforms/particles/transform';
import { TransformStructureConformation } from '@molstar/plugin/state/transforms/structure/hierarchy';
import { VolumeTransform } from '@molstar/plugin/state/transforms/volume/ops';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { decoratorOf } from '../../models/scene-cells.js';
import { nodeOf, optional, Unchanged } from '../../models/scene-edit.js';
import type { Ref, SceneNode, SceneNodeKind } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import { drawnSphere } from '../clipping/params.js';
import { shapeMatrix, shapeProviderOf } from '../shape/index.js';
import { type MovePose, type Placement, placementPose, readPose, turnOf, withPose } from './pose.js';

/** The kinds that can be moved, and the commands that write each one's matrix. */
export const MoveCommands = {
  structure: { transform: 'structure.transform', reset: 'structure.reset-transform' },
  shape: { transform: 'shape.transform', reset: 'shape.reset-transform' },
  /** A volume has no reset of its own: Reset writes the identity through `volume.transform`. */
  volume: { transform: 'volume.transform', reset: 'volume.transform' },
  particles: { transform: 'particles.transform', reset: 'particles.reset-transform' },
} as const;
export type MoveKind = keyof typeof MoveCommands;

/** A model that can be moved, as `move.list` reads it. */
export interface MoveInfo {
  readonly ref: Ref;
  readonly kind: MoveKind;
  readonly label: string;
  readonly pose: MovePose;
}

/** A model's placement now, as `move.pose` reads it: its pose, its center as loaded, its matrix (v5's, 16 numbers). */
export interface MovePlacement extends MovePose {
  readonly center: readonly [number, number, number];
  readonly matrix: readonly number[];
}

type Vec3Input = readonly [number, number, number] | readonly number[];
export interface MoveSetArgs {
  readonly ref: Ref;
  /** Where the center goes (Å). */
  readonly position?: Vec3Input;
  /** The turn about the center (axis, degrees), from as loaded. */
  readonly rotation?: { readonly axis: Vec3Input; readonly angle: number };
  /** v5's matrix (16 numbers, column-major) from as loaded, in place of a pose. */
  readonly matrix?: readonly number[];
}
export interface MoveNudgeArgs {
  readonly ref: Ref;
  /** A move by this much (Å, the scene's axes). */
  readonly by?: Vec3Input;
  /** A turn about the center as placed now (axis in the scene's axes, degrees). */
  readonly turn?: { readonly axis: Vec3Input; readonly angle: number };
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'move.list': Cmd<Record<never, never>, readonly MoveInfo[]>;
    'move.pose': Cmd<{ ref: Ref }, MovePlacement>;
    'move.set': Cmd<MoveSetArgs>;
    'move.nudge': Cmd<MoveNudgeArgs>;
    'move.reset': Cmd<{ ref: Ref }>;
  }
}

const Kinds = Object.keys(MoveCommands) as SceneNodeKind[];

/** A volume streamed for a structure: its structure (it moves with it), else none. */
export function streamedFor(engine: PluginContext, ref: Ref): Ref | undefined {
  const state = engine.state.data;
  let streamed = false;
  for (let at = state.cells.get(ref)?.transform.parent; at; at = state.cells.get(at)?.transform.parent) {
    const cell = state.cells.get(at);
    if (!cell) return undefined;
    if (/volume-streaming/.test(cell.transform.transformer.id)) streamed = true;
    if (streamed && cell.obj?.type.name === 'Structure') return at;
    if (at === state.tree.root.ref) break;
  }
  return undefined;
}

const decoratorMatrix = (engine: PluginContext, ref: Ref, transformer: string): Mat4 => {
  const d = decoratorOf(engine, ref, transformer);
  const t = d
    ? (engine.state.data.cells.get(d)?.transform.params as { transform?: MatrixParams } | undefined)?.transform
    : undefined;
  return t?.name === 'matrix' ? matrixOf(t) : Mat4.identity();
};

interface MatrixParams {
  name: string;
  params: { data: Mat4; transpose: boolean };
}
const matrixOf = (t: MatrixParams) => {
  const m = Mat4.clone(t.params.data);
  return t.params.transpose ? Mat4.transpose(m, m) : m;
};

/** A structure's conformation transform (identity when it is not moved). */
export function structureMatrix(engine: PluginContext, ref: Ref): Mat4 {
  const state = engine.state.data;
  for (const c of state.tree.children.get(ref)?.values() ?? []) {
    const cell = state.cells.get(c);
    if (cell?.transform.transformer !== TransformStructureConformation) continue;
    const t = (cell.transform.params as { transform?: MatrixParams }).transform;
    if (t?.name === 'matrix') return matrixOf(t);
  }
  return Mat4.identity();
}

/** A model's matrix now (identity when not moved). */
export function matrixNow(engine: PluginContext, kind: MoveKind, ref: Ref): Mat4 {
  switch (kind) {
    case 'structure':
      return structureMatrix(engine, ref);
    case 'shape':
      return shapeMatrix(engine, ref);
    case 'volume':
      return decoratorMatrix(engine, ref, `ms-plugin.${VolumeTransform.definition.name}`);
    case 'particles':
      return decoratorMatrix(engine, ref, `ms-plugin.${TransformParticleList.definition.name}`);
  }
}

/**
 * A model's center as loaded (plugin › Tools › Move, Pose): a structure's boundary, a volume's grid, a list's
 * particles; a shape's known once drawn (its representation's bounds, the matrix taken back). Undefined: not known yet.
 */
export function centerOf(engine: PluginContext, kind: MoveKind, ref: Ref, matrix: Mat4): Vec3 | undefined {
  const cell = engine.state.data.cells.get(ref);
  const data = cell?.obj?.data;
  switch (kind) {
    case 'structure': {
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
  if (kind === 'shape') return { ref, matrix };
  return { ref, matrix: Array.from(matrix) };
}

const isVec = (v: unknown, n = 3) =>
  Array.isArray(v) && v.length === n && v.every((x) => typeof x === 'number' && Number.isFinite(x));

/** A pose's numbers checked before anything runs: three finite numbers, an axis not of length 0, a finite angle. */
function poseProblem(args: Record<string, unknown>): { message: string; code: string; field: string } | undefined {
  const bad = (field: string, what: string) => ({
    message: `"${field}" takes ${what}`,
    code: 'struct.move.bad-pose',
    field,
  });
  for (const f of ['position', 'by'] as const) {
    if (args[f] !== undefined && !isVec(args[f])) return bad(f, 'three finite numbers');
  }
  for (const f of ['rotation', 'turn'] as const) {
    const r = args[f] as { axis?: unknown; angle?: unknown } | undefined;
    if (r === undefined) continue;
    if (!isVec(r.axis) || (r.axis as number[]).every((x) => x === 0))
      return bad(`${f}.axis`, 'a direction (three numbers, not all 0)');
    if (typeof r.angle !== 'number' || !Number.isFinite(r.angle)) return bad(`${f}.angle`, 'a finite angle in degrees');
  }
  if (args.matrix !== undefined) {
    if (!isVec(args.matrix, 16)) return bad('matrix', '16 finite numbers (column-major)');
    if (args.position !== undefined || args.rotation !== undefined)
      return bad('matrix', 'no position or rotation beside it');
  }
  return undefined;
}

/** The node, its kind and placement; refused when it cannot be moved (said why). */
export function placementOfIn(
  ctx: StructFeatureContext,
  ref: Ref,
): { node: SceneNode; kind: MoveKind; placement: Placement } {
  const { engine } = ctx;
  const has = (id: string) => ctx.commands.commands.value.some((c) => c.id === id);
  const node = nodeOf(ctx.models.scene, ref, Kinds, 'structure, shape, volume or particle list');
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

export function moveAreaCommands(ctx: StructFeatureContext): StructCommand[] {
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

  const refParam = () => ({ ref: PD.Text('') });
  const vecParam = () => optional(PD.Value<Vec3Input>([0, 0, 0]));
  const turnParam = () => optional(PD.Value<{ axis: Vec3Input; angle: number }>({ axis: [0, 0, 1], angle: 0 }));

  const list: StructCommand<object, readonly MoveInfo[]> = {
    id: 'move.list',
    title: 'What can be moved',
    category: 'Move',
    effect: 'read',
    safe: true,
    async run() {
      const data: MoveInfo[] = [];
      for (const n of ctx.models.scene.roots.value) {
        if (!(Kinds as string[]).includes(n.kind)) continue;
        try {
          const { kind, placement } = placementOf(n.id);
          data.push({ ref: n.id, kind, label: n.label, pose: readPose(placement) });
        } catch {
          // not movable (streamed, not drawn yet, its command not composed): not listed
        }
      }
      return { data, message: data.length === 1 ? '1 model can be moved' : `${data.length} models can be moved` };
    },
  };

  const pose: StructCommand<{ ref: Ref }, MovePlacement> = {
    id: 'move.pose',
    title: 'Where a model is',
    category: 'Move',
    effect: 'read',
    safe: true,
    params: refParam,
    async run(args) {
      const { node, placement } = placementOf(args.ref);
      const c = placement.center;
      const data: MovePlacement = {
        ...readPose(placement),
        center: [c[0], c[1], c[2]],
        matrix: Array.from(placement.matrix),
      };
      return { data, message: `'${node.label}' at ${data.position.map((x) => x.toFixed(1)).join(', ')}` };
    },
  };

  const set: StructCommand<MoveSetArgs> = {
    id: 'move.set',
    title: 'Place a model',
    category: 'Move',
    effect: 'commit',
    // typing a number or a slider's drag with a gesture: one step
    coalesce: 'move.set',
    params: () => ({
      ...refParam(),
      position: vecParam(),
      rotation: turnParam(),
      matrix: optional(PD.Value<readonly number[]>([])),
    }),
    check: (args) => poseProblem(args as Record<string, unknown>),
    async run(args, _c, signal, options) {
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
  };

  const nudge: StructCommand<MoveNudgeArgs> = {
    id: 'move.nudge',
    title: 'Nudge a model',
    category: 'Move',
    effect: 'commit',
    coalesce: 'move.nudge',
    params: () => ({ ...refParam(), by: vecParam(), turn: turnParam() }),
    check: (args) => poseProblem(args as Record<string, unknown>),
    async run(args, _c, signal, options) {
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
  };

  const reset: StructCommand<{ ref: Ref }> = {
    id: 'move.reset',
    title: 'Reset to as loaded',
    category: 'Move',
    effect: 'commit',
    params: refParam,
    async run(args, _c, signal, options) {
      const { node, kind, placement } = placementOf(args.ref);
      if (Mat4.isIdentity(placement.matrix)) return Unchanged(`'${node.label}' is where it was loaded`);
      await write(
        args.ref,
        kind,
        node.label,
        Mat4.identity(),
        { signal: options?.signal ?? signal, origin: options?.origin },
        true,
      );
      return { changed: true, undoable: true, message: `Reset '${node.label}'` };
    },
  };

  return [list, pose, set, nudge, reset];
}
