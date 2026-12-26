/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The move area (plugin › Tools › Move): what can be moved and where it is (`move.list`, `move.pose`), set by a pose or
// v5's matrix (`move.set`), nudged (`move.nudge`), reset to as loaded (`move.reset`), the closest movable node holding
// a target (`move.closest`: a ligand's component, not its structure). Every write is the model's own transform command
// (`structure.transform`, `component.transform`, `shape.transform`, `volume.transform`, `particles.transform`, through
// its decorator), run in a group joined by the run's signal: one step, a drag's gesture coalescing them. The
// definitions here, the runs a lazy chunk (`area-run.ts`).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { optional } from '../../models/scene-edit.js';
import type { Ref, SceneNodeKind } from '../../models/scene-types.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import type { MovePose } from './pose.js';

/** The kinds that can be moved, and the commands that write each one's matrix. */
export const MoveCommands = {
  structure: { transform: 'structure.transform', reset: 'structure.reset-transform' },
  /** A component moved apart from its structure (v5's conformation transform on any structure node). */
  component: { transform: 'component.transform', reset: 'component.reset-transform' },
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
    /** The closest movable node holding every atom of a target (the selection by default): a component, else its structure. */
    'move.closest': Cmd<{ target?: TargetInput }, MoveInfo | null>;
  }
}

export const Kinds = Object.keys(MoveCommands) as SceneNodeKind[];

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

export function moveAreaCommands(ctx: StructFeatureContext): StructCommand[] {
  // the runs from their chunk, loaded by the first run
  const runs = () => import('./area-run.js').then((m) => m.moveRuns(ctx));

  const refParam = () => ({ ref: PD.Text('') });
  const vecParam = () => optional(PD.Value<Vec3Input>([0, 0, 0]));
  const turnParam = () => optional(PD.Value<{ axis: Vec3Input; angle: number }>({ axis: [0, 0, 1], angle: 0 }));

  const list: StructCommand<object, readonly MoveInfo[]> = {
    id: 'move.list',
    title: 'What can be moved',
    category: 'Move',
    effect: 'read',
    safe: true,
    run: async () => (await runs()).list(),
  };

  const pose: StructCommand<{ ref: Ref }, MovePlacement> = {
    id: 'move.pose',
    title: 'Where a model is',
    category: 'Move',
    effect: 'read',
    safe: true,
    params: refParam,
    run: async (args) => (await runs()).pose(args),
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
    run: async (args, _c, signal, options) => (await runs()).set(args, signal, options),
  };

  const nudge: StructCommand<MoveNudgeArgs> = {
    id: 'move.nudge',
    title: 'Nudge a model',
    category: 'Move',
    effect: 'commit',
    coalesce: 'move.nudge',
    addsUp: true,
    params: () => ({ ...refParam(), by: vecParam(), turn: turnParam() }),
    check: (args) => poseProblem(args as Record<string, unknown>),
    run: async (args, _c, signal, options) => (await runs()).nudge(args, signal, options),
  };

  const reset: StructCommand<{ ref: Ref }> = {
    id: 'move.reset',
    title: 'Reset to as loaded',
    category: 'Move',
    effect: 'commit',
    params: refParam,
    run: async (args, _c, signal, options) => (await runs()).reset(args, signal, options),
  };

  const closest: StructCommand<{ target?: TargetInput }, MoveInfo | null> = {
    id: 'move.closest',
    title: 'What moves with a target',
    category: 'Move',
    effect: 'read',
    safe: true,
    params: () => ({ target: optional(PD.Value<TargetInput>('selection')) }),
    run: async (args) => (await runs()).closest(args),
  };

  return [list, pose, set, nudge, reset, closest];
}
