/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `animation` feature (plugin › Canvas › Animation): v5's state animations as commands: Unwind assembly, Spin structure,
// Explode units and the state interpolation between the snapshots, played on the engine's animation manager (stepped by
// the clock port's frames) with the params v5's have (the duration, whether it loops, the axis). A playing animation is
// a view: its cells are a drawing (transient, plugin › Engine › Transient cells) and gone when it stops. The runs are
// a chunk (`run.ts`).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { lazyCommands } from '../../commands/lazy.js';
import type { Cmd } from '../../commands/table.js';
import { optional } from '../../models/scene-edit.js';
import { setTransientCells } from '../../engine/transient-cells.js';
import { transientFilter } from '../../engine/transient-filter.js';
import type { StructFeature } from '../../spec.js';

/** What `animation.play` plays. */
export type AnimationName = 'unwind' | 'spin' | 'explode' | 'interpolate';

export const AnimationNames: readonly AnimationName[] = ['unwind', 'spin', 'explode', 'interpolate'];

/** The engine's names of what it plays, by ours. */
export const EngineAnimationNames: Readonly<Record<AnimationName, string>> = {
  unwind: 'built-in.animate-assembly-unwind',
  spin: 'struct.animate-structure-spin',
  explode: 'built-in.animate-units-explode',
  interpolate: 'built-in.animate-state-interpolation',
};

/** The tags of the cells the animations make: a drawing while one plays. */
export const AnimationTags: readonly string[] = [
  'animate-assembly-unwind',
  'animate-structure-spin',
  'animate-units-explode',
];

export type SpinAxis = 'a' | 'b' | 'c' | readonly [number, number, number];

export interface PlayAnimationArgs {
  readonly animation: AnimationName;
  /** One cycle, in ms: v5's default 3000 (the interpolation's: each transition, 2000). */
  readonly durationMs?: number;
  /** Play again from the start after one cycle (default); false plays once and stops (unwind and spin). */
  readonly loop?: boolean;
  /** Unwind: a structure (default every one). */
  readonly structure?: string;
  /** Spin: a principal axis of the structure (`a`, `b`, `c`) or a vector; default `[0, 0, 1]` (v5's). */
  readonly axis?: SpinAxis;
  /** Spin: the point the axis passes through; default the structure's center (v5's). */
  readonly origin?: readonly [number, number, number];
}

/** `plugin.models.animation`: what the engine's state animations play now. */
export interface AnimationModel {
  /** What `animation.play` started and has not stopped (nor ended), else none. */
  readonly playing: ReadonlyState<AnimationName | undefined>;
}

declare module '../../commands/types.js' {
  interface StructModels {
    readonly animation: AnimationModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** v5's state animations (Unwind assembly, Spin structure, Explode units, the interpolation of the snapshots). */
    'animation.play': Cmd<PlayAnimationArgs>;
    /** What `animation.play` started stops; the structures as they were. */
    'animation.stop': Cmd<Record<never, never>>;
  }
}

const vec3 = () => PD.Vec3([0, 0, 1] as never);

export const Animation: StructFeature = {
  id: 'animation',
  title: 'Animation',
  depends: ['scene'],
  models: (ctx) => ({
    animation: {
      playing: derive(ctx.engineAnimation, (name) => AnimationNames.find((a) => EngineAnimationNames[a] === name)),
    } satisfies AnimationModel,
  }),
  commands: (ctx) =>
    lazyCommands(
      [
        {
          id: 'animation.play',
          title: 'Play an animation',
          category: 'Animation',
          effect: 'view',
          needs: ['loaded-structure'],
          params: () => ({
            animation: PD.Select<AnimationName>('unwind', [
              ['unwind', 'Unwind assembly'],
              ['spin', 'Spin structure'],
              ['explode', 'Explode units'],
              ['interpolate', 'Interpolate snapshots'],
            ]),
            durationMs: optional(PD.Numeric(3000, { min: 100, max: 30000, step: 100 })),
            loop: optional(PD.Boolean(true)),
            structure: optional(PD.Text('')),
            axis: optional(PD.Value<SpinAxis>(vec3().defaultValue as never)),
            origin: optional(PD.Value<readonly [number, number, number]>([0, 0, 0])),
          }),
        },
        {
          id: 'animation.stop',
          title: 'Stop the animation',
          category: 'Animation',
          effect: 'view',
          params: () => ({}),
        },
      ],
      () => import('./run.js'),
      (m) => m.animationRuns(ctx),
    ),
  init(ctx) {
    // the cells an animation makes are the drawing while it plays: out of the document, out of the steps
    const data = ctx.engine.state.data;
    const filter = transientFilter(AnimationTags);
    const sub = ctx.engineAnimation.subscribe((name) => {
      const ours = AnimationNames.some((a) => EngineAnimationNames[a] === name);
      setTransientCells(data, ours ? filter : undefined, 'animation');
    });
    return () => {
      sub.unsubscribe();
      setTransientCells(data, undefined, 'animation');
    };
  },
};
