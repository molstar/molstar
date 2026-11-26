/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `particles` feature (plugin › Particles): particle lists as one lazy area. A list loads through `data.load-*`
// (its source form as the load's `params`); its representations, its read params again (`set-source`), its frames
// and their playback, its cell, its tiles, the camera on it or one particle, its transform, its eye; `plugin.models.
// particles` with each list's facts. Here only the declarations and their checks: the engine's particles registry comes
// from a chunk registered by `init`, the runs from another loaded at the first run. Out of the minimal composition.

import type { ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd, NoArgs } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { lazyChunk } from '../../load/made.js';
import { optional } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { formatsOf } from '../data-loads/index.js';
import type { PlaybackMode } from '../trajectory/index.js';
import { type ParticleListInfo, ParticlesModel } from './model.js';
import { ParticlePlayback } from './playback.js';
import { TilesFollowCamera } from './tiles-follow-camera.js';

export type { ParticleListInfo, ParticleTargetInfo } from './model.js';
export type { ParticlePlaybackState } from './playback.js';

/** A particle representation's type. */
export type ParticleReprType = 'spacefill' | 'orientation' | 'fibers' | 'target';
const ReprTypes: readonly ParticleReprType[] = ['spacefill', 'orientation', 'fibers', 'target'];

/** A color: `0xrrggbb` or `'#rrggbb'`. */
export type ColorInput = number | string;

declare module '../../commands/types.js' {
  interface StructModels {
    /** Each list with its facts, targets, representations and frame (plugin › Particles). */
    readonly particles: ReadonlyState<readonly ParticleListInfo[]>;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'particles.add-representation': Cmd<{ list: Ref; type: ParticleReprType; params?: object }, { ref: Ref }>;
    /** A type change keeps what carries over; `params` holds `colorTheme` and `sizeTheme` too. */
    'particles.set-representation': Cmd<{ ref: Ref; type?: ParticleReprType; params?: object }>;
    /** The format's read params (the source form); the list is read again, its node and representations kept. */
    'particles.set-source': Cmd<{ ref: Ref; params: object }>;
    /** 0-based; one request in flight, the latest wins. */
    'particles.set-frame': Cmd<{ ref: Ref; frame: number }>;
    'particles.play': Cmd<{ ref: Ref }>;
    'particles.stop': Cmd<{ ref: Ref }>;
    'particles.set-options': Cmd<{ ref: Ref; mode?: PlaybackMode; secondsPerPass?: number }>;
    'particles.set-unit-cell': Cmd<{ ref: Ref; visible?: boolean; color?: ColorInput; opacity?: number }>;
    /** A list read by tiles: follow the camera, particles per step, the cap drawn (0: none), occlusion culling. */
    'particles.set-tiles': Cmd<{
      ref: Ref;
      follow?: boolean;
      budget?: number;
      maxParticles?: number;
      occlusion?: boolean;
    }>;
    /** Each following list's tiles in the view's camera, within the budget; transient, unrecorded. */
    'particles.stream-tiles': Cmd<{ view?: string }>;
    /** The camera on the list, or on one particle (its index). */
    'particles.focus': Cmd<{ ref: Ref; particle?: number }>;
    /** A column-major 4×4 matrix (Mol*'s `Mat4`), as 16 numbers. */
    'particles.transform': Cmd<{ ref: Ref; matrix: readonly number[] }>;
    'particles.reset-transform': Cmd<{ ref: Ref }>;
    'particles.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
    'particles.remove': Cmd<{ ref: Ref }>;
    'particles.list': Cmd<NoArgs, readonly { ref: Ref; label: string; count: number; frames: number }[]>;
  }
}

/** What a run does: loaded at the first run. */
const runs = lazyChunk(() => import('./run.js'));
export type ParticleRuns = Awaited<ReturnType<typeof runs>>;

/** What the runs share with the feature: its context and its playback. */
export interface ParticlesHost {
  readonly ctx: StructFeatureContext;
  readonly playback: ParticlePlayback;
}

const Parts = new WeakMap<object, { model: ParticlesModel; playback: ParticlePlayback }>();

/** A command whose run is the chunk's. */
function lazily<A extends object, R>(
  h: () => ParticlesHost,
  def: Omit<StructCommand<A, R>, 'run'>,
  pick: (m: ParticleRuns) => (h: ParticlesHost, args: A, signal: AbortSignal) => Promise<object>,
): StructCommand<A, R> {
  return { ...def, run: async (args, _c, signal) => (await pick(await runs())(h(), args, signal)) as never };
}

const commit = { category: 'Particles', effect: 'commit' as const };
const view = { category: 'Particles', effect: 'view' as const };
const refParam = () => ({ ref: PD.Text('') });

export function particleCommands(ctx: StructFeatureContext): StructCommand[] {
  const h = (): ParticlesHost => ({ ctx, playback: Parts.get(ctx.config)!.playback });
  const typeParam = () => PD.Select<ParticleReprType>('spacefill', PD.arrayToOptions(ReprTypes));
  return [
    lazily<{ list: Ref; type: ParticleReprType; params?: object }, { ref: Ref }>(
      h,
      {
        ...commit,
        id: 'particles.add-representation',
        title: 'Add particle representation',
        reshapesScene: true,
        params: () => ({ list: PD.Text(''), type: typeParam(), params: optional(PD.Value<object>({})) }),
      },
      (m) => m.addRepresentation,
    ),
    lazily<{ ref: Ref; type?: ParticleReprType; params?: object }, void>(
      h,
      {
        ...commit,
        id: 'particles.set-representation',
        title: 'Set particle representation',
        params: () => ({ ...refParam(), type: optional(typeParam()), params: optional(PD.Value<object>({})) }),
      },
      (m) => m.setRepresentation,
    ),
    lazily<{ ref: Ref; params: object }, void>(
      h,
      {
        ...commit,
        id: 'particles.set-source',
        title: 'Read the list again',
        params: () => ({ ...refParam(), params: PD.Value<object>({}) }),
      },
      (m) => m.setSource,
    ),
    lazily<{ ref: Ref; frame: number }, void>(
      h,
      {
        ...view,
        id: 'particles.set-frame',
        title: 'Set particle frame',
        // it rebuilds the frame's list: one transaction, the redo list dropped (plugin › Commands › Effects)
        replacesData: true,
        params: () => ({ ...refParam(), frame: PD.Numeric(0, { min: 0, step: 1 }) }),
      },
      (m) => m.setFrame,
    ),
    lazily<{ ref: Ref }, void>(
      h,
      { ...view, id: 'particles.play', title: 'Play particle frames', params: refParam },
      (m) => m.play,
    ),
    lazily<{ ref: Ref }, void>(
      h,
      { ...view, id: 'particles.stop', title: 'Stop particle frames', params: refParam },
      (m) => m.stop,
    ),
    lazily<{ ref: Ref; mode?: PlaybackMode; secondsPerPass?: number }, void>(
      h,
      {
        ...view,
        id: 'particles.set-options',
        title: 'Particle playback options',
        params: () => ({
          ...refParam(),
          mode: optional(PD.Select<PlaybackMode>('loop', PD.arrayToOptions(['loop', 'palindrome', 'once'] as const))),
          secondsPerPass: optional(PD.Numeric(5, { min: 0.1 })),
        }),
      },
      (m) => m.setOptions,
    ),
    lazily<{ ref: Ref; visible?: boolean; color?: ColorInput; opacity?: number }, void>(
      h,
      {
        ...commit,
        id: 'particles.set-unit-cell',
        title: "Set the list's cell",
        params: () => ({
          ...refParam(),
          visible: optional(PD.Boolean(true)),
          color: optional(PD.Value<ColorInput>(0xffa500)),
          opacity: optional(PD.Numeric(1, { min: 0, max: 1 })),
        }),
      },
      (m) => m.setUnitCell,
    ),
    lazily<{ ref: Ref; follow?: boolean; budget?: number; maxParticles?: number; occlusion?: boolean }, void>(
      h,
      {
        ...commit,
        id: 'particles.set-tiles',
        title: 'Set tile streaming',
        params: () => ({
          ...refParam(),
          follow: optional(PD.Boolean(true)),
          budget: optional(PD.Numeric(0, { min: 0, step: 1 })),
          maxParticles: optional(PD.Numeric(0, { min: 0, step: 1 })),
          occlusion: optional(PD.Boolean(true)),
        }),
      },
      (m) => m.setTiles,
    ),
    lazily<{ view?: string }, void>(
      h,
      {
        category: 'Particles',
        effect: 'transient',
        record: false,
        id: 'particles.stream-tiles',
        title: 'Stream particle tiles',
        params: () => ({ view: optional(PD.Text('')) }),
      },
      (m) => m.streamTiles,
    ),
    lazily<{ ref: Ref; particle?: number }, void>(
      h,
      {
        ...view,
        id: 'particles.focus',
        title: 'Focus particles',
        params: () => ({ ...refParam(), particle: optional(PD.Numeric(0, { min: 0, step: 1 })) }),
      },
      (m) => m.focus,
    ),
    lazily<{ ref: Ref; matrix: readonly number[] }, void>(
      h,
      {
        ...commit,
        id: 'particles.transform',
        title: 'Transform particles',
        params: () => ({
          ...refParam(),
          matrix: PD.Value<readonly number[]>([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]),
        }),
      },
      (m) => m.transform,
    ),
    lazily<{ ref: Ref }, void>(
      h,
      { ...commit, id: 'particles.reset-transform', title: 'Reset particle transform', params: refParam },
      (m) => m.resetTransform,
    ),
    lazily<{ ref: Ref; visible: boolean }, void>(
      h,
      {
        ...commit,
        id: 'particles.set-visibility',
        title: 'Show or hide particles',
        params: () => ({ ...refParam(), visible: PD.Boolean(true) }),
      },
      (m) => m.setVisibility,
    ),
    lazily<{ ref: Ref }, void>(
      h,
      { ...commit, id: 'particles.remove', title: 'Remove particles', reshapesScene: true, params: refParam },
      (m) => m.remove,
    ),
    {
      id: 'particles.list',
      title: 'Particle lists',
      category: 'Particles',
      effect: 'read',
      safe: true,
      async run() {
        const data = ctx.models.particles.value.map((l) => ({
          ref: l.ref,
          label: l.label,
          count: l.count,
          frames: l.frames?.count ?? 1,
        }));
        return { data, message: data.length === 1 ? '1 particle list' : `${data.length} particle lists` };
      },
    } satisfies StructCommand<NoArgs, readonly { ref: Ref; label: string; count: number; frames: number }[]>,
  ];
}

export const Particles: StructFeature = {
  id: 'particles',
  title: 'Particles',
  depends: ['data-loads', 'scene', 'camera'],
  models(ctx) {
    const { playback: defaults } = ctx.config.particles;
    const playback = new ParticlePlayback(ctx.engine, ctx.clock, defaults, () => ctx.runs.scope() !== undefined);
    const model = new ParticlesModel(ctx.engine, () => playback.state.value.playing);
    Parts.set(ctx.config, { model, playback });
    return { particles: model.state };
  },
  commands: particleCommands,
  behaviors: [TilesFollowCamera],
  async init(ctx) {
    const { model, playback } = Parts.get(ctx.config)!;
    // the engine's particles registry from its own chunk; the format list read again
    const { ParticlesEngineEntries } = await import('./engine.js');
    const unregister = ParticlesEngineEntries.map((entry) => ctx.engine.register(entry));
    formatsOf(ctx.config)?.refresh();
    const off = ctx.settle.add(playback.settleSource);
    const sub = ctx.engineData.subscribe((change) => model.update(change));
    // the playing list is a row's fact
    const playing = playback.state.subscribe(() => model.refresh());
    return () => {
      playing.unsubscribe();
      sub.unsubscribe();
      off();
      playback.dispose();
      for (const u of unregister) u();
      formatsOf(ctx.config)?.refresh();
      model.dispose();
      Parts.delete(ctx.config);
    };
  },
};
