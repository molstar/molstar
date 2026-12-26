/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `particles` feature (plugin › Particles): particle lists as one lazy area. A list loads through `data.load-*`
// (its source form as the load's `params`); its representations, its read params again (`set-source`), its frames
// and their playback, its cell, its tiles, the camera on it or one particle, its transform, its eye; `plugin.models.
// particles` with each list's facts. Here only the declarations and their checks: the formats are listed by name, how
// they are read and drawn (the engine's particles registry) and the runs are chunks, loaded at the first use: a
// particle file, a run, a session with particles in it. Out of the minimal composition.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { StateTransformer } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import { ParticleFormatDeclarations } from '@molstar/engine/state/formats/particles/declarations';
import { lazyDataFormat } from '@molstar/engine/state/formats/provider';
import type { Cmd, NoArgs } from '../../commands/table.js';
import type { StructCommand, StructRunOptions } from '../../commands/types.js';
import type { LazyEnginePart } from '../../extensions/lazy-part.js';
import { lazyChunk } from '../../load/made.js';
import { optional } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { formatsOf } from '../data-loads/index.js';
import type { PlaybackMode } from '../trajectory/index.js';
import { type ParticleListInfo, ParticlesModel, pdbTemplate } from './model.js';
import { ParticlePlayback } from './playback.js';
import { TilesFollowCamera } from './tiles-follow-camera.js';

export type { ParticleListInfo, ParticleRepresentationInfo, ParticleTargetInfo } from './model.js';
export type { ParticlePlaybackState } from './playback.js';

/** A particle representation's type. */
export type ParticleReprType = 'spacefill' | 'orientation' | 'fibers' | 'target';
const ReprTypes: readonly ParticleReprType[] = ['spacefill', 'orientation', 'fibers', 'target'];

/** A color: `0xrrggbb` or `'#rrggbb'`. */
export type ColorInput = number | string;

/**
 * What a target of a list is read from (plugin › Particles › A list's targets): an entry of the PDB, a URL or a file,
 * read by any structure, volume or shape format (`format` names one, else it is told by the name).
 */
export type ParticleTargetSource =
  | { readonly pdb: string }
  | { readonly url: string; readonly format?: string }
  | { readonly file: { readonly name: string; readonly bytes: Uint8Array }; readonly format?: string };

/** `particles.set-representation`'s arguments: a type, params, or one param by its path (an inspector's form). */
export interface SetParticleRepresentationArgs {
  readonly ref: Ref;
  readonly type?: ParticleReprType;
  readonly params?: object;
  /** A param's path in the representation's params (`type.params.alpha`, `colorTheme.name`), set to `value`. */
  readonly path?: string;
  readonly value?: unknown;
}

/** A list's forms as they are now (`particles.read-list`): its source form, its tiles', its playback's. */
export interface ParticleListForms {
  /** The format's read params on the reader's cell and their definition; null for a reader without params. */
  readonly source: { readonly params: object; readonly definition: PD.Params } | null;
  /** A list read by tiles: its first camera tiles view's. */
  readonly tiles?: {
    readonly follow: boolean;
    readonly budget: number;
    readonly maxParticles: number;
    readonly occlusion: boolean;
  };
  readonly playback: { readonly mode: PlaybackMode; readonly secondsPerPass: number };
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** Each list with its facts, targets, representations and frame (plugin › Particles). */
    readonly particles: ReadonlyState<readonly ParticleListInfo[]>;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'particles.add-representation': Cmd<{ list: Ref; type: ParticleReprType; params?: object }, { ref: Ref }>;
    /** A type change keeps what carries over; `params` holds `colorTheme`, `sizeTheme`; or one param by `path`. */
    'particles.set-representation': Cmd<SetParticleRepresentationArgs>;
    /**
     * Each target, by id or name, read from a source, or `null` for the format's own; one step. Refused (`blocked`)
     * for a list read by tiles (its targets are its pack's).
     */
    'particles.set-targets': Cmd<{
      ref: Ref;
      targets: readonly { target: number | string; source: ParticleTargetSource | null }[];
    }>;
    /** A list's forms as they are now (a read): the source form's params and definition, its tiles', its playback's. */
    'particles.read-list': Cmd<{ ref: Ref }, ParticleListForms>;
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

/** How the engine part is fetched (a test holds it, fails it or counts it). */
export const ParticlesChunk = { load: () => import('./engine.js') };

/** The engine's particles, registered with one plugin at the first use (plugin › Particles › Loaded at first use). */
class ParticlesEngine {
  readonly #engine: PluginContext;
  readonly #chunk = lazyChunk(() => ParticlesChunk.load());
  #part?: LazyEnginePart;
  #disposed = false;
  /** What its cells are made with; none before it is there. */
  transformers?: readonly StateTransformer[];

  constructor(engine: PluginContext) {
    this.#engine = engine;
  }

  /** There once it resolves; a failed load is `struct.data.chunk-failed`, and the next use loads it again. */
  async ensure() {
    const m = await this.#chunk();
    if (this.#disposed) throw codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed'));
    this.#part ??= m.particlesPart(this.#engine);
    await this.#part.ensure();
    this.transformers = m.ParticleTransformers;
    return m;
  }

  /** What it registered goes; a load under way registers nothing. */
  async dispose() {
    this.#disposed = true;
    await this.#part?.undo();
  }
}

/** What the runs share with the feature: its context and its playback. */
export interface ParticlesHost {
  readonly ctx: StructFeatureContext;
  readonly playback: ParticlePlayback;
}

const Parts = new WeakMap<object, { model: ParticlesModel; playback: ParticlePlayback; engine: ParticlesEngine }>();

/** A command whose run is the chunk's. */
function lazily<A extends object, R>(
  h: () => ParticlesHost,
  def: Omit<StructCommand<A, R>, 'run'>,
  pick: (
    m: ParticleRuns,
  ) => (h: ParticlesHost, args: A, signal: AbortSignal, options: StructRunOptions) => Promise<object>,
): StructCommand<A, R> {
  return {
    ...def,
    async run(args, _c, signal, options) {
      const [m] = await Promise.all([runs(), Parts.get(h().ctx.config)!.engine.ensure()]);
      // stopped while they loaded: nothing changes
      signal.throwIfAborted();
      return (await pick(m)(h(), args, signal, options)) as never;
    },
  };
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
    lazily<SetParticleRepresentationArgs, void>(
      h,
      {
        ...commit,
        id: 'particles.set-representation',
        title: 'Set particle representation',
        // a slider's drag (a gesture) is one step
        coalesce: 'particles.set-representation',
        params: () => ({
          ...refParam(),
          type: optional(typeParam()),
          params: optional(PD.Value<object>({})),
          path: optional(PD.Text('')),
          value: optional(PD.Value<unknown>(undefined)),
        }),
      },
      (m) => m.setRepresentation,
    ),
    lazily<{ ref: Ref; targets: readonly { target: number | string; source: ParticleTargetSource | null }[] }, void>(
      h,
      {
        ...commit,
        id: 'particles.set-targets',
        title: "Set the list's targets",
        reshapesScene: true,
        params: () => ({
          ...refParam(),
          targets: PD.Value<readonly { target: number | string; source: ParticleTargetSource | null }[]>([]),
        }),
      },
      (m) => m.setTargets,
    ),
    lazily<{ ref: Ref }, ParticleListForms>(
      h,
      {
        category: 'Particles',
        effect: 'read',
        safe: true,
        record: false,
        id: 'particles.read-list',
        title: "Read a list's forms",
        params: refParam,
      },
      (m) => m.readList,
    ),
    lazily<{ ref: Ref; params: object }, void>(
      h,
      {
        ...commit,
        id: 'particles.set-source',
        // a slider's drag (a gesture) is one step
        coalesce: 'particles.set-source',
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
        params: () => ({
          ...refParam(),
          frame: PD.Numeric(0, { min: 0, step: 1 }, { description: 'Counted from 0: the first is 0' }),
        }),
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
        // a slider's drag (a gesture) is one step
        coalesce: 'particles.set-unit-cell',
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
        // a slider's drag (a gesture) is one step
        coalesce: 'particles.set-tiles',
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
        usesCanvas: () => true,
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
    const model = new ParticlesModel(
      ctx.engine,
      () => playback.state.value.playing,
      pdbTemplate(ctx.config),
      (i) => ctx.report(i),
    );
    Parts.set(ctx.config, { model, playback, engine: new ParticlesEngine(ctx.engine) });
    return { particles: model.state };
  },
  commands: particleCommands,
  behaviors: [TilesFollowCamera],
  session: {
    late: {
      likely: (kind) => kind.includes('particle'),
      load: async (ctx) => void (await Parts.get(ctx.config)!.engine.ensure()),
      loaded: (ctx) => Parts.get(ctx.config)?.engine.transformers,
    },
  },
  init(ctx) {
    const { model, playback, engine } = Parts.get(ctx.config)!;
    // the formats by name, told from the first bytes with no reader here (a CellPack mmCIF from any other); the format
    // list read again; a reader the engine was made with stays
    const missing = ParticleFormatDeclarations.filter(
      (d) => !ctx.engine.dataFormats.options.some(([name]) => name === d.name),
    );
    const unregister = ctx.engine.register({
      formats: missing.map((d) => lazyDataFormat(d, async () => (await engine.ensure()).particleReader(d.name))),
    });
    formatsOf(ctx.config)?.refresh();
    // a snapshot set through the engine is a use too (plugin › Particles › Loaded at first use)
    const { snapshotParts } = ctx.engine.state;
    const needed = (ids: ReadonlySet<string>) =>
      !engine.transformers && [...ids].some((id) => id.includes('particle')) ? engine.ensure() : undefined;
    snapshotParts.add(needed);
    const off = ctx.settle.add(playback.settleSource);
    const sub = ctx.engineData.subscribe((change) => model.update(change));
    // the playing list is a row's fact
    const playing = playback.state.subscribe(() => model.refresh());
    return async () => {
      playing.unsubscribe();
      sub.unsubscribe();
      off();
      playback.dispose();
      snapshotParts.delete(needed);
      unregister();
      await engine.dispose();
      formatsOf(ctx.config)?.refresh();
      model.dispose();
      Parts.delete(ctx.config);
    };
  },
};
