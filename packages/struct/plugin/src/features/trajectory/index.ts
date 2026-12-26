/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `trajectory` feature (plugin › Loading › Trajectories): the readers of models, topologies, coordinates and
// periodic boxes (from a chunk of their own, registered by `init`); a structure's frames (`trajectory.set-frame`, viewing: it rebuilds the frame's data, so the redo list
// goes), playback on the clock port (`trajectory.play`, `stop`, `set-options`), the frame read back (`get`), periodic
// boxes (`set-periodic`, a commit). `plugin.models.trajectory` says what plays.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ModelPeriodicity } from '@molstar/model/model/structure/model/periodic';
import type { Trajectory as EngineTrajectory } from '@molstar/model/model/structure/trajectory';
import type { PluginContext } from '@molstar/engine/context';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import type { StructClock } from '../../engine/ports.js';
import type { SettleSource } from '../../engine/settle.js';
import { EngineTransformers } from '../../models/scene-kinds.js';
import { Changed, cellOf, optional, Unchanged, updateCellParams } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { followHidden } from '../component/hidden.js';
import { formatsOf } from '../data-loads/index.js';
import { TrajectoryFormats } from './formats.js';
import { redactText } from '../../security/text.js';

export type PlaybackMode = 'loop' | 'palindrome' | 'once';
/** v5's direction of a loop or a single pass. */
export type PlaybackDirection = 'forward' | 'backward';
/** v5's duration: a pass in `secondsPerPass` (`fixed`), at `targetFps` (`computed`), every frame at most `maxFps`. */
export type PlaybackTiming = 'fixed' | 'computed' | 'sequential';

/** How playback runs (`trajectory.set-options`, v5's trajectory animation's params). */
export interface PlaybackOptions {
  readonly mode: PlaybackMode;
  readonly direction: PlaybackDirection;
  readonly timing: PlaybackTiming;
  readonly secondsPerPass: number;
  readonly targetFps: number;
  readonly maxFps: number;
}

const OptionKeys = ['mode', 'direction', 'timing', 'secondsPerPass', 'targetFps', 'maxFps'] as const;

/**
 * `trajectory.set-options`' params (v5's `TrajectoryAnimationParams`, flat): what a view's playback form draws, each
 * shown where v5 shows it (the direction but for a palindrome, a timing's own rate).
 */
export function playbackOptionParams(now: PlaybackOptions) {
  return {
    mode: PD.Select<PlaybackMode>(now.mode, PD.arrayToOptions(['loop', 'palindrome', 'once'] as const)),
    direction: PD.Select<PlaybackDirection>(now.direction, PD.arrayToOptions(['forward', 'backward'] as const), {
      hideIf: (p: { mode?: PlaybackMode }) => p.mode === 'palindrome',
    }),
    timing: PD.Select<PlaybackTiming>(now.timing, PD.arrayToOptions(['fixed', 'computed', 'sequential'] as const), {
      description: 'A pass in fixed seconds, at a target frame rate, or every frame at most a frame rate',
    }),
    secondsPerPass: PD.Numeric(
      now.secondsPerPass,
      { min: 1, max: 120, step: 0.1 },
      { hideIf: (p: { timing?: PlaybackTiming }) => p.timing !== undefined && p.timing !== 'fixed' },
    ),
    targetFps: PD.Numeric(
      now.targetFps,
      { min: 5, max: 250, step: 1 },
      { label: 'Target FPS', hideIf: (p: { timing?: PlaybackTiming }) => p.timing !== 'computed' },
    ),
    maxFps: PD.Numeric(
      now.maxFps,
      { min: 5, max: 60, step: 1 },
      { label: 'Max FPS', hideIf: (p: { timing?: PlaybackTiming }) => p.timing !== 'sequential' },
    ),
  };
}
export type Periodic = 'whole' | 'box' | 'nojump' | 'off';

/** `plugin.models.trajectory`: what plays, and how playback runs. */
export interface TrajectoryState extends PlaybackOptions {
  /** The structure whose frames play, if any. */
  readonly playing?: Ref;
}

/** A structure's frame (0-based) of its frames: one frame for a structure without any. */
export interface TrajectoryFrame {
  readonly frame: number;
  readonly frames: number;
  /** Its periodic box's treatment (`trajectory.set-periodic`), when its frames have a box. */
  readonly periodic?: Periodic;
}

/** `plugin.models.frames`: each structure's frame, following the engine's data (a frame shown, a playback's tick). */
export interface TrajectoryFrames {
  of(structure: Ref): ReadonlyState<TrajectoryFrame>;
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** What plays (plugin › Loading › Trajectories). */
    readonly trajectory: ReadonlyState<TrajectoryState>;
    /** Each structure's frame (plugin › Loading › Trajectories): what a frame row and the canvas bar show. */
    readonly frames: TrajectoryFrames;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'trajectory.set-frame': Cmd<{ structure?: Ref; frame: number }>;
    'trajectory.play': Cmd<{ structure?: Ref }>;
    'trajectory.stop': Cmd<Record<never, never>>;
    'trajectory.set-options': Cmd<Partial<PlaybackOptions>>;
    'trajectory.get': Cmd<{ structure?: Ref }, { frame: number; frames: number; playing: boolean }>;
    'trajectory.set-periodic': Cmd<{ structure: Ref; on: boolean; periodic?: Periodic }>;
  }
}

type ModelParams = { modelIndex: number; periodic?: Periodic };

/** A structure's model cell (`ModelFromTrajectory`) and its trajectory: what holds its frames. */
function framesOf(engine: PluginContext, structure: Ref) {
  const cells = engine.state.data.cells;
  let t = cells.get(structure)?.transform;
  while (t && t.parent !== t.ref) {
    t = cells.get(t.parent)?.transform;
    if (t?.transformer.id === EngineTransformers.modelFromTrajectory) {
      const trajectory = cells.get(t.parent)?.obj?.data as EngineTrajectory | undefined;
      const params = t.params as ModelParams;
      return { model: t.ref, trajectory, frame: params.modelIndex, frames: trajectory?.frameCount ?? 1, params };
    }
  }
  return undefined;
}

/** The next frame of a pass: wraps (`loop`), turns back (`palindrome`), or ends (`once`: undefined). */
export function nextFrame(
  frame: number,
  frames: number,
  mode: PlaybackMode,
  dir: 1 | -1,
): [number, 1 | -1] | undefined {
  const n = frame + dir;
  if (n >= 0 && n < frames) return [n, dir];
  if (mode === 'once') return undefined;
  if (mode === 'loop') return [dir > 0 ? 0 : frames - 1, dir];
  const back = (dir > 0 ? -1 : 1) as 1 | -1;
  return [Math.max(0, Math.min(frames - 1, frame + back)), back];
}

/**
 * Playback on the clock port: a frame of the clock (trigger) shows the next frame once the current one has shown
 * for its share of a pass (effect); outside a command, as a snapshot's playback. One frame update in flight at a
 * time, the latest asked wins (EC-111); a settle source while one is.
 */
export class TrajectoryPlayback {
  readonly #state: State<TrajectoryState>;
  #cancel: (() => void) | undefined;
  #shownAt: number | undefined;
  #dir: 1 | -1 = 1;
  /** No frame stepped since `play`: a single pass at its end starts over from its own first frame. */
  #fresh = false;
  #inFlight: Promise<void> | undefined;
  #wanted = new Map<Ref, number>();

  constructor(
    private readonly engine: PluginContext,
    private readonly clock: StructClock,
    defaults: PlaybackOptions,
    /** A lane run or group is open: a frame written now would join its transaction and its undo step. */
    private readonly laneOpen: () => boolean = () => false,
    /** After a frame is written: what other atoms may ask of the document (the hidden contents). */
    private readonly written: () => Promise<void> = async () => {},
  ) {
    this.#state = new State<TrajectoryState>({ ...defaults });
  }

  get state(): ReadonlyState<TrajectoryState> {
    return this.#state.asReadonly;
  }

  setOptions(o: Partial<PlaybackOptions>) {
    const now = this.#state.value;
    const next = { ...now };
    for (const k of OptionKeys) if (o[k] !== undefined) (next as Record<string, unknown>)[k] = o[k];
    this.#state.set(next);
    // another mode or direction steps its own way from the next frame (a palindrome's turn kept otherwise)
    if (next.mode !== now.mode || next.direction !== now.direction) this.#dir = this.#start();
  }

  /** The first step's direction: backward for a backward loop or pass, a palindrome's forward. */
  #start(): 1 | -1 {
    const { mode, direction } = this.#state.value;
    return mode !== 'palindrome' && direction === 'backward' ? -1 : 1;
  }

  /** Between two frames shown (ms), by the timing: a pass's share, a target rate, a rate's floor. */
  #interval(frames: number) {
    const { timing, secondsPerPass, targetFps, maxFps } = this.#state.value;
    if (timing === 'computed') return 1000 / targetFps;
    if (timing === 'sequential') return 1000 / maxFps;
    return (secondsPerPass * 1000) / frames;
  }

  /** The model cell shows `frame`: the latest asked wins while one update is in flight. */
  setFrame(model: Ref, frame: number): Promise<void> {
    this.#wanted.set(model, frame);
    if (this.#inFlight) return this.#inFlight;
    const run = async () => {
      for (const [ref, f] of this.#wanted) {
        this.#wanted.delete(ref);
        const cell = this.engine.state.data.cells.get(ref);
        // (no command's: a frame of a playback, its failure the cell's to say)
        if (!cell) continue;
        const { engine } = this;
        const params = { ...(cell.transform.params as ModelParams), modelIndex: f };
        await engine.queryWork.asFrame(() => engine.build().to(ref).update(params).commit());
      }
      await this.written();
    };
    const flight: Promise<void> = (async () => {
      while (this.#wanted.size) await run();
    })().finally(() => {
      if (this.#inFlight === flight) this.#inFlight = undefined;
    });
    this.#inFlight = flight;
    return flight;
  }

  play(structure: Ref) {
    this.stop();
    this.#state.set({ ...this.#state.value, playing: structure });
    this.#dir = this.#start();
    this.#shownAt = undefined;
    this.#fresh = true;
    this.#cancel = this.clock.requestFrame((t) => this.tick(t));
  }

  stop() {
    this.#cancel?.();
    this.#cancel = undefined;
    if (this.#state.value.playing !== undefined) {
      const { playing: _, ...rest } = this.#state.value;
      this.#state.set(rest);
    }
  }

  /** The playback's reaction: one clock frame. */
  tick(time: number) {
    this.#cancel = undefined;
    const { playing, mode, timing } = this.#state.value;
    if (playing === undefined) return;
    const f = framesOf(this.engine, playing);
    if (!f) return this.stop();
    this.#shownAt ??= time;
    const interval = this.#interval(f.frames);
    // never inside a lane run's transaction (a load, an edit): the frame waits for the next tick
    if (!this.#inFlight && !this.laneOpen() && time - this.#shownAt >= interval) {
      // a timed pass keeps its time, skipping the frames a slow update missed (v5's phase); `sequential` shows each
      const steps = timing === 'sequential' ? 1 : Math.max(1, Math.floor((time - this.#shownAt) / interval));
      let frame = f.frame;
      for (let i = 0; i < steps; i++) {
        const next = nextFrame(frame, f.frames, mode, this.#dir);
        if (!next) {
          // a single pass started at its end (a backward one at frame 0, where a load leaves it): from its first frame,
          // the last for a backward one (plugin › Loading › Trajectories)
          if (this.#fresh && frame === f.frame) {
            frame = this.#dir < 0 ? f.frames - 1 : 0;
            this.#fresh = false;
            continue;
          }
          if (frame === f.frame) return this.stop();
          break;
        }
        this.#dir = next[1];
        frame = next[0];
        this.#fresh = false;
      }
      this.#shownAt = time;
      void this.setFrame(f.model, frame);
    }
    this.#cancel = this.clock.requestFrame((t) => this.tick(t));
  }

  /** A frame update in flight: what settle waits for. */
  readonly settleSource: SettleSource = {
    collect: (out) => {
      if (this.#inFlight) out.push({ kind: 'command', label: 'trajectory frame' });
    },
  };

  dispose() {
    this.stop();
  }
}

const OneFrame: TrajectoryFrame = { frame: 0, frames: 1 };

/**
 * The frames model: a state a structure asked for, read again at each write of the engine's data (a few cells walked
 * a structure; nothing while none is asked for).
 */
export class FramesModel implements TrajectoryFrames {
  readonly #states = new Map<Ref, State<TrajectoryFrame>>();
  #off: (() => void) | undefined;

  constructor(
    private readonly engine: PluginContext,
    private readonly data: ReadonlyState<unknown>,
  ) {}

  #read(structure: Ref): TrajectoryFrame {
    const f = framesOf(this.engine, structure);
    if (!f) return OneFrame;
    const box = f.trajectory && ModelPeriodicity.isApplicable(f.trajectory.representative);
    return { frame: f.frame, frames: f.frames, ...(box ? { periodic: f.params.periodic ?? 'whole' } : {}) };
  }

  of(structure: Ref): ReadonlyState<TrajectoryFrame> {
    let state = this.#states.get(structure);
    if (!state) {
      state = new State(this.#read(structure));
      // a structure not there is never followed (nothing would let it go)
      if (!this.engine.state.data.cells.has(structure)) return state.asReadonly;
      this.#states.set(structure, state);
      this.#off ??= this.data.listen(() => this.#refresh());
    }
    return state.asReadonly;
  }

  #refresh() {
    for (const [ref, state] of this.#states) {
      // a structure gone: its state says one frame, and the model lets it go
      if (!this.engine.state.data.cells.has(ref)) {
        if (state.value !== OneFrame) state.set(OneFrame);
        this.#states.delete(ref);
        continue;
      }
      const next = this.#read(ref);
      const now = state.value;
      if (next.frame !== now.frame || next.frames !== now.frames || next.periodic !== now.periodic) state.set(next);
    }
  }

  /** The structures followed (tests: a structure gone is let go). */
  get size(): number {
    return this.#states.size;
  }

  dispose() {
    this.#off?.();
    this.#off = undefined;
    this.#states.clear();
  }
}

export function trajectoryCommands(ctx: StructFeatureContext, playback: TrajectoryPlayback): StructCommand[] {
  const { engine } = ctx;
  /** The structure named, else the playing one, else the first current structure with frames. */
  const pick = (structure: Ref | undefined) => {
    const ref =
      structure ??
      playback.state.value.playing ??
      ctx.models.scene.resolveStructures().refs.find((r) => (framesOf(engine, r)?.frames ?? 1) > 1) ??
      ctx.models.scene.resolveStructures().refs[0];
    if (ref === undefined) throw codedError('struct.target.no-structure', 'No structure with frames');
    const f = framesOf(engine, ref);
    return { ref, label: redactText(cellOf(engine, ref).obj?.label ?? ref), f };
  };
  const view = { category: 'Trajectory', effect: 'view' as const };

  const setFrame: StructCommand<{ structure?: Ref; frame: number }> = {
    ...view,
    id: 'trajectory.set-frame',
    needs: ['loaded-structure'],
    title: 'Set frame',
    // it rebuilds the frame's data: one transaction, the redo list dropped (plugin › Commands › Effects)
    replacesData: true,
    params: () => ({
      structure: optional(PD.Text('')),
      frame: PD.Numeric(0, { min: 0, step: 1 }, { description: 'Counted from 0: the first is 0' }),
    }),
    async run(args) {
      const { label, f } = pick(args.structure || undefined);
      const frames = f?.frames ?? 1;
      if (!f || !Number.isInteger(args.frame) || args.frame < 0 || args.frame >= frames) {
        const code = 'struct.trajectory.no-frame';
        throw codedError(
          code,
          codeMessage(code, { label: `'${label}'`, frame: args.frame + 1 }),
          `It has ${frames}, counted from 0: frame: 0 to ${frames - 1}`,
        );
      }
      if (f.frame === args.frame) return Unchanged(`'${label}' shows frame ${args.frame + 1} already`);
      await playback.setFrame(f.model, args.frame);
      return { changed: true, message: `'${label}': frame ${args.frame + 1} of ${frames}` };
    },
  };

  const play: StructCommand<{ structure?: Ref }> = {
    ...view,
    id: 'trajectory.play',
    needs: ['loaded-structure'],
    title: 'Play frames',
    params: () => ({ structure: optional(PD.Text('')) }),
    async run(args) {
      const { ref, label, f } = pick(args.structure || undefined);
      // EC-110: one frame is nothing to play
      if (!f || f.frames < 2) {
        const code = 'struct.trajectory.no-frames';
        throw codedError(code, codeMessage(code, { label: `'${label}'` }));
      }
      if (playback.state.value.playing === ref) return Unchanged(`'${label}' plays already`);
      playback.play(ref);
      return { changed: true, message: `Playing '${label}'` };
    },
  };

  const stop: StructCommand = {
    ...view,
    id: 'trajectory.stop',
    title: 'Stop frames',
    async run() {
      if (playback.state.value.playing === undefined) return Unchanged('Nothing plays');
      playback.stop();
      return { changed: true, message: 'Stopped' };
    },
  };

  const setOptions: StructCommand<Partial<PlaybackOptions>> = {
    ...view,
    id: 'trajectory.set-options',
    needs: ['loaded-structure'],
    title: 'Playback options',
    params: () => {
      const all = playbackOptionParams(playback.state.value) as Record<string, PD.Any>;
      return Object.fromEntries(OptionKeys.map((k) => [k, optional(all[k])]));
    },
    async run(args) {
      const now = playback.state.value;
      if (OptionKeys.every((k) => (args[k] ?? now[k]) === now[k])) return Unchanged('The playback is set so already');
      playback.setOptions(args);
      return { changed: true, message: 'Playback options set' };
    },
  };

  const get: StructCommand<{ structure?: Ref }, { frame: number; frames: number; playing: boolean }> = {
    id: 'trajectory.get',
    title: 'Frame',
    category: 'Trajectory',
    effect: 'read',
    safe: true,
    params: () => ({ structure: optional(PD.Text('')) }),
    async run(args) {
      const { ref, f } = pick(args.structure || undefined);
      const data = { frame: f?.frame ?? 0, frames: f?.frames ?? 1, playing: playback.state.value.playing === ref };
      return { data, message: `Frame ${data.frame + 1} of ${data.frames}` };
    },
  };

  const setPeriodic: StructCommand<{ structure: Ref; on: boolean; periodic?: Periodic }> = {
    id: 'trajectory.set-periodic',
    needs: ['loaded-structure'],
    title: 'Periodic box',
    category: 'Trajectory',
    effect: 'commit',
    params: () => ({
      structure: PD.Text(''),
      on: PD.Boolean(true),
      periodic: optional(PD.Select<Periodic>('whole', PD.arrayToOptions(['whole', 'box', 'nojump', 'off'] as const))),
    }),
    async run(args) {
      const { label, f } = pick(args.structure);
      if (!f?.trajectory || !ModelPeriodicity.isApplicable(f.trajectory.representative))
        throw codedError('struct.trajectory.no-box', codeMessage('struct.trajectory.no-box', { label: `'${label}'` }));
      const periodic: Periodic = args.on ? (args.periodic ?? 'whole') : 'off';
      if ((f.params.periodic ?? 'whole') === periodic) return Unchanged(`'${label}': the box is so already`);
      await updateCellParams(engine, f.model, { ...f.params, periodic });
      return Changed(`'${label}': periodic box ${periodic}`);
    },
  };

  return [setFrame, play, stop, setOptions, get, setPeriodic];
}

const Parts = new WeakMap<object, TrajectoryPlayback>();
const FrameModels = new WeakMap<object, FramesModel>();

export const Trajectory: StructFeature = {
  id: 'trajectory',
  title: 'Trajectories',
  depends: ['data', 'scene'],
  models(ctx) {
    const playback = new TrajectoryPlayback(
      ctx.engine,
      ctx.clock,
      { ...ctx.config.trajectory },
      () => ctx.runs.scope() !== undefined,
      () => followHidden(ctx),
    );
    Parts.set(ctx.config, playback);
    const frames = new FramesModel(ctx.engine, ctx.engineData);
    FrameModels.set(ctx.config, frames);
    return { trajectory: playback.state, frames };
  },
  commands(ctx) {
    return trajectoryCommands(ctx, Parts.get(ctx.config)!);
  },
  init(ctx) {
    const playback = Parts.get(ctx.config)!;
    const off = ctx.settle.add(playback.settleSource);
    // the readers registered with the engine; the format list read again
    const unregister = TrajectoryFormats.map((entry) => ctx.engine.register(entry));
    formatsOf(ctx.config)?.refresh();
    return () => {
      for (const u of unregister) u();
      formatsOf(ctx.config)?.refresh();
      off();
      playback.dispose();
      FrameModels.get(ctx.config)?.dispose();
      Parts.delete(ctx.config);
      FrameModels.delete(ctx.config);
    };
  },
};
