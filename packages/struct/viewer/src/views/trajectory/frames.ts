/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's frames as `@molstar/ui`'s counted timeline (viewer › Trajectory): its frame and count from the plugin's
// frames model, play while it plays; every press a command (`trajectory.play`, `stop`, `set-frame`: one request in
// flight, the latest wins, EC-111). What the frame row in Scene, the chip and the canvas bar share.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { TxSpec } from '@molstar/ui/commands/transactions';
import type { TimelineModel } from '@molstar/ui/components/playback/timeline-model';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { EditRunOptions } from '../run-options.js';
import type {
  Periodic,
  PlaybackDirection,
  PlaybackMode,
  PlaybackOptions,
  PlaybackTiming,
  TrajectoryFrame,
  TrajectoryFrames,
  TrajectoryState,
} from '@molstar/struct-plugin/default';

interface TrajectoryModels {
  readonly trajectory?: ReadonlyState<TrajectoryState>;
  readonly frames?: TrajectoryFrames;
}

/** The trajectory feature's models, when it is composed. */
export function trajectoryOf(
  plugin: StructPlugin,
): { trajectory: ReadonlyState<TrajectoryState>; frames: TrajectoryFrames } | undefined {
  const m = plugin.models as TrajectoryModels;
  return m.trajectory && m.frames ? { trajectory: m.trajectory, frames: m.frames } : undefined;
}

/** v5's playback modes and periodic box choices, in their words. */
export const ModeOptions: [PlaybackMode, string][] = [
  ['loop', 'Loop'],
  ['palindrome', 'Palindrome'],
  ['once', 'Once'],
];
const DirectionOptions: [PlaybackDirection, string][] = [
  ['forward', 'Forward'],
  ['backward', 'Backward'],
];
const TimingOptions: [PlaybackTiming, string][] = [
  ['fixed', 'Fixed'],
  ['computed', 'Computed'],
  ['sequential', 'Sequential'],
];

/** The playback options' keys, in the form's order (`trajectory.set-options`). */
export const PlaybackKeys = ['mode', 'direction', 'timing', 'secondsPerPass', 'targetFps', 'maxFps'] as const;

/**
 * The playback's form (`trajectory.set-options`, v5's trajectory animation's params): the mode, its direction (not a
 * palindrome's), the timing and its own rate (a pass's seconds, a target or a most frames a second), as v5 shows them.
 */
export function playbackParams(t: PlaybackOptions, passLabel = 'Seconds per pass') {
  return {
    mode: PD.Select<PlaybackMode>(t.mode, ModeOptions, { label: 'Mode' }),
    direction: PD.Select<PlaybackDirection>(t.direction, DirectionOptions, {
      label: 'Direction',
      hideIf: (p: Partial<PlaybackOptions>) => p.mode === 'palindrome',
    }),
    timing: PD.Select<PlaybackTiming>(t.timing, TimingOptions, {
      label: 'Timing',
      description: 'A pass in fixed seconds, at a target frame rate, or every frame at most a frame rate',
    }),
    secondsPerPass: PD.Numeric(
      t.secondsPerPass,
      { min: 1, max: 120, step: 0.1 },
      { label: passLabel, hideIf: (p: Partial<PlaybackOptions>) => p.timing !== 'fixed' },
    ),
    targetFps: PD.Numeric(
      t.targetFps,
      { min: 5, max: 250, step: 1 },
      { label: 'Target FPS', hideIf: (p: Partial<PlaybackOptions>) => p.timing !== 'computed' },
    ),
    maxFps: PD.Numeric(
      t.maxFps,
      { min: 5, max: 60, step: 1 },
      { label: 'Max FPS', hideIf: (p: Partial<PlaybackOptions>) => p.timing !== 'sequential' },
    ),
  };
}

/** The playback's options of the trajectory's state (the form's values). */
export function playbackValues(t: PlaybackOptions): PlaybackOptions {
  return Object.fromEntries(PlaybackKeys.map((k) => [k, t[k]])) as unknown as PlaybackOptions;
}

export const PeriodicOptions: [Periodic, string][] = [
  ['whole', 'Molecules whole'],
  ['box', 'Into the box'],
  ['nojump', 'No jumps'],
  ['off', 'As in the file'],
];

/** Scene's rail tab: a frame row is on screen while it is the open panel. */
export const SceneTab = 'core.tab.scene';

/** What a frame is called in the rows' words ("Model 3 of 10"). */
export const FrameWord = 'Model';

/** "Model 3 of 10": the chip's words, as people count. */
export const frameText = (f: TrajectoryFrame) => `${FrameWord} ${f.frame + 1} of ${f.frames}`;

export type RunCommand = (id: string, args?: object, options?: EditRunOptions) => Promise<StructResult>;

/** A playback option as the key it edits (`trajectory.set-options`): the form's row and the chip's menu, one value. */
export function playbackSpec(plugin: StructPlugin, run: RunCommand, key: keyof PlaybackOptions): TxSpec<unknown> {
  return {
    key: `trajectory/${key}`,
    read: derive(trajectoryOf(plugin)!.trajectory, (t) => t[key]),
    label: 'Playback',
    send: (value, o) => run('trajectory.set-options', { [key]: value }, o),
  };
}

/** A structure's periodic box as the key it edits (`trajectory.set-periodic`). */
export function periodicSpec(plugin: StructPlugin, run: RunCommand, structure: Ref): TxSpec<Periodic> {
  return {
    key: `frames:${structure}/periodic`,
    read: derive(trajectoryOf(plugin)!.frames.of(structure), (f) => f.periodic ?? 'whole'),
    label: 'Periodic box',
    send: (periodic, o) => run('trajectory.set-periodic', { structure, on: periodic !== 'off', periodic }, o),
  };
}

/** A structure's frames as a counted timeline; none without the trajectory feature. */
export function framesTimeline(plugin: StructPlugin, structure: Ref, run: RunCommand): TimelineModel | undefined {
  const t = trajectoryOf(plugin);
  if (!t) return undefined;
  const frame = t.frames.of(structure);
  const playing = derive(t.trajectory, (s) => s.playing === structure);
  // the frame asked for shows at once, the latest while one is made
  const { transactions } = plugin.commands;
  const at: TxSpec<number> = {
    key: `frames:${structure}/frame`,
    read: derive(frame, (f) => f.frame),
    send: (n, o) => run('trajectory.set-frame', { structure, frame: n }, o),
  };
  return {
    playing,
    togglePlay: () => void (playing.value ? run('trajectory.stop') : run('trajectory.play', { structure })),
    count: derive(frame, (f) => f.frames),
    index: transactions.field(at).value,
    seek: (n: number) => void transactions.edit(at, Math.round(n)),
    periodic: true,
  };
}
