/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's frames as `@molstar/ui`'s counted timeline (viewer › Trajectory): its frame and count from the plugin's
// frames model, play while it plays; every press a command (`trajectory.play`, `stop`, `set-frame`: one request in
// flight, the latest wins, EC-111). What the frame row in Scene, the chip and the canvas bar share.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { TimelineModel } from '@molstar/ui/components/playback/timeline-model';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type {
  Periodic,
  PlaybackMode,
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

export type RunCommand = (id: string, args?: object) => Promise<StructResult>;

/** A structure's frames as a counted timeline; none without the trajectory feature. */
export function framesTimeline(plugin: StructPlugin, structure: Ref, run: RunCommand): TimelineModel | undefined {
  const t = trajectoryOf(plugin);
  if (!t) return undefined;
  const frame = t.frames.of(structure);
  const playing = derive(t.trajectory, (s) => s.playing === structure);
  return {
    playing,
    togglePlay: () => void (playing.value ? run('trajectory.stop') : run('trajectory.play', { structure })),
    count: derive(frame, (f) => f.frames),
    index: derive(frame, (f) => f.frame),
    seek: (at: number) => void run('trajectory.set-frame', { structure, frame: Math.round(at) }),
    periodic: true,
  };
}
