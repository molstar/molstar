/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A particle list's frames as `@molstar/ui`'s counted timeline (viewer › Particles › Frames): its frame and count from
// `plugin.models.particles`, play while it plays; every press a command (`particles.play`, `stop`, `set-frame`: one
// request in flight, the latest wins, EC-111). What the list's frame row, its inspector, the chip and the canvas bar
// share, as a structure's frames are (viewer › Trajectory).

import type { TxSpec } from '@molstar/ui/commands/transactions';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { TimelineModel } from '@molstar/ui/components/playback/timeline-model';
import type { Child } from '@molstar/ui/dom';
import type { Ref, StructPlugin } from '@molstar/struct-plugin';
import type { ParticleListInfo } from '@molstar/struct-plugin/default';
import type { RunCommand } from '../trajectory/frames.js';
import { FramesPart } from '../trajectory/frames-bar.js';
import { particlesOf } from './scene-particles.js';

/** What a list's frame is called ("Frame 3 of 40"). */
export const ParticleFrameWord = 'Frame';

type Frames = NonNullable<ParticleListInfo['frames']>;
const NoFrames: Frames = { index: 0, count: 1, playing: false };

/** A list's frames (none: one frame, not playing). */
export function particleFrames(plugin: StructPlugin, list: Ref): ReadonlyState<Frames> {
  const lists = particlesOf(plugin) ?? new State<readonly ParticleListInfo[]>([]);
  return derive(lists, (ls) => ls.find((l) => l.ref === list)?.frames ?? NoFrames);
}

/** "Frame 3 of 40": the chip's words, as people count. */
export const particleFrameText = (f: Frames) => `${ParticleFrameWord} ${f.index + 1} of ${f.count}`;

/** A list's frames as a counted timeline; none without the particles feature. */
export function particleTimeline(plugin: StructPlugin, list: Ref, run: RunCommand): TimelineModel | undefined {
  if (!particlesOf(plugin)) return undefined;
  const frames = particleFrames(plugin, list);
  const playing = derive(frames, (f) => f.playing);
  // the frame asked for shows at once, the latest while one is made
  const { transactions } = plugin.commands;
  const at: TxSpec<number> = {
    key: `particles:${list}/frame`,
    read: derive(frames, (f) => f.index),
    send: (n, o) => run('particles.set-frame', { ref: list, frame: n }, o),
  };
  return {
    playing,
    togglePlay: () => void run(playing.value ? 'particles.stop' : 'particles.play', { ref: list }),
    count: derive(frames, (f) => f.count),
    index: transactions.field(at).value,
    seek: (n: number) => void transactions.edit(at, Math.round(n)),
    periodic: true,
  };
}

/** The list's frame row's content in Scene: the frames' row from the frames' views chunk. */
export function particleFrameRowContent(plugin: StructPlugin, list: Ref, run: RunCommand): Child | undefined {
  const timeline = particleTimeline(plugin, list, run);
  if (!timeline) return undefined;
  return <FramesPart>{(m) => <m.FrameRowContent timeline={timeline} word={ParticleFrameWord} />}</FramesPart>;
}
