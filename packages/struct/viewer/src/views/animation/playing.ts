/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a plugin plays now (viewer › Animation): the camera's spin and rock, the frames, the snapshots, the state
// animations, a wiggle. Apart from the panel's chunk: Scene's button says it before the panel is ever opened.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { shallowEqualArrays } from '@molstar/core/util/object';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { StructPartId } from '../../spec.js';
import type { TrajectoryState } from '@molstar/struct-plugin/default';
import { asPerson } from '../run-options.js';

/** The ids `animation.play` plays (the plugin's state animations, v5's). */
export const StateAnimations = ['unwind', 'structure-spin', 'explode', 'interpolate'] as const;
export type StateAnimationId = (typeof StateAnimations)[number];

/** What Play plays: the camera's spin and rock, a structure's frames, the snapshots, the state animations. */
export type AnimationId = 'spin' | 'rock' | 'frames' | 'snapshots' | 'wiggle' | StateAnimationId;

export const AnimationTitles: Readonly<Record<AnimationId, string>> = {
  spin: 'Camera spin',
  rock: 'Camera rock',
  frames: 'Model frames',
  snapshots: 'Snapshots',
  wiggle: 'Wiggle',
  unwind: 'Unwind assembly',
  'structure-spin': 'Spin structure',
  explode: 'Explode units',
  interpolate: 'Interpolate snapshots',
};

/** Stops one that plays, as the person. */
export function stopPlaying(plugin: StructPlugin, id: AnimationId): Promise<StructResult> {
  const run = asPerson(plugin);
  if (id === 'spin' || id === 'rock')
    return run('settings.set', { area: 'device', values: { animate: { name: 'off', params: {} } } });
  if (id === 'frames') return run('trajectory.stop');
  if (id === 'wiggle') return run('representation.wiggle', { mode: 'clear' });
  return run(id === 'snapshots' ? 'snapshot.stop' : 'animation.stop');
}

export const titlesOf = (all: readonly AnimationId[]) => all.map((id) => AnimationTitles[id]).join(', ');

/** The canvas toolbar's Stop: the part a host changes or leaves out. */
export const StopButton = 'core.toolbar.stop' satisfies StructPartId;

/**
 * What the canvas's Stop stops: what plays, but frames and snapshots, whose own bar over the canvas has their Pause
 * (viewer › Trajectory, Story).
 */
export const stoppable = (plugin: StructPlugin): ReadonlyState<readonly AnimationId[]> =>
  derive(playingNow(plugin), (all) => all.filter((id) => id !== 'frames' && id !== 'snapshots'), shallowEqualArrays);

/** The plugin's name of a state animation as the panel's id. */
function toId(name: string | undefined): AnimationId | undefined {
  return name === 'spin' ? 'structure-spin' : (name as StateAnimationId | undefined);
}

/** Everything that plays now: the camera's and the frames may play together (one started elsewhere). */
export function playingNow(plugin: StructPlugin): ReadonlyState<readonly AnimationId[]> {
  const models = plugin.models as {
    trajectory?: ReadonlyState<TrajectoryState>;
    animation?: { playing: ReadonlyState<string | undefined> };
    looks?: { wiggles: ReadonlyState<boolean> };
  };
  const animate = derive(plugin.models.settings.device, (d) => (d.animate as { name?: string } | undefined)?.name);
  const frames = models.trajectory ? derive(models.trajectory, (t) => t.playing !== undefined) : new State(false);
  const snapshots = 'snapshots' in plugin.models ? plugin.models.snapshots.playing : new State(false);
  const state = models.animation
    ? derive(models.animation.playing, toId)
    : new State<AnimationId | undefined>(undefined);
  const wiggles = models.looks?.wiggles ?? new State(false);
  return derive([animate, frames, snapshots, state, wiggles], (a, f, s, st, w) => {
    const all: AnimationId[] = [];
    if (a === 'spin' || a === 'rock') all.push(a);
    if (f) all.push('frames');
    if (s) all.push('snapshots');
    if (st) all.push(st);
    if (w) all.push('wiggle');
    return all as readonly AnimationId[];
  });
}
