/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The story's playback bar on the real plugin: `@molstar/ui`'s `PlaybackBar` over `plugin.models.snapshots`, every
// press a command (`snapshot.previous`, `.next`, `.play`, `.stop`, `.seek`, `.play-transition`). The step's
// transition is the bar's clip (its time and length in seconds); its loop is the story's, a mark.

import { derive } from '@molstar/core/reactive';
import type { ClipModel, PlaybackSequenceModel } from '@molstar/ui/components/playback/bar-model';
import { PlaybackBar } from '@molstar/ui/components/playback/playback';
import { onCleanup } from '@molstar/ui/dom';
import type { RealPlugin } from './real-plugin.js';

/** The bar's models over the real plugin's story: reads from `plugin.models.snapshots`, runs commands. */
export function storyPlayback(real: RealPlugin): { sequence: PlaybackSequenceModel; clip: ClipModel } {
  const { plugin, surface } = real;
  const snaps = plugin.models.snapshots;
  const run = (id: string, args: object = {}) => void surface.commands.run(id, args);
  const index = derive([snaps.steps, snaps.current], (steps, key) => steps.findIndex((s) => s.key === key));
  const sequence: PlaybackSequenceModel = {
    count: derive(snaps.steps, (s) => s.length),
    index,
    playing: snaps.playing,
    title: derive([snaps.steps, index], (steps, i) => steps[i]?.title || undefined),
    previous: () => run('snapshot.previous'),
    next: () => run('snapshot.next'),
    goTo: (i) => {
      const key = snaps.steps.value[i]?.key;
      if (key) run('snapshot.apply', { key });
    },
    togglePlay: () => run(snaps.playing.value ? 'snapshot.stop' : 'snapshot.play'),
  };
  const clip: ClipModel = {
    duration: derive(snaps.transitionDuration, (ms) => ms / 1000),
    time: derive(snaps.transitionTime, (ms) => ms / 1000),
    playing: snaps.transitionPlaying,
    loop: snaps.transitionLoop,
    reserve: derive(snaps.steps, (steps) => steps.some((s) => s.transition)),
    // ← → one frame of the transition
    step: derive(snaps.transitionFrameMs, (ms) => ms / 1000),
    seek: (t) => run('snapshot.seek', { time: Math.round(t * 1000) }),
    play: () => run('snapshot.play-transition', { from: snaps.transitionTime.value }),
    pause: () => run('snapshot.stop'),
  };
  return { sequence, clip };
}

/** The story's bar, for the stage's bottom row. Under reduced motion a step's transition waits for its play. */
export function StoryPlaybackBar(props: { real: RealPlugin }) {
  const reduce = typeof matchMedia === 'function' ? matchMedia('(prefers-reduced-motion: reduce)') : undefined;
  const follow = () => props.real.plugin.models.snapshots.setAutoplay(!reduce?.matches);
  follow();
  reduce?.addEventListener('change', follow);
  onCleanup(() => reduce?.removeEventListener('change', follow));
  const { sequence, clip } = storyPlayback(props.real);
  return <PlaybackBar sequence={sequence} clip={clip} label="Story" />;
}
