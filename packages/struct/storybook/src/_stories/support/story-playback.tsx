/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The story's playback bar on the real plugin: `@molstar/ui`'s `PlaybackBar` over `plugin.models.snapshots`, every
// press a command (`snapshot.previous`, `.next`, `.play`, `.stop`, `.seek`, `.play-transition`). The step's
// transition is the bar's clip (its time and length in seconds); its loop is the story's, a mark. Folded by default,
// the fold kept in the plugin's `layout` store (`settings.set`: per viewer, never in a session). Where it goes is the
// viewer's `viewerSpec.playback.place` (`playbackPlace`); until the viewer's spec (slice 2) a story passes it.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { ClipModel, PlaybackSequenceModel } from '@molstar/ui/components/playback/bar-model';
import { PlaybackBar } from '@molstar/ui/components/playback/playback';
import { onCleanup } from '@molstar/ui/dom';
import type { RealPlugin } from './real-plugin.js';

/** `viewerSpec.playback`'s items the stories use (the viewer's spec, slice 2, takes them). */
export interface PlaybackOptions {
  /** `auto` (default): the Story card's step row while the card is open, else the stage's top-left corner. */
  readonly place?: 'auto' | 'card' | 'stage' | 'off';
  /** Default off: a step without an animation shows nothing of one. */
  readonly keepClip?: boolean;
  /** Default off: the scrubber folded until the person unfolds it (then kept in `layout`). */
  readonly expanded?: boolean;
}

/** Where the bar is: the card's step row, the stage's corner, or nowhere (a closed card under `card`; `off`). */
export function playbackPlace(
  place: PlaybackOptions['place'] = 'auto',
  cardOpen: boolean,
): 'card' | 'stage' | undefined {
  if (place === 'off') return undefined;
  if (place === 'stage') return 'stage';
  if (place === 'card') return cardOpen ? 'card' : undefined;
  return cardOpen ? 'card' : 'stage';
}

/** The fold, kept per viewer in the plugin's `layout` store (`playback.expanded`), the default `expanded`. */
export function playbackFold(
  real: RealPlugin,
  fallback = false,
): { expanded: ReadonlyState<boolean>; onExpand(open: boolean): void } {
  const { plugin, surface } = real;
  const layout = plugin.models.settings.group('layout');
  const kept = (v: Readonly<Record<string, unknown>>) => v.playback as { expanded?: boolean } | undefined;
  return {
    expanded: derive(layout, (v) => kept(v)?.expanded ?? fallback),
    onExpand: (open) =>
      void surface.commands.run('settings.set', {
        area: 'layout',
        values: { playback: { ...kept(layout.value), expanded: open } },
      }),
  };
}

/** The bar's models over the real plugin's story: reads from `plugin.models.snapshots`, runs commands. */
export function storyPlayback(
  real: RealPlugin,
  options: PlaybackOptions = {},
): { sequence: PlaybackSequenceModel; clip: ClipModel } {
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
    ...(options.keepClip ? { reserve: derive(snaps.steps, (steps) => steps.some((s) => s.transition)) } : {}),
    // ← → one frame of the transition
    step: derive(snaps.transitionFrameMs, (ms) => ms / 1000),
    seek: (t) => run('snapshot.seek', { time: Math.round(t * 1000) }),
    play: () => run('snapshot.play-transition', { from: snaps.transitionTime.value }),
    pause: () => run('snapshot.stop'),
  };
  return { sequence, clip };
}

/**
 * The story's bar, folded, for the stage's corner (`floating`) or the Story card's step row (`inline`). Under reduced
 * motion a step's transition waits for its play.
 */
export function StoryPlaybackBar(props: {
  real: RealPlugin;
  options?: PlaybackOptions;
  variant?: 'floating' | 'inline';
}) {
  const reduce = typeof matchMedia === 'function' ? matchMedia('(prefers-reduced-motion: reduce)') : undefined;
  const follow = () => props.real.plugin.models.snapshots.setAutoplay(!reduce?.matches);
  follow();
  reduce?.addEventListener('change', follow);
  onCleanup(() => reduce?.removeEventListener('change', follow));
  const { sequence, clip } = storyPlayback(props.real, props.options);
  const fold = playbackFold(props.real, props.options?.expanded);
  return (
    <PlaybackBar
      sequence={sequence}
      clip={clip}
      label="Story"
      foldable
      expanded={fold.expanded}
      onExpand={fold.onExpand}
      variant={props.variant ?? 'floating'}
    />
  );
}
