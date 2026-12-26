/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The playback bar's host pieces (viewer › Stage › Playback): `@molstar/ui`'s `PlaybackBar`
// over `plugin.models.snapshots`, every press a command (`snapshot.previous`, `.next`, `.play`, `.stop`, `.seek`,
// `.play-transition`). Where it goes (`viewerSpec.playback.place`), the fold kept per viewer in the `layout` store
// (`settings.set`, never in a session), and reduced motion (a step's animation waits for its play). No part of the viewer:
// a page's own story has the same bar (`@molstar/struct-viewer/story`).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { ClipModel, PlaybackSequenceModel } from '@molstar/ui/components/playback/bar-model';
import { PlaybackBar } from '@molstar/ui/components/playback/playback-bar';
import { onCleanup } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { asPerson } from './views/run-options.js';

/** `viewerSpec.playback`. */
export interface PlaybackOptions {
  /** `auto` (default): the Story card's step row while the card is open, else the stage's top-left corner. */
  readonly place?: 'auto' | 'card' | 'stage' | 'off';
  /** Default off: a step without an animation shows nothing of one. */
  readonly keepClip?: boolean;
  /** Default off: the scrubber folded until the person unfolds it (then kept in `layout`). */
  readonly expanded?: boolean;
  /** Default off: under reduced motion a step's animation does not start on its own. */
  readonly autoplayReducedMotion?: boolean;
  /** Default on: Next at the last step goes to the first, Previous at the first to the last. Off: they end there. */
  readonly wrap?: boolean;
  /** The buttons' size: `sm` (default), a row's; `lg`, a finger's. */
  readonly size?: 'sm' | 'lg';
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

const run = (plugin: StructPlugin, id: string, args?: object) => void asPerson(plugin)(id, args);

/** The fold, kept per viewer in the plugin's `layout` store (`playback.expanded`), the default `fallback`. */
export function playbackFold(
  plugin: StructPlugin,
  fallback = false,
): { expanded: ReadonlyState<boolean>; onExpand(open: boolean): void } {
  const layout = plugin.models.settings.group('layout');
  const kept = (v: Readonly<Record<string, unknown>>) => v.playback as { expanded?: boolean } | undefined;
  return {
    expanded: derive(layout, (v) => kept(v)?.expanded ?? fallback),
    onExpand: (open) =>
      run(plugin, 'settings.set', { area: 'layout', values: { playback: { ...kept(layout.value), expanded: open } } }),
  };
}

/** The place of the step to tell: the one asked for at once (its scene comes after), else the one that shows; -1: none. */
export function toldIndex(plugin: StructPlugin): ReadonlyState<number> {
  const { steps, asked, current } = plugin.models.snapshots;
  return derive([steps, asked, current], (all, a, c) => all.findIndex((s) => s.key === (a ?? c)));
}

/** The bar's models over the plugin's story: reads from `plugin.models.snapshots`, runs commands. */
export function storyPlayback(
  plugin: StructPlugin,
  options: PlaybackOptions = {},
): { sequence: PlaybackSequenceModel; clip: ClipModel } {
  const snaps = plugin.models.snapshots;
  const index = toldIndex(plugin);
  const sequence: PlaybackSequenceModel = {
    count: derive(snaps.steps, (s) => s.length),
    index,
    playing: snaps.playing,
    title: derive([snaps.steps, index], (steps, i) => steps[i]?.title || undefined),
    // the position ("3 / 48") opens the steps' list, to go straight to one
    titles: derive(snaps.steps, (steps) => steps.map((s) => s.title || s.key)),
    previous: () => run(plugin, 'snapshot.previous'),
    next: () => run(plugin, 'snapshot.next'),
    goTo: (i) => {
      const key = snaps.steps.value[i]?.key;
      if (key) run(plugin, 'snapshot.apply', { key });
    },
    togglePlay: () => run(plugin, snaps.playing.value ? 'snapshot.stop' : 'snapshot.play'),
  };
  const clip: ClipModel = {
    duration: derive(snaps.transitionDuration, (ms) => ms / 1000),
    time: derive(snaps.transitionTime, (ms) => ms / 1000),
    playing: snaps.transitionPlaying,
    loop: snaps.transitionLoop,
    ...(options.keepClip ? { reserve: derive(snaps.steps, (steps) => steps.some((s) => s.transition)) } : {}),
    // ← → one frame of the transition
    step: derive(snaps.transitionFrameMs, (ms) => ms / 1000),
    seek: (t) => run(plugin, 'snapshot.seek', { time: Math.round(t * 1000) }),
    play: () => run(plugin, 'snapshot.play-transition', { from: snaps.transitionTime.value }),
    pause: () => run(plugin, 'snapshot.stop'),
  };
  return { sequence, clip };
}

/**
 * Reduced motion followed (viewer › Stage › Playback): under it a step's animation waits for its play, unless
 * `autoplayReducedMotion`. Follows the media query while the caller's scope lives.
 */
export function followReducedMotion(plugin: StructPlugin, autoplayReducedMotion = false): void {
  const reduce = typeof matchMedia === 'function' ? matchMedia('(prefers-reduced-motion: reduce)') : undefined;
  const follow = () => plugin.models.snapshots.setAutoplay(autoplayReducedMotion || !reduce?.matches);
  follow();
  reduce?.addEventListener('change', follow);
  onCleanup(() => reduce?.removeEventListener('change', follow));
}

/** The story's bar, folded, for the stage's corner (`floating`) or the Story card's step row (`inline`). */
export function StoryPlaybackBar(props: {
  plugin: StructPlugin;
  options?: PlaybackOptions;
  variant?: 'floating' | 'inline';
}) {
  followReducedMotion(props.plugin, props.options?.autoplayReducedMotion);
  const { sequence, clip } = storyPlayback(props.plugin, props.options);
  const fold = playbackFold(props.plugin, props.options?.expanded);
  return (
    <PlaybackBar
      sequence={sequence}
      clip={clip}
      label="Story"
      foldable
      expanded={fold.expanded}
      onExpand={fold.onExpand}
      variant={props.variant ?? 'floating'}
      size={props.options?.size}
      wrap={props.options?.wrap}
    />
  );
}
