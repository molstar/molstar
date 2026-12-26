/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The story's bar where a viewer has it (viewer › Stage › Playback): the stage's corner and the Story card's step row.

import type { Child } from '@molstar/ui/dom';
import { framePiece } from './frame.js';
import { followReducedMotion, StoryPlaybackBar, storyPlayback } from './playback.js';
import type { StructViewer } from './viewer.js';

/** The story's bar of a viewer: its own, or a host's in its place (`core.frame.playback`). */
export function StoryBar(props: { viewer: StructViewer; variant: 'floating' | 'inline' }): Child {
  const { viewer, variant } = props;
  const { plugin, spec } = viewer;
  const id = 'core.frame.playback';
  if (viewer.places.pieces.of(id)?.view) {
    followReducedMotion(plugin, spec.playback?.autoplayReducedMotion);
    return framePiece(viewer, id, { ...storyPlayback(plugin, spec.playback), variant }, () => null);
  }
  if (viewer.places.pieces.out(id)) return null;
  return <StoryPlaybackBar plugin={plugin} options={spec.playback} variant={variant} />;
}
