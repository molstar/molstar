/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The frame row's content in Scene (viewer › Trajectory): the frames' row in the tree row's text column, from the
// frames' views chunk (loaded at the first frame row); none without the trajectory feature.

import { type Child, Show } from '@molstar/ui/dom';
import type { Ref, StructPlugin } from '@molstar/struct-plugin';
import { framesTimeline, type RunCommand } from './frames.js';
import { FramesViews, needFramesViews } from './frames-bar.js';

export function frameRowContent(plugin: StructPlugin, structure: Ref, run: RunCommand): Child | undefined {
  const timeline = framesTimeline(plugin, structure, run);
  if (!timeline) return undefined;
  void needFramesViews();
  return <Show when={FramesViews}>{(m) => <m.FrameRowContent timeline={timeline} />}</Show>;
}
