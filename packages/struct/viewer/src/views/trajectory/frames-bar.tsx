/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The playing structure's frames over the canvas (viewer › Trajectory, Stage › Trajectory bar; F-TRAJ-3): while its
// frame row is on screen (Scene open in the panel), a chip in the stage's bottom row ("Model 3 of 10" and Pause);
// otherwise the full bar in the top-left corner, the frames' row with its mode and periodic box menu in the row's
// actions. A story's bar takes the corner first: the frames keep their chip then.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type Child, For, Show } from '@molstar/ui/dom';
import { findView } from '@molstar/ui/shell/layout';
import type { StructViewer } from '../../viewer.js';
import { SceneTab, trajectoryOf } from './frames.js';

/** Loads the chip's and the bar's chunk (once; at the first play). */
export const loadFramesViews = () => import('./frames-views.js');
/** The chunk once loaded (shared by every viewer: the chip, the bar, the frame row's content). */
export const FramesViews = new State<Awaited<ReturnType<typeof loadFramesViews>> | undefined>(undefined);

/** Loads the views' chunk unless loaded or loading. */
let loading: Promise<unknown> | undefined;
export function needFramesViews() {
  loading ??= loadFramesViews().then((m) => FramesViews.set(m));
}

export interface FramesChrome {
  /** The stage's bottom-row slot `trajectory` (the chip). */
  readonly row: Readonly<Record<string, () => Child>>;
  /** The top-left corner's bar, unless the story's shows there. */
  lead(): Child;
  dispose(): void;
}

const None: FramesChrome = { row: {}, lead: () => null, dispose() {} };

/** Whether Scene is the open panel (its frame rows on screen; another tab or a folded panel: not, EC-112). */
export function sceneOnScreen(viewer: StructViewer): ReadonlyState<boolean> {
  return derive([viewer.shell.layout, viewer.shell.card], (layout, card) => {
    if (card) return false;
    const place = findView(layout, SceneTab);
    return !!place && place.group.active === SceneTab && place.group.collapsed !== true;
  });
}

/**
 * The frames' chrome on a viewer's stage; none without the trajectory feature. `storyShows`: the story's bar holds
 * the corner (its frames keep their chip then).
 */
export function framesChrome(viewer: StructViewer, storyShows: ReadonlyState<boolean>): FramesChrome {
  const t = trajectoryOf(viewer.plugin);
  if (!t) return None;
  const onScreen = sceneOnScreen(viewer);
  const playing = derive(t.trajectory, (s) => s.playing);
  const sub = derive([playing, onScreen, storyShows], (p, on, story) => !!p && (on || story)).subscribe((shown) =>
    viewer.stage.showInRow('trajectory', shown),
  );
  const bar = derive([playing, onScreen, storyShows], (p, on, story) => (p && !on && !story ? [p] : []));
  // the views' chunk at the first play
  const load = playing.subscribe((p) => {
    if (p) needFramesViews();
  });
  return {
    row: {
      trajectory: () => (
        <For each={derive(playing, (p) => (p ? [p] : []))} by={(p) => p}>
          {(p) => <Show when={FramesViews}>{(m) => <m.FramesChip viewer={viewer} structure={p} />}</Show>}
        </For>
      ),
    },
    lead: () => (
      <For each={bar} by={(p) => p}>
        {(p) => <Show when={FramesViews}>{(m) => <m.FramesBar viewer={viewer} structure={p} />}</Show>}
      </For>
    ),
    dispose() {
      sub.unsubscribe();
      load.unsubscribe();
      viewer.stage.showInRow('trajectory', false);
    },
  };
}
