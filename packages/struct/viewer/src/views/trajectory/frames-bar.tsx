/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The playing frames over the canvas (viewer › Trajectory, Stage › Trajectory bar; F-TRAJ-3), a structure's or a
// particle list's (viewer › Particles › Frames): while its frame row is on screen (Scene open in the panel), a chip in
// the stage's bottom row ("Model 3 of 10", "Frame 3 of 40" and Pause); otherwise the full bar in the top-left corner,
// the frames' row with its options menu in the row's actions. A story's bar takes the corner first: the frames keep
// their chip then.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { LazyPart } from '@molstar/ui/components/content/lazy-part';
import { type Child, For } from '@molstar/ui/dom';
import { LoadOnce } from '@molstar/ui/load-once';
import { findView } from '@molstar/ui/shell/layout';
import type { Ref } from '@molstar/struct-plugin';
import type { StructViewer } from '../../viewer.js';
import { playingList } from '../particles/scene-particles.js';
import { SceneTab, trajectoryOf } from './frames.js';

/** What plays: a structure's frames or a particle list's (one player at a time). */
export interface FramesPlayer {
  readonly kind: 'structure' | 'particles';
  readonly ref: Ref;
}

/** Loads the chip's and the bar's chunk (once; at the first play). */
export const loadFramesViews = () => import('./frames-views.js');
/** The chunk, one for every viewer: the chip, the bar, the frame row's content (`LazyPart`). */
export const FramesCode = new LoadOnce(loadFramesViews);

/** The views' chunk asked for (a test or a host may wait for it). */
export const needFramesViews = (): Promise<unknown> => FramesCode.load();

/** A part of the frames' views, nothing in its place until their code is in. */
export const FramesPart = (props: { children: (views: Awaited<ReturnType<typeof loadFramesViews>>) => Child }) => (
  <LazyPart code={FramesCode} what="The frames’ controls" placeholder={() => null}>
    {(m) => props.children(m)}
  </LazyPart>
);

export interface FramesChrome {
  /** The stage's bottom-row slot `trajectory` (the chip). */
  readonly row: Readonly<Record<string, () => Child>>;
  /** The top-left corner's bar, unless the story's shows there. */
  lead(): Child;
  dispose(): void;
}

const None: FramesChrome = { row: {}, lead: () => null, dispose() {} };

/**
 * Whether Scene's rows are on screen, its frame rows among them; another tab, a folded panel or the state tree in their
 * place: not (EC-112).
 */
export function sceneOnScreen(viewer: StructViewer): ReadonlyState<boolean> {
  return derive([viewer.shell.layout, viewer.shell.card, viewer.stateTree.on], (layout, card, stateTree) => {
    if (card || stateTree) return false;
    const place = findView(layout, SceneTab);
    return !!place && place.group.active === SceneTab && !place.group.fold;
  });
}

/** What plays now, a structure's frames first; none without the trajectory and particles features. */
export function framesPlayer(viewer: StructViewer): ReadonlyState<FramesPlayer | undefined> | undefined {
  const t = trajectoryOf(viewer.plugin);
  const lists = playingList(viewer.plugin);
  if (!t && !lists) return undefined;
  const structure = t ? derive(t.trajectory, (s) => s.playing) : new State<Ref | undefined>(undefined);
  const list = lists ?? new State<Ref | undefined>(undefined);
  return derive(
    [structure, list],
    (s, l): FramesPlayer | undefined =>
      s ? { kind: 'structure', ref: s } : l ? { kind: 'particles', ref: l } : undefined,
    (a, b) => a?.kind === b?.kind && a?.ref === b?.ref,
  );
}

/**
 * The frames' chrome on a viewer's stage; none without the trajectory and particles features. `storyShows`: the
 * story's bar holds the corner (its frames keep their chip then).
 */
export function framesChrome(viewer: StructViewer, storyShows: ReadonlyState<boolean>): FramesChrome {
  const playing = framesPlayer(viewer);
  if (!playing) return None;
  const onScreen = sceneOnScreen(viewer);
  const sub = derive([playing, onScreen, storyShows], (p, on, story) => !!p && (on || story)).subscribe((shown) =>
    viewer.stage.showInRow('trajectory', shown),
  );
  const bar = derive([playing, onScreen, storyShows], (p, on, story) => (p && !on && !story ? [p] : []));
  return {
    row: {
      trajectory: () => (
        <For each={derive(playing, (p) => (p ? [p] : []))} by={(p) => `${p.kind}:${p.ref}`}>
          {(p) => <FramesPart>{(m) => <m.FramesChip viewer={viewer} player={p} />}</FramesPart>}
        </For>
      ),
    },
    lead: () => (
      <For each={bar} by={(p) => `${p.kind}:${p.ref}`}>
        {(p) => <FramesPart>{(m) => <m.FramesBar viewer={viewer} player={p} />}</FramesPart>}
      </For>
    ),
    dispose() {
      sub.unsubscribe();
      viewer.stage.showInRow('trajectory', false);
    },
  };
}
