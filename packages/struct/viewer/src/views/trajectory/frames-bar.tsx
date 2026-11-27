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

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openMenuBeside } from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { PlaybackDeck, TimelineRow } from '@molstar/ui/components/playback/playback';
import type { ToolbarGroup } from '@molstar/ui/components/toolbar/toolbar';
import { Toolbar } from '@molstar/ui/components/toolbar/toolbar';
import { type Child, For } from '@molstar/ui/dom';
import { findView } from '@molstar/ui/shell/layout';
import type { Ref } from '@molstar/struct-plugin';
import type { StructViewer } from '../../viewer.js';
import { FrameWord, frameText, framesTimeline, ModeOptions, PeriodicOptions, trajectoryOf } from './frames.js';

/** Scene's rail tab: the frame row is on screen while it is the open panel. */
const SceneTab = 'core.tab.scene';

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

/** The mode and periodic box menu (the row's actions): each item its command. */
function optionsMenu(viewer: StructViewer, structure: Ref): ContextMenuItem[] {
  const t = trajectoryOf(viewer.plugin)!;
  const mode = t.trajectory.value.mode;
  const periodic = t.frames.of(structure).value.periodic;
  return [
    ...ModeOptions.map(([value, label]) => ({
      id: `mode:${value}`,
      label,
      checked: mode === value,
      run: () => void viewer.run('trajectory.set-options', { mode: value }),
    })),
    ...(periodic === undefined
      ? []
      : [
          {
            id: 'periodic',
            label: 'Periodic box',
            icon: 'box' as const,
            separated: true,
            run: () => {},
            items: PeriodicOptions.map(([value, label]) => ({
              id: `periodic:${value}`,
              label,
              checked: periodic === value,
              run: () =>
                void viewer.run('trajectory.set-periodic', { structure, on: value !== 'off', periodic: value }),
            })),
          },
        ]),
  ];
}

function FramesChip(props: { viewer: StructViewer; structure: Ref }) {
  const t = trajectoryOf(props.viewer.plugin)!;
  const text = derive(t.frames.of(props.structure), frameText);
  const groups: ToolbarGroup[] = [
    {
      id: 'frames',
      label: 'Frames',
      items: [
        {
          id: 'frames',
          icon: 'trajectory',
          title: 'Frames',
          caption: text,
          face: derive(text, (c) => ({ icon: 'trajectory' as const, title: c })),
          run: () => void props.viewer.run('view.open', { view: SceneTab }),
        },
        { id: 'stop', icon: 'pause', title: 'Pause', run: () => void props.viewer.run('trajectory.stop') },
      ],
    },
  ];
  return (
    <div data-frames-chip="">
      <Toolbar groups={groups} elevated grouping="separators" menuSide="above" aria-label="Frames" />
    </div>
  );
}

function FramesBar(props: { viewer: StructViewer; structure: Ref }) {
  const { viewer, structure } = props;
  const timeline = framesTimeline(viewer.plugin, structure, (id, args) => viewer.run(id, args))!;
  const label = viewer.plugin.models.scene.get(structure)?.label ?? structure;
  return (
    <PlaybackDeck>
      <TimelineRow
        model={timeline}
        label={label}
        icon="trajectory"
        labels={{ frames: FrameWord }}
        actions={() => (
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name="repeat" />}
            title="Playback options"
            aria-haspopup="menu"
            onClick={(e: MouseEvent) => {
              const el = e.currentTarget as HTMLElement;
              openMenuBeside(
                el.closest<HTMLElement>('.msui-root') ?? document.body,
                el,
                optionsMenu(viewer, structure),
              );
            }}
          />
        )}
      />
    </PlaybackDeck>
  );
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
  return {
    row: {
      trajectory: () => (
        <For each={derive(playing, (p) => (p ? [p] : []))} by={(p) => p}>
          {(p) => <FramesChip viewer={viewer} structure={p} />}
        </For>
      ),
    },
    lead: () => (
      <For each={bar} by={(p) => p}>
        {(p) => <FramesBar viewer={viewer} structure={p} />}
      </For>
    ),
    dispose() {
      sub.unsubscribe();
      viewer.stage.showInRow('trajectory', false);
    },
  };
}
