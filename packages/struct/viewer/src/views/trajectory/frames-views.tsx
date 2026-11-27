/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The frames' views (viewer › Trajectory): the frame row's content in Scene, the chip and the canvas bar; their chunk,
// loaded when a frame row first shows or frames first play (`frames-bar.tsx` decides where the chip and bar show).

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openMenuBeside } from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { PlaybackDeck } from '@molstar/ui/components/playback/playback';
import { TimelineRow } from '@molstar/ui/components/playback/timeline-row';
import { Toolbar, type ToolbarGroup } from '@molstar/ui/components/toolbar/toolbar';
import type { TimelineModel } from '@molstar/ui/components/playback/timeline-model';
import type { Ref } from '@molstar/struct-plugin';
import type { StructViewer } from '../../viewer.js';
import {
  FrameWord,
  frameText,
  framesTimeline,
  ModeOptions,
  PeriodicOptions,
  SceneTab,
  trajectoryOf,
} from './frames.js';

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

export function FramesChip(props: { viewer: StructViewer; structure: Ref }) {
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

export function FramesBar(props: { viewer: StructViewer; structure: Ref }) {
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

/** The frame row's content in Scene: the frames' row, its name the tree row's; a list's frames called `word`. */
export function FrameRowContent(props: { timeline: TimelineModel; word?: string }) {
  return <TimelineRow model={props.timeline} lead={false} labels={{ frames: props.word ?? FrameWord }} />;
}
