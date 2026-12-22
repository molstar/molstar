/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The frames' views (viewer › Trajectory): the frame row's content in Scene, the chip and the canvas bar, a
// structure's frames' or a particle list's (viewer › Particles › Frames); their chunk, loaded when a frame row first
// shows or frames first play (`frames-bar.tsx` decides where the chip and bar show).

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openMenuBeside } from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { PlaybackDeck } from '@molstar/ui/components/playback/playback-parts';
import { TimelineRow } from '@molstar/ui/components/playback/timeline-row';
import { Toolbar, type ToolbarGroup } from '@molstar/ui/components/toolbar/toolbar';
import type { TimelineModel } from '@molstar/ui/components/playback/timeline-model';
import type { Ref } from '@molstar/struct-plugin';
import type { StructViewer } from '../../viewer.js';
import {
  ParticleFrameWord,
  particleFrames,
  particleFrameText,
  particleTimeline,
} from '../particles/particle-frames.js';
import type { FramesPlayer } from './frames-bar.js';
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

/** A list's playback mode menu (the row's actions): its mode (`particles.set-options`), as a structure's. */
async function particleMenu(viewer: StructViewer, list: Ref): Promise<ContextMenuItem[]> {
  const r = await viewer.run('particles.read-list', { ref: list });
  const mode = r.ok ? (r.value as { playback?: { mode?: string } } | undefined)?.playback?.mode : undefined;
  return ModeOptions.map(([value, label]) => ({
    id: `mode:${value}`,
    label,
    checked: mode === value,
    run: () => void viewer.run('particles.set-options', { ref: list, mode: value }),
  }));
}

/** What the chip and the bar show of a player: its frames' words, its timeline, its stop, its name, its menu. */
function playerViews(viewer: StructViewer, player: FramesPlayer) {
  const run = (id: string, args?: object) => viewer.run(id, args);
  const label = viewer.plugin.models.scene.get(player.ref)?.label ?? player.ref;
  if (player.kind === 'particles') {
    return {
      text: derive(particleFrames(viewer.plugin, player.ref), particleFrameText),
      timeline: particleTimeline(viewer.plugin, player.ref, run)!,
      stop: () => void viewer.run('particles.stop', { ref: player.ref }),
      word: ParticleFrameWord,
      icon: 'grip-vertical' as const,
      label,
      menu: () => particleMenu(viewer, player.ref),
    };
  }
  const t = trajectoryOf(viewer.plugin)!;
  return {
    text: derive(t.frames.of(player.ref), frameText),
    timeline: framesTimeline(viewer.plugin, player.ref, run)!,
    stop: () => void viewer.run('trajectory.stop'),
    word: FrameWord,
    icon: 'trajectory' as const,
    label,
    menu: (): ContextMenuItem[] | Promise<ContextMenuItem[]> => optionsMenu(viewer, player.ref),
  };
}

export function FramesChip(props: { viewer: StructViewer; player: FramesPlayer }) {
  const views = playerViews(props.viewer, props.player);
  const text = views.text;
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
        { id: 'stop', icon: 'pause', title: 'Pause', run: views.stop },
      ],
    },
  ];
  return (
    <div data-frames-chip="">
      <Toolbar groups={groups} elevated grouping="separators" menuSide="above" aria-label="Frames" />
    </div>
  );
}

export function FramesBar(props: { viewer: StructViewer; player: FramesPlayer }) {
  const { viewer } = props;
  const views = playerViews(viewer, props.player);
  return (
    <PlaybackDeck>
      <TimelineRow
        model={views.timeline}
        label={views.label}
        icon={views.icon}
        labels={{ frames: views.word }}
        actions={() => (
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name="repeat" />}
            title="Playback options"
            aria-haspopup="menu"
            onClick={(e: MouseEvent) => {
              const el = e.currentTarget as HTMLElement;
              const open = (items: ContextMenuItem[]) =>
                openMenuBeside(el.closest<HTMLElement>('.msui-root') ?? document.body, el, items);
              const items = views.menu();
              if (Array.isArray(items)) open(items);
              else void items.then(open);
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
