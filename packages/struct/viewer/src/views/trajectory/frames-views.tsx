/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The frames' views (viewer › Trajectory): the frame row's content in Scene, the chip and the canvas bar, a
// structure's frames' or a particle list's (viewer › Particles › Frames); their chunk, loaded when a frame row first
// shows or frames first play (`frames-bar.tsx` decides where the chip and bar show).

import { leadsTo } from '../leads.js';
import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { type MenuItem, openMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { PlaybackDeck } from '@molstar/ui/components/playback/playback-deck';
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
  periodicSpec,
  playbackSpec,
  type RunCommand,
  SceneTab,
  trajectoryOf,
} from './frames.js';

/** The mode and periodic box menu (the row's actions): each item an edit of the inspector's own key. */
function optionsMenu(viewer: StructViewer, structure: Ref): MenuItem[] {
  const t = trajectoryOf(viewer.plugin)!;
  const { transactions } = viewer.plugin.commands;
  const run: RunCommand = (id, args, options) => viewer.run(id, args, options);
  const mode = t.trajectory.value.mode;
  const periodic = t.frames.of(structure).value.periodic;
  return [
    ...ModeOptions.map(([value, label]) => ({
      id: `mode:${value}`,
      label,
      choice: true,
      on: mode === value,
      run: () => void transactions.edit(playbackSpec(viewer.plugin, run, 'mode'), value),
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
              choice: true,
              on: periodic === value,
              run: () => void transactions.edit(periodicSpec(viewer.plugin, run, structure), value),
            })),
          },
        ]),
  ];
}

/** A list's playback mode menu (the row's actions): its mode (`particles.set-options`), as a structure's. */
async function particleMenu(viewer: StructViewer, list: Ref): Promise<MenuItem[]> {
  const r = await viewer.run('particles.read-list', { ref: list });
  const mode = r.ok ? (r.value as { playback?: { mode?: string } } | undefined)?.playback?.mode : undefined;
  return ModeOptions.map(([value, label]) => ({
    id: `mode:${value}`,
    label,
    choice: true,
    on: mode === value,
    run: () =>
      // the inspector's playback row's key
      void viewer.plugin.commands.transactions.edit<string | undefined>(
        {
          key: `particles:${list}/playback/mode`,
          read: new State(mode),
          send: (v, o) => viewer.run('particles.set-options', { ref: list, mode: v }, o),
        },
        value,
      ),
  }));
}

/** What the chip and the bar show of a player: its frames' words, its timeline, its stop, its name, its menu. */
function playerViews(viewer: StructViewer, player: FramesPlayer) {
  const run: RunCommand = (id, args, options) => viewer.run(id, args, options);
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
    menu: (): MenuItem[] | Promise<MenuItem[]> => optionsMenu(viewer, player.ref),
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
        // a press on the frame leads to its row in Scene; without Scene Pause says it
        ...(leadsTo(props.viewer.plugin, SceneTab)
          ? [
              {
                id: 'frames',
                icon: 'trajectory' as const,
                label: text,
                caption: text,
                run: () => void props.viewer.run('view.open', { view: SceneTab }),
              },
              { id: 'stop', icon: 'pause' as const, label: 'Pause', run: views.stop },
            ]
          : [{ id: 'stop', icon: 'pause' as const, label: 'Pause', caption: text, run: views.stop }]),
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
              const open = (items: MenuItem[]) => openMenu({ beside: el }, items);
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
