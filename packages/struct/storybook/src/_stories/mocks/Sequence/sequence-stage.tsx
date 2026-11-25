/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Sequence mock's shell: the rail with Scene and a stand-in for another tab, the band over the canvas (the shell's
// `top` overlay in the stage's band slot, on the canvas's own color; views.md Shell), the stage with its toolbar item, its status line and the trajectory's chip
// or bar, and the command menu over the Sequence group. Every action runs a command through the fake plugin.

import { derive } from '@molstar/core/reactive';
import { CommandMenu } from '@molstar/ui/components/command-menu/command-menu';
import { Legend } from '@molstar/ui/components/legend/legend';
import { PlaybackDeck, TimelineRow } from '@molstar/ui/components/playback/playback';
import { Select } from '@molstar/ui/components/select/select';
import type { ToolbarGroup } from '@molstar/ui/components/toolbar/toolbar';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type Child, domView, effect, onCleanup, Show, watch } from '@molstar/ui/dom';
import { findView } from '@molstar/ui/shell/layout';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ShellView } from '@molstar/ui/shell/shell-view';
import { ViewEmpty, ViewStack } from '@molstar/ui/shell/view-frame';
import { Stage } from '@molstar/ui/stage/stage';
import { StageModel } from '@molstar/ui/stage/stage-model';
import { StageToolbar } from '@molstar/ui/stage/toolbar';
import { StatusChips, StatusLine } from '@molstar/ui/status/status-line';
import { SequenceBand } from './sequence-band.js';
import { FakeCanvas } from './sequence-canvas.js';
import { HELIX, STRAND } from './sequence-data.js';
import type { PlayMode, SequenceMock } from './sequence-model.js';
import { SceneBody, sequenceManager } from './sequence-panel.js';

export function SequenceStage(props: { mock: SequenceMock; controls?: () => Child }) {
  const { mock } = props;
  const shell = new ShellModel({ compactWidth: 480, top: 'overlay' });
  const stage = new StageModel({ empty: false });
  onCleanup(() => stage.dispose());
  const manager = sequenceManager(mock);
  const trajectory = [...mock.trajectories.values()][0];

  const views: ShellViewDef[] = [
    {
      id: 'scene',
      title: 'Scene',
      icon: 'layers',
      order: 1,
      compactBar: true,
      fill: true,
      render: domView(() => <SceneBody mock={mock} />),
    },
    {
      id: 'selection',
      title: 'Selection',
      icon: 'mouse-pointer-click',
      order: 2,
      compactBar: true,
      render: domView(() => (
        <ViewStack>
          <ViewEmpty>The Selection view (its own mock): the Scene's row is off screen here.</ViewEmpty>
        </ViewStack>
      )),
    },
    {
      id: 'sequence',
      title: 'Sequence',
      icon: 'sequence',
      home: 'top',
      fill: true,
      render: domView(() => <SequenceBand mock={mock} />),
    },
  ];
  shell.registerViews(views);
  shell.show('scene');

  // The band is on while the style shows something and a chain is shown (EC-124: chains none, no band).
  const bandOn = derive([mock.style, mock.bandChains], (style, chains) => style !== 'none' && chains.length > 0);
  effect(bandOn, (on) => (on ? shell.show('sequence') : shell.close('sequence')));

  // The frame row is on screen while the Scene panel is open (F-TRAJ-3; another tab, a folded panel: EC-112).
  const sceneOnScreen = derive([shell.layout, shell.card], (l, c) => {
    const place = findView(l, 'scene');
    return (!!place && place.group.active === 'scene' && place.group.collapsed !== true) || c?.ref === 'scene';
  });
  const chips = [...mock.trajectories.values()].map((t) => t.index);
  watch([sceneOnScreen, mock.allModels, ...chips], () => {
    const t = trajectory;
    if (!t || mock.allModels.value.has(t.structure) || !sceneOnScreen.value) return mock.status.setChips([]);
    mock.status.setChips([
      {
        id: 'trajectory',
        label: t.label.value,
        activate: () => void mock.plugin.commands.run('scene.pick', { node: t.structure }),
      },
    ]);
  });

  // What the pointer is on, in Mol* words, from the plugin's one hover (whichever surface it came from).
  effect(mock.plugin.models.hover, (h) => stage.setHover(h?.label ? [h.label] : []));

  const toolbar: ToolbarGroup[] = [
    {
      id: 'sequence',
      label: 'Sequence',
      items: [
        {
          id: 'sequence',
          icon: 'sequence',
          title: 'Sequence',
          menu: [
            ...(['tracks', 'text', 'none'] as const).map((style) => ({
              id: style,
              label: style === 'none' ? 'None' : style === 'text' ? 'Text' : 'Tracks',
              icon:
                style === 'tracks'
                  ? ('chart-gantt' as const)
                  : style === 'text'
                    ? ('align-left' as const)
                    : ('eye-off' as const),
              choice: true,
              pressed: derive(mock.style, (s) => s === style),
              run: () => {
                mock.plugin.commands.run('sequence.set-style', { style });
              },
            })),
            {
              id: 'edit',
              label: 'Edit in Scene',
              icon: 'layers' as const,
              group: 'edit',
              run: () => {
                mock.plugin.commands.run('scene.pick', { node: `seq:${mock.followed.value}` });
                shell.show('scene');
              },
            },
          ],
        },
      ],
    },
  ];

  const bar = (
    <Show
      when={derive([sceneOnScreen, mock.allModels], (on, all) => !!trajectory && !on && !all.has(trajectory.structure))}
    >
      {() => (
        <PlaybackDeck>
          <TimelineRow model={trajectory} label={trajectory.word} icon="trajectory" />
          <div data-row="">
            <Select
              size="sm"
              aria-label="Playback mode"
              options={[
                ['loop', 'Loop'],
                ['palindrome', 'Palindrome'],
                ['once', 'Once'],
              ]}
              value={trajectory.mode}
              onChange={(mode) =>
                void mock.plugin.commands.run('trajectory.set-options', {
                  structure: trajectory.structure,
                  mode: mode as PlayMode,
                })
              }
            />
          </div>
        </PlaybackDeck>
      )}
    </Show>
  );

  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      style="flex: 1; min-width: 0; display: flex; flex-direction: column; position: relative;"
    >
      <div style="flex: 1; min-height: 0; display: flex;">
        <ShellView
          shell={shell}
          main={({ top }) => (
            <Stage
              model={stage}
              top={top()}
              canvas={<FakeCanvas mock={mock} />}
              lead={
                <Show when={mock.legend}>
                  {() => (
                    <Legend
                      items={[
                        { label: 'Helix', color: HELIX },
                        { label: 'Strand', color: STRAND },
                      ]}
                    />
                  )}
                </Show>
              }
              status={<StatusLine status={mock.status} />}
              chips={
                <>
                  <StatusChips status={mock.status} />
                  {bar}
                </>
              }
              corner={<StageToolbar groups={toolbar} stage={stage} />}
            />
          )}
        />
      </div>
      <Show when={props.controls}>{(controls) => controls()}</Show>
      <Show when={mock.menu}>
        {(group) => <CommandMenu manager={manager} group={group} onClose={() => mock.menu.set(undefined)} />}
      </Show>
    </div>
  );
}
