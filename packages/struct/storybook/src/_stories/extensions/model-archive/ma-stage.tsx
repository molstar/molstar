/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Model Archive mock's shell: the stage (a fake canvas colored by each structure's theme, the band with the
// confidence track over it, the stage button "Predicted aligned error", the theme's legend, the status line), the Scene
// panel docked on the right, and the stage pane in the panel's place or floating over the canvas. A right-click on a
// residue opens the atom menu with the extension's row "Show in PAE".

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Legend } from '@molstar/ui/components/legend/legend';
import type { ToolbarGroup } from '@molstar/ui/components/toolbar/toolbar';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { domView, effect, onCleanup, Show } from '@molstar/ui/dom';
import { findView } from '@molstar/ui/shell/layout';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ShellView } from '@molstar/ui/shell/shell-view';
import { Stage } from '@molstar/ui/stage/stage';
import { StageModel } from '@molstar/ui/stage/stage-model';
import { StageToolbar } from '@molstar/ui/stage/toolbar';
import { StatusLine } from '@molstar/ui/status/status-line';
import {
  ALIGNED,
  chainColor,
  HOVER,
  keyOf,
  type MaStructure,
  PlddtBands,
  plddtColor,
  QmeanHigh,
  QmeanLow,
  qmeanColor,
  residueName,
  SCORED,
  SELECTED,
  targetOf,
} from './ma-data.js';
import { type MaMock, ThemeIds } from './ma-model.js';
import { PaePane } from './ma-pane.js';
import { openPae, SceneBody } from './ma-scene.js';

/** The viewer spec's numbers the mock uses (extensions.md, Configuration; the shell's compact width). */
export const viewerSpec = {
  stagePane: { floating: { width: 420, height: 420, inset: 12 } },
  compactBelowPx: 480,
};

export interface MaStageOptions {
  width: number;
  height: number;
  /** Where the PAE pane is at start. */
  pane: 'panel' | 'floating' | 'closed';
}

export function MaStage(props: { mock: MaMock; options: MaStageOptions }) {
  const { mock, options } = props;
  const { plugin } = mock;
  const shell = new ShellModel({ compactWidth: viewerSpec.compactBelowPx, top: 'overlay' });
  const stage = new StageModel({ empty: false });
  onCleanup(() => {
    stage.dispose();
    mock.status.retire();
  });
  let root!: HTMLElement;

  const paneOpen = derive([shell.layout, shell.card], (l, c) => !!findView(l, 'pae') || c?.ref === 'pae');
  // gap: commands.md names no stage-pane commands; the mock uses the StagePane mock's (one per person action).
  const ok = { ok: true as const, changed: true };
  plugin.register('stage-pane.open', () => {
    if (!paneOpen.value) shell.show('pae');
    return ok;
  });
  plugin.register('stage-pane.close', () => {
    shell.close('pae');
    return ok;
  });
  plugin.register('stage-pane.pop-out', () => {
    const f = viewerSpec.stagePane.floating;
    const area = root?.querySelector('[data-msui-stage-canvas]')?.getBoundingClientRect();
    moving = true;
    shell.close('pae');
    moving = false;
    shell.show('pae', {
      target: {
        kind: 'float',
        rect: { x: Math.max(0, (area?.width ?? 900) - f.width - f.inset), y: f.inset, ...f },
      },
    });
    return ok;
  });
  plugin.register('stage-pane.dock', () => {
    moving = true;
    shell.close('pae');
    moving = false;
    shell.show('pae');
    return ok;
  });
  // A mark without its plot is a puzzle: the pane closing (its ✕, Back, Escape) ends its box and its preview.
  let wasOpen = false;
  /** Popping out or docking closes and shows the pane: not a close (the box stays). */
  let moving = false;
  const watchOpen = paneOpen.subscribe((open) => {
    // Only a pane that was open closes (the first value, before it opens, is not a close).
    if (open || !wasOpen || moving) {
      wasOpen ||= open;
      return;
    }
    wasOpen = false;
    if (mock.marked.value) plugin.commands.run('highlight.clear', { owner: 'pae' });
    if (mock.preview.value.size) plugin.commands.run('highlight.clear', { channel: 'preview' });
  });
  onCleanup(() => watchOpen.unsubscribe());

  // The hover label: what the pointer is on, from the plugin's one hover.
  effect(plugin.models.hover, (h) => stage.setHover(h?.label ? [h.label] : []));

  const views: ShellViewDef[] = [
    {
      id: 'scene',
      title: 'Scene',
      icon: 'layers',
      order: 1,
      compactBar: true,
      fill: true,
      render: domView(() => <SceneBody mock={mock} narrow={options.width < 600} />),
    },
    {
      id: 'pae',
      title: 'Predicted aligned error',
      icon: 'gauge',
      home: 'card',
      persistent: true,
      size: { width: viewerSpec.stagePane.floating.width, height: viewerSpec.stagePane.floating.height },
      minSize: { width: 280, height: 240 },
      actions: domView(({ ctx }) => (
        <>
          <Show when={derive(ctx.shell.mode, (m) => ctx.placement === 'card' && m !== 'compact')}>
            {() => (
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="app-window" />}
                title="Pop out over the canvas"
                onClick={() => plugin.commands.run('stage-pane.pop-out')}
              />
            )}
          </Show>
          <Show when={ctx.placement === 'window'}>
            {() => (
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="panel-right" />}
                title="Dock in the panel’s place"
                onClick={() => plugin.commands.run('stage-pane.dock')}
              />
            )}
          </Show>
          <Show when={ctx.placement !== 'window'}>
            {() => (
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="chevron-left" />}
                title="Back to the panel"
                onClick={() => plugin.commands.run('stage-pane.close')}
              />
            )}
          </Show>
        </>
      )),
      render: domView(() => <PaePane mock={mock} />),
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
  shell.show('sequence');
  if (options.pane === 'panel') plugin.commands.run('stage-pane.open', { id: 'pae' });
  if (options.pane === 'floating') requestAnimationFrame(() => plugin.commands.run('stage-pane.pop-out'));

  // The stage button, while a model has or can fetch a PAE (every model here can); pressed while the pane is open.
  const toolbar: ToolbarGroup[] = [
    {
      id: 'model-archive',
      label: 'Model Archive',
      items: [
        {
          id: 'pae',
          icon: 'panel-right',
          title: 'Predicted aligned error',
          pressed: paneOpen,
          visible: mock.structures.length > 0,
          run: () => plugin.commands.run(paneOpen.value ? 'stage-pane.close' : 'stage-pane.open', { id: 'pae' }),
        },
      ],
    },
  ];

  return (
    <div
      ref={(el: HTMLElement) => {
        root = el;
        onCleanup(installTooltips(el));
      }}
      data-tip-edge="left"
      style={`width: ${options.width}px; height: ${options.height}px; display: flex;`}
    >
      <ShellView
        shell={shell}
        main={(m) => (
          <Stage
            model={stage}
            canvas={<FakeCanvas mock={mock} root={() => root} />}
            top={m.top()}
            lead={<ThemeLegend mock={mock} />}
            corner={<StageToolbar groups={toolbar} stage={stage} />}
            status={<StatusLine status={mock.status} />}
            insets={m.pane.insets}
          />
        )}
      />
    </div>
  );
}

// --- The legends: the confidence bands (the band's track and the Confidence theme), QMEAN's scale while it colors ---

function ThemeLegend(props: { mock: MaMock }) {
  const theme = props.mock.themeOf(props.mock.structures[0].id);
  return (
    <Legend
      title="Confidence (pLDDT)"
      items={PlddtBands.map((b) => ({ label: b.label, color: b.color }))}
      ramps={derive(theme, (t) =>
        t === ThemeIds.qmean
          ? [
              {
                stops: [
                  { t: 0, color: QmeanLow },
                  { t: 0.5, color: QmeanLow },
                  { t: 1, color: QmeanHigh },
                ],
                lo: '0',
                hi: '1',
                caption: 'Local QMEAN',
              },
            ]
          : [],
      )}
    />
  );
}

// --- The fake canvas: each structure's residues as discs, its theme's colors, the channels' cues ---

function colorOf(s: MaStructure, theme: string, i: number): string {
  if (theme === ThemeIds.plddt) return plddtColor(s.plddt[i]);
  if (theme === ThemeIds.qmean && s.qmean) return qmeanColor(s.qmean[i]);
  if (theme === ThemeIds.uniform) return '#9aa3ad';
  return chainColor(s, i);
}

const position = (s: MaStructure, i: number, slot: number, slots: number): [number, number] => {
  const k = s.chains.indexOf(s.chains.find((c) => i >= c.from && i < c.from + c.length)!);
  const t = i * 0.37;
  const cx = ((slot + 0.5) * 300) / slots + (k - (s.chains.length - 1) / 2) * 52;
  return [cx + 34 * Math.cos(t) + Math.sin(i * 0.11) * 12, 24 + (i - (s.chains[k]?.from ?? 0)) * (180 / s.n) * 1.3];
};

/**
 * What lights a residue: the plugin's hover over the plot's preview over its box's marks, the aligned range in its tone
 * and the scored in its own (one highlight in 3D).
 */
const cueOf = (mock: MaMock, key: string) =>
  derive([mock.hovered, mock.preview, mock.tones], (h, p, t) => {
    if (h.size) return h.has(key) ? HOVER : 'none';
    if (p.has(key)) return HOVER;
    const tone = t.get(key);
    return tone === 'aligned' ? ALIGNED : tone === 'scored' ? SCORED : 'none';
  });
const isMark = (c: string) => c === ALIGNED || c === SCORED;

const hoverAt = (mock: MaMock, s: MaStructure | undefined, i: number, surface: string) =>
  mock.plugin.commands.run(
    'hover.set',
    s ? { surface, label: `${s.label} | ${residueName(s, i)}`, target: targetOf(s, [[i, i]]) } : undefined,
  );

/** The atom menu (ux-principles.md): the target's built-in rows (stand-ins), then the extension's "Show in PAE". */
function atomMenu(mock: MaMock, s: MaStructure, i: number, at: { x: number; y: number }, root: HTMLElement) {
  const { plugin } = mock;
  const target = targetOf(s, [[i, i]]);
  openContextMenu(root.closest<HTMLElement>('.msui-root') ?? root, at, [
    {
      id: 'select',
      label: 'Select',
      icon: 'mouse-pointer-click',
      run: () => plugin.commands.run('selection.set', { summary: mock.summaryOf(s, [[i, i]]) }),
    },
    { id: 'focus', label: 'Focus', icon: 'focus', run: () => plugin.commands.run('focus.set', { target }) },
    {
      id: 'pae.show',
      label: 'Show in PAE',
      icon: 'panel-right',
      separated: true,
      disabled: mock.pae(s.id).value === 'fetching' ? `Fetching the PAE from ${s.service}` : undefined,
      run: () => {
        // Not there yet: fetch, then show (as the scene row's Open).
        if (mock.pae(s.id).value === 'loaded') {
          plugin.commands.run('pae.show', { structure: s.id, target });
          plugin.commands.run('stage-pane.open', { id: 'pae' });
        } else openPae(mock, s, () => plugin.commands.run('pae.show', { structure: s.id, target }));
      },
    },
  ]);
}

function FakeCanvas(props: { mock: MaMock; root: () => HTMLElement }) {
  const { mock } = props;
  const slots = mock.structures.length;
  return (
    <svg
      viewBox="0 0 300 260"
      preserveAspectRatio="xMidYMid meet"
      style="position: absolute; inset: 0; width: 100%; height: 100%;"
      data-msui-stage-canvas=""
      data-mock="canvas"
    >
      {mock.structures.map((s, slot) => {
        const theme = mock.themeOf(s.id);
        return Array.from({ length: s.n }, (_, i) => {
          const [x, y] = position(s, i, slot, slots);
          const key = keyOf(s.id, i);
          const fill = derive([theme, mock.selection], (t, sel) => (sel.has(key) ? SELECTED : colorOf(s, t, i)));
          const stroke = cueOf(mock, key);
          return (
            <circle
              cx={x}
              cy={y}
              r={derive(stroke, (c) => (c === HOVER ? 5 : 3.6))}
              fill={fill}
              stroke={stroke}
              stroke-width="2"
              on:pointerenter={() => hoverAt(mock, s, i, 'canvas')}
              on:pointerleave={() => hoverAt(mock, undefined, i, 'canvas')}
              on:contextmenu={(e: Event) => {
                const ev = e as MouseEvent;
                ev.preventDefault();
                atomMenu(mock, s, i, { x: ev.clientX, y: ev.clientY }, props.root());
              }}
            />
          );
        });
      })}
    </svg>
  );
}

// --- The band: the shown structure's chains, a block each, the confidence track under the residues ---

function SequenceBand(props: { mock: MaMock }) {
  const { mock } = props;
  return (
    <Show when={mock.shown}>
      {(id) => {
        const s = mock.structure(id)!;
        const gap = 2;
        const x = (i: number) =>
          i + s.chains.indexOf(s.chains.find((c) => i >= c.from && i < c.from + c.length)!) * gap;
        const width = s.n + (s.chains.length - 1) * gap;
        return (
          <div class="msui-block">
            <svg
              viewBox={`0 0 ${width} 7`}
              preserveAspectRatio="none"
              style="width: 100%; height: 36px; display: block;"
              data-mock="band"
              data-msui-hover-source=""
              aria-label={`Sequence of ${s.label}, with its confidence track`}
            >
              {Array.from({ length: s.n }, (_, i) => {
                const key = keyOf(s.id, i);
                const cue = cueOf(mock, key);
                return (
                  <g
                    on:pointerenter={() => hoverAt(mock, s, i, 'sequence')}
                    on:pointerleave={() => hoverAt(mock, undefined, i, 'sequence')}
                    on:click={() => mock.plugin.commands.run('selection.set', { summary: mock.summaryOf(s, [[i, i]]) })}
                  >
                    <rect
                      x={x(i) + 0.05}
                      y={0}
                      width={0.9}
                      height={4}
                      fill={derive([mock.selection, cue], (sel, c) =>
                        c === HOVER ? HOVER : sel.has(key) ? SELECTED : chainColor(s, i),
                      )}
                    />
                    <rect
                      x={x(i) + 0.05}
                      y={0}
                      width={0.9}
                      height={4}
                      fill="none"
                      stroke={derive(cue, (c) => (isMark(c) ? c : 'none'))}
                      stroke-width="2"
                      vector-effect="non-scaling-stroke"
                      visibility={derive(cue, (c) => (isMark(c) ? 'visible' : 'hidden'))}
                    />
                    <rect x={x(i) + 0.05} y={4.8} width={0.9} height={1.8} fill={plddtColor(s.plddt[i])} />
                  </g>
                );
              })}
            </svg>
          </div>
        );
      }}
    </Show>
  );
}
