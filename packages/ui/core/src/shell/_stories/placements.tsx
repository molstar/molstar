/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { CommandManager } from '../../commands/manager.js';
import { Button } from '../../components/button/button.js';
import { Toolbar } from '../../components/toolbar/toolbar.js';
import { domView, For, onCleanup } from '../../dom/index.js';
import { Stage, type StageInsets } from '../../stage/stage.js';
import { StageModel } from '../../stage/stage-model.js';
import { ToolbarLine } from '../../stage/toolbar-line.js';
import type { Rect } from '../layout.js';
import { shellCommands } from '../shell-commands.js';
import { type Docking, ShellModel, type ShellViewDef } from '../shell-model.js';
import { ShellView } from '../shell-view.js';
import { overItems, viewItem } from './view-items.js';
import { standardParts } from '../standard-parts.js';

// The Placements story's shell (shell §2.1, Placements): a stand-in Chart and Properties placed on the stage by their
// toolbar items (`view-items.ts`), the content a stand-in scene that draws the content's share and centres on it.

const rectText = (r: Rect) => `${r.x},${r.y} ${r.width}×${r.height}`;
const insetsText = (i: StageInsets) => `${i.top ?? 0} ${i.right ?? 0} ${i.bottom ?? 0} ${i.left ?? 0}`;

/** A bar chart stand-in. */
function ChartBody() {
  const bars = [0.4, 0.7, 0.55, 0.9, 0.3, 0.65];
  return (
    <svg viewBox="0 0 120 60" preserveAspectRatio="none" style="width: 100%; height: 100%;" aria-hidden="true">
      {bars.map((b, i) => (
        <rect
          x={6 + i * 19}
          y={60 - b * 56}
          width={13}
          height={b * 56}
          fill="var(--msui-accent)"
          opacity={0.5 + b / 2}
        />
      ))}
    </svg>
  );
}

function rowsView(rows: readonly string[]) {
  return domView(() => (
    <div style="display: grid; gap: 4px;">
      {rows.map((r) => (
        <div>{r}</div>
      ))}
    </div>
  ));
}

/** The stand-in views: Files at the left; Chart sits at every side; Properties refuses to sit beside the content. */
export const placementViews: readonly ShellViewDef[] = [
  { id: 'files', title: 'Files', icon: 'folder-open', home: 'left', render: rowsView(['notes.md', 'chart.csv']) },
  {
    id: 'chart',
    title: 'Chart',
    icon: 'chart-gantt',
    home: 'stage',
    canvas: true,
    render: domView(() => <ChartBody />),
  },
  {
    id: 'properties',
    title: 'Properties',
    icon: 'sliders-horizontal',
    home: 'stage',
    placements: { refuse: { beside: 'Properties is too wide to sit beside the content' } },
    render: rowsView(['Width 240', 'Height 120', 'Fill #f3a712']),
  },
];

const insetStyle = (i: StageInsets) =>
  `top: ${i.top ?? 0}px; right: ${i.right ?? 0}px; bottom: ${i.bottom ?? 0}px; left: ${i.left ?? 0}px;`;

/**
 * The views of the stage's own stories: Crop, a drawing over the content as a card; Table, in the content's place
 * keeping its chrome; Legend, over the content at its size; Track and Ruler, bands at the top and the bottom.
 */
export const stageViews: readonly ShellViewDef[] = [
  {
    id: 'crop',
    title: 'Crop',
    icon: 'crop',
    home: 'stage',
    placements: { card: { width: 420, height: 260, header: false } },
    render: rowsView(['Width 1920', 'Height 1080', 'Keep the ratio']),
  },
  {
    id: 'table',
    title: 'Table',
    icon: 'layout-list',
    home: 'stage',
    placements: { replaceKeeps: 'chrome' },
    render: rowsView(['Row 1 · 0.42', 'Row 2 · 0.87', 'Row 3 · 0.13']),
  },
  {
    // over the content at its corner, the rest of the content live (shell §2.1, An over view as a card)
    id: 'legend',
    title: 'Legend',
    icon: 'list',
    home: 'stage',
    placements: { card: { at: 'top-right', width: 220, height: '50%' } },
    render: rowsView(['Bound', 'Opened', 'Released']),
  },
  { id: 'track', title: 'Track', icon: 'chart-gantt', home: 'band', region: { size: 40 }, render: rowsView(['Track']) },
  {
    id: 'ruler',
    title: 'Ruler',
    icon: 'ruler',
    home: 'band',
    placements: { edges: ['bottom'] },
    region: { size: 32 },
    render: rowsView(['Ruler']),
  },
];

/**
 * The content on a stage: the stand-in scene its canvas, a toolbar line (Crop's, Table's and Chart's items, and the
 * over view's item at its end), a status, its chrome told to the shell (`onStageChrome`), its slots by the shell's `stageInsets`.
 */
function StagedScene(props: { shell: ShellModel }) {
  const { shell } = props;
  const model = new StageModel();
  const items = [
    viewItem(shell, 'chart'),
    viewItem(shell, 'crop'),
    viewItem(shell, 'table'),
    viewItem(shell, 'legend'),
  ];
  const view = derive(overItems(shell), (over) => [...items, ...over]);
  return (
    <Stage
      model={model}
      canvas={<Scene shell={shell} />}
      toolbar={<ToolbarLine stage={model} items={view} />}
      status={<span data-stage-status="">Ready</span>}
      insets={shell.stageInsets}
      onStageChrome={(c) => shell.setStageChrome(c)}
    />
  );
}

/**
 * A stand-in scene: a grid filling its box, the content's rectangle clear of every part and chrome outlined
 * (`contentInsets`), its centre marked; a labelled focusable
 * group (a canvas box) that takes keys.
 */
export function Scene(props: { shell: ShellModel }) {
  const { shell } = props;
  return (
    <div
      data-scene=""
      role="group"
      tabIndex={0}
      aria-label="Scene"
      style="position: relative; flex: 1; min-width: 0; min-height: 0; overflow: hidden; background-color: #10141c; background-image: linear-gradient(#ffffff14 1px, transparent 1px), linear-gradient(90deg, #ffffff14 1px, transparent 1px); background-size: 32px 32px;"
    >
      {/* the content's rectangle clear of every part and of the stage's chrome (`contentInsets`), its centre */}
      <div
        data-content-outline=""
        style={derive(
          shell.contentInsets,
          (i) =>
            `position: absolute; ${insetStyle(i)} box-sizing: border-box; border: 2px dashed #f3a712; transition: all 160ms; pointer-events: none;`,
        )}
      >
        <div
          data-centre=""
          style="position: absolute; left: calc(50% - 6px); top: calc(50% - 6px); width: 12px; height: 12px; border-radius: 50%; background: #f3a712;"
        />
      </div>
    </div>
  );
}

/**
 * The Placements story's content: the toolbar's items for Chart and Properties (a press toggles a view, its menu the
 * placements), readouts of each placement, the last motion and the content's share; the shell in `over` with Files at
 * the left. The shell's commands with a command manager, its keys forwarded, as a host does.
 */
export function PlacementsDemo(
  props: { setup?: (shell: ShellModel) => void; height?: string; docking?: Docking; stage?: boolean } = {},
) {
  const shell = new ShellModel({
    parts: standardParts(),
    docking: props.docking ?? 'over',
    moves: 'all',
    sizes: { left: 180 },
  });
  shell.registerViews(placementViews);
  if (props.stage) shell.registerViews(stageViews);
  props.setup?.(shell);
  const commands = new CommandManager<unknown>({
    context: new State<unknown>({}).asReadonly,
    formats: { get: () => undefined },
  });
  onCleanup(commands.register(shellCommands(shell)));
  onCleanup(() => commands.retire());
  const groups = [
    {
      id: 'views',
      label: 'Views on the stage',
      items: [viewItem(shell, 'chart'), viewItem(shell, 'properties')],
    },
  ];
  const sources = [shell.layout, shell.maximized, shell.placements.over];
  const placed = (ref: string) =>
    derive(sources, () => {
      const p = shell.placements.placed(ref);
      return `${ref} ${p.placement}${p.side && p.placement === 'beside' ? ` ${p.side}` : ''}`;
    });
  const readout = 'font: var(--msui-text-xs); color: var(--msui-text-muted); white-space: nowrap;';
  return (
    <div
      onKeyDown={(e: KeyboardEvent) => {
        if (commands.handleKey(e)) e.preventDefault();
      }}
      style={`display: grid; grid-template-rows: auto 1fr; height: ${props.height ?? '100%'}; min-height: 0;`}
    >
      <div style="display: flex; flex-wrap: wrap; gap: 12px; align-items: center; padding: 8px;">
        <Toolbar groups={groups} aria-label="Views on the stage" />
        <span style={readout} data-readout="chart">
          {placed('chart')}
        </span>
        <span style={readout} data-readout="properties">
          {placed('properties')}
        </span>
        <span style={readout} data-readout="motion">
          {derive(shell.placements.moved, (m) => `motion ${m?.motion ?? 'none'}`)}
        </span>
        <span style={readout} data-readout="content">
          {derive(shell.contentRect, (c) => `content ${rectText(c)}`)}
        </span>
        <span style={readout} data-readout="insets">
          {derive(shell.contentInsets, (i) => `insets ${insetsText(i)}`)}
        </span>
      </div>
      <div style="position: relative; display: flex; min-height: 0; border-top: 1px solid var(--msui-line);">
        <ShellView shell={shell} main={() => (props.stage ? <StagedScene shell={shell} /> : <Scene shell={shell} />)} />
      </div>
    </div>
  );
}

/**
 * The content share's insets as the docking changes (shell §2.1): the same layout `over` and `beside`, a button
 * toggling it; the outline and the readout follow `contentInsets`.
 */
export function ContentInsetsDemo() {
  const docking = new State<Docking>('over');
  const shells = derive(docking, (d) => [d]);
  return (
    <div style="display: grid; grid-template-rows: auto 1fr; height: 100vh; min-height: 0;">
      <div style="padding: 8px;">
        <Button size="sm" onClick={() => docking.set(docking.value === 'over' ? 'beside' : 'over')}>
          {derive(docking, (d) => `Docking: ${d} (toggle)`)}
        </Button>
      </div>
      <For each={shells} by={(d) => d}>
        {(d) => (
          <PlacementsDemo
            docking={d}
            stage
            setup={(s) => {
              s.show('track');
              s.place('chart', 'beside', 'right');
            }}
          />
        )}
      </For>
    </div>
  );
}
