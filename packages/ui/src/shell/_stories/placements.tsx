/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { CommandManager } from '../../commands/manager.js';
import { Toolbar } from '../../components/toolbar/toolbar.js';
import { domView, onCleanup } from '../../dom/index.js';
import type { Rect } from '../layout.js';
import { placementItem } from '../placement-items.js';
import { shellCommands } from '../shell-commands.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { ShellView } from '../shell-view.js';

// The Placements story's shell (shell §2.1, Placements): a stand-in Chart and Properties placed on the stage by their
// toolbar items (`placementItem`), the content a stand-in scene that draws the content's share and centres on it.

const px = (r: Rect) => `left: ${r.x}px; top: ${r.y}px; width: ${r.width}px; height: ${r.height}px;`;
const rectText = (r: Rect) => `${r.x},${r.y} ${r.width}×${r.height}`;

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

/**
 * A stand-in scene: a grid filling its box, the content's share outlined, its centre marked; a labelled focusable
 * group (a canvas box) that takes keys.
 */
function Scene(props: { shell: ShellModel }) {
  const { shell } = props;
  return (
    <div
      data-scene=""
      role="group"
      tabIndex={0}
      aria-label="Scene"
      style="position: relative; flex: 1; min-width: 0; min-height: 0; overflow: hidden; background-color: #10141c; background-image: linear-gradient(#ffffff14 1px, transparent 1px), linear-gradient(90deg, #ffffff14 1px, transparent 1px); background-size: 32px 32px;"
    >
      <div
        data-content-outline=""
        style={derive(
          shell.contentRect,
          (c) =>
            `position: absolute; ${px(c)} box-sizing: border-box; border: 2px dashed #f3a712; transition: all 160ms; pointer-events: none;`,
        )}
      />
      <div
        data-centre=""
        style={derive(
          shell.contentRect,
          (c) =>
            `position: absolute; left: ${c.x + c.width / 2 - 6}px; top: ${c.y + c.height / 2 - 6}px; width: 12px; height: 12px; border-radius: 50%; background: #f3a712; transition: all 160ms; pointer-events: none;`,
        )}
      />
    </div>
  );
}

/**
 * The Placements story's content: the toolbar's items for Chart and Properties (a press toggles a view, its menu the
 * placements), readouts of each placement, the last motion and the content's share; the shell in `over` with Files at
 * the left. The shell's commands with a command manager, its keys forwarded, as a host does.
 */
export function PlacementsDemo(props: { setup?: (shell: ShellModel) => void; height?: string } = {}) {
  const shell = new ShellModel({ docking: 'over', moves: 'all', sizes: { left: 180 } });
  shell.registerViews(placementViews);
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
      items: [placementItem(shell, 'chart'), placementItem(shell, 'properties')],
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
      </div>
      <div style="position: relative; display: flex; min-height: 0; border-top: 1px solid var(--msui-line);">
        <ShellView shell={shell} main={() => <Scene shell={shell} />} />
      </div>
    </div>
  );
}
