/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { CommandManager } from '../../commands/manager.js';
import { Icon } from '../../components/icon/icon.js';
import { domView, For, onCleanup } from '../../dom/index.js';
import { Stage } from '../../stage/stage.js';
import { StageModel } from '../../stage/stage-model.js';
import type { CornerPart } from '../../components/corner-stack/corner-stack.js';
import type { Rect } from '../layout.js';
import { shellCommands } from '../shell-commands.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import type { ContentCorner } from '../shell-types.js';
import { ShellView } from '../shell-view.js';
import { StandInBackground } from '../../_stories/support.js';
import { standardParts } from '../standard-parts.js';

// The Bands story's shell (shell §2.1, Bands): a stand-in Track, Scale and Colour bar laid along the content's edges,
// over a stand-in scene on a stage whose hover label the bands drive; Files at the left. The shell's commands with a
// command manager, its keys forwarded, as a host does.

const px = (r: Rect) => `left: ${r.x}px; top: ${r.y}px; width: ${r.width}px; height: ${r.height}px;`;

/** A Track row's height and the Track's cells a row (its content: `rows` of them). */
export const TrackRowPx = 20;
export const TrackCells = 60;

/** The Track: rows of cells, each saying its place in the stage's hover label. */
function TrackBody(props: { rows: State<number>; stage: StageModel }) {
  const rows = derive(props.rows, (n) => Array.from({ length: n }, (_, i) => i + 1));
  const cell = (i: number, r: number) => (
    <span
      data-cell={i}
      onPointerOver={() => props.stage.setHover([`Cell ${i} · Row ${r}`])}
      style={`flex: 1; min-width: 4px; background: hsl(${(i * 37 + r * 90) % 360} 50% 55% / 0.7);`}
    />
  );
  return (
    <div data-track="" style="display: grid; gap: 2px; padding: 2px 8px;">
      <For each={rows} by={(r) => r}>
        {(r) => (
          <div data-row={r} style={`display: flex; gap: 1px; height: ${TrackRowPx - 2}px;`}>
            {Array.from({ length: TrackCells }, (_, i) => cell(i + 1, r))}
          </div>
        )}
      </For>
    </div>
  );
}

/** The Scale: ticks along it, a position said in the hover label. */
function ScaleBody(props: { stage: StageModel }) {
  return (
    <div
      data-scale=""
      onPointerMove={(e: PointerEvent) => props.stage.setHover([`Position ${Math.round(e.offsetX)}`])}
      style="height: 24px; background: repeating-linear-gradient(90deg, var(--msui-text-muted) 0 1px, transparent 1px 40px);"
    />
  );
}

/** The Colour bar: a gradient standing upright, its value said in the hover label. */
function ColourBarBody(props: { stage: StageModel }) {
  return (
    <div
      data-colour-bar=""
      onPointerMove={(e: PointerEvent) => props.stage.setHover([`Value ${(e.offsetY / 100).toFixed(2)}`])}
      style="width: 28px; height: 100%; background: linear-gradient(#d7301f, #fdcc8a, #2c7fb8);"
    />
  );
}

/** A stand-in scene: shapes on a grid, each saying its name; the content's share outlined and its centre marked. */
function Scene(props: { shell: ShellModel; stage: StageModel }) {
  const { shell, stage } = props;
  const shapes = [
    { name: 'Circle', style: 'left: 30%; top: 30%; width: 80px; height: 80px; border-radius: 50%;' },
    { name: 'Square', style: 'left: 60%; top: 45%; width: 70px; height: 70px;' },
  ];
  return (
    <div
      data-scene=""
      style="position: absolute; inset: 0; background-color: #10141c; background-image: linear-gradient(#ffffff14 1px, transparent 1px), linear-gradient(90deg, #ffffff14 1px, transparent 1px); background-size: 32px 32px;"
    >
      {shapes.map((s) => (
        <div
          data-shape={s.name}
          onPointerOver={() => stage.setHover([s.name])}
          onPointerOut={() => stage.setHover([])}
          style={`position: absolute; ${s.style} background: #f3a712aa;`}
        />
      ))}
      <div
        data-content-outline=""
        style={derive(
          shell.contentRect,
          (c) =>
            `position: absolute; ${px(c)} box-sizing: border-box; border: 2px dashed #f3a712; pointer-events: none;`,
        )}
      />
    </div>
  );
}

/** The app's own part in the folded bands' corner stack: a stand-in Fit button, a folded band's size. */
export const FitPart: CornerPart = {
  id: 'fit',
  view: () => (
    <button
      type="button"
      data-app-stack-item=""
      aria-label="Fit the content"
      title="Fit the content"
      style="width: 24px; height: 24px; display: grid; place-items: center; padding: 0; border: 0; border-radius: var(--msui-radius-sm); background: var(--msui-surface-raised); color: var(--msui-text); box-shadow: 0 0 0 1px var(--msui-line);"
    >
      <Icon name="maximize" />
    </button>
  ),
};

/**
 * The stand-in views: Files at the left; the Track reads across (its home a band: closed, it leaves the layout), the
 * Colour bar stands upright, the Scale lies anywhere (both laid by the app: hidden, they stay in place for Put back).
 */
export function bandViews(rows: State<number>, stage: StageModel): ShellViewDef[] {
  return [
    {
      id: 'files',
      title: 'Files',
      icon: 'folder-open',
      home: 'left',
      render: domView(() => <div>scene.json</div>),
    },
    {
      id: 'track',
      title: 'Track',
      icon: 'chart-gantt',
      home: 'band',
      moves: true,
      region: { size: 2 * TrackRowPx + 4 },
      placements: { edges: ['top', 'bottom'], offEdge: 'The Track reads across' },
      render: domView(() => <TrackBody rows={rows} stage={stage} />),
    },
    {
      id: 'scale',
      title: 'Scale',
      icon: 'ruler',
      moves: true,
      region: { size: 24 },
      placements: { edges: ['bottom', 'top', 'left', 'right'] },
      render: domView(() => <ScaleBody stage={stage} />),
    },
    {
      id: 'colourBar',
      title: 'Colour bar',
      icon: 'palette',
      moves: true,
      region: { size: 28 },
      placements: { edges: ['right', 'left'], offEdge: 'The Colour bar stands upright' },
      render: domView(() => <ColourBarBody stage={stage} />),
    },
  ];
}

export interface BandsDemoOptions {
  /** The corner the folded bands' buttons stack in (`ShellOptions.band.foldTo`). */
  readonly foldTo?: ContentCorner;
  /** Called with the shell once its views are registered (the story's case, a test's handle). */
  readonly setup?: (shell: ShellModel, stage: StageModel) => void;
  readonly height?: string;
}

/**
 * The Bands story's content: Add a track row (the Track's content grows, its band with it up to its cap), the shell
 * with Files at the left and the three bands shown at their first edge, the app's Fit part in the folded corner.
 */
export function BandsDemo(props: BandsDemoOptions = {}) {
  const rows = new State(2);
  const stage = new StageModel({ empty: false, hoverPlacement: 'corner', background: StandInBackground });
  onCleanup(() => stage.dispose());
  const shell = new ShellModel({
    parts: standardParts(),
    moves: 'all',
    sizes: { left: 180 },
    band: { foldTo: props.foldTo },
  });
  shell.registerViews(bandViews(rows, stage));
  shell.show('track');
  shell.place('scale', 'band', 'bottom');
  shell.place('colourBar', 'band', 'right');
  props.setup?.(shell, stage);
  const commands = new CommandManager<unknown>({
    context: new State<unknown>({}).asReadonly,
    formats: { get: () => undefined },
  });
  onCleanup(commands.register(shellCommands(shell)));
  onCleanup(() => commands.retire());
  return (
    <div
      onKeyDown={(e: KeyboardEvent) => {
        if (commands.handleKey(e)) e.preventDefault();
      }}
      style={`display: grid; grid-template-rows: auto 1fr; height: ${props.height ?? '100%'}; min-height: 0;`}
    >
      <div style="display: flex; gap: 12px; align-items: center; padding: 8px;">
        <button type="button" data-add-row="" onClick={() => rows.set(rows.value + 1)}>
          Add a track row
        </button>
        <span data-readout="rows" style="font: var(--msui-text-xs); color: var(--msui-text-muted);">
          {derive(rows, (n) => `${n} rows`)}
        </span>
      </div>
      <div style="position: relative; display: flex; min-height: 0; border-top: 1px solid var(--msui-line);">
        <ShellView
          shell={shell}
          bandCorner={[FitPart]}
          main={() => <Stage model={stage} canvas={<Scene shell={shell} stage={stage} />} />}
        />
      </div>
    </div>
  );
}
