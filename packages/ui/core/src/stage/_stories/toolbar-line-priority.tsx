/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../components/button/button.js';
import { openMenuAbove, openMenuBelow } from '../../components/context-menu/context-menu.js';
import type { ToolbarItem } from '../../components/toolbar/toolbar.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import type { SelectionAction } from '../../status/selection-summary.js';
import { effect, onCleanup } from '../../dom/index.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { type LineSubject, type LineToolGroup, ToolbarLine, type ToolbarLineViewItem } from '../toolbar-line.js';
import { DemoCanvas } from './demo.js';
import { demoOptions } from './toolbar-line.js';

// The toolbar line by priority (stage §3.2, Items yield by priority): two tool groups, an activity, a subject and a
// view of five, over a stand-in canvas at a width the story sets.

export const PriorityGroups: readonly LineToolGroup[] = [
  {
    id: 'pick',
    label: 'Pick',
    tools: [
      { id: 'select', icon: 'mouse-pointer-2', label: 'Select' },
      { id: 'lasso', icon: 'line-squiggle', label: 'Lasso' },
    ],
  },
  {
    id: 'draw',
    label: 'Draw',
    tools: [
      { id: 'pen', icon: 'pencil', label: 'Pen' },
      { id: 'shape', icon: 'shapes', label: 'Shape' },
      { id: 'measure', icon: 'ruler', label: 'Measure' },
    ],
  },
];

function priorityView(): ToolbarLineViewItem[] {
  const grid = new State(true);
  return [
    { id: 'grid', icon: 'layout-grid', label: 'Grid', on: grid, run: () => grid.set(!grid.value) },
    { id: 'snap', icon: 'crosshair', label: 'Snap', run: () => {} },
    { id: 'fit', icon: 'maximize', label: 'Zoom to fit', caption: 'Fit', priority: 35, run: () => {} },
    { id: 'layers', icon: 'layers', label: 'Layers', run: () => {} },
    { id: 'theme', icon: 'sun-moon', label: 'Theme', run: () => {} },
  ];
}

/** The subject's counts the story steps through. */
export const SubjectCounts = [0, 1, 12, 1204, 40_000];

/**
 * The line over a stage `width` px wide (360 to 1600), its tools in two groups, the measure's activity while it is on
 * (Undo point, Done), a subject of `count` items with three actions, and five view buttons (Zoom to fit's priority 35:
 * it outlasts the tools).
 */
export function ToolbarLinePriorityDemo(props: { width?: number; count?: number }) {
  // the width as a story control (360 to 1600) sets, and the stage's size from it
  const width = new State(props.width ?? 1200);
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  effect(width, (w) => stage.setSize(w, 280));
  const tool = new State<string | undefined>('measure');
  const measuring = new State(true);
  const activity: ToolbarItem[] = [
    { id: 'undo-point', icon: 'undo-2', label: 'Undo the last point', caption: 'Undo point', run: () => {} },
    { id: 'done', icon: 'check', label: 'Done', caption: 'Done', run: () => measuring.set(false) },
  ];
  const count = new State(props.count ?? 1204);
  const actions = new State<readonly SelectionAction[]>([
    { id: 'hide', label: 'Hide', icon: 'eye-off', run: () => {} },
    { id: 'copy', label: 'Copy', icon: 'copy', run: () => {} },
    { id: 'remove', label: 'Remove', icon: 'trash-2', reason: 'Nothing removable is selected', run: () => {} },
  ]);
  const subject: LineSubject = {
    count,
    label: derive(
      count,
      (n) => `${n.toLocaleString('en-US')} ${n === 1 ? 'item' : 'items'} in the archive of folder B`,
    ),
    actions,
    clear: () => count.set(0),
    focus: () => {},
    onMore: (anchor, { side, keyboard }) =>
      (side === 'above' ? openMenuAbove : openMenuBelow)(
        anchor.parentElement ?? anchor,
        anchor,
        [
          { id: 'copy-names', label: 'Copy the names', run: () => {} },
          { id: 'invert', label: 'Invert the selection', run: () => {} },
        ],
        undefined,
        { pointer: !keyboard },
      ),
  };
  return (
    <div style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3);">
      <div style="display: flex; flex-wrap: wrap; align-items: center; gap: var(--msui-space-3);">
        <label style="display: inline-flex; align-items: center; gap: var(--msui-space-2);">
          Width
          <input
            type="range"
            min="360"
            max="1600"
            step="10"
            value={String(width.value)}
            aria-label="Stage width"
            onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
          />
        </label>
        <Button size="sm" pressed={measuring} onClick={() => measuring.set(!measuring.value)}>
          Activity
        </Button>
        {SubjectCounts.map((n) => (
          <Button size="sm" pressed={derive(count, (c) => c === n)} onClick={() => count.set(n)}>
            {n === 0 ? 'None selected' : n.toLocaleString('en-US')}
          </Button>
        ))}
        <span data-readout="width">{derive(width, (w) => `stage ${w} px`)}</span>
      </div>
      <div
        data-line-stage=""
        style={{
          position: 'relative',
          display: 'flex',
          width: derive(width, (w) => `${w}px`),
          height: '280px',
          borderRadius: 'var(--msui-radius-md)',
          overflow: 'hidden',
          boxShadow: 'inset 0 0 0 1px var(--msui-line)',
        }}
        ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      >
        <Stage
          model={stage}
          canvas={<DemoCanvas stage={stage} />}
          canvasLabel="Drawing"
          canvasRole="canvas"
          toolbar={
            <ToolbarLine
              stage={stage}
              tools={PriorityGroups}
              tool={tool}
              onTool={(id) => tool.set(id)}
              activity={{ when: measuring, items: activity, label: 'Measuring' }}
              subject={subject}
              options={demoOptions().slice(0, 2)}
              view={priorityView()}
              width={width}
              // priorities alone decide (no width sends the whole view to its menu)
              viewMenuBelow={0}
            />
          }
        />
      </div>
    </div>
  );
}
