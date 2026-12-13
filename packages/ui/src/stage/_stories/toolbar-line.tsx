/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../components/button/button.js';
import type { ToolbarItem } from '../../components/toolbar/toolbar.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { CommandManager } from '../../commands/manager.js';
import { effect, onCleanup } from '../../dom/index.js';
import { Stage, type StageTool } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { ToolbarLine, type ToolbarLineOption, type ToolbarLineTool } from '../toolbar-line.js';
import { DemoCanvas } from './demo.js';

// The toolbar line's story (stage §3.2): a drawing app's tools, their options and its view over a stand-in canvas.

export const DemoTools: readonly ToolbarLineTool[] = [
  { id: 'select', icon: 'mouse-pointer-2', title: 'Select' },
  { id: 'pen', icon: 'pencil', title: 'Pen' },
  { id: 'shape', icon: 'shapes', title: 'Shape' },
  { id: 'text', icon: 'text-cursor-input', title: 'Text', refused: 'Pick a shape to write on first' },
];

/** The options' fields with their declared widths (px). */
export const DemoFields: readonly { readonly id: string; readonly label: string; readonly width: number }[] = [
  { id: 'stroke', label: 'Stroke 2 px', width: 92 },
  { id: 'fill', label: 'Fill #f3a712', width: 100 },
  { id: 'size', label: 'Size 240 × 120', width: 116 },
  { id: 'opacity', label: 'Opacity 80 %', width: 104 },
  { id: 'corner', label: 'Corner 6 px', width: 92 },
];

const field =
  'display: inline-flex; align-items: center; box-sizing: border-box; width: 100%; height: 24px; padding: 0 6px; border-radius: 6px; background: var(--msui-surface-sunken); color: var(--msui-text);';

export function demoOptions(): ToolbarLineOption[] {
  return DemoFields.map((f) => ({
    id: f.id,
    width: f.width,
    view: () => <span style={field}>{f.label}</span>,
    row: () => ({ id: f.id, label: f.label, run: () => {} }),
  }));
}

export function demoView(): ToolbarItem[] {
  const grid = new State(true);
  const snap = new State(false);
  return [
    { id: 'grid', icon: 'layout-grid', title: 'Grid', pressed: grid, run: () => grid.set(!grid.value) },
    { id: 'snap', icon: 'crosshair', title: 'Snap', pressed: snap, run: () => snap.set(!snap.value) },
    { id: 'fit', icon: 'maximize', title: 'Zoom to fit', run: () => {} },
  ];
}

/** The story's width steps: `[` and `]` through the keymap. */
export const WidthStep = 40;
const MinWidth = 360;
const MaxWidth = 1280;

/**
 * The line over a stage `width` px wide (a slider, and `[` / `]` through a command manager's keymap, as a host binds
 * its keys), the chip on while a tool other than Select is; Escape (the same keymap) ends the tool, from the canvas
 * too: its box is named, so a press focuses it. The line is given the stage's width as its free width (no
 * insets here), and the stage its size, so the fit follows the control with or without layout.
 */
export function ToolbarLineDemo(props: { width?: number; idleHideMs?: number }) {
  const width = new State(props.width ?? 1040);
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  effect(width, (w) => stage.setSize(w, 280));
  const step = (by: number) => width.set(Math.max(MinWidth, Math.min(MaxWidth, width.value + by)));
  const commands = new CommandManager<unknown>({
    context: new State<unknown>({}).asReadonly,
    formats: { get: () => undefined },
  });
  onCleanup(
    commands.register([
      {
        id: 'story.narrower',
        title: 'Narrower stage',
        category: 'Story',
        shortcut: { key: '[' },
        run: () => {
          step(-WidthStep);
          return {};
        },
      },
      {
        id: 'story.wider',
        title: 'Wider stage',
        category: 'Story',
        shortcut: { key: ']' },
        run: () => {
          step(WidthStep);
          return {};
        },
      },
    ]),
  );
  onCleanup(() => commands.retire());
  const tool = new State<string | undefined>('pen');
  // Escape ends the tool, as the chip's Esc says (stage §3.3): a plain key, refused with no tool on, so it goes on
  onCleanup(
    commands.register([
      {
        id: 'story.done',
        title: 'End the tool',
        category: 'Story',
        shortcut: { key: 'Escape' },
        when: () => (tool.value && tool.value !== 'select' ? true : 'No tool on'),
        run: () => {
          tool.set('select');
          return {};
        },
      },
    ]),
  );
  const chipOn = new State(true);
  const chip = derive([tool, chipOn], (t, on): StageTool | undefined => {
    const def = DemoTools.find((d) => d.id === t);
    return on && def && t !== 'select' ? { title: def.title, hint: 'Drag on the canvas' } : undefined;
  });
  return (
    <div
      style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3);"
      onKeyDown={(e: KeyboardEvent) => {
        if (commands.handleKey(e)) e.preventDefault();
      }}
    >
      <div style="display: flex; flex-wrap: wrap; align-items: center; gap: var(--msui-space-3);">
        <label style="display: inline-flex; align-items: center; gap: var(--msui-space-2);">
          Width
          <input
            type="range"
            min="360"
            max="1280"
            step="10"
            value={String(width.value)}
            aria-label="Stage width"
            onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
          />
        </label>
        <Button size="sm" pressed={chipOn} onClick={() => chipOn.set(!chipOn.value)}>
          Chip
        </Button>
        <span data-readout="width">{derive(width, (w) => `stage ${w} px ([ narrower, ] wider)`)}</span>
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
              tools={DemoTools}
              tool={tool}
              onTool={(id) => tool.set(id)}
              options={demoOptions()}
              view={demoView()}
              chip={{ tool: chip, onDone: () => tool.set('select') }}
              width={width}
              {...(props.idleHideMs === undefined ? {} : { idleHideMs: props.idleHideMs })}
            />
          }
        />
      </div>
    </div>
  );
}
