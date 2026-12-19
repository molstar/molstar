/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Breadcrumb } from '../../components/breadcrumb/breadcrumb.js';
import { Button } from '../../components/button/button.js';
import type { IconRef } from '../../components/icon/icon.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { escapeLadder } from '../../commands/escape.js';
import { effect, on, onCleanup } from '../../dom/index.js';
import { Stage, type StageTool } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { type LineSubject, ToolbarLine, type ToolbarLineTool } from '../toolbar-line.js';
import { type StagePressTool, stageTools } from '../stage-tools.js';
import { Drawing, DrawingCanvas, drawTool, eraseTool, type Shape } from './drawing.js';
import { demoView } from './toolbar-line.js';

// A tool with a menu, a path where nothing is selected (stage §3.2) and tools by drags (§3.4), for their story and their
// browser case.

const Levels = [
  ['shape', 'Shape', 'square'],
  ['group', 'Group', 'layers'],
  ['page', 'Page', 'file'],
] as const;
type Level = (typeof Levels)[number][0];
const levelOf = (id: Level) => Levels.find((l) => l[0] === id)!;

const Path = [
  { id: 'doc', label: 'Poster' },
  { id: 'page', label: 'Page 2' },
  { id: 'layer', label: 'Background' },
];

export interface LineToolsProps {
  width?: number;
  tool?: string;
  /** How many shapes are selected. */
  count?: number;
  words?: boolean;
}

/**
 * A drawing on a stage `width` px wide: Select with its level (a press is the canvas's: it pans, a click picks), Draw and
 * Erase by drags (`stageTools`), the path or the selection, the view; Space in the story's keymap.
 */
export function LineToolsDemo(props: LineToolsProps) {
  const width = new State(props.width ?? 1040);
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  effect(width, (w) => stage.setSize(w, 320));
  const tool = new State<string | undefined>(props.tool ?? 'select');
  const mode = new State('box');
  const level = new State<Level>('shape');
  const words = new State(props.words ?? false);
  const drawing = new Drawing();
  drawing.picked.set(new Set(Array.from({ length: props.count ?? 0 }, (_, i) => i + 1)));
  const count = derive(drawing.picked, (p) => p.size);
  const spaces = new State(0);
  const path = new State<readonly { readonly id: string; readonly label: string }[]>(Path);
  const go = (id: string) => path.set(path.value.slice(0, path.value.findIndex((s) => s.id === id) + 1));
  const byDrags: readonly StagePressTool<Shape>[] = [drawTool(drawing), eraseTool(drawing)];
  const tools: ToolbarLineTool[] = [
    {
      id: 'select',
      icon: 'mouse-pointer-2',
      title: 'Select',
      face: derive(level, (l) => ({ icon: 'mouse-pointer-2', title: `Select: ${levelOf(l)[1].toLowerCase()}` })),
      badge: derive([level, words], (l, w): IconRef | undefined => (w ? undefined : levelOf(l)[2])),
      caption: derive([level, words], (l, w) => (w ? levelOf(l)[1] : '')),
      menu: Levels.map(([id, label, icon]) => ({
        id,
        label,
        icon,
        heading: 'A click selects',
        group: 'level',
        choice: true,
        pressed: derive(level, (l) => l === id),
        run: () => level.set(id),
      })),
    },
    { id: 'draw', icon: 'pencil', title: 'Draw' },
    { id: 'erase', icon: 'trash-2', title: 'Erase' },
  ];
  const chip = derive([tool, mode], (t, m): StageTool | undefined =>
    t === 'draw'
      ? {
          title: 'Draw',
          hint: 'Drag on the canvas',
          modes: {
            value: m,
            options: [
              { value: 'box', label: 'Box' },
              { value: 'disc', label: 'Disc' },
            ],
          },
        }
      : t === 'erase'
        ? { title: 'Erase', hint: 'Drag over shapes' }
        : undefined,
  );
  const subject: LineSubject = {
    count,
    label: derive([count, level], (n, l) => `${n} ${l}${n === 1 ? '' : 's'}`),
    clear: () => drawing.picked.set(new Set()),
    empty: {
      view: () => <Breadcrumb steps={path} go={(s) => go(s.id)} />,
      width: derive(path, (p) => [0, 60, 120, 190][p.length]),
      minWidth: 96,
      icon: {
        id: 'path',
        icon: 'folder-open',
        title: 'Where you are',
        menu: derive(path, (p) => p.map((s) => ({ id: s.id, label: s.label, run: () => go(s.id) }))),
      },
    },
  };
  return (
    <div
      style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3);"
      ref={(el: HTMLElement) => {
        // the app's ladder: the tool ends, then the selection goes (an Escape in mid drag never comes here)
        const ladder = escapeLadder(
          el,
          [
            { id: 'tool', active: () => tool.value !== 'select', run: () => tool.set('select') },
            { id: 'selection', active: () => count.value > 0, run: () => drawing.picked.set(new Set()) },
          ],
          { listen: on },
        );
        onCleanup(() => ladder.dispose());
        // the app's own key
        on<KeyboardEvent>(el.ownerDocument, 'keydown', (e) => {
          if (e.key === ' ' && e.target === el.querySelector('[data-msui-stage-canvas]')) spaces.set(spaces.value + 1);
        });
      }}
    >
      <div style="display: flex; flex-wrap: wrap; align-items: center; gap: var(--msui-space-3);">
        <label style="display: inline-flex; align-items: center; gap: var(--msui-space-2);">
          Width
          <input
            type="range"
            min="360"
            max="1240"
            step="10"
            value={String(width.value)}
            aria-label="Stage width"
            onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
          />
        </label>
        <Button size="sm" pressed={words} onClick={() => words.set(!words.value)}>
          Level in words
        </Button>
        <Button size="sm" onClick={() => path.set(Path)}>
          Whole path
        </Button>
        <span data-readout="">
          {derive(
            [width, drawing.shapes, spaces],
            (w, s, n) => `stage ${w} px, ${s.length} shapes, Space pressed ${n} times`,
          )}
        </span>
      </div>
      <div
        data-line-stage=""
        style={{
          position: 'relative',
          display: 'flex',
          width: derive(width, (w) => `${w}px`),
          height: '320px',
          borderRadius: 'var(--msui-radius-md)',
          overflow: 'hidden',
          boxShadow: 'inset 0 0 0 1px var(--msui-line)',
        }}
        ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      >
        <Stage
          model={stage}
          canvas={<DrawingCanvas drawing={drawing} />}
          canvasLabel="Drawing"
          canvasRole="canvas"
          tools={stageTools({
            tool: derive(tool, (id) => byDrags.find((t) => t.id === id)),
            mode,
            hit: (p) => drawing.at(p),
          })}
          toolbar={
            <ToolbarLine
              stage={stage}
              tools={tools}
              tool={tool}
              onTool={(id) => tool.set(id)}
              subject={subject}
              view={demoView()}
              chip={{ tool: chip, onDone: () => tool.set('select'), onMode: (m) => mode.set(m) }}
              width={width}
            />
          }
        />
      </div>
    </div>
  );
}
