/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { ToolbarItem } from '../../components/toolbar/toolbar.js';
import { flush, render } from '../../dom/index.js';
import { Stage, type StageTool } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { ToolbarLine, type ToolbarLineOption, type ToolbarLineProps, type ToolbarLineTool } from '../toolbar-line.js';

const lineCss = readFileSync(path.resolve(import.meta.dirname, '../_generated/toolbar-line.module.css.ts'), 'utf8');
const stageCss = readFileSync(path.resolve(import.meta.dirname, '../_generated/stage.module.css.ts'), 'utf8');

// The toolbar line (stage §3.2) in a stage's `toolbar` slot: its segments in order (chip, tools, options, view), an
// empty one not drawn, nothing drawn with no items; the tool group's active tool pressed, a refused one greyed with its
// reason.

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
});

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

const lineTools: readonly ToolbarLineTool[] = [
  { id: 'select', icon: 'mouse-pointer-2', title: 'Select' },
  { id: 'pen', icon: 'pencil', title: 'Pen' },
  { id: 'text', icon: 'text-cursor-input', title: 'Text', refused: 'Pick a shape to write on first' },
];

const lineOptions = (widths: readonly number[] = [92, 100, 116]): ToolbarLineOption[] =>
  widths.map((width, i) => ({
    id: `f${i}`,
    width,
    view: () => <span data-field-view={`f${i}`}>Field {i}</span>,
    row: () => ({ id: `f${i}`, label: `Field ${i}`, run: () => {} }),
  }));

const lineView = (): ToolbarItem[] => [
  { id: 'grid', icon: 'layout-grid', title: 'Grid', pressed: new State(true), run: () => {} },
  { id: 'fit', icon: 'maximize', title: 'Zoom to fit', run: () => {} },
];

function mount(props: Omit<ToolbarLineProps, 'stage'>, model = new StageModel({ empty: false })) {
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(
    render(
      () => <Stage model={model} canvas={<div />} toolbar={<ToolbarLine stage={model} {...props} />} />,
      container,
    ),
  );
  disposers.push(() => model.dispose());
  flush();
  const slot = container.querySelector<HTMLElement>('[data-msui-stage-toolbar]')!;
  const segments = () =>
    [...slot.querySelectorAll<HTMLElement>('[data-line-segment]')].map((s) => s.dataset.lineSegment);
  return { container, slot, segments, model };
}

const named = (root: ParentNode, name: string) =>
  [...root.querySelectorAll<HTMLElement>('button')].find(
    (b) => b.getAttribute('aria-label') === name || b.getAttribute('data-tip') === name,
  );

describe('ToolbarLine', () => {
  it('draws nothing with no items: the slot holds no element (the chrome under it takes its room back)', () => {
    const { slot } = mount({});
    expect(slot.children.length).toBe(0);
  });

  it('its segments in one order (chip, tools, options, view); an empty one is not drawn', () => {
    const tool = new State<StageTool | undefined>(undefined);
    const view = new State<readonly ToolbarItem[]>([]);
    const { segments } = mount({
      tools: lineTools,
      options: lineOptions(),
      view,
      chip: { tool, onDone: () => {} },
    });
    expect(segments()).toEqual(['tools', 'options']);
    view.set(lineView());
    tool.set({ title: 'Pen', hint: 'Drag to draw a line' });
    flush();
    expect(segments()).toEqual(['chip', 'tools', 'options', 'view']);
  });

  it('the tools are a toggle group: the active one pressed, a refused one greyed with its reason', () => {
    const tool = new State<string | undefined>('select');
    const onTool = vi.fn((id: string) => tool.set(id));
    const { slot } = mount({ tools: lineTools, tool, onTool });
    const group = slot.querySelector('[data-line-segment="tools"] [role="toolbar"]')!;
    expect(group.getAttribute('aria-label')).toBe('Tools');
    expect(named(group, 'Select')!.getAttribute('aria-pressed')).toBe('true');
    expect(named(group, 'Pen')!.getAttribute('aria-pressed')).toBe('false');
    named(group, 'Pen')!.click();
    flush();
    expect(onTool).toHaveBeenCalledWith('pen');
    expect(named(group, 'Pen')!.getAttribute('aria-pressed')).toBe('true');
    const text = [...group.querySelectorAll<HTMLElement>('button')].find((b) =>
      b.getAttribute('aria-label')?.startsWith('Text'),
    )!;
    expect(text.getAttribute('aria-disabled')).toBe('true');
    expect(text.outerHTML).toContain('Pick a shape to write on first');
    text.click();
    expect(onTool).not.toHaveBeenCalledWith('text');
  });

  it('the options are fields at their declared widths; the view is the toolbar items at the end', () => {
    const { slot } = mount({ options: lineOptions([92, 100]), view: lineView() });
    const fields = [...slot.querySelectorAll<HTMLElement>('[data-field]')];
    expect(fields.map((f) => f.style.width)).toEqual(['92px', '100px']);
    expect(fields[0].textContent).toBe('Field 0');
    const view = slot.querySelector('[data-line-segment="view"]')!;
    expect(named(view, 'Grid')!.getAttribute('aria-pressed')).toBe('true');
    expect(named(view, 'Zoom to fit')).toBeTruthy();
    expect(/\.msui-stage-toolbar-line-view \{[^}]*margin-left: auto/.test(lineCss)).toBe(true);
  });

  it('the chip first on the line while a tool is on: in the line, one line, never cut', () => {
    const tool = new State<StageTool | undefined>({ title: 'Pen', hint: 'Drag to draw a line' });
    const onDone = vi.fn();
    const { slot } = mount({ tools: lineTools, chip: { tool, onDone } });
    const chip = slot.querySelector<HTMLElement>('[data-line-segment="chip"] [data-tool-chip]')!;
    expect(chip.dataset.placement).toBe('line');
    expect(chip.textContent).toContain('Drag to draw a line');
    expect(/\.msui-stage-toolbar-line-chip \{[^}]*flex: none/.test(lineCss)).toBe(true);
    expect(stageCss).toMatch(/\.msui-stage-hint\[data-placement="line"\] \{[^}]*position: relative/);
    expect(stageCss).toMatch(/\.msui-stage-hint\[data-placement="line"\] \{[^}]*white-space: nowrap/);
    tool.set(undefined);
    flush();
    expect(slot.querySelector('[data-line-segment="chip"]')).toBeNull();
  });

  it('is the line’s height: 36 px (`--msui-stage-line`), its buttons 28 so a raised block fills it', () => {
    expect(stageCss).toMatch(/--msui-stage-line: calc\(9 \* var\(--msui-unit\)\)/);
    expect(lineCss).toMatch(/\[data-toolbar-button\] \{\s*--msui-header: calc\(7 \* var\(--msui-unit\)\)/);
    expect(lineCss).toMatch(/\.msui-stage-toolbar-line-line \{[^}]*height: 100%/);
  });
});
