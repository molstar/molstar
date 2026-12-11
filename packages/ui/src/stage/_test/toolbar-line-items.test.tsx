/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { type LineToolGroup, ToolbarLine, type ToolbarLineProps, type ToolbarLineTool } from '../toolbar-line.js';

// The toolbar line's items (stage §3.2): tool groups, the activity, the subject, compact keeps four, contributions that
// come and go.

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
});

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

const select: ToolbarLineTool = { id: 'select', icon: 'mouse-pointer-2', title: 'Select' };
const pen: ToolbarLineTool = { id: 'pen', icon: 'pencil', title: 'Pen' };
const shape: ToolbarLineTool = { id: 'shape', icon: 'shapes', title: 'Shape' };
const measure: ToolbarLineTool = { id: 'measure', icon: 'ruler', title: 'Measure' };
const groups: LineToolGroup[] = [
  { id: 'pick', label: 'Pick', tools: [select] },
  { id: 'draw', label: 'Draw', tools: [pen, shape, measure] },
];

export function mountLine(props: Omit<ToolbarLineProps, 'stage'>, model = new StageModel({ empty: false })) {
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
    [...slot.querySelectorAll<HTMLElement>('[data-line-segment]:not([hidden])')].map((s) => s.dataset.lineSegment);
  const line = () => slot.querySelector<HTMLElement>('[data-msui-toolbar-line]');
  return { container, slot, segments, model, line };
}

export const named = (root: ParentNode, name: string) =>
  [...root.querySelectorAll<HTMLElement>('button')].find(
    (b) => b.getAttribute('aria-label') === name || b.getAttribute('data-tip') === name,
  );

/** A press as a browser sends it. */
export function press(el: Element) {
  const init = { bubbles: true, cancelable: true, composed: true, button: 0 };
  const Pointer = typeof PointerEvent === 'undefined' ? MouseEvent : PointerEvent;
  el.dispatchEvent(new Pointer('pointerover', init));
  el.dispatchEvent(new Pointer('pointerdown', init));
  el.dispatchEvent(new MouseEvent('mousedown', init));
  el.dispatchEvent(new Pointer('pointerup', init));
  el.dispatchEvent(new MouseEvent('mouseup', init));
  el.dispatchEvent(new MouseEvent('click', init));
  flush();
}

/** The open menu's rows and headings, in order (a heading in brackets). */
export const menuText = () =>
  [...document.querySelectorAll<HTMLElement>('[role="menu"] [role^="menuitem"], [role="menu"] [role="presentation"]')]
    .map((r) => (r.getAttribute('role') === 'presentation' ? `[${r.textContent?.trim()}]` : r.textContent?.trim()))
    .filter((t) => t !== '[]');

describe('tool groups', () => {
  it('drawn with the toolbar’s separators: one raised surface, a group each under its label', () => {
    const { slot } = mountLine({ tools: groups });
    const bar = slot.querySelector<HTMLElement>('[data-line-segment="tools"] [role="toolbar"]')!;
    expect(bar.dataset.grouping).toBe('separators');
    expect(bar.hasAttribute('data-elevated')).toBe(true);
    const named = [...bar.querySelectorAll(':scope > [role="group"]')].map((g) => g.getAttribute('aria-label'));
    expect(named).toEqual(['Pick', 'Draw']);
    expect(bar.querySelectorAll('[data-toolbar-button]')).toHaveLength(4);
  });

  it('a flat list is one group under the tools’ name; loose tools between groups are a group of their own', () => {
    const flat = mountLine({ tools: [select, pen] });
    const groupsOf = (slot: HTMLElement) =>
      [...slot.querySelectorAll('[data-line-segment="tools"] [role="toolbar"] > [role="group"]')].map((g) =>
        g.getAttribute('aria-label'),
      );
    expect(groupsOf(flat.slot)).toEqual(['Tools']);
    const mixed = mountLine({ tools: [select, { id: 'draw', label: 'Draw', tools: [pen] }, shape] });
    expect(groupsOf(mixed.slot)).toEqual(['Tools', 'Draw', 'Tools']);
  });

  it('folded to one menu, the groups are its sections (a heading over each); one group has none', () => {
    const tool = new State<string | undefined>('pen');
    const { slot, model } = mountLine({ tools: groups, tool, onTool: (id) => tool.set(id) });
    model.setSize(400, 300);
    flush();
    press(named(slot.querySelector('[data-line-segment="one"]')!, 'Tools and options')!);
    expect(menuText()).toEqual(['[Pick]', 'Select', '[Draw]', 'Pen', 'Shape', 'Measure']);
    document.body.innerHTML = '';
    const flat = mountLine({ tools: [select, pen] });
    flat.model.setSize(400, 300);
    flush();
    press(named(flat.slot.querySelector('[data-line-segment="one"]')!, 'Tools and options')!);
    expect(menuText()).toEqual(['Select', 'Pen']);
  });

  it('a group’s separator is counted in the fit: two groups fold a separator’s width sooner than one', () => {
    const at = (tools: ToolbarLineProps['tools'], free: number) => {
      const width = new State(free);
      const { line } = mountLine({
        tools,
        width,
        view: [{ id: 'fit', icon: 'maximize', title: 'Fit', run: () => {} }],
        viewMenuBelow: 0,
      });
      return line()!.dataset.fit;
    };
    // the line: the tools' block (4 buttons and a pad each side), a gap, the view's block (one button), the edges
    const fits = 2 * 8 + (4 * 28 + 8) + 8 + (28 + 8);
    expect(at([select, pen, shape, measure], fits)).toBe('full');
    expect(at(groups, fits)).toBe('one-menu');
    expect(at(groups, fits + 9)).toBe('full');
  });
});
