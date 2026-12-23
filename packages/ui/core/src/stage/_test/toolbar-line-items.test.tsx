/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { derive, State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { ToolbarItem } from '../../components/toolbar/toolbar.js';
import { createRoot, flush, render } from '../../dom/index.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { Contributions } from '../../contribution-list.js';
import {
  type LineActivity,
  type LineToolGroup,
  ToolbarLine,
  type ToolbarLineProps,
  type ToolbarLineOption,
  type ToolbarLineTool,
  type ToolbarLineViewItem,
} from '../toolbar-line.js';
import { type LineItem, LinePriority, lineFit, plainItems } from '../toolbar-line-model.js';
import { type LineSubject, LineSubjectMinWidth, subjectPart } from '../toolbar-line-subject.js';
import { ToolbarLinePriorityDemo } from '../_stories/toolbar-line-priority.js';
import type { SelectionAction } from '../../status/selection-summary.js';
import { classes as summaryClasses } from '../../status/_generated/selection-bar.module.css.js';
import type { MenuItem } from '../../components/context-menu/context-menu.js';
import { hover } from '../../testing/gestures.js';

const lineCss = readFileSync(path.resolve(import.meta.dirname, '../_generated/toolbar-line.module.css.ts'), 'utf8');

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

const select: ToolbarLineTool = { id: 'select', icon: 'mouse-pointer-2', label: 'Select' };
const pen: ToolbarLineTool = { id: 'pen', icon: 'pencil', label: 'Pen' };
const shape: ToolbarLineTool = { id: 'shape', icon: 'shapes', label: 'Shape' };
const measure: ToolbarLineTool = { id: 'measure', icon: 'ruler', label: 'Measure' };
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
  hover(el);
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
    const named = [...bar.querySelectorAll(':scope > [role="group"][aria-label]')].map((g) =>
      g.getAttribute('aria-label'),
    );
    expect(named).toEqual(['Pick', 'Draw']);
    expect(bar.querySelectorAll('[data-toolbar-button]')).toHaveLength(4);
    // a block an item; a separator only before a group's first (the named one), over the toolbar's own rule
    expect(lineCss).toMatch(/\[data-elevated\] > \[role="group"\]:not\(\[aria-label\]\):?:before \{\s*content: none/);
  });

  it('a flat list is one group under the tools’ name; loose tools between groups are a group of their own', () => {
    const flat = mountLine({ tools: [select, pen] });
    const groupsOf = (slot: HTMLElement) =>
      [...slot.querySelectorAll('[data-line-segment="tools"] [role="toolbar"] > [role="group"][aria-label]')].map((g) =>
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
        view: [{ id: 'fit', icon: 'maximize', label: 'Fit', run: () => {} }],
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

/** An activity: a measure in progress, its words beside its icons; Done ends it. */
function measuring(when = new State(true)) {
  const items: ToolbarItem[] = [
    { id: 'undo-point', icon: 'undo-2', label: 'Undo the last point', caption: 'Undo point', run: () => {} },
    { id: 'done', icon: 'check', label: 'Done', caption: 'Done', run: () => when.set(false) },
  ];
  const activity: LineActivity = { when, items, label: 'Measuring' };
  return { when, activity };
}

describe('the activity', () => {
  it('drawn after the tools only while it holds something: tools, activity, options, view', () => {
    const { when, activity } = measuring(new State(false));
    const { segments } = mountLine({
      tools: [select, measure],
      activity,
      options: [{ id: 'f', width: 80, view: () => <span>F</span>, row: () => ({ id: 'f', label: 'F' }) }],
      view: [{ id: 'fit', icon: 'maximize', label: 'Fit', run: () => {} }],
    });
    expect(segments()).toEqual(['tools', 'options', 'view']);
    when.set(true);
    flush();
    expect(segments()).toEqual(['tools', 'activity', 'options', 'view']);
    when.set(false);
    flush();
    expect(segments()).toEqual(['tools', 'options', 'view']);
  });

  it('its items with their words; narrow (their icons alone) only once the tools have folded', () => {
    const { activity } = measuring();
    const width = new State(1200);
    const tool = new State<string | undefined>('measure');
    const { slot, line } = mountLine({ tools: [select, pen, shape, measure], tool, activity, width });
    const part = (name: string) => slot.querySelector<HTMLElement>(`[data-fit-part="${name}"]`)!;
    expect(part('activity-full').hidden).toBe(false);
    expect(part('activity-narrow').hidden).toBe(true);
    expect(part('activity-full').textContent).toContain('Undo point');
    expect(named(part('activity-narrow'), 'Done')!.querySelector('[data-tip-part]')).toBeNull();
    // narrower: the tools fold into the one menu first, the activity keeps its words
    width.set(240);
    flush();
    expect(line()!.dataset.fit).toBe('one-menu');
    expect(part('activity-full').hidden).toBe(false);
    width.set(120);
    flush();
    expect(part('activity-full').hidden).toBe(true);
    expect(part('activity-narrow').hidden).toBe(false);
  });

  it('its width taken from the subject: the tools and the view keep their forms as it comes and goes', () => {
    const items = (activity: boolean): LineItem[] => {
      const [tools, ...rest] = plainItems(4, [], 3);
      const subject: LineItem = {
        segment: 'subject',
        priority: LinePriority.subject,
        forms: ['full', 'min', 'icon'],
        widths: [260, 120, 56],
      };
      const act: LineItem = {
        segment: 'activity',
        priority: LinePriority.activity,
        forms: ['full', 'narrow'],
        widths: [150, 56],
      };
      return activity ? [tools, act, subject, ...rest] : [tools, subject, ...rest];
    };
    let compared = 0;
    for (let free = 1600; free >= 360; free -= 10) {
      const fit = (a: boolean) =>
        lineFit({ free, compact: false, chip: 0, viewMenuBelow: 800, items: items(a) }).steps.filter(
          (_, i, all) => i === 0 || i >= all.length - 3,
        );
      // the subject yields before them: while it can, the tools and the view are where they were
      const without = lineFit({ free, compact: false, chip: 0, viewMenuBelow: 800, items: items(false) });
      if (without.steps[1] === 0 && free >= 600) {
        expect(fit(true), `at ${free}`).toEqual(fit(false));
        compared++;
      }
    }
    expect(compared).toBeGreaterThan(50);
    // drawn so: the subject stretches over the room the others leave, the view at the line's end
    expect(lineCss).toMatch(/\[data-stretch\] \{\s*flex: auto/);
    expect(lineCss).toMatch(/-subject \{[^}]*flex: auto/);
    expect(lineCss).toMatch(/-view \{\s*margin-left: auto/);
  });

  it('a focus on it moves to its narrow form as it narrows; ended from the keyboard, to the line’s first button', async () => {
    const { activity } = measuring();
    const width = new State(1200);
    const tool = new State<string | undefined>('measure');
    const { slot } = mountLine({ tools: [select, pen, shape, measure], tool, activity, width });
    const undo = named(slot.querySelector('[data-fit-part="activity-full"]')!, 'Undo point, Undo the last point')!;
    undo.focus();
    width.set(120);
    flush();
    expect(slot.querySelector('[data-fit-part="activity-narrow"]')!.contains(document.activeElement)).toBe(true);
    width.set(1200);
    flush();
    const done = named(slot.querySelector('[data-fit-part="activity-full"]')!, 'Done')!;
    done.focus();
    done.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
    done.click();
    flush();
    await Promise.resolve();
    expect(slot.querySelector('[data-line-segment="activity"]')).toBeNull();
    expect(document.activeElement).toBe(named(slot.querySelector('[data-line-segment="tools"]')!, 'Select'));
  });
});

/** A subject: a selection of `n` items, its words the app's, two actions and its ⋯. */
function selected(n: number) {
  const count = new State(n);
  const ran: string[] = [];
  const actions = new State<readonly SelectionAction[]>([
    { id: 'hide', label: 'Hide', icon: 'eye-off', run: () => ran.push('hide') },
    { id: 'copy', label: 'Copy', icon: 'copy', run: () => ran.push('copy') },
  ]);
  const label = new State(`${n.toLocaleString('en-US')} items in the archive of folder B`);
  // the line's plain prop: its content as the selection bar's, the line draws it
  const subject: LineSubject = { count, label, actions, clear: () => count.set(0), focus: () => {}, onMore: () => {} };
  return { count, label, actions, ran, subject };
}

describe('the subject', () => {
  it('first in the options while something is selected: the selection’s summary with no surface, cut in the middle', () => {
    const { count, subject } = selected(40_000);
    const { slot, segments } = mountLine({ tools: [select, pen], subject, view: [] });
    expect(segments()).toEqual(['tools', 'options']);
    const full = slot.querySelector<HTMLElement>('[data-fit-part="subject-full"]')!;
    expect(full.hidden).toBe(false);
    expect(full.style.minWidth).toBe(`${LineSubjectMinWidth}px`);
    const summary = full.querySelector<HTMLElement>('[role="toolbar"]')!;
    expect(summary.classList.contains(summaryClasses.summary)).toBe(true);
    expect(summary.classList.contains(summaryClasses.bar)).toBe(false);
    // its words whole for a reader, drawn cut in their middle as the room asks
    expect(summary.querySelector('[data-part="focus"]')!.textContent).toBe('40,000 items in the archive of folder B');
    expect(summary.querySelector('[data-part="focus"] [data-tip-part]')).toBeTruthy();
    count.set(0);
    flush();
    expect(segments()).toEqual(['tools']);
  });

  it('its widths measured as its words change: its own (at least `minWidth`), its least, its icon form’s', () => {
    const { label, subject } = selected(40_000);
    const part = createRoot(() => subjectPart(subject));
    const before = part.widths.value;
    expect(before[1]).toBe(LineSubjectMinWidth);
    expect(before[0]).toBeGreaterThan(before[1]);
    expect(before[2]).toBeLessThan(before[1]);
    label.set(`${label.value} and the rest of the drawer`);
    expect(part.widths.value[0]).toBeGreaterThan(before[0]);
  });

  it('narrower, to its least width, then its icon: the count a badge, its menu the actions and Clear', () => {
    const { count, ran, subject } = selected(40_000);
    const width = new State(1400);
    const { slot } = mountLine({ tools: [select, pen], subject, width, viewMenuBelow: 0 });
    const part = (name: string) => slot.querySelector<HTMLElement>(`[data-fit-part="${name}"]`)!;
    expect(part('subject-full').hidden).toBe(false);
    expect(part('subject-icon').hidden).toBe(true);
    width.set(300);
    flush();
    expect(part('subject-full').hidden).toBe(false);
    width.set(200);
    flush();
    expect(part('subject-full').hidden).toBe(true);
    expect(part('subject-icon').hidden).toBe(false);
    const badge = named(part('subject-icon'), '40K, 40,000 items in the archive of folder B')!;
    expect(badge).toBeTruthy();
    press(badge);
    expect(menuText()).toEqual(['Hide', 'Copy', 'Clear the selection']);
    const row = [...document.querySelectorAll<HTMLElement>('[role="menu"] [role^="menuitem"]')];
    row[1].click();
    flush();
    expect(ran).toEqual(['copy']);
    expect(named(part('subject-icon'), 'More for the selection')).toBeTruthy();
    expect(count.value).toBe(40_000);
  });

  it('a focus on it moves to its icon as it folds; cleared from the keyboard, to the line’s first button', async () => {
    const { subject } = selected(12);
    const width = new State(1400);
    const { slot } = mountLine({ tools: [select, pen], subject, width, viewMenuBelow: 0 });
    const clear = named(slot.querySelector('[data-fit-part="subject-full"]')!, 'Clear the selection')!;
    clear.focus();
    width.set(200);
    flush();
    expect(slot.querySelector('[data-fit-part="subject-icon"]')!.contains(document.activeElement)).toBe(true);
    width.set(1400);
    flush();
    const again = named(slot.querySelector('[data-fit-part="subject-full"]')!, 'Clear the selection')!;
    again.focus();
    again.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
    again.click();
    flush();
    await Promise.resolve();
    await Promise.resolve();
    expect(slot.querySelector('[data-fit-part="subject-full"]')).toBeNull();
    expect(document.activeElement).toBe(named(slot.querySelector('[data-line-segment="tools"]')!, 'Select'));
  });
});

describe('compact keeps four', () => {
  const setup = () => {
    const tool = new State<string | undefined>('measure');
    const { activity } = measuring();
    const { subject } = selected(40_000);
    const view = mountLine({
      tools: groups,
      tool,
      onTool: (id) => tool.set(id),
      activity,
      subject,
      options: [{ id: 'f', width: 80, view: () => <span>F</span>, row: () => ({ id: 'f', label: 'Field F' }) }],
      view: [{ id: 'grid', icon: 'layout-grid', label: 'Grid', run: () => {} }],
    });
    return { ...view, tool };
  };
  const shownButtons = (root: Element) =>
    [...root.querySelectorAll<HTMLElement>('button')].filter((b) => !b.closest('[hidden]'));

  it('the active tool, the activity narrow, the subject’s icon with its ⋯; the rest in the View menu', () => {
    const { slot, model, line } = setup();
    const tools = slot.querySelector('[data-line-segment="tools"] [role="toolbar"]')!;
    const segmentButtons = (name: string) =>
      shownButtons(slot.querySelector(`[data-line-segment="${name}"]`)!).map(
        (b) => b.getAttribute('aria-label') ?? b.dataset.tip,
      );
    model.setSize(400, 300);
    flush();
    expect(line()!.dataset.fit).toBe('compact');
    expect(shownButtons(tools).map((b) => b.getAttribute('aria-label'))).toEqual(['Measure']);
    expect(segmentButtons('activity')).toEqual(['Undo the last point', 'Done']);
    expect(segmentButtons('options')).toEqual([
      '40K, 40,000 items in the archive of folder B',
      'More for the selection',
    ]);
    expect(segmentButtons('view')).toEqual(['View']);
    expect((slot.querySelector('[data-line-segment="one"]') as HTMLElement).hidden).toBe(true);
    press(named(slot.querySelector('[data-line-segment="view"]')!, 'View')!);
    expect(menuText()).toEqual(['[Pick]', 'Select', '[Draw]', 'Pen', 'Shape', 'Measure', 'Field F', 'Grid']);
  });

  it('wide again, every item back in its own form', () => {
    const { slot, model, line } = setup();
    model.setSize(400, 300);
    flush();
    model.setSize(1400, 600);
    flush();
    expect(line()!.dataset.fit).not.toBe('compact');
    expect(shownButtons(slot.querySelector('[data-line-segment="tools"]')!)).toHaveLength(4);
    expect((slot.querySelector('[data-fit-part="activity-full"]') as HTMLElement).hidden).toBe(false);
  });

  it('a focus on a tool it does not keep goes to the active one', async () => {
    const { slot, model } = setup();
    named(slot.querySelector('[data-line-segment="tools"]')!, 'Pen')!.focus();
    model.setSize(400, 300);
    flush();
    await Promise.resolve();
    expect(document.activeElement).toBe(named(slot.querySelector('[data-line-segment="tools"]')!, 'Measure'));
  });

  it('with neither an activity nor a subject: one menu, as without kept items', () => {
    const { slot, model, line } = mountLine({ tools: groups, tool: new State<string | undefined>('pen') });
    model.setSize(400, 300);
    flush();
    expect(line()!.dataset.fit).toBe('one-menu');
    expect((slot.querySelector('[data-line-segment="tools"]') as HTMLElement).hidden).toBe(true);
    expect((slot.querySelector('[data-line-segment="one"]') as HTMLElement).hidden).toBe(false);
  });
});

describe('contributions that come and go', () => {
  /** The line's points, each a list modules register into. */
  const points = () => ({
    tools: new Contributions<ToolbarLineTool | LineToolGroup>(),
    options: new Contributions<ToolbarLineOption>(),
    view: new Contributions<ToolbarLineViewItem>(),
    viewRows: new Contributions<MenuItem>(),
  });

  it('a registration adds its items in order and returns its undo, which takes them away (once)', () => {
    const list = new Contributions<string>();
    const a = list.register('a1', 'a2');
    const b = list.register('b');
    expect(list.items.value).toEqual(['a1', 'a2', 'b']);
    a();
    expect(list.items.value).toEqual(['b']);
    a();
    expect(list.items.value).toEqual(['b']);
    b();
    expect(list.items.value).toEqual([]);
  });

  it('a module that registers nothing draws nothing', () => {
    const { slot } = mountLine(points());
    expect(slot.children.length).toBe(0);
  });

  it('a module’s tool group comes with its registration and goes with its undo', () => {
    const p = points();
    const { slot, segments } = mountLine(p);
    const base = p.tools.register({ id: 'pick', label: 'Pick', tools: [select] });
    const module = p.tools.register({ id: 'draw', label: 'Draw', tools: [pen, shape] });
    flush();
    const groupsShown = () =>
      [...slot.querySelectorAll('[data-line-segment="tools"] [role="toolbar"] > [role="group"][aria-label]')].map((g) =>
        g.getAttribute('aria-label'),
      );
    expect(groupsShown()).toEqual(['Pick', 'Draw']);
    module();
    flush();
    expect(groupsShown()).toEqual(['Pick']);
    expect(named(slot, 'Pen')).toBeUndefined();
    base();
    flush();
    expect(segments()).toEqual([]);
    expect(slot.children.length).toBe(0);
  });

  it('a module’s fields, view buttons and View menu rows: drawn while registered, gone with the undo', () => {
    const p = points();
    const { slot, segments } = mountLine(p);
    const field = p.options.register({
      id: 'size',
      width: 80,
      view: () => <span>Size</span>,
      row: () => ({ id: 'size', label: 'Size' }),
    });
    const button = p.view.register({ id: 'grid', icon: 'layout-grid', label: 'Grid', run: () => {} });
    flush();
    expect(segments()).toEqual(['options', 'view']);
    expect(slot.querySelector('[data-field="size"]')).toBeTruthy();
    expect(named(slot, 'Grid')).toBeTruthy();
    // a row of the View menu only: the menu shows with it
    const row = p.viewRows.register({ id: 'axes', label: 'Axes', run: () => {} });
    flush();
    const viewMenu = slot.querySelector<HTMLElement>('[data-fit-part="view-menu"]')!;
    expect(viewMenu.hidden).toBe(false);
    press(named(viewMenu, 'View')!);
    expect(menuText()).toEqual(['Axes']);
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    row();
    flush();
    expect(slot.querySelector<HTMLElement>('[data-fit-part="view-menu"]')!.hidden).toBe(true);
    field();
    button();
    flush();
    expect(slot.children.length).toBe(0);
  });
});

describe('the By priority story', () => {
  it('its width control from 1600 to 360: every item in its own form, then the fields first, then compact', () => {
    const container = document.createElement('div');
    document.body.append(container);
    disposers.push(render(() => <ToolbarLinePriorityDemo width={1600} />, container));
    flush();
    const line = () => container.querySelector<HTMLElement>('[data-msui-toolbar-line]')!;
    const range = container.querySelector<HTMLInputElement>('input[aria-label="Stage width"]')!;
    const setWidth = (w: number) => {
      range.value = String(w);
      range.dispatchEvent(new Event('input', { bubbles: true }));
      flush();
    };
    const hidden = (part: string) => line().querySelector<HTMLElement>(`[data-fit-part="${part}"]`)!.hidden;
    expect(line().dataset.fit).toBe('full');
    expect(container.querySelectorAll('[data-field]')).toHaveLength(2);
    expect(hidden('subject-full')).toBe(false);
    expect(hidden('activity-full')).toBe(false);
    setWidth(700);
    expect(container.querySelectorAll('[data-field]').length).toBeLessThan(2);
    expect(hidden('activity-full')).toBe(false);
    setWidth(360);
    expect(line().dataset.fit).toBe('compact');
    expect(hidden('subject-icon')).toBe(false);
    expect(hidden('activity-narrow')).toBe(false);
  });
});

describe('contributions keep the focus', () => {
  it('an item that stays keeps its button and the focus as others come and go', async () => {
    const tools = new Contributions<ToolbarLineTool | LineToolGroup>();
    const view = new Contributions<ToolbarLineViewItem>();
    const { slot } = mountLine({ tools, view });
    tools.register({ id: 'pick', label: 'Pick', tools: [select] });
    view.register({ id: 'grid', icon: 'layout-grid', label: 'Grid', run: () => {} });
    flush();
    const selectButton = named(slot, 'Select')!;
    const grid = named(slot, 'Grid')!;
    selectButton.focus();
    const draw = tools.register({ id: 'draw', label: 'Draw', tools: [pen] });
    const fit = view.register({ id: 'fit', icon: 'maximize', label: 'Fit', run: () => {} });
    flush();
    await Promise.resolve();
    expect(named(slot, 'Select')).toBe(selectButton);
    expect(named(slot, 'Grid')).toBe(grid);
    expect(document.activeElement).toBe(selectButton);
    grid.focus();
    fit();
    draw();
    flush();
    await Promise.resolve();
    expect(document.activeElement).toBe(grid);
  });

  it('the focused item itself unregistered from the keyboard: the button now at its place takes the focus', async () => {
    const tools = new Contributions<ToolbarLineTool | LineToolGroup>();
    let undo = () => {};
    const { slot } = mountLine({ tools, onTool: (id) => id === 'pen' && undo() });
    tools.register({ id: 'pick', label: 'Pick', tools: [select] });
    undo = tools.register({ id: 'draw', label: 'Draw', tools: [pen] });
    tools.register({ id: 'shapes', label: 'Shapes', tools: [shape] });
    flush();
    const penButton = named(slot, 'Pen')!;
    penButton.focus();
    penButton.click();
    flush();
    await Promise.resolve();
    expect(named(slot, 'Pen')).toBeUndefined();
    // the segment's buttons now: Select, Shape; Pen's place (the second) is Shape's
    expect(document.activeElement).toBe(named(slot, 'Shape'));
  });

  it('the focused item the last of its segment: the line’s first button takes the focus', async () => {
    const view = new Contributions<ToolbarLineViewItem>();
    const { slot } = mountLine({ tools: [select, pen], view });
    const undo = view.register({ id: 'grid', icon: 'layout-grid', label: 'Grid', run: () => {} });
    flush();
    named(slot, 'Grid')!.focus();
    undo();
    flush();
    await Promise.resolve();
    expect(named(slot, 'Grid')).toBeUndefined();
    expect(document.activeElement).toBe(named(slot, 'Select'));
  });

  it('registering one item twice and undoing one leaves the other', () => {
    const list = new Contributions<string>();
    const a = list.register('x');
    list.register('x', 'y');
    a();
    expect(list.items.value).toEqual(['x', 'y']);
  });
});

describe('the review’s cases', () => {
  it('compact with a kept item and one tool not on: the tool is in the View menu', () => {
    const { activity } = measuring();
    const { slot, model, line } = mountLine({ tools: [pen], activity });
    model.setSize(400, 300);
    flush();
    expect(line()!.dataset.fit).toBe('compact');
    const viewMenu = slot.querySelector<HTMLElement>('[data-fit-part="view-menu"]')!;
    expect(viewMenu.hidden).toBe(false);
    press(named(viewMenu, 'View')!);
    expect(menuText()).toEqual(['Pen']);
  });

  it('a view item that outlasts the tools stays on the line beside the one menu, out of its rows', () => {
    const width = new State(1200);
    const { slot, line } = mountLine({
      tools: [select, pen, shape, measure],
      view: [
        { id: 'grid', icon: 'layout-grid', label: 'Grid', run: () => {} },
        { id: 'fit', icon: 'maximize', label: 'Fit', priority: 35, run: () => {} },
      ],
      width,
    });
    // the edges, the one menu's block, a gap, the view's block with Fit alone and its View menu
    width.set(2 * 8 + 36 + 8 + (28 + 72 + 8) + 4);
    flush();
    expect(line()!.dataset.fit).toBe('one-menu');
    const buttons = slot.querySelector<HTMLElement>('[data-fit-part="view-buttons"]')!;
    expect(buttons.hidden).toBe(false);
    expect(named(buttons, 'Fit')!.closest('[hidden]')).toBeNull();
    expect(named(buttons, 'Grid')!.closest('[hidden]')).not.toBeNull();
    press(named(slot.querySelector('[data-line-segment="one"]')!, 'Tools and options')!);
    expect(menuText()).toEqual(['Select', 'Pen', 'Shape', 'Measure', 'Grid']);
  });
});

describe('a tool with a menu', () => {
  const level = () => new State('shape');
  const withMenu = (at: State<string>, extra: Partial<ToolbarLineTool> = {}): ToolbarLineTool => ({
    ...select,
    label: derive(at, (l) => `Select: ${l}`),
    menu: ['shape', 'group'].map((id) => ({
      id,
      label: `Level ${id}`,
      choice: true,
      on: derive(at, (l) => l === id),
      run: () => at.set(id),
    })),
    ...extra,
  });

  it('is the toolbar item’s own: a press chooses the tool, its menu the choice, said by its title and its badge', () => {
    const at = level();
    const tool = new State<string | undefined>('pen');
    const badge = derive(at, (l) => (l === 'shape' ? ('square' as const) : ('layers' as const)));
    const { slot } = mountLine({ tools: [withMenu(at, { badge }), pen], tool, onTool: (id) => tool.set(id) });
    const button = slot.querySelector<HTMLElement>('[data-line-segment="tools"] [data-toolbar-button]')!;
    expect(button.getAttribute('aria-haspopup')).toBe('menu');
    expect(button.getAttribute('aria-label')).toBe('Select: shape');
    expect(button.querySelector('[data-toolbar-badge] svg')).toBeTruthy();
    button.click();
    flush();
    expect(tool.value).toBe('select');
    at.set('group');
    flush();
    expect(button.getAttribute('aria-label')).toBe('Select: group');
  });

  it('folded into the one menu, it is the tool’s submenu, led by the tool itself', () => {
    const at = level();
    const tool = new State<string | undefined>('pen');
    const { slot, model } = mountLine({ tools: [withMenu(at), pen], tool, onTool: (id) => tool.set(id) });
    model.setSize(400, 300);
    flush();
    press(slot.querySelector('[data-line-segment="one"] button')!);
    expect(menuText()).toEqual(['Select: shape', 'Pen']);
    press(document.querySelector('[role="menu"] [role^="menuitem"]')!);
    expect(menuText()).toEqual(['Select: shape', 'Pen', 'Select: shape', 'Level shape', 'Level group']);
    press([...document.querySelectorAll('[role^="menuitem"]')].find((r) => r.textContent === 'Level group')!);
    expect(at.value).toBe('group');
  });

  it('its words are in the fit, and followed as they change: they fold the fields earlier', () => {
    const words = new State('');
    const option: ToolbarLineOption = { id: 'f', width: 100, view: () => <i />, row: () => ({ id: 'f', label: 'F' }) };
    const width = new State(220);
    const { slot } = mountLine({ tools: [withMenu(level(), { caption: words }), pen], options: [option], width });
    const field = () => slot.querySelector('[data-field="f"]');
    expect(field()).toBeTruthy();
    words.set('A level of many words');
    flush();
    expect(field()).toBeNull();
    words.set('');
    flush();
    expect(field()).toBeTruthy();
  });
});

describe('the subject’s empty form', () => {
  const subject = (count: State<number>, width: State<number>): LineSubject => ({
    count,
    clear: () => count.set(0),
    priority: 5,
    empty: {
      view: () => <button type="button">Path</button>,
      width,
      minWidth: 60,
      icon: { id: 'path', icon: 'folder-open', label: 'Where you are', menu: [{ id: 'a', label: 'A' }] },
    },
  });

  it('is in the subject’s place with nothing selected, its own width, and the summary instead while something is', () => {
    const count = new State(0);
    const { slot, segments } = mountLine({ tools: [select], subject: subject(count, new State(200)) });
    expect(segments()).toEqual(['tools', 'options']);
    const full = slot.querySelector<HTMLElement>('[data-fit-part="subject-full"]')!;
    const options = slot.querySelector<HTMLElement>('[data-line-segment="options"]')!;
    expect([full.textContent, full.style.width, full.style.minWidth]).toEqual(['Path', '208px', '68px']);
    expect(options.hasAttribute('data-stretch')).toBe(false);
    count.set(3);
    flush();
    expect(full.textContent).toContain('3');
    expect(full.textContent).not.toContain('Path');
    expect([full.style.width, options.hasAttribute('data-stretch')]).toEqual(['auto', true]);
  });

  it('yields under the subject’s priority, to its least then to its icon with its menu; kept so under compact', () => {
    const count = new State(0);
    const width = new State(400);
    const { slot, model } = mountLine({ tools: [select, pen], subject: subject(count, new State(200)), width });
    const shown = () => slot.querySelector<HTMLElement>('[data-fit-part="subject-icon"]')!.hidden === false;
    expect(shown()).toBe(false);
    width.set(170);
    flush();
    expect(shown()).toBe(false);
    width.set(140);
    flush();
    expect(shown()).toBe(true);
    press(slot.querySelector('[data-fit-part="subject-icon"] button')!);
    expect(menuText()).toEqual(['A']);
    width.set(400);
    model.setSize(400, 300);
    flush();
    expect(shown()).toBe(true);
  });

  it('a focus in the summary, cleared, goes to the empty form in its place', async () => {
    const count = new State(2);
    const { slot } = mountLine({ tools: [select], subject: subject(count, new State(200)) });
    const clear = slot.querySelector<HTMLElement>('[data-fit-part="subject-full"] button:last-of-type')!;
    clear.focus();
    count.set(0);
    flush();
    await Promise.resolve();
    expect(document.activeElement?.textContent).toBe('Path');
  });
});
