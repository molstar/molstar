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
import { Icon } from '../../components/icon/icon.js';
import { createRoot, flush, render } from '../../dom/index.js';
import { ToolbarLineDemo, WidthStep } from '../_stories/toolbar-line.js';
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
    [...slot.querySelectorAll<HTMLElement>('[data-line-segment]:not([hidden])')].map((s) => s.dataset.lineSegment);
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
    expect(/\.msui-stage-toolbar-line-chip[^{]*\{[^}]*flex: none/.test(lineCss)).toBe(true);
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

/** A press as a browser sends it. */
function press(el: Element) {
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

/** The open menu's rows: their text and role. */
const menuRows = () =>
  [...document.querySelectorAll<HTMLElement>('[role="menu"] [role^="menuitem"]')].map((r) => r.textContent?.trim());
const menuRow = (label: string) =>
  [...document.querySelectorAll<HTMLElement>('[role="menu"] [role^="menuitem"]')].find(
    (r) => r.textContent?.trim() === label,
  )!;

describe('the three fits', () => {
  const five = () => lineOptions([92, 100, 116, 104, 92]);
  const setup = (free: number, viewMenuBelow?: number) => {
    const width = new State(free);
    const tool = new State<string | undefined>('pen');
    const view = mount({
      tools: lineTools,
      tool,
      onTool: (id) => tool.set(id),
      options: five(),
      view: lineView(),
      width,
      ...(viewMenuBelow === undefined ? {} : { viewMenuBelow }),
    });
    return { ...view, width, tool };
  };
  const fields = (slot: HTMLElement) => slot.querySelectorAll('[data-field]').length;

  it('full: every segment, every field the room allows, the view as its buttons', () => {
    const { slot, segments } = setup(1400);
    expect(segments()).toEqual(['tools', 'options', 'view']);
    expect(fields(slot)).toBe(5);
    expect(named(slot.querySelector('[data-line-segment="view"]')!, 'Grid')).toBeTruthy();
  });

  it('the options shrink first: the rest under their ⋯, its menu the fields left out', () => {
    const { slot, width } = setup(1400, 600);
    width.set(640);
    flush();
    const shown = fields(slot);
    expect(shown).toBeGreaterThan(0);
    expect(shown).toBeLessThan(5);
    // still full: the view keeps its buttons
    expect(named(slot.querySelector('[data-line-segment="view"]')!, 'Grid')).toBeTruthy();
    press(named(slot, `${5 - shown} more options`)!);
    expect(menuRows()).toEqual(Array.from({ length: 5 - shown }, (_, i) => `Field ${shown + i}`));
  });

  it('below `viewMenuBelow` the view segment is one "View" menu of its rows', () => {
    const { slot, width } = setup(1400);
    width.set(799);
    flush();
    const view = slot.querySelector('[data-line-segment="view"]')!;
    expect(view.querySelectorAll(':not([hidden]) > [role="toolbar"] button')).toHaveLength(1);
    press(named(view, 'View')!);
    expect(menuRows()).toEqual(['Grid', 'Zoom to fit']);
    expect(menuRow('Grid').getAttribute('aria-checked')).toBe('true');
  });

  it('compact: the line is one menu, its face the active tool’s icon; the tools a choice, the options, the view', () => {
    const { slot, model, tool } = setup(1400);
    model.setSize(400, 300);
    flush();
    expect(slot.querySelector('[data-line-segment="tools"]')!.hidden).toBe(true);
    const one = slot.querySelector<HTMLElement>('[data-line-segment="one"]')!;
    expect(one.hidden).toBe(false);
    const button = named(one, 'Tools and options')!;
    let pen = '';
    createRoot((dispose) => {
      pen = (Icon({ name: 'pencil' }) as Element).innerHTML;
      dispose();
    });
    expect(button.querySelector('svg')!.innerHTML).toBe(pen);
    press(button);
    expect(menuRows()).toEqual([
      'Select',
      'Pen',
      'Text',
      'Field 0',
      'Field 1',
      'Field 2',
      'Field 3',
      'Field 4',
      'Grid',
      'Zoom to fit',
    ]);
    expect(menuRow('Pen').getAttribute('role')).toBe('menuitemradio');
    expect(menuRow('Pen').getAttribute('aria-checked')).toBe('true');
    expect(menuRow('Text').getAttribute('aria-disabled')).toBe('true');
    menuRow('Select').click();
    flush();
    expect(tool.value).toBe('select');
  });

  it('the chip never yields: it stays on the line in every fit', () => {
    const width = new State(1400);
    const chip = new State<StageTool | undefined>({ title: 'Pen', hint: 'Drag to draw a line' });
    const { slot, model } = mount({
      tools: lineTools,
      options: five(),
      view: lineView(),
      width,
      chip: { tool: chip, onDone: () => {} },
    });
    for (const w of [1400, 820, 700]) {
      width.set(w);
      flush();
      expect(slot.querySelector('[data-line-segment="chip"] [data-tool-chip]'), String(w)).not.toBeNull();
    }
    model.setSize(400, 300);
    flush();
    expect(slot.querySelector('[data-line-segment="chip"] [data-tool-chip]')).not.toBeNull();
  });
});

describe('the narrow line’s menus (500 px): rows that can run read as enabled', () => {
  const toolbarCss = readFileSync(
    path.resolve(import.meta.dirname, '../../components/toolbar/_generated/toolbar.module.css.ts'),
    'utf8',
  );
  /** A top-level rule's own declarations (before its first nested rule). */
  const own = (selector: string) => {
    const at = toolbarCss.indexOf('{', toolbarCss.indexOf(`\n${selector} {`));
    const body = toolbarCss.slice(at, toolbarCss.indexOf('}', at));
    return body.slice(0, body.search(/\n\s*(&|\[|\.)[^\n]*\{/) >>> 0);
  };

  it('the ⋯ and View rows not greyed, in the menu’s ink (never the disabled one); a toggle’s check shown', () => {
    const container = document.createElement('div');
    document.body.append(container);
    disposers.push(render(() => <ToolbarLineDemo width={500} />, container));
    flush();
    const line = container.querySelector<HTMLElement>('[data-msui-toolbar-line]')!;
    expect(line.dataset.fit).toBe('view-menu');
    press(named(line, 'View')!);
    expect(menuRows()).toEqual(['Grid', 'Snap', 'Zoom to fit']);
    for (const r of ['Grid', 'Snap', 'Zoom to fit']) expect(menuRow(r).getAttribute('aria-disabled'), r).toBeNull();
    // a toggle on shows its check (the end column's check visible while checked)
    expect(menuRow('Grid').getAttribute('aria-checked')).toBe('true');
    expect(menuRow('Grid').querySelector('.msui-toolbar-end > .msui-toolbar-check')).not.toBeNull();
    expect(menuRow('Snap').getAttribute('aria-checked')).toBe('false');
    for (const el of document.querySelectorAll('[role="menu"]')) el.remove();
    const more = [...line.querySelectorAll('button')].find((b) =>
      /more options/.test(b.getAttribute('aria-label') ?? ''),
    )!;
    press(more);
    expect(menuRows().length).toBeGreaterThan(0);
    for (const r of menuRows()) expect(menuRow(r!).getAttribute('aria-disabled'), r).toBeNull();
    // a row that can run takes the menu's text ink; only a refused one the subtle (disabled) ink
    const row = own('.msui-toolbar-row');
    expect(row).toMatch(/color: var\(--msui-text\);/);
    expect(row).not.toMatch(/--msui-text-(muted|subtle)/);
    expect(toolbarCss).toMatch(
      /&\[aria-disabled="true"\] \{\s*cursor: default;\s*color: var\(--msui-text-subtle\)|&\[aria-disabled="true"\] \{\s*color: var\(--msui-text-subtle\)/,
    );
    for (const el of document.querySelectorAll('[role="menu"]')) el.remove();
  });
});

describe('the line is never marked as cut', () => {
  it('a pointer over the line marks neither the line nor its segments `data-tip-overflow` (it fits, it never cuts)', () => {
    const { slot } = mount({ tools: lineTools, options: lineOptions() });
    const pen = named(slot, 'Pen')!;
    pen.dispatchEvent(new Event('pointerover', { bubbles: true }));
    slot.querySelector('[data-field]')!.dispatchEvent(new Event('pointerover', { bubbles: true }));
    expect(slot.querySelectorAll('[data-tip-overflow]')).toHaveLength(0);
  });
});

describe('the focus across fits', () => {
  const visibleFocus = () => {
    const a = document.activeElement as HTMLElement | null;
    return !!a && a !== document.body && a.isConnected && !a.closest('[hidden]');
  };

  it('a focused tool stays the same button from full to the View menu, and goes to the one menu at compact', () => {
    const width = new State(1400);
    const { slot, model } = mount({ tools: lineTools, options: lineOptions(), view: lineView(), width });
    const pen = named(slot.querySelector('[data-line-segment="tools"]')!, 'Pen')!;
    pen.focus();
    width.set(799);
    flush();
    expect(slot.querySelector('[data-msui-toolbar-line]')!.getAttribute('data-fit')).toBe('view-menu');
    expect(document.activeElement).toBe(pen);
    model.setSize(400, 300);
    flush();
    expect(visibleFocus()).toBe(true);
    expect(document.activeElement).toBe(named(slot.querySelector('[data-line-segment="one"]')!, 'Tools and options'));
    model.setSize(1400, 600);
    flush();
    expect(visibleFocus()).toBe(true);
    expect(slot.querySelector('[data-line-segment="tools"]')!.contains(document.activeElement)).toBe(true);
  });

  it('a focused view button hands the focus to the View menu; the ⋯ keeps it as its count changes', () => {
    const width = new State(1400);
    const { slot } = mount({
      tools: lineTools,
      options: lineOptions([92, 100, 116, 104, 92]),
      view: lineView(),
      width,
      viewMenuBelow: 600,
    });
    named(slot.querySelector('[data-line-segment="view"]')!, 'Grid')!.focus();
    width.set(599);
    flush();
    expect(visibleFocus()).toBe(true);
    expect(document.activeElement).toBe(named(slot.querySelector('[data-fit-part="view-menu"]')!, 'View'));
    width.set(640);
    flush();
    const more = [...slot.querySelectorAll<HTMLElement>('[data-line-segment="options"] button')].find((b) =>
      b.getAttribute('aria-label')?.endsWith('more options'),
    )!;
    more.focus();
    const before = more.getAttribute('aria-label');
    width.set(700);
    flush();
    expect(document.activeElement).toBe(more);
    expect(more.getAttribute('aria-label')).not.toBe(before);
  });
});

describe('the free rectangle', () => {
  it('follows it as a docked column folds: the slot on the insets, the fit on the free width', () => {
    const model = new StageModel({ empty: false });
    const insets = new State({ left: 220 });
    const free = new State(1120 - 220);
    const container = document.createElement('div');
    document.body.append(container);
    disposers.push(
      render(
        () => (
          <Stage
            model={model}
            canvas={<div />}
            insets={insets}
            toolbar={
              <ToolbarLine
                stage={model}
                tools={lineTools}
                options={lineOptions([92, 100, 116, 104, 92])}
                view={lineView()}
                width={free}
              />
            }
          />
        ),
        container,
      ),
    );
    disposers.push(() => model.dispose());
    flush();
    const root = container.querySelector<HTMLElement>('[data-msui-stage]')!;
    const line = () => root.querySelector<HTMLElement>('[data-msui-toolbar-line]')!;
    // the slot keeps `--msui-stage-edge` in from the insets (its rule: stage-slots.test)
    expect(root.style.getPropertyValue('--msui-stage-inset-left')).toBe('220px');
    expect(line().dataset.fit).toBe('full');
    // the column folds to its 28 px edge: the line moves with it and has more room
    insets.set({ left: 28 });
    free.set(1120 - 28);
    flush();
    expect(root.style.getPropertyValue('--msui-stage-inset-left')).toBe('28px');
    expect(line().dataset.fit).toBe('full');
    // a wider column: below 800 of free width, the View menu
    insets.set({ left: 340 });
    free.set(1120 - 340);
    flush();
    expect(line().dataset.fit).toBe('view-menu');
  });
});

describe('the ToolbarLine story', () => {
  it('its width control through the real keymap: [ and ] step the stage, the fit follows (full, View menu, one menu)', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    disposers.push(render(() => <ToolbarLineDemo width={1040} />, container));
    flush();
    const line = () => container.querySelector<HTMLElement>('[data-msui-toolbar-line]')!;
    const chipToggle = [...container.querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Chip')!;
    // a key's command runs in the manager's queue: each press waited on
    const key = async (k: string, times: number) => {
      for (let i = 0; i < times; i++) {
        const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true });
        chipToggle.dispatchEvent(e);
        expect(e.defaultPrevented, k).toBe(true);
        await new Promise((r) => setTimeout(r));
      }
      flush();
    };
    expect(line().dataset.fit).toBe('full');
    await key('[', Math.ceil((1040 - 799) / WidthStep));
    expect(line().dataset.fit).toBe('view-menu');
    await key('[', Math.ceil((1040 - 479) / WidthStep) - Math.ceil((1040 - 799) / WidthStep));
    expect(line().dataset.fit).toBe('one-menu');
    await key(']', 20);
    expect(line().dataset.fit).toBe('full');
  });

  it('Escape ends the tool through the real keymap, as the chip’s Esc says: from the canvas a press focuses', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    disposers.push(render(() => <ToolbarLineDemo width={1040} />, container));
    flush();
    const chip = () => container.querySelector('[data-tool-chip]');
    const pressed = () => container.querySelector('[data-line-segment="tools"] [aria-pressed="true"]');
    expect(chip()?.querySelector('kbd')?.textContent).toBe('Esc');
    expect(pressed()?.getAttribute('aria-label') ?? pressed()?.getAttribute('data-tip')).toBe('Pen');
    // a click on the scene focuses its box (a focusable group), so the key reaches the story's keymap
    const canvas = container.querySelector<HTMLElement>('[data-msui-stage-canvas]')!;
    expect(canvas.tabIndex).toBe(0);
    canvas.focus();
    const e = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
    canvas.dispatchEvent(e);
    expect(e.defaultPrevented).toBe(true);
    await new Promise((r) => setTimeout(r));
    flush();
    expect(chip()).toBeNull();
    expect(pressed()?.getAttribute('aria-label') ?? pressed()?.getAttribute('data-tip')).toBe('Select');
    // with no tool on, Escape is not the story's: the key goes on (a menu's, the page's)
    const again = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
    canvas.dispatchEvent(again);
    expect(again.defaultPrevented).toBe(false);
  });
});

describe('the idle hide', () => {
  afterEach(() => {
    vi.useRealTimers();
  });
  const idleLine = (idleHideMs?: number) => {
    const view = mount({ tools: lineTools, ...(idleHideMs === undefined ? {} : { idleHideMs }) });
    const line = () => view.slot.querySelector<HTMLElement>('[data-msui-toolbar-line]')!;
    const stage = view.container.querySelector<HTMLElement>('[data-msui-stage]')!;
    return { ...view, line, stage };
  };

  it('off by default: the segments never hide', async () => {
    vi.useFakeTimers();
    const { line } = idleLine();
    await vi.advanceTimersByTimeAsync(60_000);
    flush();
    expect(line().hasAttribute('data-idle')).toBe(false);
  });

  it('after `idleHideMs` the segments fade and take no pointer; a move, a press or a key over the stage brings them back', async () => {
    vi.useFakeTimers();
    const { line, stage } = idleLine(2000);
    await vi.advanceTimersByTimeAsync(2500);
    flush();
    expect(line().hasAttribute('data-idle')).toBe(true);
    stage.dispatchEvent(new Event('pointermove', { bubbles: true }));
    flush();
    expect(line().hasAttribute('data-idle')).toBe(false);
    await vi.advanceTimersByTimeAsync(2500);
    flush();
    expect(line().hasAttribute('data-idle')).toBe(true);
    stage.querySelector('[data-msui-stage-canvas]')!.dispatchEvent(new KeyboardEvent('keydown', { bubbles: true }));
    flush();
    expect(line().hasAttribute('data-idle')).toBe(false);
    // the styles: hidden while idle, unless the focus is in the line; shown under reduced motion
    expect(lineCss).toMatch(
      /\.msui-stage-toolbar-line-line\[data-idle\]:not\(:focus-within\) \.msui-stage-toolbar-line-segment \{[^}]*opacity: 0[^}]*pointer-events: none/,
    );
    expect(lineCss).toMatch(/prefers-reduced-motion: reduce[^@]*opacity: 1/);
  });

  it('never under reduced motion', async () => {
    vi.stubGlobal('matchMedia', () => ({ matches: true, addEventListener() {}, removeEventListener() {} }));
    vi.useFakeTimers();
    const { line } = idleLine(2000);
    await vi.advanceTimersByTimeAsync(10_000);
    flush();
    expect(line().hasAttribute('data-idle')).toBe(false);
  });
});
