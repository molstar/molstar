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
import { type Child, flush, render, Show } from '../../dom/index.js';
import { applyGeneratedSheet } from '../../testing/sheet.js';
import { SlotsDemo, SlotText } from '../_stories/slots.js';
import { Stage, type StageInsets, type StageProps, type StageTool, ToolChip } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { hover } from '../../testing/gestures.js';

const stageModule = path.resolve(import.meta.dirname, '../_generated/stage.module.css.ts');
const css = readFileSync(stageModule, 'utf8');

// The stage's slots (stage §2): every slot keeps to the four-edge insets (the content's rectangle), each slot one line
// that yields by cutting. jsdom lays nothing out: the boxes are the custom properties the stage writes and the rules its
// generated CSS holds.

/**
 * A slot's computed length in px: its value as the cascade gives it (jsdom resolves no `var()` nor `calc()`), each
 * `var()` replaced by the custom property the element inherits, then the sum worked out.
 */
function px(el: HTMLElement, prop: string): number {
  const cs = getComputedStyle(el);
  let v = cs.getPropertyValue(prop);
  // jsdom keeps `inset` whole: its edge's part (top right bottom left, by var()s here)
  const edges = ['top', 'right', 'bottom', 'left'];
  if ((v === '' || v === 'auto') && edges.includes(prop)) {
    const parts = cs.getPropertyValue('inset').match(/var\([^()]*\)|calc\((?:[^()]|\([^()]*\))*\)|\S+/g) ?? [];
    v = parts[edges.indexOf(prop)] ?? v;
  }
  for (let i = 0; i < 20 && v.includes('var('); i++)
    v = v.replace(/var\((--[\w-]+)(?:,\s*([^()]*))?\)/g, (_, name: string, fallback?: string) => {
      const value = cs.getPropertyValue(name).trim();
      return value || fallback || '0px';
    });
  const expr = v.replace(/calc\(/g, '(').replace(/px/g, '');
  if (!/^[\d\s.+\-*/()]+$/.test(expr)) throw new Error(`${prop}: cannot work out ${v}`);
  return evaluate(expr);
}

/** `+ - * /` and parentheses over numbers (a resolved `calc()`), worked out left to right by precedence. */
function evaluate(expr: string): number {
  const tokens = expr.match(/\d+(?:\.\d+)?|[+\-*/()]/g) ?? [];
  let at = 0;
  const grain = (): number => {
    const t = tokens[at++];
    if (t === '(') {
      const v = sum();
      at++;
      return v;
    }
    if (t === '-') return -grain();
    return Number(t);
  };
  const product = (): number => {
    let v = grain();
    while (tokens[at] === '*' || tokens[at] === '/') v = tokens[at++] === '*' ? v * grain() : v / grain();
    return v;
  };
  const sum = (): number => {
    let v = product();
    while (tokens[at] === '+' || tokens[at] === '-') v = tokens[at++] === '+' ? v + product() : v - product();
    return v;
  };
  return sum();
}

/** A top-level rule's body in the generated CSS (its first occurrence). */
function rule(selector: string): string {
  const at = css.indexOf(`\n${selector} {`);
  expect(at, selector).toBeGreaterThanOrEqual(0);
  return css.slice(at, css.indexOf('\n}', at));
}

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
});

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

/** A stage with `props`, or with the slots `slots()` makes in its render scope (a reactive child). */
function mount(props: Partial<StageProps> & { canvas?: Child } = {}, slots?: () => Partial<StageProps>) {
  const model = props.model ?? new StageModel({ empty: false });
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(() => <Stage model={model} canvas={<div />} {...props} {...slots?.()} />, container));
  disposers.push(() => model.dispose());
  return { root: container.querySelector<HTMLElement>('[data-msui-stage]')!, model };
}

const prop = (el: HTMLElement, name: string) => el.style.getPropertyValue(name);

describe('the insets on four edges', () => {
  it('writes each edge and each corner, following a state', () => {
    const insets = new State<StageInsets>({
      top: 40,
      right: 30,
      bottom: 20,
      left: 10,
      bottomLeft: 5,
      bottomRight: 6,
      topRight: 7,
    });
    const { root } = mount({ insets });
    expect(prop(root, '--msui-stage-cover-top-right')).toBe('7px');
    expect(prop(root, '--msui-stage-inset-top')).toBe('40px');
    expect(prop(root, '--msui-stage-inset-right')).toBe('30px');
    expect(prop(root, '--msui-stage-inset-bottom')).toBe('20px');
    expect(prop(root, '--msui-stage-inset-left')).toBe('10px');
    expect(prop(root, '--msui-stage-cover-left')).toBe('5px');
    expect(prop(root, '--msui-stage-cover-right')).toBe('6px');
    insets.set({ left: 220 });
    flush();
    expect(prop(root, '--msui-stage-inset-left')).toBe('220px');
    expect(prop(root, '--msui-stage-inset-top')).toBe('0px');
    expect(prop(root, '--msui-stage-cover-left')).toBe('0px');
  });

  it("a pane's bottom-corner insets alone (shell §2.1) cover only the bottom row's ends", () => {
    const { root } = mount({ insets: { bottomLeft: 120, bottomRight: 96 } });
    expect(prop(root, '--msui-stage-cover-left')).toBe('120px');
    expect(prop(root, '--msui-stage-cover-right')).toBe('96px');
    for (const edge of ['top', 'right', 'bottom', 'left']) expect(prop(root, `--msui-stage-inset-${edge}`)).toBe('0px');
  });

  it('every slot sits inside them: the band, the line, the lead’s line, the bottom row, the overlays, the chip', () => {
    // The stage's styles in the document (jsdom cascades them, but resolves no var() nor calc(): `px` does, from the
    // custom properties the slot inherits), the foundations' two tokens the stage uses.
    disposers.push(applyGeneratedSheet(stageModule));
    const insets = new State<StageInsets>({ top: 40, right: 30, bottom: 20, left: 220, bottomLeft: 5, bottomRight: 6 });
    const tool = new State<StageTool | undefined>({ title: 'Pen', hint: 'Drag to draw' });
    const { root } = mount({ insets }, () => ({
      toolbar: <span data-item="line">line</span>,
      top: <span data-item="band">band</span>,
      lead: <span data-item="lead">lead</span>,
      status: <span data-item="status">status</span>,
      overlays: <ToolChip tool={tool} onDone={() => {}} />,
    }));
    root.style.setProperty('--msui-unit', '4px');
    root.style.setProperty('--msui-space-2', '8px');
    root.style.setProperty('--msui-space-3', '12px');
    const box = (item: string) => root.querySelector(`[data-item="${item}"]`)!.parentElement!;
    const toolbar = box('line');
    const band = root.querySelector<HTMLElement>('.msui-stage-top')!;
    const upper = box('lead').parentElement!;
    const bottom = root.querySelector<HTMLElement>('.msui-stage-bottom')!;
    const overlays = root.querySelector<HTMLElement>('.msui-stage-overlays')!;
    const chip = root.querySelector<HTMLElement>('[data-tool-chip]')!;
    // jsdom has no :has: the toolbar line's room as the stage's rule gives it while the line draws
    root.style.setProperty('--msui-stage-toolbar-room', 'calc(var(--msui-stage-line) + var(--msui-stage-edge))');
    const check = (t: number, r: number, b: number, l: number, coverL: number, coverR: number) => {
      expect([px(toolbar, 'top'), px(toolbar, 'right'), px(toolbar, 'left')], 'the line').toEqual([
        t + 8,
        r + 8,
        l + 8,
      ]);
      expect(px(toolbar, 'height')).toBe(36);
      expect([px(band, 'top'), px(band, 'right'), px(band, 'left')], 'the band').toEqual([t + 44, r, l]);
      expect([px(upper, 'top'), px(upper, 'right'), px(upper, 'bottom'), px(upper, 'left')], "the lead's line").toEqual(
        [t + 52, r + 8, b + 16, l + 8],
      );
      expect([px(bottom, 'right'), px(bottom, 'bottom'), px(bottom, 'left')], 'the bottom row').toEqual([
        r + 8 + coverR,
        b + 8,
        l + 8 + coverL,
      ]);
      expect([px(overlays, 'top'), px(overlays, 'right'), px(overlays, 'bottom'), px(overlays, 'left')]).toEqual([
        t,
        r,
        b,
        l,
      ]);
      // the chip over the canvas: below the line in the overlays (themselves inside the insets), centred in them
      expect(px(chip, 'top')).toBe(44 + 12);
      expect(getComputedStyle(chip).left).toBe('50%');
      expect(getComputedStyle(chip).transform).toBe('translateX(-50%)');
    };
    check(40, 30, 20, 220, 5, 6);
    insets.set({ left: 28 });
    flush();
    check(0, 0, 0, 28, 0, 0);
  });
});

describe('the top-right column and the bottom row', () => {
  it('the lead’s line ends above the bottom row (its height measured): a tall column scrolls before reaching it', () => {
    disposers.push(applyGeneratedSheet(stageModule));
    const observed = new Map<Element, ResizeObserverCallback>();
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(readonly fn: ResizeObserverCallback) {}
        observe(el: Element) {
          observed.set(el, this.fn);
        }
        unobserve() {}
        disconnect() {}
      },
    );
    const { root } = mount({ insets: { bottom: 20 } }, () => ({
      topRight: <span data-item="tall">legend</span>,
      corner: <span data-item="corner">tools</span>,
    }));
    root.style.setProperty('--msui-space-2', '8px');
    const bottom = root.querySelector<HTMLElement>('.msui-stage-bottom')!;
    const fn = observed.get(bottom)!;
    expect(fn).toBeDefined();
    fn([{ contentRect: { width: 600, height: 48 } } as unknown as ResizeObserverEntry], {} as ResizeObserver);
    expect(root.style.getPropertyValue('--msui-stage-bottom-height')).toBe('48px');
    const upper = root.querySelector('[data-item="tall"]')!.closest<HTMLElement>('.msui-stage-upper')!;
    expect(px(upper, 'bottom')).toBe(20 + 8 + 48 + 8);
    const column = rule('.msui-stage-topRight');
    expect(column).toMatch(/max-height: 100%/);
    expect(root.querySelector('.msui-stage-topRight')!.getAttribute('data-axis')).toBe('y');
  });

  it('the bottom row stays down: the corner’s toolbar keeps its place as a row slot and a notice show and go', () => {
    disposers.push(applyGeneratedSheet(stageModule));
    const notice = new State(false);
    const { root, model } = mount({ insets: { bottom: 20, right: 30 } }, () => ({
      status: <Show when={notice}>{() => <span data-item="notice">Selection cleared · Restore</span>}</Show>,
      row: { selection: () => <span data-item="selection">3 beads</span> },
      corner: <span data-item="corner">tools</span>,
    }));
    root.style.setProperty('--msui-space-2', '8px');
    // compact: the status on a row of its own above the corner (the narrow stage where a lift used to start)
    model.setSize(380, 400);
    flush();
    expect(root.hasAttribute('data-compact')).toBe(true);
    const bottom = root.querySelector<HTMLElement>('.msui-stage-bottom')!;
    const tools = root.querySelector('[data-item="corner"]')!.parentElement!;
    const place = () => ({
      bottom: px(bottom, 'bottom'),
      right: px(bottom, 'right'),
      lift: root.style.cssText.includes('lift'),
      tools: tools.isConnected && tools.parentElement === root.querySelector('.msui-stage-corner'),
    });
    const at = { bottom: 20 + 8, right: 30 + 8, lift: false, tools: true };
    expect(place()).toEqual(at);
    for (const shown of [true, false]) {
      model.showInRow('selection', shown);
      flush();
      expect(root.querySelector('[data-item="selection"]') !== null).toBe(shown);
      expect(place(), `the row slot ${shown ? 'shown' : 'gone'}`).toEqual(at);
      notice.set(shown);
      flush();
      expect(root.querySelector('[data-item="notice"]') !== null).toBe(shown);
      expect(place(), `the notice ${shown ? 'shown' : 'gone'}`).toEqual(at);
    }
    // the rules take no lift: the row on the stage's bottom edge, the lead's line ending above the row's height alone
    expect(rule('.msui-stage-bottom')).toMatch(
      /bottom: calc\(var\(--msui-stage-edge\) \+ var\(--msui-stage-inset-bottom\)\);/,
    );
    expect(css).not.toMatch(/lift/);
  });
});

describe('the slots one line each', () => {
  const narrow = () => {
    const model = new StageModel({ empty: false });
    model.showInRow('a', true);
    model.showInRow('b', true);
    const view = mount({
      model,
      toolbar: <span data-item="toolbar">line</span>,
      top: <span data-item="top">band</span>,
      lead: [<span data-item="lead">lead one</span>, <span data-item="lead2">lead two</span>],
      topRight: <span data-item="top-right">legend</span>,
      status: <span data-item="status">a long message</span>,
      row: { a: () => <span data-item="a">first</span>, b: () => <span data-item="b">second</span> },
      corner: <span data-item="corner">tools</span>,
      overlays: <span data-item="overlay">chip</span>,
    });
    model.setSize(360, 300);
    flush();
    return view;
  };
  const slotOf = (root: HTMLElement, item: string) => root.querySelector(`[data-item="${item}"]`)!.parentElement!;
  const line = (el: Element) => el.classList.contains('msui-stage-line');

  it('at a narrow width each slot is one line that cuts: the toolbar, the status, the row slots; the lead stacks', () => {
    const { root } = narrow();
    expect(root.hasAttribute('data-compact')).toBe(true);
    for (const item of ['toolbar', 'status', 'a']) expect(line(slotOf(root, item)), item).toBe(true);
    // the lead stacks its items (a column, as an app's deck over its bar), each one line cut on its own
    expect(line(slotOf(root, 'lead'))).toBe(false);
    expect(slotOf(root, 'lead2')).toBe(slotOf(root, 'lead'));
    const lead = rule('.msui-stage-lead');
    expect(lead).toMatch(/display: grid/);
    expect(lead).toMatch(/grid-template-columns: minmax\(0, auto\)/);
    const leadItem = /:where\(\.msui-stage-lead\) > \* \{([^}]*)\}/.exec(css)?.[1] ?? '';
    expect(leadItem).toMatch(/white-space: nowrap/);
    expect(leadItem).toMatch(/text-overflow: ellipsis/);
    expect(leadItem).toMatch(/max-width: 100%/);
    // the row's two slots on their one line
    expect(slotOf(root, 'b')).toBe(slotOf(root, 'a'));
    // the corner and the top-right column never cut
    for (const item of ['corner', 'top-right']) expect(line(slotOf(root, item)), item).toBe(false);
    // the lead shares its line with the top-right column
    expect(slotOf(root, 'lead').parentElement).toBe(root.querySelector('.msui-stage-topRight')!.parentElement);
  });

  it('a line never wraps: its items clip with an ellipsis, the first yielding first; the corner never yields', () => {
    const lineRule = /:where\(\.msui-stage-line\) \{([^}]*)\}/.exec(css)?.[1] ?? '';
    expect(lineRule).toMatch(/flex-wrap: nowrap/);
    expect(lineRule).toMatch(/overflow: clip/);
    expect(lineRule).toMatch(/white-space: nowrap/);
    const item = /:where\(\.msui-stage-line\) > \* \{([^}]*)\}/.exec(css)?.[1] ?? '';
    expect(item).toMatch(/min-width: 0/);
    expect(item).toMatch(/text-overflow: ellipsis/);
    expect(css).toMatch(/:where\(\.msui-stage-line\) > :where\(:not\(:last-child\)\) \{\s*flex-shrink: 1000/);
    expect(rule('.msui-stage-tools')).toMatch(/flex: none/);
    // the row no longer wraps above the toolbar, the status no longer onto a second line
    expect(rule('.msui-stage-row')).not.toMatch(/wrap/);
    expect(rule('.msui-stage-status')).not.toMatch(/flex-wrap/);
    // the top-right column scrolls in its column, never cut, and the lead yields to it
    const topRight = rule('.msui-stage-topRight');
    expect(topRight).toMatch(/flex: none/);
    expect(topRight).toMatch(/max-height: 100%/);
    expect(rule('.msui-stage-lead')).toMatch(/flex: 0 (1 )?auto/);
  });

  it('the toolbar line sits on the insets, and the chrome under it starts past it while it draws anything', () => {
    const toolbar = rule('.msui-stage-toolbar');
    expect(toolbar).toMatch(/top: calc\(var\(--msui-stage-inset-top\) \+ var\(--msui-stage-edge\)\)/);
    expect(toolbar).toMatch(/height: var\(--msui-stage-line\)/);
    expect(rule('.msui-stage-stage')).toMatch(/--msui-stage-line: calc\(9 \* var\(--msui-unit\)\)/);
    expect(css).toMatch(
      /\.msui-stage-stage:has\( ?> \.msui-stage-ink > \.msui-stage-toolbar > \*\) \{\s*--msui-stage-toolbar-room: calc\(var\(--msui-stage-line\) \+ var\(--msui-stage-edge\)\)/,
    );
    // the chip over the canvas too
    expect(rule('.msui-stage-hint')).toMatch(/--msui-stage-toolbar-room/);
  });

  it('a cut item shows its whole text on hover: marked as the pointer comes, unless it names itself', () => {
    const { root } = narrow();
    const over = (el: Element) => el.dispatchEvent(new Event('pointerover', { bubbles: true }));
    const status = root.querySelector('[data-item="status"]')!;
    over(status);
    expect(status.hasAttribute('data-tip-overflow')).toBe(true);
    const titled = root.querySelector('[data-item="a"]')!;
    titled.setAttribute('title', 'first, whole');
    over(titled);
    expect(titled.hasAttribute('data-tip-overflow')).toBe(false);
    const corner = root.querySelector('[data-item="corner"]')!;
    over(corner);
    expect(corner.hasAttribute('data-tip-overflow')).toBe(false);
    // a lead item, cut on its own
    const lead = root.querySelector('[data-item="lead2"]')!;
    over(lead);
    expect(lead.hasAttribute('data-tip-overflow')).toBe(true);
  });
});

describe('the Slots story', () => {
  it('every slot of the story on its line, the corner on none; the row slots follow their toggle', () => {
    const container = document.createElement('div');
    document.body.append(container);
    disposers.push(render(() => <SlotsDemo width={480} />, container));
    const slot = (id: string) => container.querySelector<HTMLElement>(`[data-slot="${id}"]`);
    for (const id of ['toolbar', 'lead', 'status', 'rowA', 'rowB'] as const) {
      expect(slot(id)?.textContent).toBe(SlotText[id]);
      const cutBy = id === 'lead' ? 'msui-stage-lead' : 'msui-stage-line';
      expect(slot(id)?.parentElement?.classList.contains(cutBy), id).toBe(true);
    }
    expect(slot('corner')?.closest('.msui-stage-line')).toBeNull();
    const rows = [...container.querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Row slots')!;
    rows.click();
    flush();
    expect(slot('rowA')).toBeNull();
    expect(slot('rowB')).toBeNull();
  });

  it('Narrow (360 px): a cut pill shows its whole text on hover, the tip wrapping, never cut itself', () => {
    vi.useFakeTimers();
    const container = document.createElement('div');
    document.body.append(container);
    disposers.push(render(() => <SlotsDemo width={360} />, container));
    flush();
    const status = container.querySelector<HTMLElement>('[data-slot="status"]')!;
    // jsdom has no layout: the pill is cut by its line
    Object.defineProperty(status, 'scrollWidth', { value: 453 });
    Object.defineProperty(status, 'clientWidth', { value: 344 });
    hover(status);
    vi.advanceTimersByTime(1000);
    const tip = container.querySelector<HTMLElement>('[role="tooltip"]')!;
    expect(tip.hidden).toBe(false);
    expect(tip.textContent).toBe(SlotText.status);
    // its own text, whole: the tip of a cut item wraps (the tooltip layer's `overflow` kind), no ellipsis of its own
    expect(tip.dataset.kind).toBe('overflow');
    const tooltipCss = readFileSync(
      path.resolve(import.meta.dirname, '../../components/tooltip/_generated/tooltip.module.css.ts'),
      'utf8',
    );
    const at = tooltipCss.indexOf('.msui-tooltip-tooltip[data-kind="overflow"] {');
    expect(at).toBeGreaterThan(0);
    const rule = tooltipCss.slice(at, tooltipCss.indexOf('}', at));
    expect(rule).toMatch(/white-space: normal/);
    expect(rule).toMatch(/text-overflow: clip/);
    // never past the window's bottom: a text taller than it is clamped inside it
    expect(rule).toMatch(/max-height: var\(--msui-float-height/);
    expect(rule).toMatch(/overflow: hidden/);
    vi.useRealTimers();
  });
});
