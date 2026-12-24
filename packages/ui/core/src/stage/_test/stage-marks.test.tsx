/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage's chrome told out and its marks layer (stage §2, A marks layer).

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { type Child, flush, render } from '../../dom/index.js';
import { state } from '../../state.js';
import { Stage, type StageChrome, type StageProps } from '../stage.js';
import { StageModel } from '../stage-model.js';

const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/stage.module.css.ts'), 'utf8');

/** jsdom has no ResizeObserver: a stub keeping the observers by element. */
const observers = new Map<Element, Set<ResizeObserverCallback>>();
function resize(el: Element, height: number, width = 800) {
  const entry = { target: el, contentRect: { width, height } } as unknown as ResizeObserverEntry;
  for (const fn of [...(observers.get(el) ?? [])]) fn([entry], {} as ResizeObserver);
  flush();
}
beforeEach(() => {
  observers.clear();
  class Stub {
    readonly #fn: ResizeObserverCallback;
    constructor(fn: ResizeObserverCallback) {
      this.#fn = fn;
    }
    observe(el: Element) {
      let s = observers.get(el);
      if (!s) observers.set(el, (s = new Set()));
      s.add(this.#fn);
    }
    unobserve() {}
    disconnect() {
      for (const s of observers.values()) s.delete(this.#fn);
    }
  }
  vi.stubGlobal('ResizeObserver', Stub);
});

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.replaceChildren();
});

function mount(props: Partial<StageProps> & { extra?: Child } = {}) {
  const model = new StageModel();
  const el = document.createElement('div');
  document.body.append(el);
  dispose = render(() => <Stage model={model} canvas={<canvas data-test-canvas="" />} {...props} />, el);
  flush();
  return { model, el, q: <T extends Element = HTMLElement>(s: string) => el.querySelector<T>(s) };
}

/** The bottom row: the status slot's parent (the status a `data-status` span). */
const bottomRow = (q: (s: string) => HTMLElement | null) => q('[data-status]')!.parentElement!.parentElement!;

describe('the stage’s chrome told out', () => {
  it('its line and its bottom row, each with its edge; 0 while one draws nothing; told when it changed', () => {
    const told: StageChrome[] = [];
    const { q } = mount({ toolbar: <div data-line="">line</div>, onStageChrome: (c) => told.push(c) });
    resize(q('[data-msui-stage-toolbar]')!, 36);
    expect(told.at(-1)).toEqual({ top: 44, bottom: 0 });
    const n = told.length;
    resize(q('[data-msui-stage-toolbar]')!, 36);
    expect(told.length).toBe(n);
  });

  it('the bottom row’s height with its edge; a line that draws nothing takes none', () => {
    const told: StageChrome[] = [];
    const { q } = mount({ toolbar: [], status: <span data-status="">Ready</span>, onStageChrome: (c) => told.push(c) });
    resize(q('[data-msui-stage-toolbar]')!, 36);
    resize(bottomRow(q), 28);
    expect(told.at(-1)).toEqual({ top: 0, bottom: 36 });
  });
});

describe('the marks layer', () => {
  it('lies over the canvas and under every chrome slot', () => {
    const { q } = mount({
      marks: <svg data-mark="" />,
      toolbar: <div data-line="">line</div>,
      status: <span data-status="">Ready</span>,
      overlays: <div data-overlay="" />,
    });
    const marks = q('[data-msui-stage-marks]')!;
    expect(marks.querySelector('[data-mark]')).not.toBeNull();
    const canvas = q('[data-msui-stage-canvas]')!;
    // after the canvas in the page's order, before every slot of the chrome (each later paints over it)
    expect(canvas.compareDocumentPosition(marks) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
    for (const slot of q('[data-msui-stage]')!.querySelectorAll('[data-stage-chrome]'))
      expect(marks.compareDocumentPosition(slot) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
    // not a chrome slot: the docking guides do not keep clear of the marks
    expect(marks.hasAttribute('data-stage-chrome')).toBe(false);
  });

  it('none without marks', () => {
    const { q } = mount({});
    expect(q('[data-msui-stage-marks]')).toBeNull();
  });

  it('keeps to the insets; takes no pointer but under data-msui-hit', () => {
    const rule = css.slice(css.indexOf('.msui-stage-marks'));
    expect(rule).toMatch(/inset: ?var\(--msui-stage-inset-top\) var\(--msui-stage-inset-right\)/);
    expect(rule).toMatch(/pointer-events: ?none/);
    expect(rule).toMatch(/\[data-msui-hit\][^{]*\{[^}]*pointer-events: ?auto/);
  });
});

describe('a press on the canvas', () => {
  it('moves no focus of the stage’s own, its canvas named or not (the press is the shell’s `focusOnPress`)', () => {
    const outside = document.createElement('button');
    document.body.append(outside);
    const { q } = mount({ canvasLabel: '3D view' });
    outside.focus();
    q('[data-test-canvas]')!.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    expect(document.activeElement).toBe(outside);
  });
});

describe('who yields in the bottom row (stage §2; its boxes in `bottom-row.browser.ts`)', () => {
  const flat = css.replace(/\s+/g, ' ');

  it('the corner’s width, measured, is what the status leaves it; `reserve` is marked while there is one', () => {
    const reserve = state(0);
    const { q } = mount({ corner: <span data-tools="">Tools</span>, reserve });
    const root = q('[data-msui-stage]')!;
    const width = () => root.style.getPropertyValue('--msui-stage-corner-width');
    expect(width()).toBe('');
    resize(q('[data-tools]')!.parentElement!, 24, 96.4);
    expect(width()).toBe('97px');
    expect(root.hasAttribute('data-reserve')).toBe(false);
    reserve.set(160);
    flush();
    expect(root.hasAttribute('data-reserve')).toBe(true);
  });

  it('the corner and the status keep their words, the chips take what is left down to their least, cut as a line', () => {
    expect(flat).toContain(
      'grid-template-columns: minmax(max-content, 1fr) minmax(var(--msui-stage-middle), auto) minmax(max-content, 1fr)',
    );
    expect(flat).toMatch(
      /--msui-stage-status-most: calc\( ?100cqi - var\(--msui-stage-corner-width, 0px\) - var\(--msui-stage-middle\)/,
    );
    const { q } = mount({ chips: <span data-chip="">Chip</span> });
    expect(q('[data-chip]')!.parentElement!.classList.contains('msui-stage-line')).toBe(true);
  });

  it('no room for the corner, the chips’ least and a status: the status on its own row; then whole chips go, the first first', () => {
    const reserve = state(0);
    const focused: string[] = [];
    const ids = ['a', 'b', 'c'];
    const { q } = mount({
      reserve,
      canvasLabel: '3D view',
      status: <span data-status="">Ready</span>,
      corner: <span data-tools="">Tools</span>,
      chips: (
        <div data-msui-chips="">
          {ids.map((id) => (
            <button type="button" id={id} style="min-width: 100px;" onFocus={() => focused.push(id)} />
          ))}
        </div>
      ),
    });
    const root = q('[data-msui-stage]')!;
    const out = () => ids.filter((id) => q(`#${id}`)!.hidden);
    // the corner 200, the chips 300, a status of 192 and two gaps of 8, in the stage less its two edges of 8
    resize(q('[data-tools]')!.parentElement!, 24, 200);
    resize(root, 600, 724);
    expect([root.hasAttribute('data-stacked'), out()]).toEqual([false, []]);
    expect(root.style.getPropertyValue('--msui-stage-chips-least')).toBe('300px');
    resize(root, 600, 723);
    expect([root.hasAttribute('data-stacked'), out()]).toEqual([true, []]);
    // on the corner's row: 524 hold 300 with the corner and a gap
    resize(root, 600, 524);
    expect(out()).toEqual([]);
    q('#a')!.focus();
    resize(root, 600, 523);
    expect([out(), document.activeElement?.id]).toEqual([['a'], 'b']);
    resize(root, 600, 323);
    expect([out(), document.activeElement]).toEqual([ids, q('[data-msui-stage-canvas]')]);
    resize(root, 600, 900);
    expect([root.hasAttribute('data-stacked'), out()]).toEqual([false, []]);
    // the middle kept clear leaves the status less: (884 - 500) / 2 - 8
    reserve.set(500);
    flush();
    expect(root.hasAttribute('data-stacked')).toBe(true);
  });
});
