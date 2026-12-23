/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { createRoot } from '../../../dom/index.js';
import { showPopovers } from '../../../testing/popovers.js';
import { float, floatMount, type FloatOptions } from '../float.js';

// A floating part tied to its anchor (popover §3): it follows it with no layout read while nothing moves, is hidden while
// its anchor is out of sight, and ends with it. The page's own layout is `floating.browser.ts`'s; here boxes are given.

let hidePopovers = () => {};
beforeAll(() => {
  hidePopovers = showPopovers();
});
afterAll(() => hidePopovers());

let frames: ((t: number) => void)[] = [];
let answers: ((left: number, top: number) => void)[] = [];
let dispose = () => {};

beforeEach(() => {
  frames = [];
  answers = [];
  vi.stubGlobal('requestAnimationFrame', (fn: (t: number) => void) => frames.push(fn));
  vi.stubGlobal(
    'IntersectionObserver',
    class {
      constructor(private readonly fn: (e: { boundingClientRect: DOMRect }[]) => void) {}
      private readonly answer = (left: number, top: number) => this.fn([{ boundingClientRect: rect(left, top) }]);
      observe() {
        answers.push(this.answer);
      }
      disconnect() {
        answers = answers.filter((a) => a !== this.answer);
      }
    },
  );
});
afterEach(() => {
  dispose();
  document.body.innerHTML = '';
  vi.unstubAllGlobals();
});

const rect = (left: number, top: number, width = 20, height = 20) =>
  ({ left, top, width, height, right: left + width, bottom: top + height, x: left, y: top }) as DOMRect;
const microtasks = () => new Promise<void>((r) => queueMicrotask(r));
/** Runs `n` frames; how many were asked for. */
function runFrames(n: number) {
  let ran = 0;
  for (let i = 0; i < n; i++) {
    const now = frames;
    frames = [];
    ran += now.length;
    for (const fn of now) fn(i);
  }
  return ran;
}

function anchorAt(left: number, top: number, into: ParentNode = document.body) {
  const el = document.createElement('button');
  const at = { left, top };
  const read = vi.fn(() => rect(at.left, at.top));
  el.getBoundingClientRect = read;
  into.append(el);
  return { el, at, read };
}

function floats(anchor: FloatOptions['anchor'], options: Partial<FloatOptions> = {}) {
  const el = document.createElement('div');
  document.body.append(el);
  const gone = vi.fn();
  createRoot((d) => {
    dispose = d;
    float(el, { anchor, gap: 0, gone, ...options });
  });
  return { el, gone, at: () => el.style.transform };
}

const hidden = (el: Element) => el.hasAttribute('data-float-away');

describe('a floating part and its anchor', () => {
  it('follows an anchor that moved with no event, and reads no layout while nothing moves', () => {
    const { el: anchor, at, read } = anchorAt(100, 50);
    const f = floats(anchor);
    expect(f.at()).toBe('translate(100px, 70px)');
    // at rest: a few frames, then only the browser's word
    runFrames(6);
    answers[0](100, 50);
    read.mockClear();
    expect(runFrames(20)).toBe(0);
    expect(read).not.toHaveBeenCalled();
    // it slides: each frame of it, then at rest again
    at.left = 130;
    answers[0](130, 50);
    runFrames(1);
    expect(f.at()).toBe('translate(130px, 70px)');
    at.left = 160;
    runFrames(1);
    expect(f.at()).toBe('translate(160px, 70px)');
    runFrames(6);
    read.mockClear();
    expect(runFrames(20)).toBe(0);
    expect(read).not.toHaveBeenCalled();
  });

  it('ends with its anchor, once; one found again is followed', async () => {
    const first = anchorAt(10, 10);
    const f = floats(first.el);
    first.el.remove();
    await microtasks();
    expect(f.gone).toHaveBeenCalledTimes(1);
    dispose();

    const list = document.createElement('div');
    document.body.append(list);
    let row = anchorAt(10, 10, list);
    const g = floats(() => list.querySelector('button') ?? undefined);
    row.el.remove();
    row = anchorAt(10, 90, list);
    await microtasks();
    expect(g.gone).not.toHaveBeenCalled();
    expect(g.at()).toBe('translate(10px, 110px)');
    list.remove();
    await microtasks();
    expect(g.gone).toHaveBeenCalledTimes(1);
  });

  it('ended with the focus in it, the focus goes to what is left around its anchor', async () => {
    const list = document.createElement('div');
    list.tabIndex = -1;
    const row = document.createElement('div');
    list.append(row);
    document.body.append(list);
    const anchor = anchorAt(10, 10, row);
    const f = floats(anchor.el, { gone: () => f.el.remove() });
    f.el.tabIndex = -1;
    f.el.focus();
    row.remove();
    await microtasks();
    expect(document.activeElement).toBe(list);
  });

  it('ends with the UI it is in, though its anchor stays', async () => {
    const anchor = anchorAt(10, 10);
    const f = floats(anchor.el);
    f.el.remove();
    await microtasks();
    expect(f.gone).toHaveBeenCalledTimes(1);
  });

  it('is hidden while its scroller has its anchor out of sight; another part’s scroll reads nothing', () => {
    const scroller = document.createElement('div');
    const other = document.createElement('div');
    scroller.style.overflowY = 'auto';
    scroller.getBoundingClientRect = () => rect(0, 100, 200, 100);
    document.body.append(scroller, other);
    const { el: anchor, at, read } = anchorAt(20, 120, scroller);
    const f = floats(anchor);
    read.mockClear();
    other.dispatchEvent(new Event('scroll'));
    expect(read).not.toHaveBeenCalled();
    at.top = 60;
    scroller.dispatchEvent(new Event('scroll'));
    expect(hidden(f.el)).toBe(true);
    at.top = 150;
    scroller.dispatchEvent(new Event('scroll'));
    expect([hidden(f.el), f.at()]).toEqual([false, 'translate(20px, 170px)']);
  });

  it('out of sight with the focus in it, it keeps the focus and what it had, and what hangs from it goes with it', () => {
    const { el: anchor, at } = anchorAt(20, 120);
    const f = floats(anchor);
    const field = document.createElement('input');
    f.el.append(field);
    field.getBoundingClientRect = () => rect(20, 150);
    field.focus();
    const list = document.createElement('div');
    document.body.append(list);
    createRoot(() => float(list, { anchor: field, gone() {} }));
    at.top = -60;
    window.dispatchEvent(new Event('scroll'));
    expect([hidden(f.el), hidden(list), document.activeElement === field, f.el.hidden]).toEqual([
      true,
      true,
      true,
      false,
    ]);
    at.top = 120;
    window.dispatchEvent(new Event('scroll'));
    expect([hidden(f.el), hidden(list), document.activeElement === field]).toEqual([false, false, true]);
  });

  it('an anchor no longer drawn (display: none) is out of sight: it keeps its place, not the window’s corner', () => {
    const { el: anchor, at, read } = anchorAt(20, 120);
    const f = floats(anchor);
    read.mockImplementation(() => rect(0, 0, 0, 0));
    window.dispatchEvent(new Event('scroll'));
    expect([hidden(f.el), f.at()]).toEqual([true, 'translate(20px, 140px)']);
    read.mockImplementation(() => rect(at.left, at.top));
    window.dispatchEvent(new Event('scroll'));
    expect(hidden(f.el)).toBe(false);
  });

  it('with nothing in the document to be by it ends at once: not found, or taken out before', () => {
    for (const anchor of [() => undefined, document.createElement('button'), () => document.createElement('button')]) {
      const f = floats(anchor);
      expect(f.gone).toHaveBeenCalledTimes(1);
      expect(f.at()).toBe('');
      dispose();
    }
  });

  it('hears a scroll inside its anchor’s shadow root', () => {
    const host = document.createElement('div');
    document.body.append(host);
    const shadow = host.attachShadow({ mode: 'open' });
    const scroller = document.createElement('div');
    shadow.append(scroller);
    const { el: anchor, at } = anchorAt(20, 120, scroller);
    const f = floats(anchor);
    at.top = 100;
    scroller.dispatchEvent(new Event('scroll'));
    expect(f.at()).toBe('translate(20px, 120px)');
  });
});

describe('where a floating part is put', () => {
  it('in its anchor’s UI root; outside any, in one made for it with the theme around it, taken away after', () => {
    const root = document.createElement('div');
    root.className = 'msui-root';
    const inside = document.createElement('button');
    root.append(inside);
    const page = document.createElement('section');
    page.dataset.msuiTheme = 'dark';
    const outside = document.createElement('button');
    page.append(outside);
    document.body.append(root, page);
    expect(floatMount(inside).mount).toBe(root);
    const made = floatMount(outside);
    expect([made.mount.className, made.mount.dataset.msuiTheme, made.mount.parentNode]).toEqual([
      'msui-root',
      'dark',
      document.body,
    ]);
    made.end();
    expect(made.mount.isConnected).toBe(false);
  });

  it('in the anchor’s own shadow root, where its styles are, though the page around has a root', () => {
    const page = document.createElement('div');
    page.className = 'msui-root';
    const host = document.createElement('div');
    page.append(host);
    document.body.append(page);
    const shadow = host.attachShadow({ mode: 'open' });
    const anchor = document.createElement('button');
    shadow.append(anchor);
    const made = floatMount(anchor);
    expect(made.mount.getRootNode()).toBe(shadow);
    made.end();
  });
});
