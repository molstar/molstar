// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DomHost, render } from '@molstar/ui/dom';
import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { PaeMatrix } from '../pae/data.js';
import { axisTicks, type PaeBox, PaePlot } from '../struct/plot.js';

// The Struct* PAE plot alone (the package's `_spec`, Viewer part, Gestures are commands): real pointer sequences over a
// measured plot (jsdom lays nothing out: 240 px, 4 px a cell), the frame run by the test.

/** `n` × `n`, the chains as [label, length], numbered from 1 each. */
function matrixOf(chains: [string, number][]): PaeMatrix {
  const residues = chains.flatMap(([chain, len]) =>
    Array.from({ length: len }, (_, k) => ({ chain, seq: k + 1, insCode: '', name: 'ALA' })),
  );
  const n = residues.length;
  return {
    name: 'PAE',
    size: n,
    values: new Float32Array(n * n).map((_, k) => Math.abs(Math.floor(k / n) - (k % n)) % 30),
    max: 30,
    residues,
  };
}

const realFrame = DomHost.requestAnimationFrame;
let ticks: ((t: number) => void)[] = [];
const frame = () => {
  const run = ticks;
  ticks = [];
  for (const f of run) f(0);
};
beforeEach(() => {
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
  DomHost.requestAnimationFrame = (f) => {
    ticks.push(f);
    return 0;
  };
});
afterEach(() => {
  frame();
  DomHost.requestAnimationFrame = realFrame;
  document.body.innerHTML = '';
});

const Size = 240;

/** The tones the pane passes (the look's mark tones, `paeTones`). */
const tones = new State({ aligned: '#ff6699', scored: '#e8730c' });

/** A `calc(a% + bpx)` position on the plot, in pixels. */
const px = (v: string) => {
  const m = /calc\(([-\d.]+)% \+ (-?[\d.]+)px\)/.exec(v.replace('- ', '+ -'))!;
  return (Number(m[1]) * Size) / 100 + Number(m[2]);
};
/** The ✕'s rectangle (18 px) clear of every shown handle's (9 px, from 4 px before its point). */
const clear = (p: ReturnType<typeof mount>) => {
  const [x, y] = [px(p.close().style.left), px(p.close().style.top)];
  return [...p.host.querySelectorAll<HTMLElement>('[data-pae-handle]')].every((h) => {
    const [hx, hy] = [(parseFloat(h.style.left) * Size) / 100 - 4, (parseFloat(h.style.top) * Size) / 100 - 4];
    return hx + 9 <= x || x + 18 <= hx || hy + 9 <= y || y + 18 <= hy;
  });
};
const within = (p: ReturnType<typeof mount>) => {
  const [x, y] = [px(p.close().style.left), px(p.close().style.top)];
  return x >= 0 && y >= 0 && x + 18 <= Size && y + 18 <= Size;
};

function mount() {
  const boxes: (PaeBox | undefined)[] = [];
  const hovers: unknown[] = [];
  const host = document.createElement('div');
  document.body.append(host);
  const dispose = render(
    () => (
      <PaePlot
        matrix={matrixOf([['A', 60]])}
        strips={new State(false)}
        tones={tones}
        onBox={(b) => boxes.push(b)}
        onHover={(c) => hovers.push(c)}
      />
    ),
    host,
  );
  const plot = host.querySelector<HTMLElement>('[data-pae-plot]')!;
  plot.getBoundingClientRect = () =>
    ({ left: 0, top: 0, width: Size, height: Size, right: Size, bottom: Size, x: 0, y: 0 }) as DOMRect;
  const fire = (type: string, x: number, y: number, buttons = 0) => {
    const e = new MouseEvent(type, { clientX: x, clientY: y, button: 0, buttons, bubbles: true });
    Object.defineProperty(e, 'pointerId', { value: 1 });
    Object.defineProperty(e, 'pointerType', { value: 'mouse' });
    plot.dispatchEvent(e);
  };
  /** A press at (x0, y0) dragged to (x1, y1) in steps, released there. */
  const dragFrom = (x0: number, y0: number, x1: number, y1: number, release = true) => {
    fire('pointermove', x0, y0);
    fire('pointerdown', x0, y0, 1);
    for (let k = 1; k <= 4; k++) fire('pointermove', x0 + ((x1 - x0) * k) / 4, y0 + ((y1 - y0) * k) / 4, 1);
    frame();
    if (release) fire('pointerup', x1, y1);
    frame();
  };
  const box = () => boxes.at(-1);
  const close = () => host.querySelector<HTMLButtonElement>('[data-pae-close]')!;
  const hair = () =>
    [...plot.querySelectorAll('line')].filter((l) => l.getAttribute('visibility') === 'visible').length;
  return { host, plot, fire, dragFrom, box, boxes, hovers, close, hair, dispose };
}

describe('the Struct* PAE plot: the box under a real pointer', () => {
  it('a small box dragged from its middle moves (its four edges grabbed at once collapsed it to a cell)', () => {
    const p = mount();
    // cells 10–11 both ways: 40–48 px
    p.dragFrom(41, 41, 47, 47);
    expect(p.box()).toEqual({ i0: 10, i1: 11, j0: 10, j1: 11 });
    // its middle (44, 44), 20 px (5 cells) right and down
    p.dragFrom(44, 44, 64, 64);
    expect(p.box()).toEqual({ i0: 15, i1: 16, j0: 15, j1: 16 });
    // an edge still resizes: the right one, from just outside it
    p.dragFrom(69, 64, 89, 64);
    expect(p.box()).toEqual({ i0: 15, i1: 16, j0: 15, j1: 22 });
    p.dispose();
  });

  it('a press off the box clears it; a press inside keeps it', () => {
    const p = mount();
    p.dragFrom(40, 40, 119, 119);
    expect(p.box()).toEqual({ i0: 10, i1: 29, j0: 10, j1: 29 });
    p.fire('pointerdown', 80, 80, 1);
    p.fire('pointerup', 80, 80);
    frame();
    expect(p.box()).toEqual({ i0: 10, i1: 29, j0: 10, j1: 29 });
    p.fire('pointerdown', 200, 200, 1);
    p.fire('pointerup', 200, 200);
    frame();
    expect(p.boxes).toHaveLength(2);
    expect(p.box()).toBeUndefined();
    p.dispose();
  });

  it('Escape during a drag ends it with the box as it was; again, it clears the box', () => {
    const p = mount();
    p.dragFrom(40, 40, 119, 119);
    p.plot.focus();
    p.dragFrom(80, 80, 160, 160, false);
    p.plot.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    p.fire('pointerup', 160, 160);
    frame();
    expect(p.boxes).toHaveLength(1);
    expect(p.plot.querySelector('[data-pae-box]')!.getAttribute('x')).toBe('10');
    p.plot.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(p.box()).toBeUndefined();
    p.dispose();
  });

  it("the box's ✕ just outside its top-right corner (named, beside the plot) clears it", () => {
    const p = mount();
    expect(p.close().style.display).toBe('none');
    p.dragFrom(40, 40, 119, 119);
    const x = p.close();
    expect(x.getAttribute('aria-label')).toBe('Clear the box');
    expect(x.tagName).toBe('BUTTON');
    expect(x.style.display).not.toBe('none');
    // beside the plot (an image's content is presentational), just outside the box's top-right corner
    expect(p.plot.contains(x)).toBe(false);
    expect(x.style.left).toContain('50%');
    expect(x.style.top).toContain('16.6');
    expect(clear(p)).toBe(true);
    x.click();
    expect(p.box()).toBeUndefined();
    expect(x.style.display).toBe('none');
    expect(document.activeElement).toBe(p.plot);
    p.dispose();
  });

  it("the ✕ never covers a handle: at the plot's top-right it goes to another corner, over the whole plot inside", () => {
    const p = mount();
    p.dragFrom(120, 0, 239, 100);
    expect(clear(p)).toBe(true);
    expect(within(p)).toBe(true);
    p.dragFrom(0, 0, 239, 239);
    expect(clear(p)).toBe(true);
    expect(within(p)).toBe(true);
    p.dispose();
  });

  it('the pointer leaving: the crosshair goes, the keyboard cursor too while the plot is not focused', () => {
    const p = mount();
    p.plot.focus();
    p.plot.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true }));
    p.plot.blur();
    p.fire('pointermove', 100, 100);
    frame();
    expect(p.hair()).toBe(2);
    p.plot.dispatchEvent(new MouseEvent('pointerleave'));
    frame();
    expect(p.hair()).toBe(0);
    expect(p.hovers.at(-1)).toBeUndefined();
    p.dispose();
  });

  it("the box's tones are the pane's (the 3D marks'), none fixed in the plot; a change redraws them", () => {
    const p = mount();
    p.dragFrom(40, 40, 119, 119);
    const bar = (k: string) => p.plot.querySelector<HTMLElement>(`[data-pae-range="${k}"]`)!.style.background;
    expect(p.plot.querySelector('[data-pae-box]')!.getAttribute('stroke')).toBe('#ff6699');
    expect(bar('aligned')).toBe('rgb(255, 102, 153)');
    expect(bar('scored')).toBe('rgb(232, 115, 12)');
    tones.set({ aligned: '#00ff00', scored: '#0000ff' });
    expect(bar('aligned')).toBe('rgb(0, 255, 0)');
    expect(bar('scored')).toBe('rgb(0, 0, 255)');
    expect(p.plot.querySelector<HTMLElement>('[data-pae-handle]')!.style.borderColor).toBe('rgb(0, 255, 0)');
    tones.set({ aligned: '#ff6699', scored: '#e8730c' });
    p.dispose();
  });

  it("the box's two ranges on the diagonal, each a segment in its tone (the scored one outside the box: designed)", () => {
    const p = mount();
    p.dragFrom(40, 120, 100, 200);
    expect(p.box()).toEqual({ i0: 30, i1: 50, j0: 10, j1: 25 });
    const seg = (range: string) => p.plot.querySelector(`[data-pae-diagonal-range="${range}"]`)!;
    const extent = (l: Element) => ['x1', 'y1', 'x2', 'y2'].map((a) => Number(l.getAttribute(a)));
    for (const r of ['aligned', 'scored']) expect(seg(r).getAttribute('visibility')).toBe('visible');
    expect(extent(seg('aligned'))).toEqual([30, 30, 51, 51]);
    expect(extent(seg('scored'))).toEqual([10, 10, 26, 26]);
    expect(seg('aligned').getAttribute('stroke')).toBe('#ff6699');
    expect(seg('scored').getAttribute('stroke')).toBe('#e8730c');
    // the ranges projected to the axes too (the bars)
    for (const r of ['aligned', 'scored'])
      expect(p.host.querySelector<HTMLElement>(`[data-pae-range="${r}"]`)!.style.display).toBe('block');
    // the aligned wide under the scored narrow: both read where they overlap
    expect(Number(seg('aligned').getAttribute('stroke-width'))).toBeGreaterThan(
      Number(seg('scored').getAttribute('stroke-width')),
    );
    expect(seg('aligned').compareDocumentPosition(seg('scored')) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
    // under the keyboard's cursor and the box
    const after = (x: Element, y: Element) => !!(x.compareDocumentPosition(y) & Node.DOCUMENT_POSITION_FOLLOWING);
    const rects = [...p.plot.querySelectorAll('svg rect')];
    expect(rects.length).toBeGreaterThan(1);
    for (const r of rects) expect(after(seg('scored'), r)).toBe(true);
    p.close().click();
    for (const r of ['aligned', 'scored']) expect(seg(r).getAttribute('visibility')).toBe('hidden');
    p.dispose();
  });

  it('every casing is under both tones: the aligned tone is not covered where the ranges overlap', () => {
    const p = mount();
    p.dragFrom(40, 120, 100, 200);
    const all = [...p.plot.querySelectorAll('svg line')];
    const at = (sel: string) => all.indexOf(p.plot.querySelector(sel)!);
    const lastCasing = Math.max(
      ...[...p.plot.querySelectorAll('[data-pae-diagonal-casing]')].map((c) => all.indexOf(c)),
    );
    expect(lastCasing).toBeLessThan(at('[data-pae-diagonal-range="aligned"]'));
    expect(at('[data-pae-diagonal-range="aligned"]')).toBeLessThan(at('[data-pae-diagonal-range="scored"]'));
    p.dispose();
  });

  it('each diagonal segment is cased in a dark and a light outline, so it reads on a dark cell and a light one', () => {
    const p = mount();
    p.dragFrom(40, 120, 100, 200);
    for (const r of ['aligned', 'scored']) {
      const line = p.plot.querySelector(`[data-pae-diagonal-range="${r}"]`)!;
      const casings = [...p.plot.querySelectorAll(`[data-pae-diagonal-casing="${r}"]`)];
      expect(casings.map((c) => c.getAttribute('stroke'))).toEqual(['rgba(0, 0, 0, 0.7)', 'rgba(255, 255, 255, 0.95)']);
      for (const c of casings) {
        expect(c.getAttribute('visibility')).toBe('visible');
        expect(['x1', 'y1', 'x2', 'y2'].map((a) => c.getAttribute(a))).toEqual(
          ['x1', 'y1', 'x2', 'y2'].map((a) => line.getAttribute(a)),
        );
        expect(Number(c.getAttribute('stroke-width'))).toBeGreaterThan(Number(line.getAttribute('stroke-width')));
        // under the tone, the dark outside the light
        expect(c.compareDocumentPosition(line) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
      }
      expect(Number(casings[0].getAttribute('stroke-width'))).toBeGreaterThan(
        Number(casings[1].getAttribute('stroke-width')),
      );
    }
    p.dispose();
  });
});

describe("the Struct* PAE plot's axes", () => {
  it("no residue number crowds a chain's start: the last of chain A is not drawn over B's letter", () => {
    const ticks = axisTicks(
      matrixOf([
        ['A', 810],
        ['B', 300],
      ]),
    );
    const labelled = ticks.filter((t) => t.label);
    // B starts at 810; A's "800" (index 799) sat 11 residues before it
    expect(labelled.map((t) => t.label)).not.toContain('800');
    for (const t of labelled) expect(Math.abs(t.at - 810)).toBeGreaterThanOrEqual(1110 / 12);
    expect(labelled.length).toBeGreaterThan(3);
  });

  it('a short chain in a big complex keeps a number where it fits (the room hid every one of its numbers)', () => {
    const m = matrixOf([
      ['A', 1400],
      ['B', 300],
      ['C', 1400],
    ]);
    const ticks = axisTicks(m);
    const inB = ticks.filter((t) => t.label && t.at >= 1400 && t.at < 1700);
    // B's first multiple of 20 at half the room (a twelfth of the axis) from its letter and C's
    expect(inB.map((t) => t.label)).toEqual(['140']);
    for (const t of inB) for (const s of [1400, 1700]) expect(Math.abs(t.at - s)).toBeGreaterThanOrEqual(3100 / 24);
    // a chain too short for any: none
    const tiny = axisTicks(
      matrixOf([
        ['A', 1500],
        ['B', 100],
        ['C', 1500],
      ]),
    ).filter((t) => t.label && t.at >= 1500 && t.at < 1600);
    expect(tiny).toEqual([]);
  });
});
