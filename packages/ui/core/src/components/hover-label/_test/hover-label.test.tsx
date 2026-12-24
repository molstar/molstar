/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createRoot, DomHost, render } from '../../../dom/index.js';
import { classes } from '../_generated/hover-label.module.css.js';
import { besidePointer, type FollowedLabel, type FollowedLayer, HoverFollower, HoverLabel } from '../hover-label.js';
import type { HoverLine } from '../hover-label-model.js';

// The hover label (hover-label §1): in the corner by default, beside the pointer when asked; text only; it appears at once
// (in the corner; beside the pointer in the frame that places it), a hide waits one frame and happens in it, fading
// with its last text, out of the accessibility tree; a held button hides it at once.

const host = DomHost.requestAnimationFrame;
let queue: ((t: number) => void)[] = [];
let now = 0;
const frame = () => {
  now += 16;
  const run = queue;
  queue = [];
  for (const f of run) f(now);
};

beforeEach(() => {
  DomHost.requestAnimationFrame = (f) => {
    queue.push(f);
    return 0;
  };
});
// Every mounted label's disposer: its scroll listener is on the document, so one left behind counts in a later test.
let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
  for (let i = 0; i < 4 && queue.length; i++) frame();
  DomHost.requestAnimationFrame = host;
  queue = [];
});

async function mount(placement: 'corner' | 'top-right' | 'cursor', initial: readonly HoverLine[] = ['Item 12']) {
  const area = document.createElement('div');
  document.body.append(area);
  const lines = new State<readonly HoverLine[]>(initial);
  const dispose = render(() => <HoverLabel model={{ lines }} area={() => area} placement={placement} />, area);
  disposers.push(dispose);
  // The pointer's listeners attach once the label is in the page (a microtask).
  await Promise.resolve();
  const label = area.querySelector<HTMLElement>('[data-placement]')!;
  const move = (buttons = 0) =>
    area.dispatchEvent(new PointerEvent('pointermove', { clientX: 40, clientY: 30, buttons, bubbles: true }));
  const leave = () => area.dispatchEvent(new PointerEvent('pointerleave'));
  const shown = () => !label.classList.contains(classes.out) && !label.hasAttribute('aria-hidden');
  return { label, lines, move, leave, shown, dispose };
}

describe('hover label beside the pointer: the layer’s box', () => {
  it('is read once, and again only after `invalidate` (a resize, a scroll, the pointer coming in)', () => {
    let reads = 0;
    const layer: FollowedLayer = {
      getBoundingClientRect: () => {
        reads++;
        return { left: 10, top: 20 };
      },
      clientWidth: 1000,
      clientHeight: 800,
    };
    const written = new Map<string, string>();
    const label: FollowedLabel = {
      offsetWidth: 100,
      offsetHeight: 30,
      classList: { toggle: () => true },
      style: { setProperty: (k, v) => written.set(k, v) },
      setAttribute: () => {},
      removeAttribute: () => {},
    };
    let follower!: HoverFollower;
    const dispose = createRoot((d) => {
      follower = new HoverFollower(label, () => layer, false, 'out');
      return d;
    });
    follower.setContent(true);
    for (let i = 0; i < 3; i++) {
      follower.move(100 + i, 100, false, true);
      frame();
    }
    expect(reads).toBe(1);
    expect(written.get('--msui-hover-x')).toBe('104px');
    follower.invalidate();
    follower.move(200, 100, false, true);
    frame();
    expect(reads).toBe(2);
    expect(written.get('--msui-hover-x')).toBe('202px');
    dispose();
  });

  it('is invalidated by a scroll anywhere and the pointer coming in', async () => {
    const invalidate = vi.spyOn(HoverFollower.prototype, 'invalidate');
    const { dispose } = await mount('cursor');
    const area = document.body.lastElementChild!;
    document.dispatchEvent(new Event('scroll'));
    area.dispatchEvent(new PointerEvent('pointerenter'));
    expect(invalidate).toHaveBeenCalledTimes(2);
    dispose();
    invalidate.mockRestore();
  });
});

describe('hover label placement', () => {
  it('is in the corner by default and never moves there', async () => {
    const { label, move, shown } = await mount('corner');
    expect(label.classList.contains(classes.corner)).toBe(true);
    move();
    expect(shown()).toBe(true);
    frame();
    expect(label.style.getPropertyValue('--msui-hover-x')).toBe('');
  });

  it('at the top right, shows at once and never moves there', async () => {
    const { label, move, shown } = await mount('top-right');
    expect(label.classList.contains(classes.top)).toBe(true);
    expect(label.getAttribute('data-placement')).toBe('top-right');
    move();
    expect(shown()).toBe(true);
    frame();
    expect(label.style.getPropertyValue('--msui-hover-x')).toBe('');
  });

  it('beside the pointer: right of and below it, flipped at an edge, kept inside the stage, never under it', () => {
    const at = { left: -1, top: -1 };
    const place = (x: number, y: number, w = 100, h = 40) => {
      besidePointer(at, x, y, w, h, 400, 300);
      return [at.left, at.top];
    };
    // the middle: 12 px right of and below the pointer
    expect(place(100, 100)).toEqual([112, 112]);
    // near the right and bottom edges: left of and above it
    expect(place(350, 280)).toEqual([238, 228]);
    // the pointer outside the label's box on both flips
    for (const [x, y] of [
      [100, 100],
      [350, 280],
      [5, 290],
      [395, 5],
    ]) {
      place(x, y);
      const under = x >= at.left && x <= at.left + 100 && y >= at.top && y <= at.top + 40;
      expect(under).toBe(false);
      expect(at.left).toBeGreaterThanOrEqual(0);
      expect(at.top).toBeGreaterThanOrEqual(0);
      expect(at.left + 100).toBeLessThanOrEqual(400);
      expect(at.top + 40).toBeLessThanOrEqual(300);
    }
    // wider than the room on either side: kept inside, from the left edge
    expect(place(200, 100, 380)).toEqual([0, 112]);
    // wider than the stage: at its left edge
    expect(place(200, 100, 500)[0]).toBe(0);
  });

  it('beside the pointer, shows in the frame that places it', async () => {
    const { label, move, shown } = await mount('cursor');
    expect(label.classList.contains(classes.cursor)).toBe(true);
    move();
    expect(shown()).toBe(false);
    frame();
    expect(shown()).toBe(true);
    // No layout in jsdom: the offset parent is none, so nothing is placed but it shows.
    expect(label.getAttribute('aria-hidden')).toBeNull();
  });
});

describe('hover label content', () => {
  it('renders runs as elements, never as markup', async () => {
    const { label } = await mount('corner', [
      { runs: [{ text: 'Tag', bold: true }, { text: ' <img src=x onerror=alert(1)>' }] },
      {
        runs: [
          { text: 'H', code: true },
          { text: '2', sub: true },
        ],
      },
    ]);
    expect(label.querySelector('strong')?.textContent).toBe('Tag');
    expect(label.querySelector('code')?.textContent).toBe('H');
    expect(label.querySelector('sub')?.textContent).toBe('2');
    expect(label.querySelector('img')).toBeNull();
    expect(label.textContent).toContain('<img src=x onerror=alert(1)>');
  });

  it('takes its first line as the title, plain or formatted; an item is indented', async () => {
    const { label } = await mount('corner', [
      { runs: [{ text: 'Tag 12', bold: true }] },
      'Strand A',
      { item: true, runs: [{ text: '• cluster' }] },
    ]);
    const lines = [...(label.firstElementChild?.children ?? [])];
    expect(lines.map((l) => l.className)).toEqual([
      classes.primary,
      classes.secondary,
      `${classes.secondary} ${classes.item}`,
    ]);
    const plain = await mount('corner', ['Item 12', 'Strand B']);
    expect(plain.label.firstElementChild?.firstElementChild?.className).toBe(classes.primary);
  });

  it('is no tooltip (nothing it describes): text shown, and out of the accessibility tree while hidden', async () => {
    const { label } = await mount('corner');
    expect(label.hasAttribute('role')).toBe(false);
    expect(label.getAttribute('aria-hidden')).toBe('true');
  });

  it('keeps the last label a frame when it empties, and swaps in the next without hiding', async () => {
    const { label, lines } = await mount('corner');
    lines.set([]);
    expect(label.textContent).toBe('Item 12');
    lines.set(['Item 13']);
    expect(label.textContent).toBe('Item 13');
    frame();
    expect(label.textContent).toBe('Item 13');
  });
});

describe('hover label frames', () => {
  for (const placement of ['corner', 'cursor'] as const) {
    it(`${placement}: emptied, hides one frame later, in that frame, keeping its text to fade`, async () => {
      const { label, lines, move, shown } = await mount(placement);
      move();
      frame();
      expect(shown()).toBe(true);
      lines.set([]);
      expect(shown()).toBe(true);
      frame();
      expect(shown()).toBe(false);
      expect(label.getAttribute('aria-hidden')).toBe('true');
      expect(label.textContent).toBe('Item 12');
    });

    it(`${placement}: the pointer gone, hides one frame later; back within the frame, stays`, async () => {
      const { move, leave, shown } = await mount(placement);
      move();
      frame();
      leave();
      move();
      frame();
      expect(shown()).toBe(true);
      leave();
      expect(shown()).toBe(true);
      frame();
      expect(shown()).toBe(false);
    });

    it(`${placement}: hidden at once while a button is held`, async () => {
      const { move, shown } = await mount(placement);
      move();
      frame();
      expect(shown()).toBe(true);
      move(1);
      expect(shown()).toBe(false);
    });
  }

  it('asks for no frame at rest', async () => {
    const { move } = await mount('cursor');
    move();
    frame();
    frame();
    expect(queue.length).toBe(0);
  });

  it('its listeners go with its scope', async () => {
    const { move, dispose, label, shown } = await mount('cursor');
    dispose();
    move();
    expect(queue.length).toBe(0);
    expect(shown()).toBe(false);
    expect(label.isConnected).toBe(false);
  });
});

describe('a long label', () => {
  // jsdom lays nothing out: what cuts, fades and ignores the pointer is the stylesheet's, read as text
  const css = readFileSync(resolve(import.meta.dirname, '../hover-label.module.css'), 'utf8');
  const rule = (selector: string) =>
    new RegExp(`${selector.replace('.', '\\.')}\\s*\\{([^}]*)\\}`).exec(css)?.[1] ?? '';

  it('is cut at a width with a fade over its last lines, and takes no pointer (EC-80)', () => {
    expect(rule('.label')).toMatch(/max-width:\s*calc\(70 \* var\(--msui-unit\)\)/);
    expect(rule('.label')).toMatch(/pointer-events:\s*none/);
    const body = /\{[^}]*mask-image:[^}]*\}/.exec(css)?.[0] ?? '';
    expect(body).toMatch(/overflow:\s*hidden/);
    expect(body).toMatch(/overflow-wrap:\s*anywhere/);
    expect(body).toMatch(
      /mask-image:\s*linear-gradient\(to bottom, #000 calc\(var\(--cap\) - 2\.5em\), transparent var\(--cap\)\)/,
    );
  });
});
