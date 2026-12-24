/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Bands story on the built parts (shell §2.1, Bands), driven as a person does: a band's menu (a right-click, or
// Shift+F10 with the focus in it), its resize bar (a drag, the arrows, a double-click), its fold and its folded button,
// the story's Add a track row, the pointer over the Track's cells. Each case of the design mock's twin, on the shell;
// its two drag cases are the drag's (`dock-drag.test.tsx`, the band guides) and Move to's (`move-to.test.tsx`).

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { DomHost, flush, flushFrame, render } from '../../dom/index.js';
import { pointer, stubPointerCapture } from '../../testing/gestures.js';
import type { StageModel } from '../../stage/stage-model.js';
import { BandsDemo, type BandsDemoOptions, TrackRowPx } from '../_stories/bands.js';
import { BandChromeLingerMs } from '../band-view.js';
import { BandMaxShare } from '../layout.js';
import type { ShellModel } from '../shell-model.js';
import { key, stubResizeObserver } from './fixture.js';

/** The story's main area: 800 × 400 (jsdom lays nothing out). */
const W = 800;
const H = 400;
/** The Track's size before it measures its content: two rows. */
const Track = 2 * TrackRowPx + 4;

let cleanup: (() => void) | undefined;
afterEach(() => {
  for (const el of document.querySelectorAll('[role="menu"]')) el.remove();
  cleanup?.();
  cleanup = undefined;
});

function mount(options: BandsDemoOptions = {}) {
  let shell!: ShellModel;
  let stage!: StageModel;
  const container = document.createElement('div');
  container.className = 'msui-root';
  document.body.append(container);
  const dispose = render(
    () => (
      <BandsDemo
        {...options}
        setup={(s, st) => {
          shell = s;
          stage = st;
          s.setArea(W, H);
          options.setup?.(s, st);
        }}
      />
    ),
    container,
  );
  flush();
  cleanup = () => {
    dispose();
    container.remove();
  };
  const q = <T extends Element = HTMLElement>(s: string) => container.querySelector<T>(s);
  return { shell, stage, root: container, q };
}

type Story = ReturnType<typeof mount>;

const band = (m: Story, ref: string) => m.q<HTMLElement>(`[data-band="${ref}"]`)!;
const px = (el: HTMLElement, p: 'left' | 'top' | 'width' | 'height') => Number.parseFloat(el.style[p]);
const rows = () => [...document.querySelectorAll<HTMLElement>('[role^="menuitem"]')];
const row = (label: string) => rows().find((r) => r.textContent?.trim() === label)!;
const menuOf = (m: Story, ref: string) => {
  band(m, ref).dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40 }));
  flush();
};
const closeMenus = () => {
  for (const el of document.querySelectorAll('[role="menu"]')) el.remove();
};

describe('edges (the twin’s edges)', () => {
  it('lays the three bands at their edges, two at one edge in their order', () => {
    const m = mount({ setup: (s) => s.move('scale', { kind: 'band', edge: 'top' }) });
    expect(px(band(m, 'track'), 'top')).toBe(0);
    expect(px(band(m, 'scale'), 'top')).toBe(px(band(m, 'track'), 'height'));
    const bar = band(m, 'colourBar');
    expect(px(bar, 'left') + px(bar, 'width')).toBe(W);
  });

  it('moves a band from its menu (through the keys), a refused edge greyed with its reason', () => {
    const m = mount();
    const menu = band(m, 'track').querySelector<HTMLButtonElement>('[data-band-menu] button')!;
    menu.focus();
    key(menu, 'F10', { shiftKey: true });
    row('Move to').click();
    flush();
    expect(row('Left').getAttribute('aria-disabled')).toBe('true');
    expect(row('Left').getAttribute('aria-description')).toContain('reads across');
    row('Bottom').click();
    flush();
    expect(m.shell.bands.of('track')?.edge).toBe('bottom');
    // last at the bottom: farther from the edge than the Scale
    const t = band(m, 'track');
    expect(px(t, 'top') + px(t, 'height')).toBe(H - px(band(m, 'scale'), 'height'));
  });

  it('hides a band and puts it back', () => {
    const m = mount();
    menuOf(m, 'scale');
    row('Hide').click();
    flush();
    expect(m.q('[data-band="scale"]')).toBeNull();
    closeMenus();
    menuOf(m, 'track');
    row('Put back').click();
    flush();
    row('Put back Scale').click();
    flush();
    expect(m.shell.bands.of('scale')?.edge).toBe('bottom');
    expect(m.q('[data-band="scale"]')).not.toBeNull();
  });
});

/** The view's and the shell's rules (generated): the CSS text the modules register. */
const cssOf = (file: string) => {
  const text = readFileSync(path.resolve(import.meta.dirname, '..', `_generated/${file}`), 'utf8');
  return text.slice(text.indexOf('`') + 1, text.lastIndexOf('`'));
};

describe('an upright band draws its content (shell §2.1, Bands: the whole band along it)', () => {
  // jsdom lays nothing out, but it cascades a stylesheet's flat rules: the body's content resolves to the band's height
  // (100 % of a definite box: the band's own px, its body and frame filling it) and grows with taller content
  let sheet: HTMLStyleElement | undefined;
  beforeEach(() => {
    sheet = document.createElement('style');
    // the flat rules only (jsdom's parser drops a sheet's nested ones and what follows them)
    const flat = (css: string) => css.match(/(^|\n)[^\s{}][^{}]*\{[^{}]*\}/g)?.join('\n') ?? '';
    sheet.textContent = flat(cssOf('view.module.css.ts'));
    document.head.append(sheet);
  });
  afterEach(() => sheet?.remove());

  for (const edge of ['left', 'right'] as const) {
    for (const mode of ['over', 'push'] as const) {
      it(`at the ${edge}, ${mode === 'over' ? 'over the content' : 'pushing it'}: its body’s content is the band’s height`, () => {
        const m = mount({
          setup: (s) => {
            s.place('colourBar', 'band', edge);
            s.bands.setMode('colourBar', mode);
          },
        });
        const bar = band(m, 'colourBar');
        expect(bar.dataset.edge).toBe(edge);
        expect(bar.dataset.mode).toBe(mode);
        expect(px(bar, 'height')).toBeGreaterThan(0);
        const content = bar
          .querySelector<HTMLElement>('[data-colour-bar]')!
          .closest<HTMLElement>('.msui-shell-view-bodyContent')!;
        const cs = getComputedStyle(content);
        expect(cs.height).toBe('100%');
        expect(cs.minHeight).toBe('max-content');
        // never a band across the content: its size is its content's (the fit)
        const track = band(m, 'track').querySelector<HTMLElement>('.msui-shell-view-bodyContent')!;
        expect(getComputedStyle(track).height).not.toBe('100%');
      });
    }
  }
});

describe('over or push (the twin’s over or push)', () => {
  it('over keeps the content’s size and insets the free rectangle, its backdrop fading', () => {
    const m = mount();
    const size = (ref: string, p: 'width' | 'height') => px(band(m, ref), p);
    expect(m.shell.bands.docked.value).toEqual({ x: 0, y: 0, width: W, height: H });
    const f = m.shell.free.value;
    expect(f.y).toBe(size('track', 'height'));
    expect(f.height).toBe(H - size('track', 'height') - size('scale', 'height'));
    expect(f.width).toBe(W - size('colourBar', 'width'));
    expect(band(m, 'track').querySelector('[data-band-fade]')).not.toBeNull();
    // nothing pushed: the region fills the main area
    expect(m.q<HTMLElement>('[data-msui-shell-main]')!.style.getPropertyValue('--msui-shell-push-top')).toBe('0px');
  });

  it('push makes a pane at the edge with its hairline, the region inset by it', () => {
    const m = mount();
    menuOf(m, 'track');
    row('Pushing it').click();
    flush();
    expect(m.shell.bands.modeOf('track')).toBe('push');
    expect(band(m, 'track').dataset.mode).toBe('push');
    expect(band(m, 'track').querySelector('[data-band-fade]')).toBeNull();
    const main = m.q<HTMLElement>('[data-msui-shell-main]')!;
    expect(main.style.getPropertyValue('--msui-shell-push-top')).toBe(`${Track}px`);
    expect(m.shell.free.value.y).toBe(Track);
  });
});

describe('fit and size (the twin’s fit and size)', () => {
  it('takes its content’s height, at most 0.4 of the main area, then scrolls inside', () => {
    const ro = stubResizeObserver();
    const m = mount();
    const frame = () => band(m, 'track').querySelector<HTMLElement>('[data-band-body] > *')!;
    expect(px(band(m, 'track'), 'height')).toBe(Track);
    // the story's Add a track row: its content grows (measured), the band with it
    m.q<HTMLButtonElement>('[data-add-row]')!.click();
    flush();
    expect(m.q('[data-readout="rows"]')!.textContent).toBe('3 rows');
    ro.resize(frame(), { height: 3 * TrackRowPx + 4 });
    expect(px(band(m, 'track'), 'height')).toBe(3 * TrackRowPx + 4);
    ro.resize(frame(), { height: 15 * TrackRowPx + 4 });
    expect(px(band(m, 'track'), 'height')).toBe(Math.floor(BandMaxShare * H));
    expect(m.shell.bands.capOf('track')).toBe(Math.floor(BandMaxShare * H));
  });

  it('a drag on its inner edge sets a kept size, the arrows step it, a double-click fits again', () => {
    stubPointerCapture();
    const ro = stubResizeObserver();
    const m = mount();
    const handle = band(m, 'track').querySelector<HTMLElement>('[data-band-resize]')!;
    handle.dispatchEvent(pointer('pointerdown', { x: 100, y: Track }));
    handle.dispatchEvent(pointer('pointermove', { x: 100, y: Track + 36 }));
    flushFrame();
    handle.dispatchEvent(pointer('pointerup', { x: 100, y: Track + 36 }));
    flush();
    expect(m.shell.bands.of('track')?.size).toBe(Track + 36);
    // kept: its content growing does not change it
    m.q<HTMLButtonElement>('[data-add-row]')!.click();
    ro.resize(band(m, 'track').querySelector('[data-band-body] > *')!, { height: 3 * TrackRowPx + 4 });
    expect(px(band(m, 'track'), 'height')).toBe(Track + 36);
    key(handle, 'ArrowUp');
    expect(m.shell.bands.of('track')?.size).toBe(Track + 20);
    handle.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    flush();
    expect(m.shell.bands.of('track')?.size).toBeUndefined();
    expect(px(band(m, 'track'), 'height')).toBe(3 * TrackRowPx + 4);
  });
});

describe('little chrome and fold (the twin’s little chrome and fold)', () => {
  const end = (m: Story, ref: string) => band(m, ref).querySelector<HTMLElement>('[data-band-end]')!;
  afterEach(closeMenus);

  it('shows its fold and menu at its end on hover or focus (no title), and the menu on a right-click', () => {
    const m = mount();
    expect(band(m, 'track').querySelector('header:not([hidden])')).toBeNull();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(false);
    band(m, 'track').dispatchEvent(new PointerEvent('pointerenter'));
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(true);
    vi.useFakeTimers();
    band(m, 'track').dispatchEvent(new PointerEvent('pointerleave'));
    vi.advanceTimersByTime(BandChromeLingerMs);
    vi.useRealTimers();
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(false);
    end(m, 'track').querySelector<HTMLElement>('[data-band-menu] button')!.focus();
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(true);
    menuOf(m, 'scale');
    // Fold is the button at its end, never repeated in the menu
    expect(rows().map((r) => r.textContent?.trim())).not.toContain('Fold');
  });

  it('folded, takes no room; its button joins one stack in the app’s corner, the app’s Fit part after it', () => {
    const m = mount();
    const stack = () => m.q<HTMLElement>('[data-band-stack]')!;
    const buttons = () => [
      ...m.root.querySelectorAll<HTMLElement>('[data-band-stack] [data-band-fold="unfold"] button'),
    ];
    const before = m.shell.free.value;
    band(m, 'track').querySelector<HTMLElement>('[data-band-fold] button')!.click();
    flush();
    expect(m.shell.free.value.y).toBe(before.y - Track);
    expect(m.shell.free.value.height).toBe(before.height + Track);
    expect(band(m, 'track').hidden).toBe(true);
    expect(buttons().map((b) => b.getAttribute('aria-label'))).toEqual(['Unfold Track']);
    const f = m.shell.free.value;
    expect(stack().style.top).toBe(`${f.y + 8}px`);
    expect(stack().style.right).toBe(`${W - (f.x + f.width) + 8}px`);
    const parts = [...stack().querySelectorAll<HTMLElement>('[data-stack-part]')].map((p) => p.dataset.stackPart);
    expect(parts).toEqual(['band:track', 'fit']);
    // the Colour bar folds into the same stack, after the Track; its width given back
    const w = m.shell.free.value.width;
    band(m, 'colourBar').querySelector<HTMLElement>('[data-band-fold] button')!.click();
    flush();
    expect(m.shell.free.value.width).toBeGreaterThan(w);
    expect(buttons().map((b) => b.getAttribute('aria-label'))).toEqual(['Unfold Track', 'Unfold Colour bar']);
    expect(stack().style.right).toBe('8px');
    buttons()[0].click();
    flush();
    expect(px(band(m, 'track'), 'height')).toBe(Track);
    expect(buttons().map((b) => b.getAttribute('aria-label'))).toEqual(['Unfold Colour bar']);
  });

  it('the app picks the corner (Folded to)', () => {
    const m = mount({ foldTo: 'bottom-left', setup: (s) => s.bands.fold('track', true) });
    const stack = m.q<HTMLElement>('[data-band-stack]')!;
    const f = m.shell.free.value;
    expect(stack.style.left).toBe(`${f.x + 8}px`);
    expect(stack.style.bottom).toBe(`${H - (f.y + f.height) + 8}px`);
  });
});

describe('hover (the twin’s hover)', () => {
  // frames run by hand (the relay sends the last move once a frame; the label hides a frame after it is emptied)
  const host = DomHost.requestAnimationFrame;
  let queue: ((t: number) => void)[] = [];
  const frame = () => {
    const run = queue;
    queue = [];
    for (const f of run) f(0);
  };
  beforeEach(() => {
    vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
    DomHost.requestAnimationFrame = (f) => {
      queue.push(f);
      return 0;
    };
  });
  afterEach(() => {
    for (let i = 0; i < 10 && queue.length; i++) frame();
    DomHost.requestAnimationFrame = host;
    queue = [];
  });

  it("drives the stage's hover label from the Track's cells; leaving the band, it goes", async () => {
    const m = mount();
    await Promise.resolve(); // the label's listeners attach once it is in the page
    const track = band(m, 'track');
    const cell = track.querySelector<HTMLElement>('[data-row="1"] [data-cell="42"]')!;
    track.dispatchEvent(new PointerEvent('pointerenter', { clientX: 200, clientY: 10 }));
    cell.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, clientX: 200, clientY: 10 }));
    cell.dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: 200, clientY: 10 }));
    frame();
    flush();
    const label = m.q<HTMLElement>('[data-msui-stage] [data-placement="corner"]')!;
    expect(label.textContent).toContain('Cell 42 · Row 1');
    expect(label.hasAttribute('aria-hidden')).toBe(false);
    track.dispatchEvent(new PointerEvent('pointerleave', { clientX: 200, clientY: 300 }));
    flush();
    frame();
    frame();
    expect(label.getAttribute('aria-hidden')).toBe('true');
  });
});
