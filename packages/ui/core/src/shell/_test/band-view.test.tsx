/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bands drawn (shell §2.1, Bands): each band at the model's box, its body the view's; over the content its backdrop
// fading past it (the faded part taking no pointer), pushing it a pane whose hairline is on its inner edge and the
// region inset by it. jsdom lays nothing out: boxes are the model's, and the pointer rules are read from the CSS.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { DomHost, flush, flushFrame, render } from '../../dom/index.js';
import { Stage } from '../../stage/stage.js';
import { StageModel } from '../../stage/stage-model.js';
import { pointer, stubPointerCapture } from '../../testing/gestures.js';
import { applyGeneratedSheet } from '../../testing/sheet.js';
import { BandChromeLingerMs, bandMenu } from '../band-view.js';
import { FoldedBands } from '../parts/bands.js';
import type { ShellOptions } from '../shell-model.js';
import { key, type Mounted, mountShell, probeView, stubResizeObserver } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
});

function mountBands(options: ShellOptions = {}): Mounted {
  m = mountShell(
    [
      probeView('track', { region: { size: 60 }, moves: true }),
      probeView('bar', { region: { size: 50 }, moves: true, placements: { edges: ['left', 'right'] } }),
    ],
    { moves: 'all', ...options },
  );
  m.shell.setArea(800, 400);
  m.shell.place('track', 'band', 'top');
  m.shell.place('bar', 'band', 'right');
  flush();
  return m;
}

const band = (m: Mounted, ref: string) => m.q<HTMLElement>(`[data-band="${ref}"]`)!;
const px = (el: HTMLElement, p: 'left' | 'top' | 'width' | 'height') => Number.parseFloat(el.style[p]);

const css = readFileSync(path.resolve(import.meta.dirname, '..', '_generated/bands.module.css.ts'), 'utf8');
const shellCss = readFileSync(path.resolve(import.meta.dirname, '..', '_generated/shell.module.css.ts'), 'utf8');
const rule = (selector: string) => {
  const at = css.indexOf(`${selector} {`);
  return at < 0 ? '' : css.slice(at, css.indexOf('\n}', at));
};

describe('bands drawn', () => {
  it('the wheel goes on from the view’s own scroll area in a band, and stops at it elsewhere', () => {
    const m = mountBands();
    const inner = (ref: string) => m.q(`[data-msui-view="${ref}"] [data-view-body] [data-axis]`)!;
    expect(inner('track').hasAttribute('data-chain')).toBe(true);
    // the kept body follows where its view is shown
    m.shell.place('track', 'beside', 'right');
    flush();
    expect(band(m, 'track')?.hidden ?? true).toBe(true);
    expect(inner('track').hasAttribute('data-chain')).toBe(false);
    m.shell.place('track', 'band', 'top');
    flush();
    expect(inner('track').hasAttribute('data-chain')).toBe(true);
  });

  it('lays each band at its box with its body, a region named by its title', () => {
    const m = mountBands();
    const track = band(m, 'track');
    expect([px(track, 'left'), px(track, 'top'), px(track, 'width'), px(track, 'height')]).toEqual([0, 0, 800, 60]);
    expect(track.getAttribute('aria-label')).toBe('Track');
    expect(track.querySelector('[data-probe="track"]')).not.toBeNull();
    const bar = band(m, 'bar');
    expect([px(bar, 'left'), px(bar, 'top'), px(bar, 'width'), px(bar, 'height')]).toEqual([750, 60, 50, 340]);
    expect(bar.dataset.edge).toBe('right');
  });

  it('over: the backdrop fades past its inner edge and the fade takes no pointer; the layer takes none but its bands', () => {
    const m = mountBands();
    const track = band(m, 'track');
    expect(track.dataset.mode).toBe('over');
    expect(track.querySelector('[data-band-fade]')).not.toBeNull();
    expect(rule('.msui-shell-bands-fade')).toContain('pointer-events: none');
    expect(rule('.msui-shell-bands-layer')).toContain('pointer-events: none');
    expect(rule('.msui-shell-bands-band')).toContain('pointer-events: auto');
    expect(rule('.msui-shell-bands-band')).toContain(
      'color-mix(in srgb, var(--msui-stage-color, var(--msui-surface)) 70%',
    );
    // nothing pushed: the region fills the main area
    expect(m.main().style.getPropertyValue('--msui-shell-push-top')).toBe('0px');
  });

  it('what it draws to press is a row high (24 px), none a small control: a band’s end, its header, a pane’s header', () => {
    m = mountShell(
      [
        probeView('track', { region: { size: 60 }, moves: true }),
        probeView('titled', { region: { size: 60 }, moves: true, band: { header: {} } }),
        probeView('plot', { moves: true }),
      ],
      { moves: 'all' },
    );
    m.shell.setArea(800, 400);
    m.shell.place('track', 'band', 'top');
    m.shell.place('titled', 'band', 'bottom');
    m.shell.place('plot', 'beside', 'right');
    flush();
    const buttons = (at: string) => m!.root.querySelectorAll(`${at} button`).length;
    expect(buttons('[data-band-end]')).toBe(2);
    expect(buttons('[data-band-header]')).toBe(3);
    expect(buttons('[data-msui-view="plot"] > header')).toBeGreaterThan(0);
    expect(m.root.querySelectorAll('button.msui-button-small, button.msui-button-tiny')).toHaveLength(0);
    // the icon keeps a small control's size
    const sheets = ['bands', 'view'].map((n) =>
      applyGeneratedSheet(path.resolve(import.meta.dirname, '..', `_generated/${n}.module.css.ts`)),
    );
    try {
      for (const b of m.root.querySelectorAll('[data-band-end] button, [data-band-header] button, header button'))
        expect(getComputedStyle(b).getPropertyValue('--msui-button-icon')).toBe('var(--msui-icon-sm)');
    } finally {
      for (const remove of sheets) remove();
    }
  });

  it('bare: no padding around its view', () => {
    const shown = mountShell([
      probeView('plain', { home: 'band', region: { size: 40 } }),
      probeView('bare', { home: 'band', band: { bare: true }, region: { size: 40 } }),
    ]);
    m = shown;
    m.shell.setArea(800, 400);
    m.shell.show('plain');
    m.shell.show('bare');
    flush();
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '..', '_generated/view.module.css.ts'));
    try {
      // its content's box, in the view's body
      const box = (ref: string) => band(shown, ref).querySelector('.msui-shell-view-bodyContent')!;
      expect(getComputedStyle(box('plain')).padding).not.toBe('0px');
      expect(getComputedStyle(box('bare')).padding).toBe('0px');
    } finally {
      remove();
    }
  });

  it('bare, pushing: no line of its own (its view covers it but in the room of its buttons, a stub there)', () => {
    const shown = mountShell([
      probeView('plain', { home: 'band', band: { mode: 'push' }, region: { size: 40 } }),
      probeView('bare', { home: 'band', band: { mode: 'push', bare: true }, region: { size: 40 } }),
    ]);
    m = shown;
    m.shell.setArea(800, 400);
    m.shell.show('plain');
    m.shell.show('bare');
    flush();
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '..', '_generated/bands.module.css.ts'));
    try {
      const line = (ref: string) => getComputedStyle(band(shown, ref)).getPropertyValue('box-shadow');
      expect(line('plain')).toMatch(/^inset /);
      expect(line('bare')).toBe('none');
    } finally {
      remove();
    }
  });

  it('push: no fade, its hairline on its inner edge, the region inset by it', () => {
    const m = mountBands();
    m.shell.bands.setMode('track', 'push');
    flush();
    const track = band(m, 'track');
    expect(track.dataset.mode).toBe('push');
    expect(track.querySelector('[data-band-fade]')).toBeNull();
    // its hairline on its inner edge: a top band's under it
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '..', '_generated/bands.module.css.ts'));
    try {
      expect(getComputedStyle(track).getPropertyValue('box-shadow')).toMatch(/^inset 0 -1px 0\b/);
    } finally {
      remove();
    }
    expect(m.main().style.getPropertyValue('--msui-shell-push-top')).toBe('60px');
    // the region inset: the content and the panes beside it
    expect(shellCss).toMatch(/\.msui-shell-region \{[^}]*inset: var\(--msui-shell-push-top, 0\)/);
  });

  it('keeps the body as the band moves to another edge; hidden, it is gone and the region whole', () => {
    const m = mountBands();
    const input = band(m, 'track').querySelector<HTMLInputElement>('[data-input="track"]')!;
    input.value = 'kept';
    m.shell.place('track', 'band', 'bottom');
    flush();
    const track = band(m, 'track');
    expect(track.dataset.edge).toBe('bottom');
    expect(px(track, 'top')).toBe(400 - 60);
    expect(track.querySelector<HTMLInputElement>('[data-input="track"]')!.value).toBe('kept');
    m.shell.place('track', 'off');
    flush();
    expect(m.q('[data-band="track"]')).toBeNull();
  });
});

describe('along the content’s own edge', () => {
  function withPane(options: ShellOptions = {}) {
    m = mountShell(
      [
        probeView('track', { region: { size: 60 }, moves: true }),
        probeView('plot', { home: 'stage', region: { side: 'right', size: 200 } }),
      ],
      { moves: 'all', ...options },
    );
    m.shell.setArea(800, 400);
    m.shell.show('plot');
    m.shell.place('track', 'band', 'top');
    flush();
    return m;
  }

  for (const docking of ['beside', 'over'] as const) {
    it(`${docking}: a band and the folded stack lie along the content, never over a pane beside it`, () => {
      const m = withPane({ docking });
      const c = m.shell.contentRect.value;
      const track = band(m, 'track');
      expect([px(track, 'left'), px(track, 'top'), px(track, 'width')]).toEqual([0, 0, 600]);
      expect(c).toEqual({ x: 0, y: 60, width: 600, height: 340 });
      m.shell.bands.fold('track', true);
      flush();
      const stack = m.q<HTMLElement>('[data-band-stack]')!;
      // the content's top right, 8 px in: left of the pane beside it
      expect(stack.style.right).toBe(`${800 - 600 + 8}px`);
      expect(stack.style.top).toBe('8px');
    });
  }

  it('pushing: the band spans the content and the pane beside it, the region inside it', () => {
    const m = withPane();
    m.shell.bands.setMode('track', 'push');
    flush();
    expect(m.main().style.getPropertyValue('--msui-shell-push-top')).toBe('60px');
    expect(m.shell.contentRect.value).toEqual({ x: 0, y: 60, width: 600, height: 340 });
    expect(px(band(m, 'track'), 'width')).toBe(800);
  });

  it('under a replace the bands and their stack are away; back when it ends', () => {
    const m = withPane();
    m.shell.place('plot', 'replace');
    flush();
    expect(band(m, 'track').hidden).toBe(true);
    expect(m.shell.bands.geometry.value.boxes).toEqual([]);
    m.shell.place('plot', 'beside', 'right');
    flush();
    expect(band(m, 'track').hidden).toBe(false);
    expect(px(band(m, 'track'), 'width')).toBe(600);
  });
});

describe('folded where the app places them', () => {
  it('foldTo app: no stack of the shell’s; FoldedBands draws the buttons where the app puts it', () => {
    m = mountShell([probeView('track', { region: { size: 60 }, moves: true })], {
      moves: 'all',
      band: { foldTo: 'app' },
    });
    const shell = m.shell;
    const app = m.q<HTMLElement>('[data-app-main]')!;
    const stop = render(() => <FoldedBands shell={shell} />, app);
    m.shell.setArea(800, 400);
    m.shell.place('track', 'band', 'top');
    m.shell.bands.fold('track', true);
    flush();
    expect(m.q('[data-msui-bands] [data-band-stack]')).toBeNull();
    const button = m.q<HTMLButtonElement>('[data-app-main] [data-band-fold="unfold"] button')!;
    expect(button.getAttribute('aria-label')).toBe('Unfold Track');
    button.click();
    flush();
    expect(m.shell.bands.folded()).toEqual([]);
    stop();
  });
});

describe('the fit drawn', () => {
  it("takes its content's measured extent, at most 0.4 of the main area, the body scrolling past it", () => {
    const ro = stubResizeObserver();
    const m = mountBands();
    const frame = band(m, 'track').querySelector<HTMLElement>('[data-band-body] > *')!;
    ro.resize(frame, { height: 80 });
    expect(px(band(m, 'track'), 'height')).toBe(80);
    ro.resize(frame, { height: 500 });
    expect(px(band(m, 'track'), 'height')).toBe(160);
    // by the one bar, in a gutter of its own (never over the content), the wheel going on at its end
    const area = band(m, 'track').querySelector<HTMLElement>('[data-band-body]')!.closest<HTMLElement>('[data-axis]')!;
    expect({ ...area.dataset }).toMatchObject({ axis: 'y', chain: '', gutter: '' });
  });

  it('a drag on its inner edge keeps a size, written once a frame; a double-click fits again; the arrows step it', () => {
    stubPointerCapture();
    const m = mountBands();
    const handle = band(m, 'track').querySelector<HTMLElement>('[data-band-resize]')!;
    expect(handle.getAttribute('role')).toBe('separator');
    expect(handle.getAttribute('aria-label')).toBe('Resize Track');
    let writes = 0;
    const sub = m.shell.layout.subscribe(() => writes++);
    writes = 0;
    handle.dispatchEvent(pointer('pointerdown', { x: 10, y: 60 }));
    handle.dispatchEvent(pointer('pointermove', { x: 10, y: 70 }));
    handle.dispatchEvent(pointer('pointermove', { x: 10, y: 80 }));
    handle.dispatchEvent(pointer('pointermove', { x: 10, y: 96 }));
    expect(writes).toBe(0);
    flushFrame();
    flush();
    // three moves, one frame: one layout write
    expect(writes).toBe(1);
    handle.dispatchEvent(pointer('pointerup', { x: 10, y: 96 }));
    flush();
    expect(m.shell.bands.of('track')?.size).toBe(96);
    expect(px(band(m, 'track'), 'height')).toBe(96);
    sub.unsubscribe();
    // the gesture is one undo step
    m.shell.undoLayout();
    flush();
    expect(m.shell.bands.of('track')?.size).toBeUndefined();
    key(handle, 'ArrowDown');
    expect(m.shell.bands.of('track')?.size).toBe(76);
    handle.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    flush();
    expect(m.shell.bands.of('track')?.size).toBeUndefined();
    expect(px(band(m, 'track'), 'height')).toBe(60);
  });
});

describe('little chrome', () => {
  const end = (m: Mounted, ref: string) => band(m, ref).querySelector<HTMLElement>('[data-band-end]')!;
  const rows = () => [...document.querySelectorAll<HTMLElement>('[role^="menuitem"]')];
  const row = (label: string) => rows().find((r) => r.textContent?.trim() === label);
  const closeMenus = () => {
    for (const el of document.querySelectorAll('[role="menu"]')) el.remove();
  };
  afterEach(closeMenus);

  it('has no header and no title: its fold and its menu at its end, shown on hover or with the focus in it', () => {
    const m = mountBands();
    const track = band(m, 'track');
    expect(track.querySelector('header:not([hidden])')).toBeNull();
    expect(end(m, 'track').textContent?.trim()).toBe('');
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(false);
    track.dispatchEvent(new PointerEvent('pointerenter'));
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(true);
    // the pointer on its way to them leaves the band: they wait for it, and go when it does not come
    vi.useFakeTimers();
    track.dispatchEvent(new PointerEvent('pointerleave'));
    vi.advanceTimersByTime(BandChromeLingerMs - 1);
    track.dispatchEvent(new PointerEvent('pointerenter'));
    vi.advanceTimersByTime(BandChromeLingerMs);
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(true);
    track.dispatchEvent(new PointerEvent('pointerleave'));
    vi.advanceTimersByTime(BandChromeLingerMs);
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(false);
    vi.useRealTimers();
    // the keys reach them: the focus in it shows them
    const menuButton = end(m, 'track').querySelector<HTMLButtonElement>('[data-band-menu] button')!;
    expect(menuButton.tabIndex).toBe(0);
    expect(menuButton.getAttribute('aria-haspopup')).toBe('menu');
    menuButton.focus();
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(true);
    expect(end(m, 'track').querySelector('[data-band-fold] button')!.getAttribute('aria-label')).toBe('Fold Track');
  });

  it('opens its menu on a right-click anywhere on it: Over or Push, Move to, Nearer the edge, Hide (Fold is its button)', () => {
    const m = mountBands();
    // the app's move puts it at the top (a placement asked of the person would be refused there)
    m.shell.move('bar', { kind: 'band', edge: 'top' });
    flush();
    band(m, 'bar').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40 }));
    flush();
    const labels = rows().map((r) => r.textContent?.trim());
    expect(labels).toEqual(
      expect.arrayContaining(['Over the content', 'Pushing it', 'Move to', 'Nearer the edge', 'Hide']),
    );
    expect(labels).not.toContain('Fold');
    expect(row('Over the content')!.getAttribute('aria-checked')).toBe('true');
    row('Nearer the edge')!.click();
    flush();
    expect(m.shell.bands.list.map((b) => b.views[0])).toEqual(['bar', 'track']);
  });

  it('shows its menu (⋯) only while the menu has rows: a band the person may neither move nor hide has its fold alone', () => {
    m = mountShell([probeView('fixed', { region: { size: 40 }, removable: false })]);
    m.shell.setArea(800, 400);
    m.shell.move('fixed', { kind: 'band', edge: 'top' });
    flush();
    expect(bandMenu(m.shell, 'fixed')).toEqual([]);
    expect(end(m, 'fixed').querySelector<HTMLElement>('[data-band-menu]')!.hidden).toBe(true);
    expect(end(m, 'fixed').querySelector('[data-band-fold] button')).not.toBeNull();
  });

  it('puts its fold and menu past its inner edge, over none of its content, `band.end` px from its end', () => {
    m = mountShell(
      [
        probeView('track', { region: { size: 60 }, moves: true }),
        probeView('ruled', { region: { size: 60 }, moves: true, band: { end: 8 } }),
      ],
      { moves: 'all' },
    );
    m.shell.setArea(800, 400);
    m.shell.place('track', 'band', 'top');
    m.shell.place('ruled', 'band', 'top');
    flush();
    expect(band(m, 'ruled').style.getPropertyValue('--msui-band-end')).toBe('8px');
    expect(band(m, 'track').style.getPropertyValue('--msui-band-end')).toBe('0px');
    const chrome = rule('.msui-shell-bands-end');
    for (const [edge, past, along] of [
      ['top', 'top', 'right'],
      ['bottom', 'bottom', 'right'],
      ['left', 'left', 'bottom'],
      ['right', 'right', 'bottom'],
    ]) {
      const at = chrome.slice(chrome.indexOf(`[data-edge="${edge}"] > & {`)).split('}')[0];
      expect(at).toContain(`${past}: 100%`);
      expect(at).toContain(`${along}: var(--msui-band-end, 0px)`);
    }
  });

  it('keeps room for them at its own end where another band lies past its inner edge, over neither’s content', () => {
    const m = mountBands();
    m.shell.place('bar', 'band', 'right');
    flush();
    // the track's right end lies over the bar's top; the bar's bottom end over the content
    expect(end(m, 'track').hasAttribute('data-inside')).toBe(true);
    expect(end(m, 'bar').hasAttribute('data-inside')).toBe(false);
    // two at one edge: the outer one's
    m.shell.move('bar', { kind: 'band', edge: 'top' });
    flush();
    expect(end(m, 'track').hasAttribute('data-inside')).toBe(true);
    expect(end(m, 'bar').hasAttribute('data-inside')).toBe(false);
    m.shell.bands.fold('bar', true);
    flush();
    expect(end(m, 'track').hasAttribute('data-inside')).toBe(false);
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '..', '_generated/bands.module.css.ts'));
    try {
      expect(getComputedStyle(end(m, 'track')).position).toBe('absolute');
      m.shell.bands.fold('bar', false);
      flush();
      expect(getComputedStyle(end(m, 'track')).position).toBe('static');
    } finally {
      remove();
    }
  });

  it('keeps that room where a pane’s header lies past it: a pushing band over a pane beside the content', () => {
    m = mountShell(
      [
        probeView('track', { region: { size: 60 }, moves: true, band: { mode: 'push' } }),
        probeView('plot', { region: { size: 200 }, moves: true }),
        probeView('stage', { canvas: true, region: { size: 200 }, moves: true }),
      ],
      { moves: 'all' },
    );
    const { shell } = m;
    shell.setArea(800, 400);
    shell.place('track', 'band', 'top');
    flush();
    const inside = () => end(m!, 'track').hasAttribute('data-inside');
    expect(inside()).toBe(false);
    shell.place('plot', 'beside', 'right');
    flush();
    expect(inside()).toBe(true);
    // over the content alone, no pane is under them
    shell.bands.setMode('track', 'over');
    flush();
    expect(inside()).toBe(false);
    shell.bands.setMode('track', 'push');
    shell.close('plot');
    // a canvas alone in its pane has no header
    shell.place('stage', 'beside', 'right');
    flush();
    expect(inside()).toBe(false);
  });

  it('waits only for a pointer that left by its inner edge near them and comes nearer; not for one that goes elsewhere', () => {
    vi.useFakeTimers();
    const m = mountBands();
    m.shell.close('bar');
    flush();
    const track = band(m, 'track');
    track.getBoundingClientRect = () => new DOMRect(0, 0, 800, 60);
    end(m, 'track').getBoundingClientRect = () => new DOMRect(748, 60, 52, 24);
    const at = (type: string, clientX: number, clientY: number, pointerType = 'mouse') => {
      const to = type === 'pointermove' ? document : track;
      to.dispatchEvent(new PointerEvent(type, { clientX, clientY, pointerType }));
      flush();
      return end(m, 'track').hasAttribute('data-shown');
    };
    const wait = () => (
      vi.advanceTimersByTime(BandChromeLingerMs), flush(), end(m, 'track').hasAttribute('data-shown')
    );
    // far from them, or by another side: gone at once
    expect(at('pointerenter', 300, 30)).toBe(true);
    expect(at('pointerleave', 300, 61)).toBe(false);
    at('pointerenter', 780, 30);
    expect(at('pointerleave', 801, 30)).toBe(false);
    // near: while it comes nearer
    at('pointerenter', 680, 30);
    expect(at('pointerleave', 690, 62)).toBe(true);
    expect(at('pointermove', 710, 66)).toBe(true);
    expect(at('pointermove', 700, 80)).toBe(false);
    // it stands still: gone after a while; a press past the band ends it
    at('pointerenter', 680, 30);
    expect(at('pointerleave', 690, 62)).toBe(true);
    expect(wait()).toBe(false);
    at('pointerenter', 680, 30);
    at('pointerleave', 690, 62);
    document.body.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(false);
    // a finger lifted: they stay a while to be pressed
    at('pointerenter', 300, 30, 'touch');
    expect(at('pointerleave', 300, 30, 'touch')).toBe(true);
    expect(wait()).toBe(false);
    vi.useRealTimers();
  });

  it('has no Nearer the edge when nothing of its mode is before it', () => {
    const m = mountBands();
    m.shell.bands.setMode('track', 'push');
    m.shell.move('bar', { kind: 'band', edge: 'top' });
    flush();
    expect(bandMenu(m.shell, 'bar').some((i) => i.id === 'band-nearer')).toBe(false);
    m.shell.bands.setMode('bar', 'push');
    expect(bandMenu(m.shell, 'bar').some((i) => i.id === 'band-nearer')).toBe(true);
  });

  it('through the keys: Shift+F10 and the menu key open it from its controls; Move to greys a refused edge', () => {
    const m = mountBands();
    const menuButton = end(m, 'track').querySelector<HTMLButtonElement>('[data-band-menu] button')!;
    menuButton.focus();
    key(menuButton, 'F10', { shiftKey: true });
    expect(row('Pushing it')).toBeDefined();
    row('Pushing it')!.click();
    flush();
    expect(m.shell.bands.modeOf('track')).toBe('push');
    closeMenus();
    key(menuButton, 'ContextMenu');
    row('Move to')!.click();
    flush();
    const left = row('Left')!;
    expect(left.getAttribute('aria-disabled')).toBe('true');
    expect(left.getAttribute('aria-description')).toContain('does not lie at the left');
    row('Bottom')!.click();
    flush();
    expect(m.shell.placements.placed('track')).toEqual({ placement: 'band', side: 'bottom' });
  });

  it('Hide hides it in place; Put back returns it to its edge', () => {
    const m = mountBands();
    band(m, 'track').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    flush();
    row('Hide')!.click();
    flush();
    expect(m.q('[data-band="track"]')).toBeNull();
    band(m, 'bar').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    flush();
    row('Put back')!.click();
    flush();
    row('Put back Track')!.click();
    flush();
    expect(m.shell.placements.placed('track')).toEqual({ placement: 'band', side: 'top' });
  });
});

describe('folded, no room', () => {
  const stack = (m: Mounted) => m.q<HTMLElement>('[data-band-stack]')!;
  const buttons = (m: Mounted) => m.qa<HTMLElement>('[data-band-stack] [data-band-fold="unfold"] button');

  it('gives its room back; its icon button joins one stack at the free rectangle’s top right, over the bands', () => {
    const m = mountBands();
    expect(stack(m).hidden).toBe(true);
    const before = m.shell.free.value;
    band(m, 'track').querySelector<HTMLElement>('[data-band-fold] button')!.click();
    flush();
    expect(m.shell.free.value.y).toBe(before.y - 60);
    expect(band(m, 'track').hidden).toBe(true);
    expect(stack(m).hidden).toBe(false);
    expect(buttons(m).map((b) => b.getAttribute('aria-label'))).toEqual(['Unfold Track']);
    expect(buttons(m)[0].querySelector('svg')).not.toBeNull();
    const f = m.shell.free.value;
    expect(stack(m).style.top).toBe(`${f.y + 8}px`);
    expect(stack(m).style.right).toBe(`${800 - (f.x + f.width) + 8}px`);
    expect(css).toMatch(/\.msui-shell-bands-stack \{[^}]*z-index: 3/);
    // the bar folds into the same stack, after the track; its width given back
    band(m, 'bar').querySelector<HTMLElement>('[data-band-fold] button')!.click();
    flush();
    expect(buttons(m).map((b) => b.getAttribute('aria-label'))).toEqual(['Unfold Track', 'Unfold Bar']);
    expect(stack(m).style.right).toBe('8px');
    // a press unfolds it at its size
    buttons(m)[0].click();
    flush();
    expect(px(band(m, 'track'), 'height')).toBe(60);
    expect(buttons(m).map((b) => b.getAttribute('aria-label'))).toEqual(['Unfold Bar']);
  });

  it('lies further in than an open band’s fold and menu at its corner: neither over the other', () => {
    const m = mountBands();
    m.shell.move('bar', { kind: 'band', edge: 'top' });
    m.shell.bands.fold('bar', true);
    flush();
    // the track open at the top, its buttons 24 px under it at the right
    expect(stack(m).style.top).toBe(`${60 + 24 + 8}px`);
    expect(stack(m).style.right).toBe('8px');
    m.shell.bands.fold('track', true);
    flush();
    expect(stack(m).style.top).toBe('8px');
  });

  it('opens its menu on a right-click on its button (Unfold first); the corner and the app’s parts are the app’s', () => {
    m = mountShell(
      [probeView('track', { region: { size: 60 }, moves: true })],
      { moves: 'all', band: { foldTo: 'bottom-left' } },
      {
        bandCorner: [
          {
            id: 'fit',
            view: () => (
              <button type="button" data-app-part="">
                Fit
              </button>
            ),
          },
        ],
      },
    );
    m.shell.setArea(800, 400);
    m.shell.place('track', 'band', 'top');
    m.shell.bands.fold('track', true);
    flush();
    const s = m.q<HTMLElement>('[data-band-stack]')!;
    expect(s.style.left).toBe('8px');
    expect(s.style.bottom).toBe('8px');
    const parts = m.qa<HTMLElement>('[data-band-stack] [data-stack-part]').map((p) => p.dataset.stackPart);
    expect(parts).toEqual(['band:track', 'fit']);
    m.q('[data-band-fold="unfold"]')!.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    flush();
    const first = document.querySelector<HTMLElement>('[role^="menuitem"]')!;
    expect(first.textContent?.trim()).toBe('Unfold Track');
    first.click();
    flush();
    expect(m.shell.bands.folded()).toEqual([]);
    expect(m.qa('[data-band-stack] [data-stack-part]').length).toBe(1);
  });
});

describe('hover from a band', () => {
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

  it("drives the content's stage's hover label: shown over the band, gone as it leaves", async () => {
    const model = new StageModel({ empty: false, hoverPlacement: 'corner' });
    m = mountShell(
      [probeView('track', { region: { size: 60 }, moves: true })],
      { moves: 'all' },
      {
        main: () => <Stage model={model} canvas={<div />} corner={<span>tools</span>} />,
      },
    );
    m.shell.setArea(800, 400);
    m.shell.place('track', 'band', 'top');
    flush();
    await Promise.resolve(); // the label's listeners attach once it is in the page
    model.setHover(['Cell 42']);
    flush();
    const label = m.q<HTMLElement>('[data-msui-stage] [data-placement="corner"]')!;
    const track = band(m, 'track');
    track.dispatchEvent(new PointerEvent('pointerenter', { clientX: 200, clientY: 30 }));
    track
      .querySelector('[data-probe="track"]')!
      .dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: 200, clientY: 30 }));
    frame();
    flush();
    expect(label.textContent).toContain('Cell 42');
    expect(label.hasAttribute('aria-hidden')).toBe(false);
    track.dispatchEvent(new PointerEvent('pointerleave', { clientX: 200, clientY: 300 }));
    flush();
    frame();
    frame();
    expect(label.getAttribute('aria-hidden')).toBe('true');
    model.dispose();
  });
});
