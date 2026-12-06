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
import { afterEach, describe, expect, it } from 'vitest';
import { flush, flushFrame } from '../../dom/index.js';
import { pointer, stubPointerCapture } from '../../testing/gestures.js';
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

const css = readFileSync(path.resolve(import.meta.dirname, '..', '_generated/shell.module.css.ts'), 'utf8');
const rule = (selector: string) => {
  const at = css.indexOf(`${selector} {`);
  return at < 0 ? '' : css.slice(at, css.indexOf('\n}', at));
};

describe('bands drawn', () => {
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
    expect(rule('.msui-shell-bandFade')).toContain('pointer-events: none');
    expect(rule('.msui-shell-bands')).toContain('pointer-events: none');
    expect(rule('.msui-shell-band')).toContain('pointer-events: auto');
    expect(rule('.msui-shell-band')).toContain('color-mix(in srgb, var(--msui-stage-color, var(--msui-surface)) 70%');
    // nothing pushed: the region fills the main area
    expect(m.main().style.getPropertyValue('--msui-shell-push-top')).toBe('0px');
  });

  it('push: no fade, its hairline on its inner edge, the region inset by it', () => {
    const m = mountBands();
    m.shell.bands.setMode('track', 'push');
    flush();
    const track = band(m, 'track');
    expect(track.dataset.mode).toBe('push');
    expect(track.querySelector('[data-band-fade]')).toBeNull();
    expect(css).toContain('[data-mode="push"][data-edge="top"]');
    expect(m.main().style.getPropertyValue('--msui-shell-push-top')).toBe('60px');
    expect(css).toMatch(/\n\.msui-shell-region \{\s*inset: var\(--msui-shell-push-top, 0\)/);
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

describe('the fit drawn', () => {
  it("takes its content's measured extent, at most 0.4 of the main area, the body scrolling past it", () => {
    const ro = stubResizeObserver();
    const m = mountBands();
    const frame = band(m, 'track').querySelector<HTMLElement>('[data-band-body] > *')!;
    ro.resize(frame, { height: 80 });
    expect(px(band(m, 'track'), 'height')).toBe(80);
    ro.resize(frame, { height: 500 });
    expect(px(band(m, 'track'), 'height')).toBe(160);
    expect(css).toMatch(/\.msui-shell-bandBody \{[^}]*overflow: auto/);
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

  it('has no header: its title, menu and fold at its end, shown on hover or with the focus in it', () => {
    const m = mountBands();
    const track = band(m, 'track');
    expect(track.querySelector('header:not([hidden])')).toBeNull();
    expect(end(m, 'track').querySelector('[data-band-title]')!.textContent).toBe('Track');
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(false);
    track.dispatchEvent(new PointerEvent('pointerenter'));
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(true);
    track.dispatchEvent(new PointerEvent('pointerleave'));
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(false);
    // the keys reach them: the focus in it shows them
    const menuButton = end(m, 'track').querySelector<HTMLButtonElement>('[data-band-menu] button')!;
    expect(menuButton.tabIndex).toBe(0);
    expect(menuButton.getAttribute('aria-haspopup')).toBe('menu');
    menuButton.focus();
    flush();
    expect(end(m, 'track').hasAttribute('data-shown')).toBe(true);
    expect(end(m, 'track').querySelector('[data-band-fold] button')!.getAttribute('aria-label')).toBe('Fold Track');
  });

  it('opens its menu on a right-click anywhere on it: Fold, Over or Push, Move to, Nearer the edge, Hide', () => {
    const m = mountBands();
    // the app's move puts it at the top (a placement asked of the person would be refused there)
    m.shell.move('bar', { kind: 'band', edge: 'top' });
    flush();
    band(m, 'bar').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40 }));
    flush();
    const labels = rows().map((r) => r.textContent?.trim());
    expect(labels).toEqual(
      expect.arrayContaining(['Fold', 'Over the content', 'Pushing it', 'Move to', 'Nearer the edge', 'Hide']),
    );
    expect(row('Over the content')!.getAttribute('aria-checked')).toBe('true');
    row('Nearer the edge')!.click();
    flush();
    expect(m.shell.bands.list.map((b) => b.views[0])).toEqual(['bar', 'track']);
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
