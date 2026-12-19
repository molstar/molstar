// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A view's handle (shell §2.1, A view's handle): an element the app draws that drags its view as the shell's own frame
// does, and opens the view's places on a press without a drag. Driven with the browser's event order over
// `dock-geometry.ts`'s fed boxes.

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { derive } from '@molstar/core/reactive';
import { Toolbar } from '../../components/toolbar/toolbar.js';
import { flush, flushFrame, render } from '../../dom/index.js';
import { flushAnnouncements } from '../../dom/announce.js';
import { announcerRegion } from '../../testing/announcer.js';
import { dockLoader } from '../dock-load.js';
import { findView } from '../layout.js';
import { overItem } from '../placement-items.js';
import { viewHandle } from '../view-handle.js';
import { mountDocked } from './dock-geometry.js';
import { type Mounted, key, mountShell, probeView } from './fixture.js';

beforeAll(() => dockLoader.load());

let mounted: Mounted | undefined;
afterEach(() => {
  mounted?.dispose();
  mounted = undefined;
  flushAnnouncements();
  announcerRegion()?.remove();
});

function pointer(type: string, x: number, y: number): PointerEvent {
  return new PointerEvent(type, {
    bubbles: true,
    cancelable: true,
    composed: true,
    clientX: x,
    clientY: y,
    button: 0,
    buttons: type === 'pointerup' ? 0 : 1,
    pointerType: 'mouse',
    pointerId: 1,
  });
}

/** A grip the app draws in the main area, marked as Outline's handle. */
function grip(m: Mounted): HTMLButtonElement {
  const b = document.createElement('button');
  b.type = 'button';
  b.textContent = 'Outline grip';
  b.setAttribute('data-msui-view-handle', 'outline');
  m.main().append(b);
  return b;
}

const overlay = (m: Mounted) => m.q<HTMLElement>('[data-msui-dock]');
const menuRows = () => [...document.querySelectorAll<HTMLElement>('[role="menu"] [role^="menuitem"]')];
const groupOf = (m: Mounted, ref: string) => findView(m.shell.layout.value, ref)?.group;

/** Press at `from`, past the slop, to `to`; the frame run. */
function start(el: HTMLElement, from: [number, number], to: [number, number]): void {
  el.dispatchEvent(pointer('pointerdown', ...from));
  el.dispatchEvent(pointer('pointermove', from[0] + 6, from[1] + 2));
  el.dispatchEvent(pointer('pointermove', ...to));
  flushFrame();
}

/** The release and the click the browser sends after it (a mouse's: `detail` 1). */
function up(el: HTMLElement, at: [number, number]): void {
  el.dispatchEvent(pointer('pointerup', ...at));
  el.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true, detail: 1 }));
  flush();
}

describe('a view’s handle: a drag', () => {
  it('a press on a marked element moved past the slop starts the shell’s drag of its view; the drop moves it', () => {
    const m = (mounted = mountDocked());
    const b = grip(m);
    start(b, [300, 300], [120, 300]);
    expect(overlay(m)?.hidden).toBe(false);
    up(b, [120, 300]);
    expect(groupOf(m, 'outline')?.id).toBe(groupOf(m, 'files')?.id);
    // the click after the drop is the drag's: no menu
    expect(document.querySelector('[role="menu"]')).toBeNull();
    expect(m.shell.canUndoLayout.value).toBe(true);
  });

  it('Escape cancels: nothing moved, no menu', () => {
    const m = (mounted = mountDocked());
    const b = grip(m);
    const before = m.shell.layout.value;
    start(b, [300, 300], [120, 300]);
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    up(b, [120, 300]);
    expect(m.shell.layout.value).toBe(before);
    expect(overlay(m)?.hidden).toBe(true);
    expect(document.querySelector('[role="menu"]')).toBeNull();
  });

  it('a handle of a view in no place yet drags it there', () => {
    const m = (mounted = mountDocked({ moves: 'all' }, {}, []));
    m.shell.registerViews([{ ...m.shell.view('notes')!, id: 'chart', title: 'Chart', home: 'stage' }]);
    const b = grip(m);
    b.setAttribute('data-msui-view-handle', 'chart');
    expect(findView(m.shell.layout.value, 'chart')).toBeUndefined();
    start(b, [300, 300], [120, 300]);
    up(b, [120, 300]);
    expect(groupOf(m, 'chart')?.id).toBe(groupOf(m, 'files')?.id);
  });

  it('a mark naming no view, or a fixed view, starts nothing; a chosen view’s does', () => {
    // Notes chosen, Outline fixed
    const m = (mounted = mountDocked({ moves: 'chosen' }, { notes: { moves: true } }));
    const b = grip(m);
    const o = () => m.q<HTMLElement>('[data-msui-dock]')!;
    start(b, [300, 300], [120, 300]);
    expect(o().hidden).toBe(true);
    up(b, [120, 300]);
    b.setAttribute('data-msui-view-handle', 'nothing');
    start(b, [300, 300], [120, 300]);
    expect(o().hidden).toBe(true);
    up(b, [120, 300]);
    // the same press on a chosen view's mark drags
    b.setAttribute('data-msui-view-handle', 'notes');
    start(b, [300, 300], [120, 300]);
    expect(o().hidden).toBe(false);
    up(b, [120, 300]);
    expect(groupOf(m, 'notes')?.id).toBe(groupOf(m, 'files')?.id);
  });

  for (const home of [false, true]) {
    it(`a view over the content${home ? ' with a docked home' : ''}, dropped by its handle on its own group: back in its tab; one undo step`, () => {
      const m = (mounted = mountDocked({ moves: 'all' }, home ? { outline: { placements: { home: true } } } : {}));
      m.shell.place('outline', 'over', undefined, { by: 'person' });
      flush();
      const before = m.shell.layout.value;
      expect(before.hidden).toContain('outline');
      const b = grip(m);
      // the rail's group (620–960), its centre: Outline's own group, its tab hidden there
      start(b, [300, 300], [790, 300]);
      expect(overlay(m)?.getAttribute('data-zone')).toBe('home');
      up(b, [790, 300]);
      expect(m.shell.placements.over.value).toBeUndefined();
      expect(m.shell.layout.value.hidden).not.toContain('outline');
      expect(groupOf(m, 'outline')?.active).toBe('outline');
      expect(groupOf(m, 'outline')?.views).toEqual(['notes', 'outline']);
      m.shell.undoLayout();
      expect(m.shell.layout.value).toEqual(before);
    });
  }
});

describe('a view’s handle in the compact layout', () => {
  it('its press opens its view’s places (the drag is the desktop’s)', () => {
    const m = (mounted = mountShell([probeView('files', { home: 'left' }), probeView('outline')], { mode: 'compact' }));
    flush();
    const b = grip(m);
    b.dispatchEvent(pointer('pointerdown', 300, 300));
    up(b, [300, 300]);
    expect(menuRows().length).toBe(7);
    key(document.activeElement!, 'Escape');
    b.focus();
    key(b, 'F10', { shiftKey: true });
    expect(menuRows().length).toBe(7);
    key(document.activeElement!, 'Escape');
    expect(document.activeElement).toBe(b);
  });
});

describe('a view’s handle: a press without a drag', () => {
  it('opens the view’s places as a menu; a row places it, one undo step', () => {
    const m = (mounted = mountDocked());
    const b = grip(m);
    b.dispatchEvent(pointer('pointerdown', 300, 300));
    b.dispatchEvent(pointer('pointermove', 302, 300));
    up(b, [302, 300]);
    const rows = menuRows();
    expect(rows.map((r) => r.textContent)).toEqual([
      'Replace the content',
      'Beside the content, right',
      'Beside the content, left',
      'Beside the content, bottom',
      'Beside the content, top',
      'Over the content',
      'Off',
    ]);
    rows[1].click();
    flush();
    expect(m.shell.placements.placed('outline')).toEqual({ placement: 'beside', side: 'right' });
    expect(m.shell.canUndoLayout.value).toBe(true);
  });

  it('by the keys: a button’s activation opens it, the focus in it; Escape closes it, the focus back on the handle', () => {
    const m = (mounted = mountDocked());
    const b = grip(m);
    b.focus();
    // Enter on a button is its click (detail 0)
    b.click();
    flush();
    expect(menuRows().length).toBe(7);
    expect(document.querySelector('[role="menu"]')?.contains(document.activeElement)).toBe(true);
    key(document.activeElement!, 'Escape');
    expect(document.querySelector('[role="menu"]')).toBeNull();
    expect(document.activeElement).toBe(b);
    // Shift+F10 too
    key(b, 'F10', { shiftKey: true });
    expect(menuRows().length).toBe(7);
    key(document.activeElement!, 'Escape');
    expect(document.activeElement).toBe(b);
  });

  it('`viewHandle` makes an element that takes no focus a button in the tab order: Enter and Space open the menu', () => {
    const m = (mounted = mountDocked());
    const el = document.createElement('div');
    el.textContent = '⋮⋮';
    el.setAttribute('aria-label', 'Move Outline');
    m.main().append(el);
    const undo = viewHandle(el, 'outline');
    expect(el.getAttribute('role')).toBe('button');
    expect(el.tabIndex).toBe(0);
    expect(el.getAttribute('aria-haspopup')).toBe('menu');
    el.focus();
    key(el, 'Enter');
    expect(menuRows().length).toBe(7);
    key(document.activeElement!, 'Escape');
    expect(document.activeElement).toBe(el);
    key(el, ' ');
    expect(menuRows().length).toBe(7);
    key(document.activeElement!, 'Escape');
    undo();
    expect(el.hasAttribute('data-msui-view-handle')).toBe(false);
    expect(el.hasAttribute('role')).toBe(false);
    expect(el.hasAttribute('tabindex')).toBe(false);
    // no longer a handle: no menu, no drag
    key(el, 'Enter');
    expect(document.querySelector('[role="menu"]')).toBeNull();
  });

  it('a handle whose press is its own (`data-own-press`) drags, and opens no menu of the shell’s', () => {
    const m = (mounted = mountDocked());
    const b = grip(m);
    b.setAttribute('data-own-press', '');
    b.dispatchEvent(pointer('pointerdown', 300, 300));
    up(b, [300, 300]);
    expect(document.querySelector('[role="menu"]')).toBeNull();
    start(b, [300, 300], [120, 300]);
    up(b, [120, 300]);
    expect(groupOf(m, 'outline')?.id).toBe(groupOf(m, 'files')?.id);
  });
});

describe('the over view’s item: its face is the view’s handle', () => {
  /** The line's stand-in: a toolbar of the over view's items, in the shell. */
  function withLine(m: Mounted): () => void {
    const line = document.createElement('div');
    m.q('[data-msui-shell]')!.append(line);
    const shell = m.shell;
    const off = render(
      () => (
        <Toolbar
          groups={derive(overItem(shell), (items) => [{ id: 'over', label: 'Over the content', items }])}
          aria-label="Line"
        />
      ),
      line,
    );
    flush();
    return off;
  }
  const face = (m: Mounted) => m.q<HTMLElement>('[data-msui-view-handle]');

  it('marks the face (not the ✕) as the over view’s handle; it goes with the item', () => {
    const m = (mounted = mountDocked());
    const off = withLine(m);
    expect(face(m)).toBeNull();
    m.shell.place('outline', 'over');
    flush();
    const f = face(m)!;
    expect(f.getAttribute('data-msui-view-handle')).toBe('outline');
    expect(f.hasAttribute('data-own-press')).toBe(true);
    expect(m.q('button[aria-label="Close Outline"]')!.hasAttribute('data-msui-view-handle')).toBe(false);
    m.shell.place('outline', 'off');
    flush();
    expect(face(m)).toBeNull();
    off();
  });

  it('a drag from the face moves the view out of over, into a group; one undo step', () => {
    const m = (mounted = mountDocked());
    const off = withLine(m);
    m.shell.place('outline', 'over');
    flush();
    const f = face(m)!;
    start(f, [300, 10], [120, 300]);
    expect(overlay(m)?.hidden).toBe(false);
    up(f, [120, 300]);
    expect(m.shell.placements.over.value).toBeUndefined();
    expect(groupOf(m, 'outline')?.id).toBe(groupOf(m, 'files')?.id);
    m.shell.undoLayout();
    expect(groupOf(m, 'outline')?.id).not.toBe(groupOf(m, 'files')?.id);
    off();
  });

  it('a press without a drag opens the item’s own menu (the places), not a second one', () => {
    const m = (mounted = mountDocked());
    const off = withLine(m);
    m.shell.place('outline', 'over');
    flush();
    const f = face(m)!;
    f.focus();
    // the keys' activation (detail 0): the toolbar opens its menu, the focus in it
    f.click();
    flush();
    expect(document.querySelectorAll('[role="menu"]').length).toBe(1);
    const labels = menuRows().map((r) => r.textContent);
    expect(labels).toContain('Over the content');
    off();
  });
});
