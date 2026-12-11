// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The content's compass (shell §3.10): its centre and the content's area away from its edges, by the pointer over
// `dock-geometry.ts`'s fed boxes (the content 240–620 × 0–600, its centre 430 × 300).

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush, flushFrame } from '../../dom/index.js';
import { flushAnnouncements } from '../../dom/announce.js';
import { announcerRegion } from '../../testing/announcer.js';
import { dockLoader } from '../dock-load.js';
import { findView } from '../layout.js';
import { mountDocked } from './dock-geometry.js';
import type { Mounted } from './fixture.js';

beforeAll(() => dockLoader.load());

let mounted: Mounted | undefined;
afterEach(() => {
  mounted?.dispose();
  mounted = undefined;
  flushAnnouncements();
  announcerRegion()?.remove();
});

function mount(...args: Parameters<typeof mountDocked>): Mounted {
  return (mounted = mountDocked(...args));
}

/** Outline's drop on the content's centre is the stage's (`placements.drop`), with what else it says. */
const staged = (placements: object = {}) =>
  mount({ moves: 'all' }, { outline: { placements: { drop: 'stage', ...placements } } });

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

const overlay = (m: Mounted) => m.q('[data-msui-dock]')!;
const lit = (m: Mounted) => overlay(m).querySelector('[data-pictogram][data-on]')?.getAttribute('data-pictogram');

/** Press at `from`, past the slop, to `to`; the overlay's frame run. */
function start(el: HTMLElement, from: [number, number], to: [number, number]): void {
  el.dispatchEvent(pointer('pointerdown', ...from));
  el.dispatchEvent(pointer('pointermove', from[0] + 6, from[1] + 2));
  el.dispatchEvent(pointer('pointermove', ...to));
  flushFrame();
}

function up(el: HTMLElement, at: [number, number]): void {
  el.dispatchEvent(pointer('pointerup', ...at));
  el.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
  flush();
}

describe('the content’s compass: its centre', () => {
  it('a view whose drop is the stage’s but that allows neither over nor in place: the centre floats a window', () => {
    const m = staged({ refuse: { over: 'No', replace: 'No' } });
    const b = m.railButton('Outline')!;
    start(b, [980, 50], [430, 300]);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    expect(lit(m)).toBe('window');
    up(b, [430, 300]);
    expect(findView(m.shell.layout.value, 'outline')!.window).toBeDefined();
  });

  it('by default (`placements.drop` unset: `window`) the centre floats a window, no In place nor Over', () => {
    const m = mount();
    const b = m.railButton('Outline')!;
    start(b, [980, 50], [330, 450]);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    expect(lit(m)).toBe('window');
    expect(overlay(m).querySelector('[data-pictogram="over"], [data-pictogram="replace"]')).toBeNull();
    up(b, [330, 450]);
    expect(findView(m.shell.layout.value, 'outline')!.window).toBeDefined();
  });
});

/** The centre of the guide shown with a pictogram, and the guide (the overlay's px: it covers the shell at 0, 0). */
const guide = (m: Mounted, pictogram: string): HTMLElement =>
  [...overlay(m).querySelectorAll<HTMLElement>(`[data-pictogram="${pictogram}"]`)].find((e) => !e.hidden)!;
const at = (g: HTMLElement): [number, number] => [
  parseFloat(g.style.left) + parseFloat(g.style.width) / 2,
  parseFloat(g.style.top) + parseFloat(g.style.height) / 2,
];
const pill = (m: Mounted) => overlay(m).querySelector('[class*="pill"]')?.textContent;
const status = () => {
  flushAnnouncements();
  return announcerRegion()?.lastElementChild?.textContent ?? '';
};

describe('the content’s compass: In place and Over', () => {
  it('the centre guide is In place, Over a diagonal step beside it; each its pictogram', () => {
    const m = staged();
    const b = m.railButton('Outline')!;
    start(b, [980, 50], [330, 450]);
    const replace = guide(m, 'replace');
    const over = guide(m, 'over');
    expect(at(replace)).toEqual([430, 300]);
    expect(at(over)).toEqual([470, 260]);
    expect(replace.querySelector('svg')).not.toBeNull();
    expect(over.querySelector('svg')).not.toBeNull();
    expect(over.querySelector('svg')!.innerHTML).not.toBe(replace.querySelector('svg')!.innerHTML);
    // no Window guide
    expect(overlay(m).querySelector('[data-pictogram="window"]:not([hidden])')).toBeNull();
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    up(b, [330, 450]);
  });

  it('the content’s area away from its edges is Over’s: a drop there lays the view over the content; one undo step', () => {
    const m = staged();
    const b = m.railButton('Outline')!;
    start(b, [980, 50], [330, 450]);
    expect(overlay(m).getAttribute('data-zone')).toBe('over');
    expect(lit(m)).toBe('over');
    expect(pill(m)).toBe('Over the content');
    up(b, [330, 450]);
    expect(m.shell.placements.placementOf('outline')).toBe('over');
    expect(status()).toBe('Moved Outline: Over the content');
    // the moved view has the focus: its frame's first control, over the content
    expect(m.q('[data-over-view]')?.contains(document.activeElement)).toBe(true);
    expect(m.shell.canUndoLayout.value).toBe(true);
    m.shell.undoLayout();
    expect(m.shell.placements.placementOf('outline')).toBe('off');
    expect(findView(m.shell.layout.value, 'outline')!.group.views).toContain('outline');
  });

  it('the centre guide puts the view in the content’s place; one `place` call', () => {
    const m = staged();
    const b = m.railButton('Outline')!;
    start(b, [980, 50], [330, 450]);
    const c = at(guide(m, 'replace'));
    b.dispatchEvent(pointer('pointermove', ...c));
    flushFrame();
    expect(overlay(m).getAttribute('data-zone')).toBe('replace');
    expect(pill(m)).toBe('Replace the content');
    up(b, c);
    expect(m.shell.placements.placementOf('outline')).toBe('replace');
    expect(status()).toBe('Moved Outline: Replace the content');
  });

  it('the Over guide aimed at lays it over', () => {
    const m = staged();
    const b = m.railButton('Outline')!;
    start(b, [980, 50], [330, 450]);
    const o = at(guide(m, 'over'));
    b.dispatchEvent(pointer('pointermove', ...o));
    flushFrame();
    expect(lit(m)).toBe('over');
    up(b, o);
    expect(m.shell.placements.placementOf('outline')).toBe('over');
  });

  it('a refused one greyed with its reason, no area: the area falls to the other; a drop on it moves nothing', () => {
    const m = staged({ refuse: { over: 'Too wide to lie over' } });
    const b = m.railButton('Outline')!;
    start(b, [980, 50], [330, 450]);
    expect(guide(m, 'over').hasAttribute('data-refused')).toBe(true);
    expect(guide(m, 'replace').hasAttribute('data-refused')).toBe(false);
    // the area is In place's
    expect(overlay(m).getAttribute('data-zone')).toBe('replace');
    const o = at(guide(m, 'over'));
    b.dispatchEvent(pointer('pointermove', ...o));
    flushFrame();
    expect(overlay(m).getAttribute('data-zone')).toBe('refused');
    expect(pill(m)).toBe('Over the content: Too wide to lie over');
    const before = m.shell.layout.value;
    up(b, o);
    expect(m.shell.layout.value).toBe(before);
    expect(m.shell.placements.placementOf('outline')).toBe('off');
    expect(status()).toBe('Too wide to lie over');
  });

  it('a view over the content dragged by its handle: Over is where it is (greyed); a group’s centre docks it there', () => {
    const m = staged();
    m.shell.place('outline', 'over');
    flush();
    const h = document.createElement('button');
    h.textContent = 'Outline';
    h.setAttribute('data-msui-view-handle', 'outline');
    m.main().append(h);
    start(h, [300, 300], [330, 450]);
    expect(guide(m, 'over').hasAttribute('data-refused')).toBe(true);
    // the area is In place's
    expect(overlay(m).getAttribute('data-zone')).toBe('replace');
    b(h, at(guide(m, 'over')));
    expect(overlay(m).getAttribute('data-zone')).toBe('refused');
    expect(pill(m)).toBe('Over the content: Outline is already there');
    b(h, [120, 300]);
    up(h, [120, 300]);
    expect(m.shell.placements.placementOf('outline')).toBe('off');
    expect(m.shell.placements.over.value).toBeUndefined();
    expect(findView(m.shell.layout.value, 'outline')!.group.id).toBe(findView(m.shell.layout.value, 'files')!.group.id);
  });

  it('a group dragged by its header keeps Window', () => {
    const m = staged();
    m.shell.show('properties');
    flush();
    const header = m.q<HTMLElement>('[data-group="left"] header')!;
    start(header, [200, 16], [330, 450]);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    expect(lit(m)).toBe('window');
    expect(overlay(m).querySelector('[data-pictogram="over"]:not([hidden])')).toBeNull();
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    up(header, [330, 450]);
  });
});

function b(el: HTMLElement, to: [number, number]): void {
  el.dispatchEvent(pointer('pointermove', ...to));
  flushFrame();
}
