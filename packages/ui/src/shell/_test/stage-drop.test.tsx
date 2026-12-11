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
  it('a view whose placements allow neither over nor in place: the centre floats a window at the pointer', () => {
    const m = mount({ moves: 'all' }, { outline: { placements: { refuse: { over: 'No', replace: 'No' } } } });
    const b = m.railButton('Outline')!;
    start(b, [980, 50], [430, 300]);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    expect(lit(m)).toBe('window');
    up(b, [430, 300]);
    expect(findView(m.shell.layout.value, 'outline')!.window).toBeDefined();
  });

  it('a view with no refusal: the content’s centre floats a window too', () => {
    const m = mount();
    const b = m.railButton('Outline')!;
    start(b, [980, 50], [430, 300]);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    up(b, [430, 300]);
    expect(findView(m.shell.layout.value, 'outline')!.window).toBeDefined();
  });
});
