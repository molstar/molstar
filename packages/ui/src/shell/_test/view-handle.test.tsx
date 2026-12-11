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
import { flush, flushFrame } from '../../dom/index.js';
import { flushAnnouncements } from '../../dom/announce.js';
import { announcerRegion } from '../../testing/announcer.js';
import { dockLoader } from '../dock-load.js';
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

describe('a view’s handle: what stands', () => {
  it('a press on a marked element moved past the slop starts no drag of its own', () => {
    const m = (mounted = mountDocked());
    const b = grip(m);
    b.dispatchEvent(pointer('pointerdown', 300, 300));
    b.dispatchEvent(pointer('pointermove', 310, 300));
    b.dispatchEvent(pointer('pointermove', 430, 300));
    flushFrame();
    expect(m.q<HTMLElement>('[data-msui-dock]')?.hidden ?? true).toBe(true);
    b.dispatchEvent(pointer('pointerup', 430, 300));
    flush();
  });
});
