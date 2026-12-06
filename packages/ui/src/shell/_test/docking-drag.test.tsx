/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a drag reads in `over` (shell §2.1 Docking, §3.10): the content's box is the part of it in the free rectangle
// (from the model, not measured), so its edge zones, previews, compass and Window drop sit in the part no docked part
// covers; a window's rectangle stays relative to the whole main area. jsdom lays nothing out: the main area's and the
// content pane's boxes are stubbed as a browser would measure them (the shell's box at 10, 20; 1000 × 600).

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import { dockBoxes } from '../dock-read.js';
import { dockTargets } from '../dock-targets.js';
import type { ShellOptions } from '../shell-model.js';
import type { ShellBusy } from '../shell-view.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
  const whole = { left: 10, top: 20, width: 1000, height: 600, right: 1010, bottom: 620, x: 10, y: 20 };
  vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(function (this: Element) {
    const r = this.matches('[data-msui-shell-main], [data-pane="content"], [data-msui-shell], [role="alertdialog"]')
      ? whole
      : null;
    return { ...(r ?? { left: 0, top: 0, width: 0, height: 0, right: 0, bottom: 0, x: 0, y: 0 }), toJSON() {} };
  });
});
afterEach(() => {
  m?.dispose();
  m = undefined;
});

function mount(options: ShellOptions = {}, busy?: State<ShellBusy | undefined>) {
  m = mountShell(
    [probeView('files', { home: 'left' }), probeView('properties'), probeView('outline'), probeView('notes')],
    { moves: 'all', sizes: { left: 200, right: 220, bottom: 120 }, ...options },
    busy ? { busy } : {},
  );
  m.shell.setArea(1000, 600);
  m.shell.show('properties');
  flush();
  return m;
}

const shellEl = (m: Mounted) => m.q<HTMLElement>('[data-msui-shell]')!;

describe('drag targets in over', () => {
  it('the content box is its part in the free rectangle; the main area stays the windows’ origin', () => {
    const m = mount({ docking: 'over' });
    const boxes = dockBoxes(m.shell, shellEl(m));
    // free: x 200, width 1000 - 200 - (220 + 40), height 600 - 0 (no bottom group here)
    expect(boxes.content).toEqual({ x: 210, y: 20, width: 540, height: 600 });
    expect(boxes.main).toEqual({ x: 10, y: 20, width: 1000, height: 600 });
  });

  it('the content’s edge zones, its previews and the Window drop lie in the free rectangle', () => {
    const m = mount({ docking: 'over' });
    const boxes = dockBoxes(m.shell, shellEl(m));
    const zones = dockTargets(m.shell.layout.value, { kind: 'view', ref: 'outline' }, boxes, { title: (r) => r });
    const content = zones.filter((z) => z.owner === 'content');
    expect(content.length).toBeGreaterThan(0);
    for (const z of content) {
      // a band's guide has no area (shell §3.10)
      if (z.target.kind === 'band') expect(z.hit.width).toBe(0);
      else expect(z.hit.x).toBeGreaterThanOrEqual(210);
      if (z.target.kind !== 'band') expect(z.hit.x + z.hit.width).toBeLessThanOrEqual(750);
      expect(z.preview.x).toBeGreaterThanOrEqual(210);
      expect(z.preview.x + z.preview.width).toBeLessThanOrEqual(750);
    }
    const win = content.find((z) => z.target.kind === 'float')!;
    // centred on the free rectangle, relative to the whole main area
    expect(win.target.kind === 'float' && win.target.rect.x + win.target.rect.width / 2).toBe(200 + 540 / 2);
  });

  it('beside: the content box is the measured one', () => {
    const m = mount();
    expect(dockBoxes(m.shell, shellEl(m)).content).toEqual({ x: 10, y: 20, width: 1000, height: 600 });
  });
});

describe('the busy card in over', () => {
  it('is centred on the free rectangle (placed by its edges in the overlay)', async () => {
    const busy = new State<ShellBusy | undefined>(undefined);
    const m = mount({ docking: 'over' }, busy);
    busy.set({ label: 'Loading' });
    flush();
    await Promise.resolve();
    const place = m.q<HTMLElement>('[role="alertdialog"] > *')!;
    // free: 200 from the left, 260 from the right (the column and the rail), nothing at the top or the bottom
    expect(place.style.inset).toBe('0px 260px 0px 200px');
  });
});
