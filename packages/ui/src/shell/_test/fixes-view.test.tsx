/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it, vi } from 'vitest';
import { flushAnnouncements } from '../../dom/announce.js';
import { flush, render } from '../../dom/index.js';
import { StatusLine } from '../../status/status-line.js';
import { StatusModel } from '../../status/status-model.js';
import { announcerRegion } from '../../testing/announcer.js';
import type { ShellBusy } from '../shell-view.js';
import { mountShell, probeView } from './fixture.js';

// Regressions of the shell's review, in the view: the compact sheet leaves the panes' bodies where they are, the busy
// overlay's Cancel follows the current task, a view registered anew is a new rail button.

describe('the shell view’s review regressions', () => {
  it('compact: a stage view’s body stays in its pane; the sheet shows only views docked beside the main area', () => {
    const stage = probeView('stage', { home: 'stage', canvas: true });
    const layers = probeView('layers', { compactBar: true });
    const m = mountShell([stage, layers], { mode: 'compact' });
    m.shell.show('stage');
    flush();
    expect(m.q('[data-pane] [data-probe="stage"]')).not.toBeNull();
    expect(m.q('[data-placement="sheet"] [data-probe="stage"]')).toBeNull();
    expect(m.probes.stage.mounts).toBe(1);
    m.shell.show('layers');
    flush();
    expect(m.q('[data-placement="sheet"] [data-probe="layers"]')).not.toBeNull();
    expect(m.q('[data-pane] [data-probe="stage"]')).not.toBeNull();
    m.dispose();
  });

  it('the busy overlay’s Cancel shows while the current task has one, and cancels that one', () => {
    const busy = new State<ShellBusy | undefined>(undefined);
    const m = mountShell([probeView('home')], {}, { busy });
    const cancel = () => m.q<HTMLButtonElement>('[role="alertdialog"] button');
    busy.set({ label: 'First' });
    flush();
    expect(cancel()).toBeNull();
    const second = vi.fn();
    busy.set({ label: 'Second', cancel: second });
    flush();
    expect(m.q('[role="alertdialog"]')!.textContent).toContain('Second');
    cancel()!.click();
    expect(second).toHaveBeenCalledTimes(1);
    busy.set({ label: 'Third' });
    flush();
    expect(cancel()).toBeNull();
    m.dispose();
  });

  it('the busy overlay is the modal the announcer speaks in: the status line’s words land in it (dom §7)', () => {
    const busy = new State<ShellBusy | undefined>(undefined);
    const m = mountShell([probeView('home')], {}, { busy });
    const status = new StatusModel();
    const line = document.createElement('div');
    document.body.append(line);
    const off = render(() => <StatusLine status={status} />, line);
    busy.set({ label: 'Loading' });
    flush();
    const overlay = m.q<HTMLElement>('[role="alertdialog"][aria-modal="true"]')!;
    // the status line is outside the overlay: its words go where the person is
    status.post('Loaded 1CBS');
    flushAnnouncements();
    expect(announcerRegion('polite', overlay)?.textContent).toBe('Loaded 1CBS');
    expect(announcerRegion()).toBeUndefined();
    // gone with the overlay; then the body's again
    busy.set(undefined);
    flush();
    expect(m.q('[data-msui-announcer]')).toBeNull();
    status.post('Saved');
    flushAnnouncements();
    expect(announcerRegion()?.textContent).toBe('Saved');
    off();
    m.dispose();
  });

  it('the busy card is centred on the main area (the canvas), not the shell: the panels beside it stay in sight', async () => {
    const busy = new State<ShellBusy | undefined>(undefined);
    const m = mountShell([probeView('home')], {}, { busy });
    const rect = (x: number, y: number, width: number, height: number) =>
      ({ x, y, left: x, top: y, width, height, right: x + width, bottom: y + height, toJSON: () => ({}) }) as DOMRect;
    // the overlay (over the shell) 1000 × 600 at (10, 20); the main area its left 640 px past a 48 px rail
    vi.spyOn(m.main(), 'getBoundingClientRect').mockReturnValue(rect(58, 20, 640, 600));
    busy.set({ label: 'Rendering frame 2 of 12' });
    flush();
    vi.spyOn(m.q<HTMLElement>('[role="alertdialog"]')!, 'getBoundingClientRect').mockReturnValue(
      rect(10, 20, 1000, 600),
    );
    await new Promise((r) => setTimeout(r, 0));
    flush();
    const place = m.q<HTMLElement>('[role="alertdialog"] [data-busy-place]')!;
    expect(place).not.toBeNull();
    // its four edges from the overlay's: left 48, right 1000 − 48 − 640, top and bottom 0
    expect(place.style.inset).toBe('0px 312px 0px 48px');
    expect(place.querySelector('[role="progressbar"]')).not.toBeNull();
    // the fill a share of its track, never past it
    const fill = () => place.querySelector<HTMLElement>('[role="progressbar"] > span')!.style.width;
    const widths = [-0.5, 0, 0.5, 1, 1.5].map((progress) => {
      busy.set({ label: 'Rendering', progress });
      flush();
      return fill();
    });
    expect(widths).toEqual(['0%', '0%', '50%', '100%', '100%']);
    expect(place.querySelector('[role="progressbar"]')!.getAttribute('aria-valuenow')).toBe('100');
    // the main area with no size (hidden): back on the whole overlay
    vi.spyOn(m.main(), 'getBoundingClientRect').mockReturnValue(rect(0, 0, 0, 0));
    busy.set(undefined);
    flush();
    busy.set({ label: 'Again' });
    flush();
    await new Promise((r) => setTimeout(r, 0));
    expect(m.q<HTMLElement>('[role="alertdialog"] [data-busy-place]')!.style.inset).toBe('');
    busy.set(undefined);
    flush();
    m.dispose();
  });

  it('a view registered anew under its id is a new rail button (its new title and icon)', () => {
    const m = mountShell([probeView('home')]);
    m.shell.show('home');
    flush();
    expect(m.railButton('Home')).not.toBeNull();
    m.shell.registerViews([{ ...probeView('home').def, title: 'Start', icon: 'house' }]);
    flush();
    expect(m.railButton('Home')).toBeNull();
    expect(m.railButton('Start')).not.toBeNull();
    m.dispose();
  });
});
