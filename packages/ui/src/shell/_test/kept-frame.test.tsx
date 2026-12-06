/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A frame keeps its view's body (shell §3.1): made once, its state kept while it is hidden (a folded group, another tab
// in front), paused meanwhile, resumed when it shows; and where the focus goes when it hides (dom §7).

import { batch } from '@molstar/core/reactive';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { domView, flush } from '../../dom/index.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import { findView, railGroup } from '../layout.js';
import type { ShellModel } from '../shell-model.js';
import { key, type Mounted, mountShell, probeView, stubResizeObserver } from './fixture.js';

beforeAll(() => stubPointerCapture());

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

// the focus's move is a rare path, loaded on the first fold (shell §3.2): its module imported, then the DOM
const loaded = async () => {
  await vi.dynamicImportSettled();
  flush();
};

const input = (ref: string) => m!.q<HTMLInputElement>(`[data-input="${ref}"]`)!;

/** Two groups in the right column: `layers` above, `notes` below (the lower one folds to its header). */
function mountColumn() {
  m = mountShell([
    probeView('home', { place: 'head', order: 0 }),
    probeView('layers', { order: 1 }),
    probeView('notes', { order: 2 }),
  ]);
  m.shell.show('layers');
  m.shell.splitBelow('notes');
  flush();
  return { m, lower: findView(m.shell.layout.value, 'notes')!.group.id };
}

describe('a kept frame (shell §3.1)', () => {
  it('a group folded to its header: its body made once, kept and paused while folded, resumed unfolded', () => {
    const { m, lower } = mountColumn();
    const probe = m.probes.notes;
    expect(probe.mounts).toBe(1);
    input('notes').value = 'draft';
    m.shell.toggleFold(lower);
    flush();
    expect(m.groupNode(lower)!.hasAttribute('data-folded')).toBe(true);
    expect(probe.scope!.active).toBe(false);
    m.shell.toggleFold(lower);
    flush();
    expect(probe.scope!.active).toBe(true);
    expect(probe.mounts).toBe(1);
    expect(probe.cleanups).toBe(0);
    expect(input('notes').value).toBe('draft');
  });

  it('a tab in front of it: its body kept and paused, the same one back when its tab is chosen again', () => {
    m = mountShell([probeView('files', { home: 'left', order: 0 }), probeView('outline', { home: 'left', order: 1 })]);
    m.shell.show('files');
    flush();
    input('files').value = 'draft';
    m.shell.select('outline');
    flush();
    expect(m.frame('files')).toBeNull();
    expect(m.probes.files.scope!.active).toBe(false);
    m.shell.select('files');
    flush();
    expect(m.probes.files.mounts).toBe(1);
    expect(m.probes.files.cleanups).toBe(0);
    expect(m.probes.files.scope!.active).toBe(true);
    expect(input('files').value).toBe('draft');
  });

  it('its column hidden with the rail: the body paused, resumed when the column shows again', () => {
    const { m } = mountColumn();
    m.shell.toggleRail(false);
    flush();
    expect(m.probes.layers.scope!.active).toBe(false);
    m.shell.toggleRail(true);
    flush();
    expect(m.probes.layers.scope!.active).toBe(true);
    expect(m.probes.layers.mounts).toBe(1);
  });

  it('a group that starts folded to its header makes its body when it first unfolds (dom §1)', () => {
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('notes', { order: 2 }),
    ]);
    const shell = m.shell;
    batch(() => {
      shell.show('layers');
      shell.splitBelow('notes');
      shell.toggleFold(findView(shell.layout.value, 'notes')!.group.id);
    });
    flush();
    const lower = findView(shell.layout.value, 'notes')!.group.id;
    expect(m.groupNode(lower)!.hasAttribute('data-folded')).toBe(true);
    expect(m.frame('notes')).not.toBeNull();
    expect(m.probes.notes.mounts).toBe(0);
    shell.toggleFold(lower);
    flush();
    expect(m.probes.notes.mounts).toBe(1);
    expect(m.frame('notes')!.querySelector('[data-probe="notes"]')).not.toBeNull();
  });

  it('the fold pressed from the keyboard: the focus on the same header’s unfold button, and back (dom §7)', () => {
    const { m } = mountColumn();
    const fold = m.frame('notes')!.querySelector<HTMLElement>('[aria-label="Fold Notes"]')!;
    fold.focus();
    key(fold, 'Enter');
    fold.click();
    flush();
    expect(document.activeElement).toBe(m.frame('notes')!.querySelector('[aria-label="Unfold Notes"]'));
    const unfold = document.activeElement as HTMLElement;
    key(unfold, 'Enter');
    unfold.click();
    flush();
    expect(document.activeElement).toBe(m.frame('notes')!.querySelector('[aria-label="Fold Notes"]'));
  });

  it('a column folded whole by its header’s fold: the focus on the button that brings it back (dom §7)', async () => {
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('files', { home: 'left', order: 0 }),
    ]);
    m.shell.show('layers');
    m.shell.show('files');
    flush();
    // Enter on the right column's fold: into the rail, the focus on its open view's rail button
    const fold = m.frame('layers')!.querySelector<HTMLElement>('[aria-label="Fold Layers"]')!;
    fold.focus();
    key(fold, 'Enter');
    fold.click();
    flush();
    await loaded();
    expect(m.rail()!.contains(document.activeElement)).toBe(true);
    expect((document.activeElement as HTMLElement).dataset.ref).toBe('layers');
    // a press on the left column's fold: to its strip, the focus on its view's button there
    const left = m.frame('files')!.querySelector<HTMLElement>('[aria-label="Fold Files"]')!;
    left.focus();
    left.click();
    flush();
    await loaded();
    expect((document.activeElement as HTMLElement).hasAttribute('data-edge-button')).toBe(true);
    expect((document.activeElement as HTMLElement).dataset.ref).toBe('files');
  });

  it('a column folded into a rail out of room: its view’s button under More, the focus on More (dom §7)', async () => {
    const ro = stubResizeObserver();
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      ...['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h'].map((id, i) => probeView(id, { order: i + 1 })),
    ]);
    m.shell.show('h');
    flush();
    ro.resize(m.rail()!, { height: 150 });
    expect(m.q('nav [data-rail-button][data-ref="h"]')!.hasAttribute('hidden')).toBe(true);
    const fold = m.frame('h')!.querySelector<HTMLElement>('[data-fold]')!;
    fold.focus();
    key(fold, 'Enter');
    fold.click();
    flush();
    await loaded();
    expect(document.activeElement).toBe(m.q('nav button[aria-label="More"]'));
  });

  it('with the rail hidden: the left column to its strip’s button, the bottom to its handle, never the page', async () => {
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('files', { home: 'left', order: 0 }),
      probeView('out', { home: 'bottom', order: 0 }),
    ]);
    m.shell.show('files');
    m.shell.show('out');
    m.shell.toggleRail(false);
    flush();
    const left = m.frame('files')!.querySelector<HTMLElement>('[data-fold]')!;
    left.focus();
    key(left, 'Enter');
    left.click();
    flush();
    await loaded();
    expect((document.activeElement as HTMLElement).dataset.ref).toBe('files');
    expect((document.activeElement as HTMLElement).hasAttribute('data-edge-button')).toBe(true);
    const bottom = m.frame('out')!.querySelector<HTMLElement>('[data-fold]')!;
    bottom.focus();
    key(bottom, 'Enter');
    bottom.click();
    flush();
    await loaded();
    expect((document.activeElement as HTMLElement).hasAttribute('data-bottom-fold')).toBe(true);
    expect(m.rail()?.contains(document.activeElement) ?? false).toBe(false);
  });

  it('the bottom group folded by its header’s fold: the focus on its fold button (dom §7)', async () => {
    m = mountShell([probeView('home', { place: 'head', order: 0 }), probeView('out', { home: 'bottom', order: 0 })]);
    m.shell.show('out');
    flush();
    const fold = m.frame('out')!.querySelector<HTMLElement>('[aria-label="Fold Out"]')!;
    fold.focus();
    key(fold, 'Enter');
    fold.click();
    flush();
    await loaded();
    expect((document.activeElement as HTMLElement).hasAttribute('data-bottom-fold')).toBe(true);
  });

  it('a key in its body folds its group: the focus on the header’s unfold button, never the page (dom §7)', () => {
    let shell!: ShellModel;
    const notes = probeView('notes', {
      order: 2,
      // A view whose own key folds its group (an app's "Done").
      render: domView(() => (
        <button
          type="button"
          data-done=""
          onKeyDown={(e: KeyboardEvent) => {
            if (e.key === 'Escape') shell.toggleFold(findView(shell.layout.value, 'notes')!.group.id);
          }}
        >
          Done
        </button>
      )),
    });
    m = mountShell([probeView('home', { place: 'head', order: 0 }), probeView('layers', { order: 1 }), notes]);
    shell = m.shell;
    shell.show('layers');
    shell.splitBelow('notes');
    flush();
    const done = m.q<HTMLElement>('[data-done]')!;
    done.focus();
    key(done, 'Escape');
    expect(document.activeElement).toBe(m.frame('notes')!.querySelector('[aria-label="Unfold Notes"]'));
  });

  it('a column folded into the rail: its lower group’s body stays shown as the column slides out, not cut to a header', () => {
    const { m } = mountColumn();
    const rail = railGroup(m.shell.layout.value)!.id;
    m.shell.toggleFold(rail);
    flush();
    const kept = m.frame('notes')!.querySelector<HTMLElement>('[data-msui-kept]')!;
    expect(kept.style.display).toBe('contents');
    expect(m.probes.notes.scope!.active).toBe(false);
  });

  it('a column that starts folded: its lower group’s body is made, paused, so it slides in whole', () => {
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('notes', { order: 2 }),
    ]);
    const shell = m.shell;
    batch(() => {
      shell.show('layers');
      shell.splitBelow('notes');
      shell.toggleFold(railGroup(shell.layout.value)!.id);
    });
    flush();
    expect(m.probes.notes.mounts).toBe(1);
    expect(m.probes.notes.scope!.active).toBe(false);
  });
});
