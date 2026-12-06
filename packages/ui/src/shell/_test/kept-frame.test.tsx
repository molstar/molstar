/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A frame keeps its view's body (shell §3.1): made once, its state kept while it is hidden (a folded group, another tab
// in front), paused meanwhile, resumed when it shows; and where the focus goes when it hides (dom §7).

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import { findView } from '../layout.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

beforeAll(() => stubPointerCapture());

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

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
});
