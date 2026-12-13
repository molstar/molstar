/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A changed view's mark wherever its button or header stands (shell §3.2): a group folded to its header (its fold
// button), the left edge's folded buttons, the folded bottom's button, the compact bar and its More, the rail's More.

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import { findView } from '../layout.js';
import { type Mounted, mountShell, probeView, stubResizeObserver } from './fixture.js';

beforeAll(() => stubPointerCapture());

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

/** The mark is the button's `data-changed` (its dot drawn by the style). */
const marked = (el: Element | null) => !!el?.hasAttribute('data-changed');

describe('a changed view’s mark, wherever its button stands (shell §3.2)', () => {
  it('a single view’s group folded to its header: on its fold button, read in its name', () => {
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('notes', { order: 2 }),
    ]);
    m.shell.show('layers');
    m.shell.splitBelow('notes');
    flush();
    m.shell.toggleFold(findView(m.shell.layout.value, 'notes')!.group.id);
    flush();
    m.shell.markChanged('notes');
    flush();
    const fold = m.frame('notes')!.querySelector<HTMLElement>('header [data-fold]')!;
    expect(marked(fold)).toBe(true);
    expect(fold.getAttribute('aria-label')).toBe('Unfold Notes, changed');
  });

  it('the left edge’s folded buttons', () => {
    m = mountShell([probeView('files', { home: 'left', order: 0 }), probeView('outline', { home: 'left', order: 1 })]);
    m.shell.show('files');
    m.shell.fold('left');
    flush();
    m.shell.markChanged('outline');
    flush();
    const b = m.q('[data-edge="left"] [data-edge-button][data-ref="outline"]')!;
    expect(marked(b)).toBe(true);
    expect(b.getAttribute('aria-label')).toBe('Outline, changed');
    expect(marked(m.q('[data-edge="left"] [data-edge-button][data-ref="files"]'))).toBe(false);
  });

  it('the folded bottom’s button, when one of its views changed', () => {
    m = mountShell([probeView('home', { place: 'head', order: 0 }), probeView('output', { home: 'bottom' })]);
    m.shell.show('output');
    m.shell.fold('bottom');
    flush();
    m.shell.markChanged('output');
    flush();
    const b = m.q('[data-bottom-fold]')!;
    expect(marked(b)).toBe(true);
    expect(b.getAttribute('aria-label')).toBe('Output, changed');
  });

  it('the compact bar’s button, and More for a view under it', () => {
    m = mountShell(
      [
        probeView('layers', { order: 1, compactBar: true }),
        probeView('inspect', { order: 2, compactBar: true }),
        probeView('log', { order: 3 }),
      ],
      { mode: 'compact' },
    );
    m.shell.show('layers');
    flush();
    m.shell.markChanged('inspect');
    m.shell.markChanged('log');
    flush();
    const buttons = m.qa('[role="tablist"] button');
    const inspect = buttons.find((b) => b.textContent?.includes('Inspect'))!;
    expect(marked(inspect)).toBe(true);
    expect(inspect.getAttribute('aria-label')).toBe('Inspect, changed');
    const more = m.q('button[aria-haspopup="menu"]')!;
    expect(marked(more)).toBe(true);
    expect(more.getAttribute('aria-label')).toBe('More, changed');
  });

  it('the rail’s More, when a view under it changed', () => {
    const ro = stubResizeObserver();
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      ...['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h'].map((id, i) => probeView(id, { order: i + 1 })),
    ]);
    ro.resize(m.rail()!, { height: 150 });
    const more = m.q<HTMLElement>('nav button[aria-label="More"]');
    expect(more).not.toBeNull();
    const under = m.qa('nav [data-rail-button][data-ref][hidden]').map((b) => b.getAttribute('data-ref')!);
    expect(under.length).toBeGreaterThan(0);
    m.shell.markChanged(under[0]);
    flush();
    expect(marked(more)).toBe(true);
    expect(more!.getAttribute('aria-label')).toBe('More, changed');
  });
});
