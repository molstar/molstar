/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, onTestFinished, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import { RightGroup } from '../layout.js';
import { bands } from '../parts/bands.js';
import { compact } from '../parts/compact.js';
import { dragging } from '../parts/dragging.js';
import { layers } from '../parts/layers.js';
import { placements } from '../parts/placements.js';
import { rail } from '../parts/rail.js';
import { windows } from '../parts/windows.js';
import { adoptStyles, releaseStyles } from '../../styles/registry.js';
import type { ShellPart } from '../shell-part.js';
import type { ShellOptions } from '../shell-types.js';
import { key, type Mounted, mountShell, probeView } from './fixture.js';

// What is drawn with the parts an app takes (shell §2.2).

const P = { by: 'person' } as const;

let m: Mounted;
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(() => {
  m?.dispose();
  document.body.innerHTML = '';
});

function mount(parts: readonly ShellPart[], options: ShellOptions = {}) {
  m = mountShell(
    [
      probeView('files', { home: 'left' }),
      probeView('notes', { home: 'right', moves: true }),
      probeView('tools', { home: 'right', moves: true, region: {} }),
      probeView('strip', { home: 'band', moves: true }),
      probeView('about', { home: 'card' }),
      probeView('help', { home: 'page' }),
    ],
    { parts, docking: 'over', ...options },
  );
  m.shell.setArea(1000, 600);
  m.shell.show('notes');
  flush();
  return m;
}
const all = (s: string) => m.qa(s).length;

describe('the core alone', () => {
  it('draws the docked groups and the main area, and nothing of a part', () => {
    mount([]);
    expect(m.frame('files')).not.toBeNull();
    expect(m.frame('notes')).not.toBeNull();
    expect(all('nav, [data-window], [data-msui-bands], [data-card], [data-over-view], [data-dock-place]')).toBe(0);
    expect(m.q('[data-msui-drags]')).toBeNull();
    // a card's view opens docked, its body the one it keeps
    m.shell.show('about');
    flush();
    expect(m.frame('about')!.closest('[data-group]')).not.toBeNull();
    m.shell.close('about');
    flush();
    expect(m.frame('about')).toBeNull();
    key(m.main(), 'F6');
    key(m.main(), 'Escape');
  });

  it('the right column folds to its edge as the left does, its buttons there, and comes back', () => {
    mount([]);
    const right = m.shell.freeInsets.value.right;
    const fold = m.frame('notes')!.querySelector<HTMLElement>('[data-fold]')!;
    fold.focus();
    fold.click();
    flush();
    const strip = m.q('[data-edge="right"]')!;
    expect([...strip.querySelectorAll('button')].map((b) => b.dataset.ref)).toEqual(['notes', 'tools']);
    // the strip after the docked tree, at the end edge; the focus on the view's button there
    expect(m.q('[data-node]')!.compareDocumentPosition(strip) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
    expect((document.activeElement as HTMLElement).dataset.ref).toBe('notes');
    expect(m.shell.freeInsets.value.right).toBe(28);
    strip.querySelector<HTMLElement>('[data-ref="tools"]')!.click();
    flush();
    expect(m.q('[data-edge="right"]')).toBeNull();
    expect(m.frame('tools')).not.toBeNull();
    expect(m.shell.freeInsets.value.right).toBe(right);
  });

  it('a right column whose part rests keeps its header while the group under it is open', () => {
    mount([]);
    m.shell.move('tools', { kind: 'split', node: RightGroup, side: 'bottom' });
    m.shell.rest(RightGroup);
    flush();
    expect(m.groupNode(RightGroup)!.getAttribute('data-shown')).not.toBe('false');
    expect(m.groupNode(RightGroup)!.hasAttribute('data-folded')).toBe(true);
  });
});

describe('each part alone is drawn', () => {
  it('windows', () => {
    mount([windows()]);
    m.shell.float('notes', undefined, P);
    flush();
    expect(m.win('notes')).not.toBeNull();
    m.shell.maximize('notes', P);
    flush();
    expect(m.q('[data-maximized-pane="notes"]')).not.toBeNull();
  });

  it('bands, their menu moving one to another edge', async () => {
    mount([bands()]);
    m.shell.show('strip');
    flush();
    expect(m.q('[data-band="strip"]')!.dataset.edge).toBe('top');
    const { bandMenu } = await import('../band-view.js');
    const move = bandMenu(m.shell, 'strip').find((i) => i.id === 'band-move')!;
    const rows = move.items as readonly { id: string; reason?: unknown; run(): void }[];
    // the edges it may not lie at are said, the shell's words
    expect(rows.map((r) => [r.id, !!r.reason])).toEqual([
      ['band-edge:bottom', false],
      ['band-edge:left', true],
      ['band-edge:right', true],
    ]);
    rows[0].run();
    flush();
    expect(m.q('[data-band="strip"]')!.dataset.edge).toBe('bottom');
  });

  it('layers', () => {
    mount([layers()]);
    m.shell.show('about');
    flush();
    // the card is placed in the docked tree's box, the rail beside it
    adoptStyles(document);
    onTestFinished(() => releaseStyles(document));
    const card = m.q('[data-card="about"]')!;
    expect(getComputedStyle(card.parentElement!.parentElement!).position).toBe('relative');
    m.shell.show('help');
    flush();
    expect(m.frame('help')!.closest('[role="region"]')!.getAttribute('aria-label')).toBe('Help');
    key(m.frame('help')!, 'Escape');
    expect(m.frame('help')).toBeNull();
  });

  it('placements, off by Escape', () => {
    mount([placements()]);
    m.shell.place('notes', 'over', undefined, P);
    flush();
    expect(m.q('[data-over-view="notes"]')).not.toBeNull();
    key(m.main(), 'Escape');
    expect(m.q('[data-over-view]')).toBeNull();
  });

  it('the rail', () => {
    mount([rail()]);
    expect(m.railButton('Notes')).not.toBeNull();
    m.shell.fold(RightGroup, P);
    flush();
    expect(m.q('[data-edge="right"]')).toBeNull();
  });

  it('compact', () => {
    mount([compact()], { mode: 'compact' });
    expect(m.q('[role="tablist"]')).not.toBeNull();
    expect(m.q('[data-node]')!.closest('[data-msui-shell-main]')).not.toBeNull();
  });

  it('dragging marks where a long press starts one, not while the layout is locked', () => {
    mount([dragging()]);
    expect(m.q('[data-msui-drags]')).not.toBeNull();
    m.shell.locked.set(true);
    flush();
    expect(m.q('[data-msui-drags]')).toBeNull();
  });
});
