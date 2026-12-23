/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, onTestFinished, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import { flushAnnouncements } from '../../dom/announce.js';
import { announcerRegion } from '../../testing/announcer.js';
import { DockFolds, DockHoverMs } from '../dock-folds.js';
import { findGroup, findView, RightGroup } from '../layout.js';
import { bands } from '../parts/bands.js';
import { compact } from '../parts/compact.js';
import { dragging } from '../parts/dragging.js';
import { layers } from '../parts/layers.js';
import { placements } from '../parts/placements.js';
import { rail } from '../parts/rail.js';
import { windows } from '../parts/windows.js';
import { adoptStyles, releaseStyles } from '../../styles/registry.js';
import type { ShellPart } from '../shell-part.js';
import type { ShellModel } from '../shell-model.js';
import type { ShellOptions } from '../shell-types.js';
import { standardParts } from '../standard-parts.js';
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

describe('what a shell without a part, or with an app’s in its place, still does', () => {
  it('core: the last view closed leaves a button to put it back, and the words name it', () => {
    mount([]);
    const said = () => (flushAnnouncements(), announcerRegion()?.textContent ?? '');
    m.shell.close('files', P);
    flush();
    // Notes still shows: its frame's menu has it
    expect(said()).toBe('Files hidden. Put back from ⋯');
    expect(m.q('[data-put-back]')).toBeNull();
    m.shell.close('tools', P);
    flush();
    expect(said()).toBe('Tools hidden. Put back from ⋯');
    m.shell.close('notes', P);
    flush();
    expect(said()).toBe('Notes hidden. Put back from the eye button');
    m.q('[data-put-back]')!.click();
    flush();
    const rows = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')];
    expect(rows.map((r) => r.textContent)).toEqual(['Put back Files', 'Put back Tools', 'Put back Notes']);
    rows[2].click();
    flush();
    expect(m.frame('notes')).not.toBeNull();
    expect(m.q('[data-put-back]')).toBeNull();
  });

  it('dragging without the rail: a right head folded to its header opens under a drag held on it', () => {
    vi.useFakeTimers();
    mount([dragging()]);
    m.shell.move('tools', { kind: 'split', node: RightGroup, side: 'bottom' });
    m.shell.rest(RightGroup);
    const folded = () => findGroup(m.shell.layout.value, RightGroup)!.group.fold;
    expect(folded()).toBeDefined();
    const folds = new DockFolds(m.shell, () => {});
    const box = { x: 700, y: 0, width: 300, height: 32 };
    folds.read({ shell: box, main: box, content: box, groups: [{ id: RightGroup, box }] });
    folds.frame(710, 10);
    vi.advanceTimersByTime(DockHoverMs);
    expect(folded()).toBeUndefined();
    folds.end();
    expect(folded()).toBeDefined();
    vi.useRealTimers();
  });

  it('compact: the mode is there when a part draws it, whatever its id', () => {
    const sheet: ShellPart = {
      id: 'sheet',
      view: { compact: ({ main }) => <div data-sheet="">{main}</div> },
    };
    mount([sheet]);
    m.shell.setWidth(400);
    flush();
    expect(m.shell.mode.value).toBe('compact');
    expect(m.q('[data-sheet] [data-msui-shell-main]')).not.toBeNull();
  });
});

describe('the order in the main area (Tab, F6)', () => {
  it('windows, the folded bottom group’s button, a maximized window, the page, the corner', () => {
    mount(standardParts(), { bottomFold: 'handle' });
    m.shell.move('tools', { kind: 'edge', home: 'bottom' });
    m.shell.fold(findView(m.shell.layout.value, 'tools')!.group.id);
    m.shell.float('notes');
    m.shell.float('files');
    m.shell.maximize('notes');
    m.shell.show('help');
    m.shell.toggleRail(false);
    flush();
    const at = [
      '[data-window]',
      '[data-bottom-fold]',
      '[data-maximized-pane]',
      '[data-msui-view="help"]',
      '[data-rail-toggle]',
    ];
    const order = at.map((s) => m.main().querySelector(s)!);
    expect(order.map((e, i) => (e ? '' : at[i])).join('')).toBe('');
    for (let i = 1; i < order.length; i++)
      expect(!!(order[i - 1].compareDocumentPosition(order[i]) & Node.DOCUMENT_POSITION_FOLLOWING), at[i]).toBe(true);
  });
});

describe('every pair of parts, and all of them the other way round', () => {
  const makes = { windows, bands, layers, placements, rail, compact, dragging };
  const ids = Object.keys(makes) as (keyof typeof makes)[];
  const sets: (keyof typeof makes)[][] = [
    ...ids.flatMap((a, i) => ids.slice(i + 1).map((b) => [a, b])),
    [...ids].reverse(),
  ];
  // an operation of a part not there answers with a refusal, or is nothing: none throws
  const everything = (s: ShellModel) => {
    s.show('strip');
    if (s.hasPart('bands')) {
      s.bands.fold('strip', true, P);
      s.bands.fold('strip', false, P);
    }
    s.show('about');
    s.show('help');
    s.close('help', P);
    s.float('notes', undefined, P);
    s.maximize('notes', P);
    s.maximize(undefined, P);
    if (s.hasPart('placements')) {
      s.place('tools', 'over', undefined, P);
      s.place('tools', 'off', undefined, P);
    }
    s.fold('left', P);
    s.unfold('left', undefined, P);
    s.toggleRail(false, P);
    s.toggleRail(true, P);
    s.close('files', P);
    s.undoLayout(P);
    s.setWidth(400);
    flush();
    s.setWidth(1400);
  };

  it.each(sets.map((s) => [s.join(' + '), s] as const))('%s', (_, set) => {
    const errors = vi.spyOn(console, 'error');
    mount(set.map((id) => makes[id]()));
    everything(m.shell);
    flush();
    expect(m.frame('files')).not.toBeNull();
    // the views' bodies: one each, all ended with the shell
    for (const [ref, p] of Object.entries(m.probes)) expect(m.qa(`[data-probe="${ref}"]`).length, ref).toBeLessThan(2);
    m.dispose();
    for (const [ref, p] of Object.entries(m.probes)) expect(p.cleanups, ref).toBe(p.mounts);
    expect(document.querySelector('[data-msui-shell]')).toBeNull();
    expect(errors).not.toHaveBeenCalled();
  });
});
