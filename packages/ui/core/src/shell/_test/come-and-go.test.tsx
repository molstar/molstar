/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Contributions that come and go (shell §2): views, bands and rail items each take a registration that returns its
// undo; a module that registers nothing draws nothing; unregistered, a view leaves as a hidden one does (its group shows
// the one before it), and registered again it comes back at its place.

import { afterEach, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { flush, render } from '../../dom/index.js';
import { ModuleDemo } from '../_stories/contributions.js';
import { findGroup } from '../layout.js';
import type { RailItem, ShellModel } from '../shell-model.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
});

const railTitles = (m: Mounted) => m.qa('nav button[aria-label]').map((b) => b.getAttribute('aria-label'));

/** A module's contributions: a view, a band and a rail item. */
function loadModule(m: Mounted): () => void {
  const views = m.shell.registerViews([
    probeView('plot').def,
    probeView('ruler', { home: 'band', region: { size: 40 }, moves: true }).def,
  ]);
  const item: RailItem = { id: 'tool', icon: 'wrench', title: 'Tool', group: 'tools', run: () => {} };
  const items = m.shell.registerRailItems([item]);
  m.shell.show('ruler');
  flush();
  return () => {
    views();
    items();
    flush();
  };
}

describe('contributions that come and go', () => {
  it('a module loaded draws its view, band and rail item; unloaded, nothing of it is drawn', () => {
    m = mountShell([probeView('layers')]);
    m.shell.setArea(800, 600);
    const bare = railTitles(m);
    expect(m.q('[data-band]')).toBeNull();
    const unload = loadModule(m);
    expect(railTitles(m)).toEqual(expect.arrayContaining(['Plot', 'Tool']));
    expect(m.q('[data-band="ruler"] [data-probe="ruler"]')).not.toBeNull();
    expect(m.shell.bands.boxOf('ruler')).toBeDefined();
    unload();
    expect(railTitles(m)).toEqual(bare);
    expect(m.q('[data-band]')).toBeNull();
    expect(m.shell.bands.geometry.value.boxes).toEqual([]);
    expect(m.q('[data-probe="plot"]')).toBeNull();
  });

  it('unregistered, the active view leaves as a hidden one does: its group shows the one before it', () => {
    m = mountShell([probeView('layers'), probeView('inspect')]);
    const s = m.shell;
    s.show('inspect');
    const undo = s.registerViews([probeView('plot').def]);
    s.show('plot');
    flush();
    expect(findGroup(s.layout.value, 'right')!.group.active).toBe('plot');
    undo();
    flush();
    expect(findGroup(s.layout.value, 'right')!.group.active).toBe('inspect');
    expect(m.q('[data-probe="inspect"]')).not.toBeNull();
    // its place kept: registered again it lands there, at the end of the group
    s.registerViews([probeView('plot').def]);
    flush();
    expect(findGroup(s.layout.value, 'right')!.group.views).toEqual(['layers', 'inspect', 'plot']);
    expect(s.shows('plot')).toBe(true);
  });

  it('a rail item’s undo takes its button away; a module registering nothing adds nothing', () => {
    m = mountShell([probeView('layers')]);
    const before = m.root.innerHTML;
    const none = [m.shell.registerViews([]), m.shell.registerRailItems([]), m.shell.registerSections([])];
    flush();
    expect(m.root.innerHTML).toBe(before);
    for (const undo of none) undo();
    flush();
    expect(m.root.innerHTML).toBe(before);
  });
});

describe('the Come and go story', () => {
  it('Load draws the module’s view, band and item; Unload takes them away and the column shows Layers', () => {
    let shell!: ShellModel;
    let loaded!: State<boolean>;
    const container = document.createElement('div');
    container.className = 'msui-root';
    document.body.append(container);
    const dispose = render(
      () => (
        <ModuleDemo
          setup={(s, l) => {
            shell = s;
            loaded = l;
            s.setArea(800, 600);
          }}
        />
      ),
      container,
    );
    flush();
    try {
      const rail = () =>
        [...container.querySelectorAll('nav button[aria-label]')].map((b) => b.getAttribute('aria-label'));
      const bare = rail();
      expect(container.querySelector('[data-band]')).toBeNull();
      container.querySelector<HTMLButtonElement>('[data-module]')!.click();
      flush();
      expect(rail()).toEqual(expect.arrayContaining(['Plot', 'Tool']));
      expect(container.querySelector('[data-band="ruler"] [data-band-header]')).not.toBeNull();
      shell.show('plot');
      flush();
      container.querySelector<HTMLButtonElement>('[data-module]')!.click();
      flush();
      expect(loaded.value).toBe(false);
      expect(rail()).toEqual(bare);
      expect(container.querySelector('[data-band]')).toBeNull();
      expect(findGroup(shell.layout.value, 'right')!.group.active).toBe('layers');
    } finally {
      dispose();
      container.remove();
    }
  });
});
