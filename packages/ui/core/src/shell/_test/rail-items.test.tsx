/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Rail items whose command nobody registered (shell §3.2): they take no place, and a group of them alone draws nothing.

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { CommandManager } from '../../commands/manager.js';
import { flush } from '../../dom/index.js';
import { type Mounted, mountShell, probeView, stubResizeObserver } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

describe('rail items of commands nobody registered (shell §3.2)', () => {
  it('a group of them alone draws no section, and none is under More; registered, they are drawn', () => {
    vi.spyOn(console, 'warn').mockImplementation(() => {});
    const { resize } = stubResizeObserver();
    const source = new CommandManager({ context: new State({}), formats: { get: () => undefined } });
    m = mountShell([probeView('home', { place: 'head', order: 0 })], { source });
    m.shell.registerRailItems(
      ['a', 'b', 'c'].map((id) => ({ id, group: 'app', command: `t.${id}`, icon: 'eye' as const, priority: 50 })),
    );
    flush();
    const group = () => m!.q('nav [data-rail-section="group:app"]');
    const more = () => m!.q('nav [data-rail-more]');
    expect(group()).toBeNull();
    // too short for the items, were they there
    resize(m.q('nav')!, { height: 90 });
    expect([group(), more()]).toEqual([null, null]);
    const off = source.register(
      ['a', 'b', 'c'].map((id) => ({ id: `t.${id}`, title: id.toUpperCase(), category: 'T', run: () => ({}) })),
    );
    flush();
    expect(more()).not.toBeNull();
    resize(m.q('nav')!, { height: 900 });
    expect(group()!.querySelectorAll('button:not([hidden])')).toHaveLength(3);
    off();
    flush();
    expect(group()).toBeNull();
  });
});
