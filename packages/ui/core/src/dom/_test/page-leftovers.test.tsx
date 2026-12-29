/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What the runtime itself puts on the page (dom §1): a file of its own, isolated
// (`vitest.config.ts`): a root left by another test keeps it, as does an element made with no root.

import { describe, expect, it, vi } from 'vitest';
import { announce, flushAnnouncements } from '../announce.js';
import { type Child, render } from '../index.js';

function mount(content: () => Child) {
  const host = document.body.appendChild(document.createElement('div'));
  return { host, dispose: render(content, host) };
}

describe('what the runtime puts on the page', () => {
  it('goes with the last root: its listeners on the document, the announcer; the next root brings them again', async () => {
    const live = new Map<unknown, number>();
    const count = (by: number) => (type: string, f: unknown) => {
      const key = `${type} ${(f as { name: string }).name}`;
      live.set(key, (live.get(key) ?? 0) + by);
    };
    const add = vi.spyOn(document, 'addEventListener').mockImplementation(count(1) as never);
    const remove = vi.spyOn(document, 'removeEventListener').mockImplementation(count(-1) as never);
    const settled = () => new Promise((r) => setTimeout(r));
    const pressed = vi.fn();
    const one = mount(() => <button onClick={pressed}>One</button>);
    const two = mount(() => <button onClick={pressed}>Two</button>);
    announce('Said', { from: one.host });
    // said now: its frame, on a busy machine after the last root is gone, would bring the announcer back
    flushAnnouncements();
    expect(document.querySelectorAll('[data-msui-announcer]')).toHaveLength(1);
    one.dispose();
    await settled();
    expect(document.querySelectorAll('[data-msui-announcer]')).toHaveLength(1);
    expect(remove).not.toHaveBeenCalled();
    two.dispose();
    await settled();
    expect(document.querySelectorAll('[data-msui-announcer]')).toHaveLength(0);
    expect(remove.mock.calls.length).toBeGreaterThan(0);
    const removed = remove.mock.calls.length;
    add.mockClear();
    mount(() => <button onClick={pressed}>Three</button>).dispose();
    expect(add).toHaveBeenCalledTimes(removed);
    await settled();
    add.mockRestore();
    remove.mockRestore();
  });
});
