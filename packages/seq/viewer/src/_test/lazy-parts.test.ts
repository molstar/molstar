// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The headers' lazy DOM (_spec/composition.md "Ports", Header menu and Header parts): a chunk that failed to load is
// asked for again by the next press (the parts: the next update), and holds no settle.

import { describe, expect, it, vi } from 'vitest';
import type { HeaderMenuPort, HeaderPartsPort } from '../header-entries.js';
import { lazyMenu, lazyParts } from '../mount-header-menu.js';

/** A chunk whose first load fails. */
function failsOnce<T>(value: T) {
  let n = 0;
  return vi.fn(() => (n++ ? Promise.resolve(value) : Promise.reject(new Error('offline'))));
}

describe('a header chunk that failed to load', () => {
  it('the menu opens on the next press', async () => {
    const port = { show: vi.fn(), hide: vi.fn() } satisfies HeaderMenuPort;
    const load = failsOnce(() => port);
    const menu = lazyMenu(load)(document.createElement('div'));
    const args = [{} as never, { x: 1, y: 2 } as never, {} as never] as const;
    menu.show(...args);
    await menu.loaded?.()?.catch(() => undefined);
    expect(port.show).not.toHaveBeenCalled();
    expect(menu.loaded?.()).toBeUndefined();
    menu.show(...args);
    await menu.loaded?.();
    expect(port.show).toHaveBeenCalledExactlyOnceWith(...args);
    expect(load).toHaveBeenCalledTimes(2);
    // hidden before it lands: dropped
    const other = lazyMenu(() => Promise.resolve(() => port))(document.createElement('div'));
    other.show(...args);
    const landing = other.loaded?.();
    other.hide();
    await landing;
    expect(port.show).toHaveBeenCalledTimes(1);
  });

  it('the parts are drawn by the next update', async () => {
    const port = { update: vi.fn() } as unknown as HeaderPartsPort & { update: ReturnType<typeof vi.fn> };
    const parts = lazyParts(failsOnce(() => port))(document.createElement('div'), {} as never);
    parts.update({ headers: [] });
    await new Promise((r) => setTimeout(r));
    expect(port.update).not.toHaveBeenCalled();
    parts.update({ headers: [] });
    await parts.loaded?.();
    expect(port.update).toHaveBeenCalledTimes(1);
  });
});
