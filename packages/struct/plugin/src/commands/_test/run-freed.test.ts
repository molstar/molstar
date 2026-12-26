/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, expect, it, vi } from 'vitest';
import { asked, close, entry, makeFull, serve, server } from '../../load/_test/held-server.js';
import { testStructPlugin } from '../../testing.js';

afterEach(() => vi.restoreAllMocks());

// Node.js keeps a combined signal with a listener alive, and the plugin with it: after a load no disposed plugin was freed
/** The listeners left on each combined signal made from now on. */
function listeners() {
  const combined = new Map<AbortSignal, number>();
  const any = AbortSignal.any.bind(AbortSignal);
  vi.spyOn(AbortSignal, 'any').mockImplementation((signals) => {
    const s = any(signals);
    combined.set(s, 0);
    const [add, remove] = [s.addEventListener.bind(s), s.removeEventListener.bind(s)];
    s.addEventListener = ((...a: Parameters<typeof add>) => {
      combined.set(s, combined.get(s)! + 1);
      add(...a);
    }) as never;
    s.removeEventListener = ((...a: Parameters<typeof remove>) => {
      combined.set(s, combined.get(s)! - 1);
      remove(...a);
    }) as never;
    return s;
  });
  return combined;
}
const left = (combined: Map<AbortSignal, number>) => [...combined.values()].filter((n) => n > 0);

it('a run that ended leaves no listener on its signal', async () => {
  const p = await testStructPlugin({});
  const combined = listeners();
  await p.commands.run('camera.set', { camera: { radius: 5 } });
  await p.settle();
  expect(combined.size).toBeGreaterThan(0);
  expect(left(combined)).toEqual([]);
  await p.dispose();
});

it('nor does a load read ahead of its turn, or a run that waited for it', async () => {
  await serve();
  try {
    const q = await makeFull();
    const combined = listeners();
    const load = entry(q, '1cbs');
    const color = q.commands.run('representation.color-by', { target: 'polymer', theme: 'chain-id' });
    await asked('1cbs.cif');
    server.answer('1cbs.cif');
    expect(await load).toMatchObject({ ok: true });
    expect(await color).toMatchObject({ ok: true });
    await q.settle();
    expect(combined.size).toBeGreaterThan(1);
    expect(left(combined)).toEqual([]);
  } finally {
    await close();
  }
});
