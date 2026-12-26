/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { createStructMenu } from '../../commands/menu.js';
import type { StructPlugin } from '../../plugin.js';
import { close, entry, makeFull, names, person, serve, server, steps } from './held-server.js';

// A scene replaced is one step, whatever way it came in (plugin › Loading, One step).

beforeEach(serve);
afterEach(close);

const utf8 = new TextEncoder();

/** A scene of two entries; `y.molsx` the session of the first alone, its cells under the refs they still have here. */
async function scene() {
  server.open = true;
  const p = await makeFull();
  expect((await entry(p, '1cbs')).ok).toBe(true);
  const saved = await p.commands.run('session.save', {});
  if (!saved.ok) throw new Error(saved.message);
  const empty = { metadata: { version: '1', timestamp: '' }, root: { kind: 'root' } };
  server.files.set('empty.mvsj', JSON.stringify(empty));
  server.files.set('y.molsx', (saved.value as { bytes: Uint8Array }).bytes);
  expect((await entry(p, '1crn')).ok).toBe(true);
  return p;
}
const file = (name: string) => {
  const f = server.files.get(name)!;
  return { name, bytes: typeof f === 'string' ? utf8.encode(f) : f };
};
const url = (name: string) => `https://a.test/${name}`;

type Open = (p: StructPlugin, name: string) => Promise<unknown>;
const ways: readonly (readonly [string, Open])[] = [
  ['its address', (p, n) => p.commands.run('data.load-url', { url: url(n) }, person)],
  ['a file opened or dropped', (p, n) => p.commands.run('data.load-files', { files: [file(n)] }, person)],
  [
    'the command menu',
    async (p, n) => {
      const done = new Promise((r) => p.commands.outcomes.subscribe(r));
      createStructMenu(p).rowsOf(url(n))[0].run();
      await done;
    },
  ],
];
const own: Record<string, Open> = {
  'y.molsx': (p, n) => p.commands.run('session.open', { file: file(n) }, person),
  'scene.mvsj': (p, n) => p.commands.run('data.load-mvs', { url: url(n) }, person),
};

describe.each([
  ['y.molsx', 1],
  ['scene.mvsj', 1],
  // a story that shows nothing yet
  ['empty.mvsj', 0],
] as const)('%s replaces the scene in one step, and Undo brings it back', (name, structures) => {
  it.each([...ways, ['its own command', own[name.replace('empty', 'scene')]] as const])('by %s', async (_way, open) => {
    const p = await scene();
    const [before, shown] = [steps(p), names(p)];
    expect(shown).toHaveLength(2);
    await open(p, name);
    await p.settle();
    expect(names(p)).toHaveLength(structures);
    expect(steps(p)).toHaveLength(before.length + 1);
    const r = await p.commands.run('history.undo', {}, person);
    expect(r.ok).toBe(true);
    await p.settle();
    expect(names(p)).toEqual(shown);
    expect(steps(p).slice(0, before.length)).toEqual(before);
  });
});
