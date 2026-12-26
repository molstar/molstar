/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import { close, entry, makeFull, names, person, serve, server } from '../../load/_test/held-server.js';

// A step holds the files of its scene (plugin › History, Files of a step): a server that answers once is enough.

beforeEach(serve);
afterEach(close);

const make = async (history?: object) => {
  server.open = true;
  return (await makeFull([], [], history ? { history } : {})) as StructPluginInternals;
};
const run = async (p: StructPluginInternals, id: string, args: object = {}) => {
  const r = await p.commands.run(id as 'history.undo', args as never, person);
  await p.settle();
  return r as { ok: boolean; message?: string; value?: any };
};
const failing = (p: StructPluginInternals) =>
  [...p.host.engine.state.data.cells.values()].filter((c) => c.status === 'error').length;
const times = (name: string) => server.asked.filter((n) => n === name).length;
/** The server answers `name` no more: 404, or never. */
const gone = (name: string, how: '404' | 'never') => {
  if (how === '404') server.files.delete(name);
  else {
    server.open = false;
    server.shut(name);
    for (const n of server.files.keys()) if (n !== name) server.answer(n);
  }
};
async function saved(p: StructPluginInternals, name: string) {
  const r = await run(p, 'session.save');
  server.files.set(name, r.value.bytes as Uint8Array);
}

describe.each(['404', 'never'] as const)('a server that answers once, then %s', (how) => {
  it('an open that fails leaves the scene whole, and its Undo and Redo', async () => {
    const p = await make();
    await entry(p, '1crn');
    await saved(p, 's.molsx');
    await run(p, 'session.clear', { confirm: true });
    await entry(p, '1cbs');
    server.files.delete('1crn.cif');
    gone('1cbs.cif', how);
    if (how === 'never') for (const name of ['s.molsx', '1crn.cif']) server.answer(name);
    const r = await run(p, 'data.load-url', { url: 'https://a.test/s.molsx' });
    expect(r.ok).toBe(false);
    expect(r.message).not.toMatch(/brought back/);
    expect([names(p), failing(p), times('1cbs.cif')]).toEqual([['1CBS'], 0, 1]);
  });

  it('Undo and Redo past another scene read nothing', async () => {
    const p = await make();
    await entry(p, '1cbs');
    await run(p, 'data.load-url', { url: 'https://a.test/scene.mvsj' });
    expect(names(p)).toEqual(['1CRN']);
    for (const name of ['1cbs.cif', '1crn.cif']) gone(name, how);
    for (const [id, name] of [
      ['history.undo', '1CBS'],
      ['history.redo', '1CRN'],
      ['history.undo', '1CBS'],
    ]) {
      const r = await run(p, id);
      expect([r.ok, r.message, names(p), failing(p)]).toEqual([
        true,
        expect.not.stringMatching(/brought|Read again/),
        [name],
        0,
      ]);
    }
    expect([times('1cbs.cif'), times('1crn.cif')]).toEqual([1, 1]);
  });
});

it('a file loaded anew by a person is read anew, whatever a step holds', async () => {
  const p = await make();
  await entry(p, '1cbs');
  await run(p, 'session.clear', { confirm: true });
  await entry(p, '1cbs');
  expect(times('1cbs.cif')).toBe(2);
});

describe('the bytes undo may hold', () => {
  it('files that do not fit go, the oldest first; Undo reads them again and says so', async () => {
    const size = (name: string) => server.files.get(name)!.length;
    const p = await make({ maxCheckpointBytes: size('1crn.cif') + 60_000 });
    await entry(p, '1cbs');
    await run(p, 'session.clear', { confirm: true });
    await entry(p, '1crn');
    await run(p, 'session.clear', { confirm: true });
    expect((await run(p, 'history.undo')).message).not.toMatch(/Read again/);
    expect([names(p), times('1crn.cif')]).toEqual([['1CRN'], 1]);
    await run(p, 'history.undo');
    const r = await run(p, 'history.undo');
    expect(r.message).toMatch(/\. Read again: 1cbs\.cif$/);
    expect([names(p), times('1cbs.cif')]).toEqual([['1CBS'], 2]);
  });

  it('one that is not read again is tried at each next Undo and Redo', async () => {
    const p = await make({ maxCheckpointBytes: 60_000 });
    await entry(p, '1cbs');
    await run(p, 'session.clear', { confirm: true });
    const file = server.files.get('1cbs.cif')!;
    server.files.delete('1cbs.cif');
    expect((await run(p, 'history.undo')).message).toMatch(/Not brought back: .*1cbs/i);
    expect(failing(p)).toBeGreaterThan(0);
    server.files.set('1cbs.cif', file);
    // a step over the failed scene, taken back
    await run(p, 'camera.save-view', { name: 'A' });
    const r = await run(p, 'history.undo');
    expect(r.message).not.toMatch(/brought/);
    expect([names(p), failing(p)]).toEqual([['1CBS'], 0]);
  });

  it("a story's pictures count, once for a scene, however many steps", async () => {
    const p = await make({ maxCheckpointBytes: 400_000 });
    server.files.set(
      'story.mvsj',
      JSON.stringify({
        kind: 'multiple',
        metadata: { version: '1', timestamp: '', title: 'S' },
        snapshots: [
          { kind: 'single', metadata: { key: 'a', title: 'A', linger_duration_ms: 1 }, root: { kind: 'root' } },
        ],
      }),
    );
    for (let i = 0; i < 6; i++) {
      await run(p, 'data.load-url', { url: 'https://a.test/story.mvsj' });
      const manager = p.host.engine.managers.snapshot;
      const e = manager.state.entries.get(0)!;
      const image = { kind: 'file', id: `picture-${i}`, name: 'a.png' } as never;
      p.host.engine.managers.asset.set(image, new File([new Uint8Array(150_000)], 'a.png'));
      manager.replace(e.snapshot.id, e.snapshot, { ...e, image } as never);
    }
    await run(p, 'session.clear', { confirm: true });
    const { undo } = p.models.history.checkpoints;
    expect(undo.length).toBeLessThanOrEqual(3);
    expect(undo.length).toBeGreaterThan(1);
    expect(p.issues.value.map((i) => i.code)).toContain('struct.history.checkpoints-dropped');
  });
});

describe('a password in what a file calls its own', () => {
  const Secret = /PASS|token/;
  const all = (p: StructPluginInternals) =>
    JSON.stringify([
      p.log.entries.value.map((e) => [e.text, e.detail, e.source]),
      p.issues.value,
      p.models.scene.roots.value.map((n) => [n.label, n.error]),
      p.models.history.steps.value.map((s) => [s.label, s.target]),
    ]);

  it('is in nothing said: a label, a failed open, what Undo missed', async () => {
    const p = await make({ maxCheckpointBytes: 60_000 });
    const label = 'https://user:PASS@a.test/1cbs.cif?token=1';
    await entry(p, '1cbs');
    const { data } = p.host.engine.state;
    const ref = [...data.cells.values()].find((c) => c.transform.transformer.id === 'ms-plugin.download')!.transform
      .ref;
    const messages = [await run(p, 'state.update', { ref, path: 'label', params: label })];
    await saved(p, 's.molsx');
    messages.push(await run(p, 'session.clear', { confirm: true }));
    server.files.delete('1cbs.cif');
    messages.push(await run(p, 'data.load-url', { url: 'https://a.test/s.molsx' }));
    expect(messages.at(-1)!.ok).toBe(false);
    messages.push(await run(p, 'history.undo'));
    expect(messages.at(-1)!.message).toMatch(/Not brought back/);
    expect(JSON.stringify(messages.map((m) => m.message))).not.toMatch(Secret);
    expect(all(p)).not.toMatch(Secret);
  });

  it('is in no error of an engine', async () => {
    const p = await make();
    p.host.engine.managers.asset.resolve = (() => {
      throw new Error('No https://user:PASS@a.test/x.cif?token=1');
    }) as never;
    const r = await run(p, 'data.load-url', { url: 'https://user:PASS@a.test/x.cif?token=1' });
    expect(r.ok).toBe(false);
    expect(JSON.stringify(r)).not.toMatch(Secret);
    expect(all(p)).not.toMatch(Secret);
  });
});
