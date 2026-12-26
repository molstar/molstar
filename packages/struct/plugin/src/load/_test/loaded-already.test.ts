/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { StructPlugin } from '../../plugin.js';
import { close, entry, file, makeFull, names, person, serve, server, steps } from './held-server.js';

// "Loaded already" is of what is there to be seen (EC-50): a file outlives its structure by what else was made of it.

beforeEach(serve);
afterEach(close);

const Address = 'https://a.test/1crn.cif';
const ask = (p: StructPlugin, id: string, args: object) => p.commands.run(id, args, person);
const url = (p: StructPlugin, o: object = {}) => ask(p, 'data.load-url', { url: Address, ...o });
const structure = (p: StructPlugin) => p.models.scene.roots.value.find((n) => n.kind === 'structure')?.id;
const reads = () => server.asked.filter((n) => n === '1crn.cif').length;
const ways = [
  ['its address', url],
  ['its entry', (p: StructPlugin) => entry(p, '1crn', person)],
] as const;

async function loaded(ids = '1crn') {
  server.open = true;
  const p = await makeFull();
  expect(await entry(p, ids, person)).toMatchObject({ ok: true });
  return p;
}

describe('a file kept without its structure', () => {
  it.each(ways)('builds it again, nothing read, asked for by %s: its unit cell was shown', async (_way, load) => {
    const p = await loaded();
    expect(await ask(p, 'structure.show-unit-cell', { structure: structure(p), visible: true })).toMatchObject({
      ok: true,
    });
    await ask(p, 'structure.remove', { structure: structure(p) });
    expect(structure(p)).toBeUndefined();
    const before = steps(p).length;
    const r = await load(p);
    expect(r).toMatchObject({ ok: true, value: { skipped: [] }, message: expect.stringMatching(/^Loaded 1crn/i) });
    expect(names(p)).toContain('1CRN');
    expect([reads(), steps(p).length]).toEqual([1, before + 1]);
    // the unit cell is its own again
    expect(await ask(p, 'structure.show-unit-cell', { structure: structure(p), visible: true })).toMatchObject({
      result: { changed: false },
    });
    await ask(p, 'history.undo', {});
    expect(structure(p)).toBeUndefined();
  });

  it('is gone with it by a measurement or a superposition: read again', async () => {
    const p = await loaded('1crn 1cbs');
    const [a, b] = p.models.scene.roots.value.map((n) => n.id);
    const part = { structures: [a], select: { address: 'A:1-20' } };
    const measured = await ask(p, 'measurement.add-plane', { target: part });
    expect(measured, measured.message).toMatchObject({ ok: true });
    const placed = await ask(p, 'superposition.by-chains', { structures: [b, a] });
    expect(placed).toMatchObject({ ok: true });
    await ask(p, 'structure.remove', { structure: a });
    expect(await url(p)).toMatchObject({ ok: true, value: { skipped: [] } });
    expect(names(p)).toContain('1CRN');
  });

  it('a model a trajectory was made with: loaded while that is there, then built from the file', async () => {
    server.open = true;
    server.files.set('protein.pdb', file('trajectory/protein.pdb'));
    server.files.set('protein.dcd', file('trajectory/protein.dcd'));
    const p = await makeFull();
    const at = (name: string) => ({ url: `https://a.test/${name}` });
    const made = await ask(p, 'data.load-trajectory', {
      model: { ...at('protein.pdb'), format: 'pdb' },
      coordinates: { ...at('protein.dcd'), format: 'dcd' },
    });
    expect(made).toMatchObject({ ok: true });
    const again = () => ask(p, 'data.load-url', { ...at('protein.pdb'), format: 'pdb' });
    expect(await again()).toMatchObject({ result: { changed: false }, value: { skipped: [{ what: 'protein.pdb' }] } });
    await ask(p, 'structure.remove', { structure: structure(p) });
    expect(await again()).toMatchObject({ ok: true, value: { skipped: [], structures: [expect.any(String)] } });
    expect(structure(p)).toBeDefined();
    expect(server.asked.filter((n) => n === 'protein.pdb')).toHaveLength(1);
  });
});

describe('what is loaded already', () => {
  it.each(ways)('and hidden is shown again, a step, asked for by %s', async (_way, load) => {
    const p = await loaded();
    const node = structure(p)!;
    await ask(p, 'scene.set-visibility', { node, visible: false });
    const before = steps(p).length;
    expect(await load(p)).toMatchObject({
      ok: true,
      message: expect.stringMatching(/^1crn(\.cif)? is loaded already and was hidden: shown again$/),
      value: { made: [], skipped: [{ reason: 'loaded already' }] },
    });
    expect([p.models.scene.get(node)?.visible, steps(p).length, reads()]).toEqual([true, before + 1, 1]);
    // seen: nothing to do, and said
    expect(await load(p)).toMatchObject({ ok: true, result: { changed: false } });
    expect(steps(p)).toHaveLength(before + 1);
  });

  it.each(ways)('and hidden in part is there: its hidden part stays hidden, asked for by %s', async (_way, load) => {
    const p = await loaded();
    const [part] = p.models.scene.children(structure(p)!, 'components').value;
    await ask(p, 'scene.set-visibility', { node: part.id, visible: false });
    const before = steps(p).length;
    expect(await load(p)).toMatchObject({
      result: { changed: false },
      message: expect.stringMatching(/^1crn(\.cif)? is loaded already: Load a copy$/),
    });
    expect([p.models.scene.get(part.id)?.visible, steps(p).length, reads()]).toEqual([false, before, 1]);
  });

  it('a copy hidden and one seen: there, the hidden one stays hidden', async () => {
    const p = await loaded();
    const [first] = p.models.scene.roots.value.map((n) => n.id);
    expect(await url(p, { copy: true })).toMatchObject({ ok: true });
    await ask(p, 'scene.set-visibility', { node: first, visible: false });
    expect(await url(p)).toMatchObject({ result: { changed: false } });
    expect(p.models.scene.roots.value.map((n) => n.visible)).toEqual([false, true]);
  });

  it("a map: said while it is there, read again once it was removed, its structure's file left alone", async () => {
    const p = await loaded();
    const map = () => ask(p, 'data.load-url', { url: 'https://a.test/map.ccp4' });
    expect(await map()).toMatchObject({ ok: true, value: { skipped: [] } });
    const volume = () => p.models.scene.roots.value.find((n) => n.kind === 'volume')?.id;
    expect(await map()).toMatchObject({ result: { changed: false }, value: { skipped: [{ what: 'map.ccp4' }] } });
    await ask(p, 'scene.set-visibility', { node: volume(), visible: false });
    expect(await map()).toMatchObject({ message: 'map.ccp4 is loaded already and was hidden: shown again' });
    await ask(p, 'volume.remove', { ref: volume() });
    expect(volume()).toBeUndefined();
    expect(await map()).toMatchObject({ ok: true, value: { skipped: [] } });
    expect(volume()).toBeDefined();
    expect(reads()).toBe(1);
  });
});
