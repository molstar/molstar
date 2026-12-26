/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { StructPlugin } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { exampleCif } from '../../models/_test/scene-fixture.js';
import { testStructPlugin } from '../../testing.js';
import { fakeImagePass, standInCanvasHost, withImagePass } from '../../testing-canvas.js';

// What a remade structure and an undone step do to selections: a name goes with what was loaded (plugin › Selection ›
// Named), what a step's own runs selected goes back with it (plugin › History).

let p: StructPlugin;
beforeEach(async () => {
  p = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { session: { stateServer: 'https://states.example/api' } },
  });
  await load();
});
afterEach(() => p.dispose());

const run = async (id: string, args: object = {}) => {
  const r = await (p.commands as any).run(id, args, { origin: 'person' });
  if (!r.ok) throw new Error(`${id}: ${r.message}`);
  await p.settle();
  return r;
};
const load = async () =>
  run('data.load-files', {
    files: [{ name: '1cbs.cif', bytes: new TextEncoder().encode(exampleCif('1cbs_updated.cif')) }],
  });
const structures = () => p.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
const count = (target: string) => p.targets.resolve(target as never).count.atoms;
const selected = () => p.models.selection.summary.value.count.atoms;
const undo = () => run('history.undo');
const redo = () => run('history.redo');

describe('a name lives as long as what was loaded', () => {
  it('a preset, a unit cell and all models keep it; symmetry gives it copies', async () => {
    await run('selection.save-named', { name: 'site', target: 'resi 45' });
    const [ref] = structures();
    for (const [preset, copies] of [
      ['default', 1],
      ['unitcell', 4],
      ['all-models', 1],
    ] as const) {
      await run('structure.apply-hierarchy', { preset, structure: structures()[0] });
      expect(structures()[0], preset).not.toBe(ref);
      expect([preset, count('site')]).toEqual([preset, 9 * copies]);
      expect([preset, count('chimerax: #1 & site')]).toEqual([preset, 9 * copies]);
    }
    for (let i = 0; i < 3; i++) await undo();
    expect(structures()).toEqual([ref]);
    expect(count('site')).toBe(9);
    await redo();
    expect(count('site')).toBe(9);
  });

  it('a session after a preset keeps it on the structure there is', async () => {
    await run('selection.save-named', { name: 'site', target: 'resi 45' });
    await run('structure.apply-hierarchy', { preset: 'default', structure: structures()[0] });
    const { bytes } = (await run('session.save')).value;
    await run('session.clear', { confirm: true });
    await run('data.load-files', { files: [{ name: 's.molsx', bytes }] });
    expect(count('site')).toBe(9);
  });

  it('only a removal loses it, not to another structure of the same file, and undo brings it back', async () => {
    await run('selection.save-named', { name: 'site', target: 'resi 45' });
    await load();
    await run('structure.remove', { structure: structures()[0] });
    expect(() => count('site')).toThrow(/no longer there/);
    await undo();
    expect(count('site')).toBe(9);
  });
});

describe('what a step’s own runs selected', () => {
  const group = (target: string) =>
    p.commands.group('G', async (g) => {
      await g.run('selection.set', { target } as never);
      await g.run('representation.color', { target, color: 'red' } as never);
    });

  it('goes back with its undo, and comes again with its redo', async () => {
    await run('selection.set', { target: 'resi 45' });
    await group('resi 50-51');
    const after = selected();
    await group('resi 60');
    const last = selected();
    expect(new Set([9, after, last]).size).toBe(3);
    await undo();
    expect(selected()).toBe(after);
    await undo();
    expect(selected()).toBe(9);
    await redo();
    expect(selected()).toBe(after);
    await undo();
    expect(selected()).toBe(9);
  });

  it('is left where somebody selected since, and no other step touches the selection', async () => {
    await group('resi 50-51');
    await run('selection.set', { target: 'resi 45' });
    await undo();
    expect(selected()).toBe(9);
    await run('representation.color', { target: 'resi 60', color: 'red' });
    await run('selection.set', { target: 'resi 50' });
    const now = selected();
    await undo();
    expect(selected()).toBe(now);
  });

  it('asked for at once, each step still has its own', async () => {
    await run('selection.set', { target: 'resi 45' });
    await Promise.all([group('resi 50-51'), run('representation.color', { target: 'resi 60', color: 'red' })]);
    const after = selected();
    await undo();
    expect(selected()).toBe(after);
    await undo();
    expect(selected()).toBe(9);
  });
});

describe('a link writes no file', () => {
  it('every command that gives something out refuses an address, a file and a link; a person’s and the page’s go on', async () => {
    const outputs = ['export.image', 'export.models', 'session.save', 'session.upload'] as const;
    await p.attachCanvas(withImagePass(standInCanvasHost(), fakeImagePass()).host);
    for (const id of outputs) {
      expect(p.commands.get(id)?.effect, id).toBe('output');
      for (const origin of ['url', 'file', 'link'])
        expect(await (p.commands as any).run(id, {}, { origin }), `${id} ${origin}`).toMatchObject({
          ok: false,
          detail: { code: 'struct.security.link-refused' },
        });
    }
    for (const origin of ['person', 'host'])
      expect(await (p.commands as any).run('session.save', { form: 'tree' }, { origin })).toMatchObject({ ok: true });
    // nor inside another's group
    const r = await p.commands.group('G', (g) => g.run('session.save', {} as never), undefined, { origin: 'url' });
    expect(r.ok).toBe(false);
  });
});
