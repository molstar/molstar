/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { exampleCif, type SceneTestPlugin, sceneFeatures } from '../../models/_test/scene-fixture.js';
import { sessionFeatures, sessionTestPlugin } from '../../session/_test/fixture.js';
import { Selection } from '../../features/selection/index.js';
import type { SavedFile } from '../../session/index.js';
import { QueryLanguages } from '../languages.js';

// A named selection is the atoms it was, each in its own structure (plugin › Selection › Named): over two copies of one
// file, in other texts, in a component and a layer, in every language, in a session.

const made: SceneTestPlugin[] = [];
afterEach(async () => {
  for (const p of made.splice(0)) await p.dispose();
});
const load = async (p: SceneTestPlugin, name = '1cbs.cif') => {
  const before = new Set(p.models.scene.roots.value.map((n) => n.id));
  await p.run('data.load-files', {
    files: [{ name, bytes: new TextEncoder().encode(exampleCif('1cbs_updated.cif')) }],
  });
  return p.models.scene.roots.value.find((n) => !before.has(n.id))!.id;
};
const open = async (copies: number) => {
  const p = await sessionTestPlugin({
    features: sessionFeatures([...sceneFeatures(), QueryLanguages, Selection]),
  });
  made.push(p);
  const refs: string[] = [];
  for (let i = 0; i < copies; i++) refs.push(await load(p, `copy${i + 1}.cif`));
  const count = (target: string) => p.plugin.targets.resolve(target).count.atoms;
  const save = (name: string, target?: string) =>
    p.run('selection.save-named', { name, ...(target ? { target } : {}) });
  return { p, refs, count, save };
};
/** Two copies of 1cbs and `site1`: 9 atoms of the first, 13 of the second. */
const Two = 'chimerax: #1:45 | #2:46-47';

describe('a name over two copies of one file', () => {
  it('is each one’s own atoms, there and in other texts', async () => {
    const { p, count, save } = await open(2);
    const all = count(Two);
    const [one, two] = [count('chimerax: #1:45'), count('chimerax: #2:46-47')];
    expect(one + two).toBe(all);
    await p.run('selection.set', { target: Two });
    // the selection itself, as what is saved of it
    expect(p.plugin.targets.resolve(p.models.selection.asTarget()).count.atoms).toBe(all);
    expect((await save('site1')).message).toBe(`Saved 'site1' as these ${all} atoms`);
    await save('site2', Two);
    for (const name of ['site1', 'site2']) {
      expect(count(name)).toBe(all);
      expect(count(`chimerax: #1 & ${name}`)).toBe(one);
      expect(count(`chimerax: #2 & ${name}`)).toBe(two);
      expect(count(`${name} and name CA`)).toBe(3);
    }
  });

  it('is saved, drawn and colored again from a text that uses it', async () => {
    const { p, refs, count, save } = await open(2);
    await save('site1', Two);
    for (const text of ['site1 and name CA', 'site1 or resi 50', 'chimerax: site1 & @CA', 'chimerax: #1:45 | #2:50']) {
      await save('again', text);
      expect([text, count('again')]).toEqual([text, count(text)]);
      expect((await p.run('component.add', { target: text })).changed).toBe(true);
    }
    const r = await p.run<{ layers: string[] }>('representation.add-layer', {
      target: 'all',
      kind: 'color',
      value: 'red',
    });
    expect(r.changed).toBe(true);
    for (const ref of refs) {
      const [layer] = p.models.looks.layers(ref).value;
      expect(
        (await p.run('representation.update-layer', { ref: layer.ref, target: 'site1 and name CA' })).changed,
      ).toBe(true);
      const own = p.models.looks.layers(ref).value[0].target;
      expect(p.plugin.targets.resolve({ ...own, structures: [ref] }).count.atoms).toBe(ref === refs[0] ? 1 : 2);
    }
  });

  it('a layer whose structure it is nothing in says so', async () => {
    const { p, refs, save } = await open(2);
    await save('first', 'chimerax: #1:45');
    await p.run('representation.add-layer', { target: 'all', kind: 'color', value: 'red' });
    const [layer] = p.models.looks.layers(refs[1]).value;
    await expect(p.run('representation.update-layer', { ref: layer.ref, target: 'site9' })).rejects.toThrow();
    await expect(p.run('representation.update-layer', { ref: layer.ref, target: 'first' })).rejects.toMatchObject({
      code: 'struct.target.not-found',
    });
    await save('both', Two);
    await p.run('representation.update-layer', { ref: layer.ref, target: 'both' });
    await expect(
      p.run('representation.update-layer', { ref: layer.ref, target: 'chimerax: #1:45 | #1:46' }),
    ).rejects.toMatchObject({ code: 'struct.target.not-found' });
  });
});

describe('a name is fixed atoms', () => {
  it('nothing of a structure loaded later, whatever it was written as', async () => {
    const { p, count, save } = await open(1);
    await save('n', 'resi 45');
    await save('none', 'resi 900');
    const n = count('n');
    await load(p, 'later.cif');
    expect(count('n')).toBe(n);
    expect(count('resi 45')).toBe(2 * n);
    expect(count('none')).toBe(0);
  });

  it('is read in every language where the word is free, in any case', async () => {
    const { count, save } = await open(1);
    await save('Site1', 'resi 45');
    const n = count('Site1');
    for (const t of ['pymol: site1', 'chimerax: site1', 'vmd: site1', 'jmol: site1', 'site1'])
      expect([t, count(t)]).toEqual([t, n]);
    expect(count('vmd: site1 and name CA')).toBe(1);
    expect(count('jmol: site1 and atomName = CA')).toBe(1);
    // in another case only where nothing else is called so
    await save('Polymer', 'resi 45');
    expect(count('polymer')).toBe(1091);
    // a word of the language stays its own
    const [water, ca] = [count('vmd: water'), count('vmd: name CA')];
    await save('water', 'resi 45');
    await save('CA', 'resi 45');
    expect(count('vmd: water')).toBe(water);
    expect(count('vmd: name CA')).toBe(ca);
  });
});

describe('a session', () => {
  it('keeps the names, each on its own structure, and an undo of the open what was there', async () => {
    const { p, count, save } = await open(2);
    await save('site1', Two);
    await save('Mine', 'chimerax: #2:50');
    const was = [count('site1'), count('Mine'), count('chimerax: #1 & site1')];
    const { data } = await p.run<SavedFile>('session.save');
    const { p: q, count: there, save: saveThere } = await open(1);
    await saveThere('gone', 'resi 45');
    await q.run('session.open', { data: data!.bytes, confirm: true });
    expect(q.models.selection.named.value.map((n) => n.name)).toEqual(['site1', 'Mine']);
    expect([there('site1'), there('Mine'), there('chimerax: #1 & site1')]).toEqual(was);
    await q.run('history.undo');
    expect(q.models.selection.named.value.map((n) => n.name)).toEqual(['gone']);
  });

  it('with none takes away those there', async () => {
    const { p } = await open(1);
    const { data } = await p.run<SavedFile>('session.save');
    const { p: q, save } = await open(1);
    await save('gone', 'resi 45');
    await q.run('session.open', { data: data!.bytes, confirm: true });
    expect(q.models.selection.named.value).toEqual([]);
  });
});
