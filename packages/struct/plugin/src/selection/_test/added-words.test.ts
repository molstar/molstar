/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import {
  exampleCif,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../models/_test/scene-fixture.js';
import { Selection } from '../../features/selection/index.js';
import type { CodedError } from '../../reporting/errors.js';
import type { StructExtension } from '../../spec.js';
import type { AddedWord } from '../added-words.js';
import { QueryLanguages } from '../languages.js';

// Words added to the languages (plugin › Targets › Added words), on 1CBS.

const made: SceneTestPlugin[] = [];
afterEach(async () => {
  for (const p of made.splice(0)) await p.dispose();
});
const plugin = async (extensions: StructExtension[] = [], load = true) => {
  const p = await sceneTestPlugin({
    features: [...sceneFeatures(), QueryLanguages, Selection, ...extensions],
  });
  made.push(p);
  if (load) await load1cbs(p.engine);
  await p.settle();
  return p;
};
const error = (fn: () => unknown): CodedError => {
  try {
    fn();
  } catch (e) {
    return e as CodedError;
  }
  throw new Error('it did not fail');
};
const refusal = (adding: Promise<unknown>): Promise<CodedError> =>
  adding.then(
    () => Promise.reject(new Error('it did not fail')),
    (e) => e,
  );

const Pocket: AddedWord = {
  name: 'pocket',
  aliases: ['site_1'],
  about: 'Residues around the ligand',
  select: 'byres (polymer within 5 of organic)',
  examples: ['pocket and name CA'],
};
const rows = [
  { chain: 'A', residue: 10, value: 0.2 },
  { chain: 'A', residue: 11, value: 0.9 },
  { chain: 'A', residue: '12', value: 0.95 },
  { chain: 'A', residue: 13, value: null },
  { chain: 'B', residue: 14, value: 0.99 },
];
const Conservation: AddedWord = { name: 'conservation', about: 'Conservation, 0 to 1', values: rows };

describe('words added to the languages', () => {
  let p: SceneTestPlugin;
  let n: (text: string, language?: string) => number;
  const ready = async () => {
    p = await plugin();
    n = (text, language) =>
      p.plugin.targets.resolve(language ? ({ select: { query: text, language } } as never) : text).count.residues;
  };

  it('a selection by a name, alone, in a text and in every language', async () => {
    await ready();
    const { targets } = p.plugin;
    const text = (Pocket as { select: string }).select;
    const wanted = n(text);
    expect(wanted).toBeGreaterThan(10);
    const remove = await targets.addWords('page', [Pocket]);
    expect([n('pocket'), n('Pocket'), n('site_1'), n('pocket and name CA')]).toEqual([wanted, wanted, wanted, wanted]);
    expect(n('pocket and name CA', 'vmd')).toBe(wanted);
    expect(n('pocket and protein', 'jmol')).toBe(wanted);
    expect(targets.keywords.find((k) => k.name === 'pocket')?.description).toBe('Residues around the ligand');
    expect(targets.words.map((w) => [w.owner, w.word.name])).toEqual([['page', 'pocket']]);
    // what is stored is plain MolQL
    expect(JSON.stringify(targets.normalize(targets.read('pocket')))).not.toContain('pocket');
    remove();
    expect(targets.keywords.some((k) => k.name === 'pocket')).toBe(false);
    expect(error(() => n('pocket and name CA')).code).toBe('struct.target.invalid-query');
  });

  it('values by rows: compared, and nothing where there is none', async () => {
    await ready();
    await p.plugin.targets.addWords('page', [
      Conservation,
      {
        name: 'role',
        about: 'Role',
        field_name: 'role',
        values: [
          { auth_asym_id: 'A', auth_seq_id: 20, role: 'active' },
          { auth_asym_id: 'A', auth_seq_id: 21, role: 'Binding' },
          { auth_asym_id: 'A', auth_seq_id: 22, role: '' },
        ],
      },
      {
        name: 'in_site',
        about: 'In the site',
        values: [
          { label_asym_id: 'A', label_seq_id: 1, value: true },
          { label_asym_id: 'A', label_seq_id: 2, value: false },
        ],
      },
      { name: 'moved', about: 'Moved atoms', values: [{ chain: 'A', residue: 30, atom: 'CA', value: 1.5 }] },
    ]);
    expect(n('conservation > 0.8')).toBe(2);
    expect(n('conservation gt 0.8 and name CA', 'vmd')).toBe(2);
    expect(n('conservation <= 0.2')).toBe(1);
    expect(n('conservation != 0.2')).toBe(2);
    expect(n('polymer and not conservation > 0.8')).toBe(n('polymer') - 2);
    expect(n('role active+binding')).toBe(2);
    expect(n('role active binding', 'vmd')).toBe(2);
    expect(n('role != active')).toBe(1);
    expect(n('in_site')).toBe(1);
    expect(p.plugin.targets.resolve('moved > 1').count.atoms).toBe(1);
    expect(error(() => n('conservation > high')).message).toContain("'high'");
    expect(error(() => n('role > active')).message).toContain('role = active');
    expect(error(() => n('conservation')).message).toContain('conservation > 0.5');
  });

  it('values by a function, of what is loaded, each residue asked once', async () => {
    const value = vi.fn((r: { auth_seq_id: number; label_comp_id: string; label_seq_id?: number }) =>
      r.label_seq_id === undefined ? Number.NaN : r.auth_seq_id,
    );
    const ext: StructExtension = {
      id: 'acme',
      title: 'Acme',
      words: [
        { name: 'height', about: 'Height', value },
        // made before anything was loaded, and from the other
        { name: 'top', about: 'The top', select: 'height > 130 and polymer' },
      ],
    };
    p = await plugin([ext], false);
    n = (text) => p.plugin.targets.resolve(text).count.residues;
    await load1cbs(p.engine);
    await p.settle();
    expect(n('height > 130')).toBe(7);
    const asked = value.mock.calls.length;
    expect([n('top'), n('height <= 2'), n('height != 1')]).toEqual([7, 2, 136]);
    expect(value.mock.calls.length).toBe(asked);
    expect(value.mock.calls[0][0]).toMatchObject({
      entry_id: '1CBS',
      auth_asym_id: 'A',
      auth_seq_id: 1,
      label_comp_id: 'PRO',
    });
  });

  it('the same word again from its owner is the new one', async () => {
    await ready();
    const { targets } = p.plugin;
    const first = await targets.addWords('page', [
      Conservation,
      { name: 'high', about: 'High', select: 'conservation > 0.8' },
    ]);
    expect(n('high')).toBe(2);
    const second = await targets.addWords('page', [{ ...Conservation, values: rows.slice(0, 2) } as AddedWord]);
    expect([n('conservation > 0.8'), n('high')]).toEqual([1, 1]);
    second();
    expect(n('high')).toBe(2);
    first();
    expect(targets.words).toEqual([]);
  });

  it.each<[string, unknown, string, string]>([
    [
      'a language’s own',
      { name: 'resi', about: 'x', select: 'all' },
      'struct.compose.duplicate-word',
      "'resi' is PyMOL's",
    ],
    [
      'a keyword',
      { name: 'ligand', about: 'x', select: 'all' },
      'struct.compose.duplicate-word',
      "'ligand' is Mol*'s keyword",
    ],
    ['a live word', { name: 'focus', about: 'x', select: 'all' }, 'struct.compose.duplicate-word', "Mol*'s own"],
    ['no form', { name: 'mine', about: 'x' }, 'struct.compose.invalid-word', 'needs one of select, values, value, run'],
    [
      'two forms',
      { name: 'mine', about: 'x', select: 'all', run: 'zoom' },
      'struct.compose.invalid-word',
      'select and run',
    ],
    ['two words', { name: 'my-word', about: 'x', select: 'all' }, 'struct.compose.invalid-word', "'my-word'"],
    ['no about', { name: 'mine', select: 'all' }, 'struct.compose.invalid-word', 'about'],
    [
      'a text that does not read',
      { name: 'mine', about: 'x', select: 'chian A' },
      'struct.compose.invalid-word',
      "Did you mean 'chain'",
    ],
    ['itself', { name: 'mine', about: 'x', select: 'polymer and mine' }, 'struct.compose.invalid-word', 'mine → mine'],
    [
      'an example',
      { name: 'mine', about: 'x', select: 'polymer', examples: ['mine nad all'] },
      'struct.compose.invalid-word',
      'mine',
    ],
    [
      'rows in two namings',
      {
        name: 'mine',
        about: 'x',
        values: [
          { chain: 'A', residue: 1, value: 1 },
          { auth_asym_id: 'A', auth_seq_id: 2, value: 1 },
        ],
      },
      'struct.compose.invalid-word',
      'values[1]',
    ],
    [
      'rows without the field',
      { name: 'mine', about: 'x', values: [{ chain: 'A', residue: 1, score: 1 }] },
      'struct.compose.invalid-word',
      "field_name: 'score'",
    ],
    [
      'an argument of no kind',
      { name: 'mine', about: 'x', run: 'zoom', args: { a: 'selecton' } },
      'struct.compose.invalid-word',
      'args.a',
    ],
  ])('refused, and nothing added: %s', async (_, word, code, says) => {
    const q = await plugin([], false);
    const e = await refusal(q.plugin.targets.addWords('page', [Pocket, word as AddedWord]));
    expect([e.code, e.message]).toEqual([code, expect.stringContaining(says)]);
    expect(q.plugin.targets.words).toEqual([]);
  });

  it('two parts with one word are refused, a language left out is not', async () => {
    const part = (id: string): StructExtension => ({ id, title: id, words: [Pocket] });
    await expect(plugin([part('a'), part('b')], false)).rejects.toMatchObject({
      code: 'struct.compose.duplicate-word',
    });
    const q = await plugin([part('a')], false);
    const none = { name: 'mine', about: 'x' } as unknown as AddedWord;
    expect((await refusal(q.plugin.targets.addWords('page', [none]))).code).toBe('struct.compose.invalid-word');
    expect((await refusal(q.plugin.targets.addWords('page', [Pocket]))).message).toContain("by 'a' and by 'page'");
    await q.plugin.targets.addWords('page', [{ name: 'resi', about: 'x', select: 'all', languages: ['vmd'] }]);
  });

  it('two plugins know their own', async () => {
    const [a, b] = [await plugin([], false), await plugin([], false)];
    await a.plugin.targets.addWords('page', [Pocket]);
    expect(a.plugin.targets.read('pocket')).toEqual({ select: { keyword: 'pocket' } });
    expect(() => b.plugin.targets.read('pocket')).toThrow();
  });

  it('one used before it is in says what to wait for', async () => {
    const q = await plugin([], false);
    const adding = q.plugin.targets.addWords('page', [Pocket]);
    expect(error(() => q.plugin.targets.read('pymol: pocket and name CA')).detail).toContain('await plugin.targets');
    await adding;
    expect(q.plugin.targets.read('pocket')).toEqual({ select: { keyword: 'pocket' } });
  });

  it('a lazy extension’s stub has its words before it loads, and they go with it', async () => {
    await ready();
    const { extensions, targets } = p.plugin;
    const remove = await extensions.mount({
      id: 'acme',
      title: 'Acme',
      stub: { words: [Pocket] },
      load: async () => ({ id: 'acme', title: 'Acme', words: [Pocket] }),
    });
    expect(n('pocket')).toBeGreaterThan(10);
    expect(await extensions.load('acme')).toEqual({ ok: true });
    expect(n('pocket')).toBeGreaterThan(10);
    await remove();
    expect(targets.words).toEqual([]);
    await expect(
      extensions.mount({
        id: 'bad',
        title: 'Bad',
        stub: { words: [{ name: 'resi', about: 'x', select: 'all' }] },
        load: async () => ({ id: 'bad', title: 'Bad' }),
      }),
    ).rejects.toMatchObject({ code: 'struct.compose.duplicate-word' });
    expect(extensions.list.value.some((e) => e.id === 'bad')).toBe(false);
  });

  it('a mounted extension brings its words and takes them with it', async () => {
    await ready();
    const remove = await p.plugin.extensions.mount({ id: 'acme', title: 'Acme', words: [Pocket] });
    expect(n('pocket')).toBeGreaterThan(10);
    await remove();
    expect(p.plugin.targets.words).toEqual([]);
  });

  it('a selection is not saved under a word', async () => {
    await ready();
    await p.plugin.targets.addWords('page', [Pocket]);
    const r = await p.plugin.commands.run('selection.save-named', { name: 'Pocket', target: 'polymer' });
    expect([r.ok, r.message]).toEqual([false, expect.stringContaining("'page' adds")]);
  });

  it('insertion codes: a number alone is every residue of it, a code its own', async () => {
    p = await plugin([], false);
    await load1cbs(p.engine, 'ins1', exampleCif('ins1.cif'));
    await p.settle();
    const { targets } = p.plugin;
    const at = { chain: 'H', value: 1 };
    await targets.addWords('page', [
      { name: 'any', about: 'x', values: [{ ...at, residue: 52 }] },
      {
        name: 'coded',
        about: 'x',
        values: [
          { ...at, residue: '52A', value: 2 },
          { ...at, residue: 52 },
        ],
      },
      { name: 'only', about: 'x', values: [{ ...at, residue: '52A' }] },
      {
        name: 'but',
        about: 'x',
        values: [
          { ...at, residue: 52 },
          { ...at, residue: '52A', value: null },
        ],
      },
      { name: 'label', about: 'x', values: [{ auth_asym_id: 'H', auth_seq_id: 52, pdbx_PDB_ins_code: 'B', value: 1 }] },
    ]);
    // 52 ALA, 52A ARG, 52B ILE
    const found = (query: string) =>
      ['ALA', 'ARG', 'ILE'].filter(
        (name) => targets.resolve(`chain H and resn ${name} and (${query})`).count.residues === 1,
      );
    expect(targets.resolve('resi 52').count.residues).toBe(3);
    expect(found('any = 1')).toEqual(['ALA', 'ARG', 'ILE']);
    expect(found('coded = 1')).toEqual(['ALA', 'ILE']);
    expect(found('coded = 2')).toEqual(['ARG']);
    expect(found('coded > 0')).toEqual(['ALA', 'ARG', 'ILE']);
    expect(found('only = 1')).toEqual(['ARG']);
    expect(found('but = 1')).toEqual(['ALA', 'ILE']);
    expect(found('label = 1')).toEqual(['ILE']);
  });

  it('the row that names more counts, whatever the order; of two alike the last', async () => {
    await ready();
    const atoms = (t: string) => p.plugin.targets.resolve(t).count.atoms;
    const whole = atoms('chain A and resi 10');
    const add = (name: string, values: object[]) =>
      p.plugin.targets.addWords('page', [{ name, about: 'x', values } as AddedWord]);
    await add('byatom', [
      { chain: 'A', residue: 10, atom: 'CA', value: 1 },
      { chain: 'A', residue: 10, value: 9 },
    ]);
    expect([atoms('byatom = 1'), atoms('byatom = 9'), atoms('byatom > 0')]).toEqual([1, whole - 1, whole]);
    await add('chained', [
      { chain: 'A', residue: 10, value: 1 },
      { residue: 10, value: 9 },
      { residue: 11, value: 9 },
    ]);
    expect([n('chained = 1'), n('chained = 9')]).toEqual([1, n('resi 10+11') - 1]);
    await add('twice', [
      { chain: 'A', residue: 10, value: 1 },
      { chain: 'A', residue: 10, value: 9 },
    ]);
    expect([n('twice = 1'), n('twice = 9')]).toEqual([0, 1]);
  });

  it('a row’s entry_id is honored, and a field nothing reads is refused', async () => {
    await ready();
    const at = { chain: 'A', residue: 10, value: 1 };
    await p.plugin.targets.addWords('page', [
      { name: 'here', about: 'x', values: [{ ...at, entry_id: '1cbs' }] },
      { name: 'there', about: 'x', values: [{ ...at, entry_id: '1TUP' }] },
      { name: 'both', about: 'x', values: [{ ...at, entry_id: '1CBS', value: 2 }, at] },
    ]);
    expect([n('here > 0'), n('there > 0'), n('both = 2'), n('both = 1')]).toEqual([1, 0, 1, 0]);
    const e = await refusal(
      p.plugin.targets.addWords('page', [{ name: 'mine', about: 'x', values: [{ ...at, resn: 'ALA' }] } as AddedWord]),
    );
    expect(e.code).toBe('struct.compose.invalid-word');
    expect(e.message).toMatch(/'resn'.*entry_id.*chain.*auth_asym_id/);
  });

  it('a function’s values are of their own file, whatever its name', async () => {
    p = await plugin([], false);
    // two files of one id, one renumbered: only the first has 1 to 137
    await load1cbs(p.engine);
    const other = await load1cbs(p.engine, 'other', exampleCif('ins1.cif').replaceAll(/\b1INS\b|\bins1\b/gi, '1CBS'));
    await p.settle();
    const { targets, models } = p.plugin;
    const [a, b] = models.scene.roots.value.map((r) => r.id);
    expect(b).toBe(other.structure);
    const val = (r: { label_comp_id: string }) => (r.label_comp_id === 'VAL' ? 1 : -1);
    await targets.addWords('page', [
      { name: 'val', about: 'x', value: val },
      { name: 'some', about: 'x', select: 'val > 0 and polymer' },
    ]);
    for (const text of ['val > 0', 'some', 'not val < 0 and resn VAL']) {
      const { byStructure } = targets.resolve({
        structures: [a, b],
        select: { query: text, language: 'pymol' },
      } as never);
      for (const ref of [a, b]) {
        const wanted = targets.resolve({
          structures: [ref],
          select: { query: 'resn VAL', language: 'pymol' },
        } as never);
        const got = targets.resolve({ structures: [ref], select: { query: text, language: 'pymol' } } as never);
        expect(got.count, `${text} ${ref}`).toEqual(wanted.count);
        expect(wanted.count.residues).toBeGreaterThan(0);
      }
      expect(byStructure.size).toBe(2);
    }
  });

  it('a function that gives a Promise, or nothing at all, says so', async () => {
    await ready();
    const add = (name: string, value: (r: { auth_seq_id: number }) => unknown) =>
      p.plugin.targets.addWords('page', [{ name, about: 'x', value } as AddedWord]);
    const late = await refusal(add('late', async () => 1));
    expect([late.code, late.message]).toEqual([
      'struct.compose.invalid-word',
      expect.stringMatching(/Promise.*`values`/),
    ]);
    const none = await refusal(add('nothing', (r) => (r as { residue?: number }).residue));
    expect(none.message).toMatch(/no value for any residue.*auth_seq_id/);
  });

  it('a component is what it draws, whatever its word says later', async () => {
    p = await plugin();
    const { targets, commands } = p.plugin;
    const word = (residue: number) => ({ name: 'mark1', about: 'x', values: [{ chain: 'A', residue, value: 1 }] });
    const site = (resi: string) => ({ name: 'site', about: 'x', select: `resi ${resi}` });
    const drop = await targets.addWords('page', [word(10), site('10')]);
    const refs: string[] = [];
    for (const target of ['mark1 > 0', 'site'])
      refs.push((await p.run<{ ref: string }>('component.add', { target })).data!.ref);
    const names = () => refs.map((r) => targets.resolve(`@${r}`).count);
    const before = names();
    const again = await targets.addWords('page', [word(20), site('20+21')]);
    expect(names()).toEqual(before);
    expect(targets.nameOf(`@${refs[0]}`)).toBe(targets.nameOf('A:10'));
    expect(p.models.log.entries.value.at(-1)).toMatchObject({
      code: 'struct.component.older-word',
      text: expect.stringContaining('2 components'),
    });
    again();
    drop();
    // the words are gone, as in a session opened where nothing adds them
    expect(names()).toEqual(before);
    expect((await commands.run('selection.set', { target: `@${refs[1]}` })).ok).toBe(true);
    // editing it by the gone word says so, and leaves it
    const edit = await commands.run('component.modify', { ref: refs[1], by: 'union', target: 'site' });
    expect([edit.ok, edit.message]).toEqual([false, expect.stringContaining('site')]);
    expect(names()).toEqual(before);
    expect((await commands.run('component.add', { target: 'resi 30' })).ok).toBe(true);
  });

  it('an unknown word names a near one; how to add it is its detail', async () => {
    await ready();
    const e = error(() => n('chain A and conserved'));
    // the page's maker is told, not who typed it
    expect(e.message).toMatch(/named 'conserved'$/);
    expect(e.detail).toContain("targets.addWords('page', [{ name: 'conserved', about: '…', select: '…' }])");
    expect(error(() => n('conserved > 0.8')).detail).toContain("name: 'conserved', about: '…', values: [");
    await p.plugin.targets.addWords('page', [Pocket]);
    const near = error(() => n('chain A and pockt'));
    expect(near.message).toMatch(/Did you mean 'pocket'\?$/);
    expect(near.detail).toContain("name: 'pockt'");
    expect(near.data).toMatchObject({ unknown: 'pockt' });
  });
});
