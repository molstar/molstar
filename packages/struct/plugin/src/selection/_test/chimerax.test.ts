/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { exampleCif, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { Selection } from '../../features/selection/index.js';
import type { CodedError } from '../../reporting/errors.js';
import { QueryLanguages } from '../languages.js';

// ChimeraX's selections in the plugin (plugin › Targets › Resolution): the structures' numbers, `sel`, what another
// language's error says, and the documentation's page. The language itself is counted in model's
// `script/_test/chimerax-counts.test.ts`.

const made: SceneTestPlugin[] = [];
afterEach(async () => {
  for (const p of made.splice(0)) await p.dispose();
});

const Files = { '1cbs.cif': '1cbs_updated.cif', 'ins1.cif': 'ins1.cif', '1grm.cif': '1grm_updated.cif' } as const;
type Name = keyof typeof Files;
const load = async (p: SceneTestPlugin, name: Name) => {
  const before = new Set(p.models.scene.roots.value.map((n) => n.id));
  await p.run('data.load-files', { files: [{ name, bytes: new TextEncoder().encode(exampleCif(Files[name])) }] });
  return p.models.scene.roots.value.find((n) => !before.has(n.id))!.id;
};
const plugin = async (names: Name[] = ['1cbs.cif', 'ins1.cif'], defaultLanguage?: 'chimerax') => {
  const p = await sceneTestPlugin({
    features: [...sceneFeatures(), QueryLanguages, Selection],
    ...(defaultLanguage ? { config: { targets: { defaultLanguage } } } : {}),
  });
  made.push(p);
  const refs: string[] = [];
  for (const name of names) refs.push(await load(p, name));
  /** Atoms by structure, of those with any. */
  const atoms = (text: string) =>
    Object.fromEntries(
      [...p.plugin.targets.resolve(text).byStructure].flatMap(([ref]) => {
        const n = p.plugin.targets.resolve({ ...p.plugin.targets.read(text), structures: [ref] } as never).count.atoms;
        return n ? [[p.models.scene.numberOf(ref)!, n]] : [];
      }),
    );
  return { p, refs, atoms, numbers: () => p.models.scene.roots.value.map((n) => p.models.scene.numberOf(n.id)) };
};
const said = (fn: () => unknown): string => {
  try {
    fn();
  } catch (e) {
    return (e as CodedError).message;
  }
  return 'read';
};

describe('the structures’ numbers', () => {
  it('name a structure, all of it there and nothing elsewhere', async () => {
    const { atoms } = await plugin();
    expect(atoms('chimerax: #1')).toEqual({ 1: 1213 });
    expect(atoms('chimerax: #2')).toEqual({ 2: 8 });
    expect(atoms('chimerax: #1,2')).toEqual({ 1: 1213, 2: 8 });
    expect(atoms('chimerax: ~#1')).toEqual({ 2: 8 });
    expect(atoms('chimerax: #1/A:45')).toEqual({ 1: 9 });
    expect(atoms('chimerax: ligand | #2/H')).toEqual({ 1: 22, 2: 8 });
    expect(said(() => atoms('chimerax: #7'))).toMatch(/no model #7: there is #1 .*, #2 /);
  });

  it('two copies of one entry stay apart', async () => {
    const { atoms } = await plugin(['1cbs.cif', '1cbs.cif']);
    expect(atoms('chimerax: #2:45')).toEqual({ 2: 9 });
  });

  it('two structures of one model have each its own, kept when the other goes and with an undo', async () => {
    const { p, refs } = await plugin(['1cbs.cif']);
    const { cells } = p.engine.state.data;
    const { transform } = cells.get(refs[0])!;
    const copy = async () =>
      (await p.engine.build().to(transform.parent).apply(transform.transformer, transform.params).commit()).ref;
    const second = await copy();
    const number = (ref: string) => p.models.scene.numberOf(ref);
    expect([number(refs[0]), number(second)]).toEqual(['1', '2']);
    await load(p, 'ins1.cif');
    const third = await copy();
    const all = p.models.scene.roots.value.map((n) => number(n.id));
    expect([...all].sort()).toEqual(['1', '2', '3', '4']);
    expect(number(third)).toBe('4');
    await p.run('structure.remove', { structure: refs[0] });
    expect([number(second), number(third)]).toEqual(['2', '4']);
    await p.run('history.undo');
    expect(p.models.scene.roots.value.map((n) => number(n.id))).toEqual(all);
    const { data } = await p.run<{ bytes: Uint8Array }>('session.save', {});
    const q = await plugin([]);
    await q.p.run('data.load-files', { files: [{ name: 's.molsx', bytes: data!.bytes }] });
    expect(q.numbers()).toEqual(all);
  });

  it('stay when another is removed, and come back with it', async () => {
    const { p, refs, numbers } = await plugin();
    await p.run('structure.remove', { structure: refs[0] });
    expect(numbers()).toEqual(['2']);
    const third = await load(p, '1cbs.cif');
    expect(numbers()).toEqual(['2', '3']);
    await p.run('history.undo');
    await p.run('history.undo');
    expect(numbers()).toEqual(['1', '2']);
    await p.run('history.redo');
    await p.run('history.redo');
    expect(p.models.scene.numberOf(third)).toBe('3');
    // the last one's too, though the scene was empty between
    await p.run('structure.remove', { structure: refs[1] });
    await p.run('structure.remove', { structure: third });
    await p.run('history.undo');
    expect(numbers()).toEqual(['3']);
    // an empty scene starts from 1
    await p.run('structure.remove', { structure: third });
    await load(p, 'ins1.cif');
    expect(numbers()).toEqual(['1']);
  });

  it('come back with a session, into an empty viewer and over others', async () => {
    const { p, refs, numbers } = await plugin();
    const save = async (q: SceneTestPlugin) =>
      (await q.run<{ bytes: Uint8Array }>('session.save', {})).data!.bytes as Uint8Array;
    const first = await save(p);
    await p.run('structure.remove', { structure: refs[0] });
    await load(p, '1cbs.cif');
    expect(numbers()).toEqual(['2', '3']);
    const later = await save(p);
    for (const before of [[], ['1cbs.cif'], ['ins1.cif', '1cbs.cif']] as Name[][]) {
      const q = await plugin(before);
      const own = q.numbers();
      const open = (bytes: Uint8Array) => q.p.run('data.load-files', { files: [{ name: 's.molsx', bytes }] });
      await open(later);
      expect(q.numbers()).toEqual(['2', '3']);
      await load(q.p, 'ins1.cif');
      expect(q.numbers()).toEqual(['2', '3', '4']);
      await q.p.run('history.undo');
      await q.p.run('history.undo');
      expect(q.numbers()).toEqual(own);
      await q.p.run('history.redo');
      expect(q.numbers()).toEqual(['2', '3']);
      // one with nothing to say of numbers: they are its own, from 1, whatever was open
      await open(first);
      expect(q.numbers()).toEqual(['1', '2']);
    }
  });

  it('stay with what was loaded: structures made again, one for each of its models', async () => {
    const { p, refs, atoms, numbers } = await plugin(['1cbs.cif', '1grm.cif']);
    await p.run('structure.apply-hierarchy', { structure: refs[0], preset: 'default' });
    // (a unit cell is no structure)
    expect(
      numbers()
        .filter((n) => n)
        .sort(),
    ).toEqual(['1', '2']);
    expect(said(() => atoms('chimerax: #2.2'))).toMatch(
      /#2 shows one of its 5 models: .*Hierarchy preset, All Models.* opens each as #2\.1, #2\.2/,
    );
    await p.run('structure.apply-hierarchy', { structure: refs[1], preset: 'all-models' });
    const all = numbers().filter((n) => n?.startsWith('2'));
    expect(all).toEqual(['2.1', '2.2', '2.3', '2.4', '2.5']);
    expect(Object.keys(atoms('chimerax: #2.2,4'))).toEqual(['2.2', '2.4']);
    expect(Object.keys(atoms('chimerax: #2'))).toEqual(all);
    expect(Object.keys(atoms('chimerax: ~#2.1 & ~#1'))).toEqual(all.slice(1));
    expect(said(() => atoms('chimerax: #2.9'))).toContain('there is no model #2.9: #2 has 1 to 5');
    expect(said(() => atoms('chimerax: #1.1'))).toContain('#1 has no models in it');
    const { data } = await p.run<{ bytes: Uint8Array }>('session.save', {});
    const q = await plugin([]);
    await q.p.run('data.load-files', { files: [{ name: 's.molsx', bytes: data!.bytes }] });
    expect(q.numbers().filter((n) => n)).toEqual(numbers().filter((n) => n));
    // one that is left keeps its place, and is read by it
    const last = p.models.scene.roots.value.filter((n) => p.models.scene.numberOf(n.id)?.startsWith('2.'));
    for (const n of last.filter((_, i) => i !== 2)) await p.run('structure.remove', { structure: n.id });
    expect(numbers().filter((n) => n?.startsWith('2'))).toEqual(['2.3']);
    expect(Object.keys(atoms('chimerax: #2.3'))).toEqual(['2.3']);
    expect(said(() => atoms('chimerax: #2.1'))).toContain('there is no model #2.1: #2 has 3');
  });

  it('are kept by nothing drawn: a component holds plain MolQL', async () => {
    const { p, refs } = await plugin();
    const { data } = await p.run<{ ref: string }>('component.add', { target: 'chimerax: #2/H & ~@CB' });
    const cell = p.engine.state.data.cells.get(data!.ref)!;
    expect(p.models.scene.structureOf(data!.ref)).toBe(refs[1]);
    expect(JSON.stringify(cell.transform.params)).not.toContain('chimerax');
    await p.run('structure.remove', { structure: refs[0] });
    expect(p.plugin.targets.resolve(`@${data!.ref}`).count.atoms).toBe(8);
  });

  it('are printed as typed and said in the scene’s words; shown with two structures, or where the language is ChimeraX', async () => {
    const { p } = await plugin();
    const { targets } = p.plugin;
    expect(targets.print(targets.read('chimerax: #2/H'))).toBe('chimerax: #2/H');
    expect((await p.run<string>('scene.describe')).data).toMatch(/^#1 structure '1CBS'.*\n(.*\n)*#2 structure/);
    const { numbersShown } = p.models.scene;
    expect(numbersShown.value).toBe(true);
    await p.run('structure.remove', { structure: p.models.scene.roots.value[1].id });
    expect(numbersShown.value).toBe(false);
    const [one, two] = [p.models.scene.useNumbers(), p.models.scene.useNumbers()];
    one();
    one();
    expect(numbersShown.value).toBe(true);
    two();
    expect(numbersShown.value).toBe(false);
    const own = await plugin(['1cbs.cif'], 'chimerax');
    expect((await own.p.run<string>('scene.describe')).data).toMatch(/^#1 structure '1CBS'/);
    expect(own.p.models.scene.numbersShown.value).toBe(true);
    expect(own.atoms('/A:45')).toEqual({ 1: 9 });
  });
});

describe('the selection, `sel`', () => {
  it('is each structure’s own, and stored as the atoms it was', async () => {
    const { p, atoms } = await plugin();
    await p.run('selection.set', { target: 'chimerax: #1:45 | #2:50' });
    expect(atoms('chimerax: sel')).toEqual({ 1: 9, 2: 1 });
    expect(atoms('chimerax: sel & #1')).toEqual({ 1: 9 });
    const { data } = await p.run<{ ref: string }>('component.add', { target: 'chimerax: sel & #1 & C' });
    const drawn = p.plugin.targets.resolve(`@${data!.ref}`).count.atoms;
    await p.run('selection.set', { target: 'chimerax: #1:46-60' });
    expect(p.plugin.targets.resolve(`@${data!.ref}`).count.atoms).toBe(drawn);
  });
});

describe('what an error of another language says', () => {
  it('a text of ChimeraX’s names its language; one that is not does not', async () => {
    const { p } = await plugin(['1cbs.cif']);
    const read = (text: string) => said(() => p.plugin.targets.resolve(text));
    for (const text of ['/A:45', '#1/A', ':LYS', 'ligand :<5']) {
      expect(read(text)).toContain(`This is ChimeraX's: write chimerax: ${text}`);
      expect(read(`chimerax: ${text}`)).toBe('read');
    }
    expect(read('@CA')).toContain('chimerax: @CA');
    // only where it reads so and finds atoms: not a node that is gone, not Jmol's
    for (const text of ['chian A', '@foo', '@x', ':HIS', '/Z:45']) expect(read(text)).not.toContain('ChimeraX');
    expect(read('chimerax: A:45')).toContain('/A:45');
  });
});

describe('a selection saved by name', () => {
  it('means its atoms in any text: in the structure it was saved in', async () => {
    const { p, refs, atoms } = await plugin(['1cbs.cif', '1cbs.cif']);
    await p.run('selection.save-named', { name: 'kk', target: 'chimerax: #1:45' });
    const select = { query: 'resi 45', language: 'pymol' };
    await p.run('selection.save-named', { name: 'keep', target: { structures: [refs[1]], select } });
    expect(atoms('kk and name CA')).toEqual({ 1: 1 });
    expect(atoms('chimerax: kk & @CA')).toEqual({ 1: 1 });
    expect(atoms('vmd: name CA and resid 45')).toEqual({ 1: 1, 2: 1 });
    expect(atoms('keep and name CA')).toEqual({ 2: 1 });
    expect(atoms('kk or keep')).toEqual({ 1: 9, 2: 9 });
    expect(atoms('not kk and resi 45')).toEqual({ 2: 9 });
    expect(atoms('chimerax: #2 & kk')).toEqual({});
    // stored, as any text that is other atoms in each
    const { data } = await p.run<{ ref: string }>('component.add', { target: 'kk and name CA', structures: [refs[0]] });
    expect(p.plugin.targets.resolve(`@${data!.ref}`).count.atoms).toBe(1);
    await p.run('structure.remove', { structure: refs[0] });
    expect(said(() => atoms('kk and name CA'))).toContain('no longer there');
    expect(atoms('keep and name CA')).toEqual({ 2: 1 });
  });
});

describe('words not of ChimeraX', () => {
  it('a group it has and this does not is refused, and a mistake says the likely one', async () => {
    const { p } = await plugin(['1cbs.cif']);
    const read = (text: string) => said(() => p.plugin.targets.resolve(`chimerax: ${text}`));
    expect(read('aromatic-ring')).toContain('not read here');
    for (const text of ['hem', 'HEM', 'rea']) expect(read(text)).toContain(`:${text.toUpperCase()}`);
    expect(read('hem')).not.toContain("'he'");
    // stored in a structure, `sel` says that nothing is selected, as `selection` does
    const { targets } = p.plugin;
    const target = { ...targets.read('chimerax: sel'), structures: [p.models.scene.roots.value[0].id] };
    expect(said(() => (targets as unknown as { snapshot(t: object): void }).snapshot(target))).toContain('Select');
  });
});

describe('the documentation page', () => {
  const page = readFileSync(
    new URL('../../../../../../apps/docs/src/content/docs/v6/library/chimerax-selections.md', import.meta.url),
    'utf8',
  );
  const cells = (row: string) => row.replaceAll('\\|', '|');

  it('its counts are what the selections give', async () => {
    const { p } = await plugin(['1cbs.cif']);
    const rows = [...page.matchAll(/^\| `([^`]+)` +\|[^|]+\| +(\d+) +\| +(\d+) +\|$/gm)];
    expect(rows.length).toBeGreaterThan(20);
    const count = (text: string) => p.plugin.targets.resolve(`chimerax: ${cells(text)}`).count;
    expect(rows.map(([, t]) => [t, count(t).atoms, count(t).residues])).toEqual(rows.map(([, t, a, r]) => [t, +a, +r]));
  });

  it('what it says is not read is not, and what to write instead is', async () => {
    const { p } = await plugin(['1cbs.cif']);
    const read = (text: string) => said(() => p.plugin.targets.resolve(`chimerax: ${cells(text)}`));
    const rows = [...page.matchAll(/^\| `([^`]+)` +\| `([^`]+)` +\|$/gm)];
    expect(rows.length).toBeGreaterThan(5);
    for (const [, wrong, instead] of rows) {
      expect([wrong, read(wrong) === 'read']).toEqual([wrong, false]);
      expect([instead, read(instead)]).toEqual([instead, 'read']);
    }
  });
});
