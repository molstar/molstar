/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What an eye says is what is drawn (plugin › Scene › Hidden contents), after any order of commands: contents hidden and
// shown where they are and where they are not, by row and by text, over assemblies, models and presets. No canvas.

import { afterEach, describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import type { SceneNode } from '../../../models/scene-types.js';
import type { StructFeature } from '../../../spec.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';

/** Chains A and B of 6 residues (the last not in model 2) and a ligand; assembly 1 of two copies, 2 of A alone. */
function cif(): string {
  const l = ['data_T', '_entry.id T', 'loop_', '_entity.id', '_entity.type', '1 polymer', '2 non-polymer'];
  l.push('loop_', '_pdbx_struct_assembly.id', '_pdbx_struct_assembly.details', '1 a', '2 b');
  l.push('loop_', '_pdbx_struct_assembly_gen.assembly_id', '_pdbx_struct_assembly_gen.oper_expression');
  l.push('_pdbx_struct_assembly_gen.asym_id_list', '1 1,2 A,B,C', '2 1 A');
  l.push('loop_', '_pdbx_struct_oper_list.id', '_pdbx_struct_oper_list.type');
  for (const i of [1, 2, 3]) for (const j of [1, 2, 3]) l.push(`_pdbx_struct_oper_list.matrix[${i}][${j}]`);
  for (const i of [1, 2, 3]) l.push(`_pdbx_struct_oper_list.vector[${i}]`);
  l.push("1 'identity operation' 1 0 0 0 1 0 0 0 1 0 0 0", '2 x 1 0 0 0 1 0 0 0 1 0 90 0', 'loop_');
  const fields = 'group_PDB id type_symbol label_atom_id label_comp_id label_asym_id label_entity_id label_seq_id';
  for (const f of `${fields} Cartn_x Cartn_y Cartn_z auth_asym_id auth_seq_id pdbx_PDB_model_num`.split(' '))
    l.push(`_atom_site.${f}`);
  let id = 1;
  for (const m of [1, 2]) {
    for (const [c, y] of [
      ['A', 0],
      ['B', 40],
    ] as const)
      for (let r = 1; r <= (m === 2 ? 5 : 6); r++)
        ['N', 'CA', 'C'].forEach((a, i) =>
          l.push(`ATOM ${id++} ${a[0]} ${a} ALA ${c} 1 ${r} ${(r * 3.8 + i).toFixed(2)} ${y} ${m} ${c} ${r} ${m}`),
        );
    ['C1', 'O1'].forEach((a, i) => l.push(`HETATM ${id++} ${a[0]} ${a} LIG C 2 . ${20 + i} 20 ${m} C 101 ${m}`));
  }
  return `${l.join('\n')}\n`;
}

const made: SceneTestPlugin[] = [];
afterEach(async () => {
  for (const p of made.splice(0)) await p.dispose();
});
async function loaded() {
  const p = await sceneTestPlugin({ features: DefaultStructPluginSpec().features as StructFeature[] });
  made.push(p);
  await p.run('data.load-data', { data: cif(), format: 'mmcif' });
  await p.settle();
  const s = p.models.scene.roots.value[0].id;
  await p.run('component.add', { target: 'all' });
  await p.settle();
  return { p, s };
}
type Made = Awaited<ReturnType<typeof loaded>>;

const show = ({ p, s }: Made, target: string, visible: boolean) =>
  p.run('contents.set-visibility', { structure: s, target, visible });
const assembly = ({ p, s }: Made, id: string) => p.run('structure.set-assembly', { structure: s, assembly: id });
const model = ({ p, s }: Made, i: number) => p.run('structure.set-model', { structure: s, model: i });

/** Every atom with the row it is of: what the rows are held against, read from the structure alone. */
function atomsOf(structure: Structure | undefined): Map<string, string> {
  const out = new Map<string, string>();
  for (const u of structure?.units ?? []) {
    if (!Unit.isAtomic(u)) continue;
    const { chainAtomSegments, chains } = u.model.atomicHierarchy;
    for (const e of u.elements as unknown as Iterable<number>) {
      const op = u.conformation.operator;
      const chain = chains.label_asym_id.value(chainAtomSegments.index[e as never]);
      out.set(`${op.name}/${e}`, `${chain}${op.isIdentity ? '' : ` ${op.name}`}`);
    }
  }
  return out;
}

async function rows({ p, s }: Made): Promise<{ entity: SceneNode; leaves: readonly SceneNode[] }[]> {
  const { scene } = p.models;
  scene.children(s, 'entities');
  await p.settle();
  return scene.children(s, 'entities').value.map((entity) => ({ entity, leaves: scene.children(entity.id).value }));
}
/** The leaf of a chain (its label id) in a copy: the one in place, or the only one, without `copy`. */
const leaf = async (m: Made, chain: string, copy?: string) =>
  (await rows(m))
    .flatMap((r) => r.leaves)
    .find(
      (l) =>
        l.id.split('/')[3].split(' ')[0] === chain && (l.id.split(' ')[1] ?? 'ASM_1').startsWith(`ASM_${copy ?? 1}`),
    )!;

const stateOf = (n: { shown: number; atoms: number }) =>
  n.shown === n.atoms ? 'on' : n.shown ? `${n.shown} of ${n.atoms}` : 'off';
const said = (n: SceneNode) => (n.visible ? 'on' : n.partly ? stateOf(n.partly) : 'off');

/** Each row's eye against the atoms drawn, every component's too. */
async function check(m: Made, words = '') {
  const { p, s } = m;
  await p.settle();
  const cells = p.engine.state.data.cells;
  const all = atomsOf(p.models.scene.structureData(s));
  const drawn = new Set<string>();
  for (const c of p.models.scene.children(s, 'components').value)
    for (const a of atomsOf(cells.get(c.id)?.obj?.data as Structure | undefined).keys()) drawn.add(a);
  const of = new Map<string, { shown: number; atoms: number }>();
  for (const [atom, row] of all) {
    const n = of.get(row) ?? { shown: 0, atoms: 0 };
    of.set(row, { shown: n.shown + (drawn.has(atom) ? 1 : 0), atoms: n.atoms + 1 });
  }
  const eyes: Record<string, string> = {};
  const want: Record<string, string> = {};
  for (const { entity, leaves } of await rows(m)) {
    const sum = { shown: 0, atoms: 0 };
    for (const l of leaves) {
      const chain = l.id.split('/')[3].split(' ')[0];
      const op = l.id.split('/')[3].split(' ')[1];
      const key = op && op !== 'ASM_1' ? `${chain} ${op}` : chain;
      eyes[key] = said(l);
      want[key] = stateOf(of.get(key)!);
      sum.shown += of.get(key)!.shown;
      sum.atoms += of.get(key)!.atoms;
    }
    eyes[entity.label] = said(entity);
    want[entity.label] = stateOf(sum);
  }
  expect(eyes, words).toEqual(want);
  return { eyes, drawn: drawn.size, atoms: all.size };
}

describe('what a row turned on leaves hidden', () => {
  it('a text a row touched is shown by its own words', async () => {
    const m = await loaded();
    const start = await check(m);
    await show(m, 'resi 3', false);
    await show(m, `@${(await leaf(m, 'A')).id}`, true);
    await show(m, 'resi 3', true);
    expect((await check(m)).drawn).toBe(start.atoms);
    // hidden by something else: shown too, never "already shown"
    await show(m, `@${(await leaf(m, 'A')).id}`, false);
    await show(m, 'resi 3', true);
    expect((await check(m)).eyes).toMatchObject({ A: '3 of 18' });
    expect((await show(m, 'resi 3', true)).message).toContain('already shown');
  });

  it('a row turned on where others are absent keeps them hidden, in an assembly and a model', async () => {
    const m = await loaded();
    await show(m, 'resi 3', false);
    await assembly(m, '2');
    await show(m, `@${(await leaf(m, 'A')).id}`, true);
    await assembly(m, '1');
    expect((await check(m)).eyes).toMatchObject({ A: 'on', 'A ASM_2': 'on', B: '15 of 18', 'B ASM_2': '15 of 18' });
    const n = await loaded();
    await show(n, 'resi 5-6 and chain A or resi 6', false);
    await model(n, 1);
    await show(n, 'resi 5', true);
    await model(n, 0);
    expect((await check(n)).eyes).toMatchObject({ A: '15 of 18', B: '15 of 18' });
  });

  it('a chain with all its copies off is off in the plain model; with one on, drawn; each copy as it was after', async () => {
    const m = await loaded();
    const [one, two] = [(await leaf(m, 'B')).id, (await leaf(m, 'B', '2')).id];
    expect((await leaf(m, 'B')).label).toBe('B | ASM_1');
    await show(m, `@${one}`, false);
    await assembly(m, 'model');
    expect((await check(m)).eyes).toMatchObject({ A: 'on', B: 'on' });
    expect((await leaf(m, 'B')).label).toBe('B');
    await assembly(m, '1');
    expect((await check(m)).eyes).toMatchObject({ B: 'off', 'B ASM_2': 'on' });
    await show(m, `@${two}`, false);
    await assembly(m, 'model');
    expect((await check(m)).eyes).toMatchObject({ A: 'on', B: 'off' });
    await assembly(m, '1');
    expect((await check(m)).eyes).toMatchObject({ B: 'off', 'B ASM_2': 'off' });
    // off in the plain model: every copy; one of them on again: drawn there
    await assembly(m, 'model');
    await show(m, `@${(await leaf(m, 'B')).id}`, true);
    await show(m, `@${(await leaf(m, 'B')).id}`, false);
    await assembly(m, '1');
    await show(m, `@${two}`, true);
    expect((await check(m)).eyes).toMatchObject({ B: 'off', 'B ASM_2': 'on' });
    await assembly(m, 'model');
    expect((await check(m)).eyes).toMatchObject({ B: 'on' });
    // a copy hidden by a text beside one by its eye
    await assembly(m, '1');
    await show(m, 'resi 3', false);
    await assembly(m, 'model');
    expect((await check(m)).eyes).toMatchObject({ A: '15 of 18', B: '15 of 18' });
  });

  it('`representation.hide` turns the row off, and one press shows it in one step', async () => {
    const m = await loaded();
    const id = (await leaf(m, 'A')).id;
    const eye = async () => (await m.p.settle(), said(await leaf(m, 'A')));
    await m.p.run('representation.hide', { target: `@${id}` });
    expect(await eye()).toBe('off');
    const steps = m.p.models.history.steps.value.length;
    await show(m, `@${id}`, true);
    expect(await eye()).toBe('on');
    expect(m.p.models.history.steps.value.length).toBe(steps + 1);
    await m.p.run('history.undo');
    expect(await eye()).toBe('off');
    await m.p.run('representation.show', { target: `@${id}` });
    await m.p.run('representation.hide', { target: 'resi 3' });
    expect(await eye()).toBe('15 of 18');
    await show(m, `@${id}`, true);
    expect(await eye()).toBe('on');
    expect(said(await leaf(m, 'B'))).toBe('15 of 18');
  });
});

describe('an eye pressed where its atoms are not', () => {
  it('hidden, shown in an assembly without them, back: drawn; the reverse: not', async () => {
    const m = await loaded();
    const b = `@${(await leaf(m, 'B')).id}`;
    const start = await check(m);
    expect(start.drawn).toBe(start.atoms);
    await show(m, b, false);
    await check(m);
    await assembly(m, '2');
    await show(m, b, true);
    await assembly(m, '1');
    expect((await check(m)).drawn).toBe(start.atoms);
    await assembly(m, '2');
    await show(m, 'chain B', false);
    await assembly(m, '1');
    expect(await check(m)).toMatchObject({ eyes: { B: 'off', 'B ASM_2': 'off' }, drawn: start.atoms - 36 });
    // one step with the switch: taken back with it
    await m.p.run('history.undo');
    await m.p.run('history.undo');
    await assembly(m, '1');
    expect((await check(m)).drawn).toBe(start.atoms);
  });

  it('the same over models, by a command and by a frame', async () => {
    const m = await loaded();
    await model(m, 1);
    await show(m, 'resi 6', false);
    await model(m, 0);
    expect((await check(m)).eyes).toMatchObject({ A: '15 of 18' });
    await model(m, 1);
    await show(m, 'resi 6', true);
    await model(m, 0);
    expect((await check(m)).eyes).toMatchObject({ A: 'on' });
    await model(m, 1);
    await show(m, 'resi 6', false);
    await m.p.run('trajectory.set-frame', { structure: m.s, frame: 0 });
    expect((await check(m)).eyes).toMatchObject({ A: '15 of 18' });
  });
});

it('a preset keeps what is off, off, and shows it again', async () => {
  const m = await loaded();
  const start = await check(m);
  const lig = `@${(await rows(m))[1].entity.id}`;
  for (const preset of ['auto', 'polymer-and-ligand', 'atomic-detail']) {
    await show(m, lig, false);
    await show(m, 'resi 3', false);
    await m.p.run('structure.apply-preset', { preset });
    const { drawn } = await check(m, preset);
    expect(drawn, preset).toBe(start.atoms - 4 - 12);
    await show(m, lig, true);
    await show(m, 'resi 3', true);
    expect((await check(m, preset)).drawn, preset).toBe(start.atoms);
  }
});

it('a representation of a component whose atoms are all off comes with the next preset', async () => {
  const m = await loaded();
  const { p, s } = m;
  const lig = `@${(await rows(m))[1].entity.id}`;
  await p.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
  const ligand = p.models.scene.children(s, 'components').value.find((c) => c.label === 'Ligand')!;
  // a person's own on it: the component stays, its preset's representation made again (EC-252)
  await p.run('representation.set', { target: `@${ligand.id}`, type: 'spacefill' });
  const shown = () => p.models.scene.children(ligand.id).value.length;
  const before = shown();
  await show(m, lig, false);
  await p.run('structure.apply-preset', { preset: 'polymer-and-ligand' });
  expect(shown()).toBe(before);
  await show(m, lig, true);
  expect((await check(m)).eyes).toMatchObject({ C: 'on' });
});

describe('rows', () => {
  it('each copy has its own eye, an entity with one chain off the part state', async () => {
    const m = await loaded();
    await show(m, `@${(await leaf(m, 'B')).id}`, false);
    const [protein] = await rows(m);
    expect((await check(m)).eyes).toMatchObject({ A: 'on', B: 'off', 'B ASM_2': 'on' });
    expect(protein.entity).toMatchObject({ visible: false });
    expect((await rows(m))[0].entity.partly).toEqual({ shown: 54, atoms: 72 });
    await show(m, `@${(await leaf(m, 'B', '2')).id}`, false);
    expect((await check(m)).eyes).toMatchObject({ B: 'off', 'B ASM_2': 'off' });
    await show(m, `@${(await leaf(m, 'B')).id}`, true);
    expect((await check(m)).eyes).toMatchObject({ B: 'on', 'B ASM_2': 'off' });
  });

  it('atoms hidden by a text: the row that holds them the part state, one press shows them, and only its own', async () => {
    const m = await loaded();
    await show(m, 'resi 3', false);
    expect((await check(m)).eyes).toMatchObject({ A: '15 of 18', B: '15 of 18' });
    await show(m, `@${(await leaf(m, 'A')).id}`, true);
    expect((await check(m)).eyes).toMatchObject({ A: 'on', 'A ASM_2': '15 of 18', B: '15 of 18' });
    await show(m, `@${(await rows(m))[0].entity.id}`, true);
    const { drawn, atoms } = await check(m);
    expect(drawn).toBe(atoms);
    expect(m.p.engine.state.data.cells.get(m.s)!.state.hiddenParts).toBeUndefined();
  });

  it('exact atoms made a component come back whole', async () => {
    const m = await loaded();
    const root = m.p.models.scene.structureData(m.s)!;
    const u = root.units[0];
    const loci = StructureElement.Loci(root, [{ unit: u, indices: OrderedSet.ofBounds(3, 9) as never }]);
    const bundle = StructureElement.Bundle.fromLoci(loci);
    const { ref } = (await m.p.run<{ ref: string }>('component.add', { target: { select: { bundle } } })).data!;
    const count = () => (m.p.engine.state.data.cells.get(ref)!.obj?.data as Structure | undefined)?.elementCount ?? 0;
    const before = count();
    await show(m, 'resi 3', false);
    expect(count()).toBe(before / 2);
    await show(m, 'resi 3', true);
    expect(count()).toBe(before);
  });
});

it('a frame compiles nothing, where what is hidden is not in it either', async () => {
  const m = await loaded();
  await show(m, 'resi 2', false);
  await show(m, 'resi 6', false);
  await model(m, 1);
  await model(m, 0);
  const version = () =>
    m.p.models.scene
      .children(m.s, 'components')
      .value.map((c) => m.p.engine.state.data.cells.get(c.id)!.transform.version);
  const before = version();
  await m.p.run('trajectory.set-frame', { structure: m.s, frame: 1 });
  expect(version()).toEqual(before);
  await model(m, 0);
  expect(version()).toEqual(before);
});

/** A small generator with a seed (mulberry32). */
const random = (seed: number) => () => {
  seed = (seed + 0x6d2b79f5) | 0;
  let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

/** What is hidden in the structure as it stands: `<chain>/<operator>/<element>`. */
function hiddenNow({ p, s }: Made): { place: string; off: Set<string> } {
  const cells = p.engine.state.data.cells;
  const keys = (st: Structure | undefined) => [...atomsOf(st)].map(([a, row]) => `${row.split(' ')[0]}/${a}`);
  const data = p.models.scene.structureData(s)!;
  const drawn = new Set<string>();
  for (const c of p.models.scene.children(s, 'components').value)
    for (const a of keys(cells.get(c.id)?.obj?.data as Structure | undefined)) drawn.add(a);
  const all = new Set(keys(data));
  const place = `${data.model.modelNum} ${data.units.map((u) => u.conformation.operator.name).join()} ${all.size}`;
  return { place, off: new Set([...all].filter((a) => !drawn.has(a))) };
}

async function walk(seed: number, steps: number) {
  const next = random(seed);
  const pick = <T>(list: readonly T[]) => list[Math.floor(next() * list.length)];
  const m = await loaded();
  const start = (await check(m)).atoms;
  const words: string[] = [];
  const texts = ['resi 3', 'resi 6', 'chain B', 'name CA', 'resn LIG', 'resi 2-4 and chain A'];
  let undos = 0;
  // per place, what was off when last there, less the chains turned on since: still off when back
  const seen = new Map<string, Set<string>>();
  const turnedOn = (row: SceneNode) => {
    const [, entity, chain] = row.id.split('/entities')[1].split('/');
    const on = (a: string) =>
      chain ? a.startsWith(`${chain.split(' ')[0]}/`) : a.startsWith('C/') === (entity === '2');
    for (const off of seen.values()) for (const a of off) if (on(a)) off.delete(a);
  };
  for (let i = 0; i < steps; i++) {
    const at = next();
    const n = m.p.models.history.steps.value.length;
    if (at < 0.4) {
      const all = (await rows(m)).flatMap((r) => [r.entity, ...r.leaves]);
      const row = pick(all);
      words.push(`${row.visible ? 'hide' : 'show'} ${row.label}`);
      await show(m, `@${row.id}`, !row.visible);
      if (!row.visible) turnedOn(row);
      // the press did what it says
      const now = (await rows(m)).flatMap((r) => [r.entity, ...r.leaves]).find((r) => r.id === row.id)!;
      expect(said(now), words.join('; ')).toBe(row.visible ? 'off' : 'on');
    } else if (at < 0.6) {
      const text = pick(texts);
      const visible = next() < 0.4;
      words.push(`${visible ? 'show' : 'hide'} ${text}`);
      await show(m, text, visible);
      if (visible) seen.clear();
    } else if (at < 0.75) {
      const id = pick(['1', '2', 'model']);
      words.push(`assembly ${id}`);
      await assembly(m, id);
    } else if (at < 0.85) {
      const id = pick([0, 1]);
      words.push(`model ${id}`);
      await (next() < 0.5 ? model(m, id) : m.p.run('trajectory.set-frame', { structure: m.s, frame: id }));
    } else if (at < 0.9) {
      const preset = pick(['auto', 'polymer-and-ligand', 'atomic-detail']);
      words.push(`preset ${preset}`);
      await m.p.run('structure.apply-preset', { preset });
      await m.p.run('component.add', { target: 'all' });
    } else if (undos > 0) {
      words.push('undo');
      await m.p.run('history.undo');
      seen.clear();
      undos -= 2;
    }
    undos += Math.max(0, m.p.models.history.steps.value.length - n);
    await check(m, words.join('; '));
    const { place, off } = hiddenNow(m);
    expect(
      [...(seen.get(place) ?? [])].filter((a) => !off.has(a)),
      words.join('; '),
    ).toEqual([]);
    seen.set(place, off);
  }
  // every row on: every atom drawn, wherever it was hidden
  await model(m, 0);
  await assembly(m, '1');
  for (const { entity } of await rows(m)) if (!entity.visible) await show(m, `@${entity.id}`, true);
  expect((await check(m, words.join('; '))).drawn, words.join('; ')).toBe(start);
}

it.each([1, 2])('in any order (%i)', (seed) => walk(seed, 14));
it('in any order, more of them', { tags: ['medium'] }, async () => {
  for (let seed = 100; seed < 125; seed++) await walk(seed, 20);
});
