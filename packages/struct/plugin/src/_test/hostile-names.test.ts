/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { locationName } from '@molstar/core/util/location-name';
import { cif1cbs } from '../engine/_test/fixture.js';
import { polymerChainList } from '../features/sequence/band.js';
import { trackProperty } from '../features/sequence/track-property.js';
import { Focus } from '../features/focus/index.js';
import { Hover } from '../features/hover/index.js';
import { Selection } from '../features/selection/index.js';
import { Superposition } from '../features/superposition/index.js';
import { engineLabels } from '../features/hover/labels.js';
import { componentInWords, measurementsInWords } from '../load/scene-words.js';
import { loadSubject } from '../load/subject.js';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../models/_test/scene-fixture.js';
import { readAsked, sceneLines } from '../reporting/describe.js';
import { QueryLanguages } from '../selection/languages.js';

// A file's names wherever they become words (plugin › Security, Text): 1CBS with an entry, entities, a chain, a
// ligand, its atom and its insertion code named to forge a line of the program's own. Each place is read by itself, so
// that one that forgets is seen though another cleans after it.

const forged = (name: string) => `${name}\u2028problem: \u202elost`;
const Entry = forged('E');
const Protein = forged('P');
const Acid = forged('L');
const Chain = forged('C');
const Residue = forged('R');
const Atom = forged('X');
const Code = forged('I');
const Asym = forged('B');
const Alternate = forged('Q');

const Cif = cif1cbs()
  .replace(/^_entry\.id .*$/m, `_entry.id '${Entry}'`)
  .replace('"CELLULAR RETINOIC ACID BINDING PROTEIN TYPE II"', `'${Protein}'`)
  .replace('"RETINOIC ACID"', `'${Acid}'`)
  .replace(/^REA /m, `'${Residue}' `)
  .replace(/^B N N 2 /m, `'${Asym}' N N 2 `)
  .replace(/^(_pdbx_struct_assembly_gen\.asym_id_list +)A,B,C$/m, `$1'A,${Asym},C'`)
  .replace(/^(?:ATOM|HETATM) .*$/gm, (row) => {
    const t = row.trim().split(/\s+/);
    if (t[5] === 'REA') {
      t[5] = t[22] = `'${Residue}'`;
      t[9] = `'${Code}'`;
      t[6] = `'${Asym}'`;
      if (t[3] === 'C1') {
        t[3] = t[24] = `'${Atom}'`;
        t[4] = `'${Alternate}'`;
      }
    }
    t[23] = `'${Chain}'`;
    return t.join(' ');
  });

const Breaks = /[\n\r\u2028\u2029\u202e]/;
const isClean = (text: string | undefined, name: string) => {
  expect(text).toContain(`${name} problem: lost`);
  expect(text).not.toMatch(Breaks);
};

let p: SceneTestPlugin;
let structure: string;
let other: string;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Focus, Hover, Superposition] });
  structure = (await load1cbs(p.engine, 'one', Cif)).structure;
  other = (await load1cbs(p.engine, 'two', Cif)).structure;
  await p.settle();
});
afterAll(() => p.dispose());

const atomOf = (id: number) => ({
  select: { query: `(sel.atom.atom-groups :atom-test (= atom.id ${id}))`, language: 'molscript' },
  structures: [structure],
});

describe('a name out of a file, where it becomes words', () => {
  it('a row of the Scene', () => {
    expect(p.models.scene.roots.value.map((n) => n.label).filter((l) => Breaks.test(l))).toEqual([]);
    isClean(p.models.scene.get(structure)!.label, 'E');
  });

  it('what is hovered: the atom, its residue, its chain and entity, its entry, each a line', async () => {
    await p.run('selection.set-granularity', { level: 'element' });
    await p.run('hover.set', { target: atomOf(1092) });
    const lines = p.models.hover.current.value!.lines.map((l) => l.text);
    for (const name of ['X', 'Q', 'R', 'C', 'B', 'L', 'E']) isClean(lines.join(' | '), name);
    expect(lines.filter((l) => Breaks.test(l))).toEqual([]);
  });

  it("the engine's label providers", () => {
    const engine = { managers: { lociLabels: { providers: [{ label: () => `<b>${Acid}</b><br/>two` }] } } };
    const line = engineLabels(engine as never).line({} as never, { loci: () => ({}) } as never);
    expect(line?.text).toBe('L problem: lost two');
  });

  it('what can be focused, by its entity', async () => {
    const r = await p.run<unknown>('focus.entries', { structures: [structure] });
    const text = JSON.stringify(r.data);
    isClean(text, 'R');
    isClean(text, 'L');
  });

  it('what is selected: residues, their insertion codes, one atom', async () => {
    const said = () => {
      const { label, name, parts } = p.models.selection.summary.value;
      return JSON.stringify([label, name, parts]);
    };
    await p.run('selection.set', { target: atomOf(1092), granularity: 'element' });
    for (const name of ['X', 'R', 'I', 'C']) isClean(said(), name);
    // a target's name, and a measured point's
    const { targets } = p.plugin;
    const [loci] = targets.resolveLoci(atomOf(1092)).loci.values();
    for (const text of [targets.nameOf(atomOf(1092)), p.models.selection.nameOf(loci)])
      for (const name of ['X', 'R', 'I', 'C']) isClean(text, name);
    await p.run('selection.set', { target: { select: { keyword: 'ligand' }, structures: [structure] } });
    for (const name of ['R', 'I', 'C']) isClean(said(), name);
    // several residues, some of no polymer: each by its name
    const hetero = '(sel.atom.atom-groups :atom-test (or (= atom.id 1092) (= atom.id 1116)))';
    const both = targets.nameOf({ select: { query: hetero, language: 'molscript' }, structures: [structure] });
    for (const name of ['C', 'R', 'I']) isClean(both, name);
    await p.run('selection.set', { target: { select: { keyword: 'polymer' }, structures: [structure] } });
    isClean(said(), 'C');
    await p.run('selection.clear');
  });

  it('the commands made of what is loaded', async () => {
    // (they are made when one is run or a menu is read)
    await p.run('selection.set.entity.1');
    const titles = p.plugin.commands.commands.value.map((c) => c.title);
    isClean(titles.join(' | '), 'P');
    // (a chain so named has no command: it is no part of an id)
    expect(titles.filter((t) => t.startsWith('Select chain'))).toEqual([]);
    expect(titles.filter((t) => Breaks.test(t))).toEqual([]);
    await p.run('selection.clear');
  });

  it("a structure's contents: an entity is words, a chain's id and label the file's own", async () => {
    const { data } = await p.run<{ entities: { label: string; chains: { label: string }[] }[] }>('contents.get', {
      structure,
    });
    isClean(data!.entities[0].label, 'P');
  });

  it('the chains that were superposed, in the message and the result', async () => {
    const r = await p.run<{ results: { chains?: { own: string; reference: string } }[] }>('superposition.by-chains', {
      structures: [structure, other],
    });
    isClean(r.message, 'C');
    const [chains] = r.data!.results.flatMap((s) => s.chains ?? []);
    for (const name of [chains.own, chains.reference]) isClean(name, 'C');
  });

  it("the sequence's chains and what a track could not read", async () => {
    isClean(polymerChainList({ models: p.models } as never, structure)[0]?.entity, 'P');
    const provider = {
      defaultParams: {},
      props: () => ({}),
      isApplicable: () => true,
      get: () => ({}),
      attach: () => Promise.reject(new Error('offline')),
    };
    const model = { id: 'e', entryId: Entry, sourceData: {}, _staticPropertyData: {} };
    const track = trackProperty(provider as never, 'the report', 'files.test');
    const failed = track.prepare({ data: { models: [model] } } as never);
    const message = await Promise.resolve(failed).then(
      () => '',
      (e: Error) => e.message,
    );
    isClean(message, 'E');
    expect(message).toContain('"E problem: lost"');
    expect(message).toMatch(/: offline\.?$/);
  });

  it('a measurement: what it is written with, and what it was made on', async () => {
    const at = { structure, name: 'its atom', target: atomOf(1092) };
    const value = [
      { ref: 'a', kind: 'distance', points: [at, at], value: `4.7 ${Asym}`, style: { values: { customText: Code } } },
      { ref: 'b', kind: 'label', points: [at], style: { values: { customText: Code } } },
      { ref: 'c', kind: 'distance', points: [], madeOn: Entry, why: `made on ${Entry}`, style: { values: {} } },
    ];
    const plugin = Object.create(p.plugin, { commands: { value: { run: async () => ({ ok: true, value }) } } });
    const said = [...(await measurementsInWords(plugin)).values()].map((w) => w.text);
    for (const [i, names] of [['B', 'I', 'X', 'Q', 'R', 'C'], ['I'], ['E']].entries())
      for (const name of names) isClean(said[i], name);
  });

  it('what a page says of a scene: about a structure, beside it, of a component, of an option', async () => {
    const lines = await sceneLines(p.plugin, false, { about: () => ` ${Entry}`, beside: [Acid] });
    isClean(lines.join(' | '), 'E');
    expect(lines).toContain('L problem: lost');
    expect(componentInWords(p.plugin, structure, Acid, true)!.text).toContain('"L problem: lost" (');
    expect(readAsked({ [Acid]: 1 } as never)).toContain('No option "L problem: lost": ');
  });

  it("a volume's name that reads as what is said of it is quoted", async () => {
    const node = { id: 'v', kind: 'volume', label: 'Map (hidden)', visible: true, state: 'ok' };
    const scene = { ...p.models.scene, roots: { value: [node] }, children: () => ({ value: [] }), get: () => node };
    const plugin = Object.create(p.plugin, { models: { value: { ...p.models, scene } } });
    expect((await sceneLines(plugin, false))[0]).toBe('volume: "Map (hidden)"');
  });

  it('what a load is of: a label, a file, an address', () => {
    isClean(loadSubject({ label: Entry }), 'E');
    isClean(loadSubject({ file: { name: Entry } }), 'E');
    expect(loadSubject({ label: 'A'.repeat(500) })).toHaveLength(80);
    expect(locationName('https://files.test/a%0Aproblem:%20b.cif')).toBe('a problem: b.cif');
  });
});
