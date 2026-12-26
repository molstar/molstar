/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The property (plugin › Measurements, Another entry): over made-up entries whose atoms share names, numbers and ids, a
// measurement is right (of the atoms picked) or hidden, whatever its ref comes to hold; so are the selection and the
// hover. Each atom's x tells which one it is. No DOM.

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { afterAll, beforeAll, expect, it } from 'vitest';
import type { LoadResult } from '../../load/types.js';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { findPlaces, placesOf } from '../places.js';
import { fakeFont } from './font.js';

beforeAll(fakeFont);
afterAll(() => {
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

/** An atom: `x` is which one it is, whatever it is named. */
interface Atom {
  readonly x: number;
  readonly name: string;
}
interface Residue {
  readonly seq: number;
  readonly auth: number;
  readonly comp: string;
  readonly atoms: readonly Atom[];
}
interface Chain {
  readonly label: string;
  readonly auth: string;
  readonly polymer: boolean;
  readonly residues: readonly Residue[];
}

const Comps = 'ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(
  ' ',
) as readonly string[];

/** A seeded source of numbers. */
function randomOf(seed: number) {
  let s = seed * 7919 + 17;
  const next = () => {
    s = (Math.imul(s, 1103515245) + 12345) & 0x7fffffff;
    return (s >>> 8) / 0x800000;
  };
  const int = (from: number, to: number) => from + Math.floor(next() * (to - from + 1));
  return { next, int, chance: (p: number) => next() < p, of: <T>(l: readonly T[]) => l[int(0, l.length - 1)] };
}
type Random = ReturnType<typeof randomOf>;

let lastX = 0;
const atom = (name: string): Atom => ({ x: (lastX += 3), name });

/** Polymers (or none), a ligand whose carbons share a name or have each its own, waters with a number each or one for all. */
function entry(r: Random): Chain[] {
  const out: Chain[] = [];
  const polymers = r.int(0, 3);
  const oneLetter = r.chance(0.3);
  for (let k = 0; k < polymers; k++) {
    const [shift, wrap] = [r.int(-3, 40), r.chance(0.3) ? 7 : 1000];
    const names = r.chance(0.3) ? ['CA', 'CA', 'C'] : ['N', 'CA', 'C'];
    const residues = Array.from({ length: r.int(12, 30) }, (_, i) => ({
      seq: i + 1,
      auth: (i % wrap) + shift,
      comp: r.of(Comps),
      atoms: names.map(atom),
    }));
    out.push({ label: 'ABC'[k], auth: oneLetter ? 'A' : 'CAB'[k], polymer: true, residues });
  }
  const other = (label: string, residues: Residue[]) => out.push({ label, auth: 'A', polymer: false, residues });
  if (!polymers || r.chance(0.6)) {
    const own = r.chance(0.5);
    const carbons = Array.from({ length: r.int(3, 9) }, (_, i) => atom(own ? `C${i + 1}` : r.chance(0.8) ? 'C' : 'O'));
    other('L', [{ seq: 0, auth: r.of([1, 5]), comp: 'LIG', atoms: carbons }]);
  }
  if (!polymers || r.chance(0.6)) {
    const numbered = r.chance(0.4);
    const waters = Array.from({ length: r.int(2, 8) }, () => atom('O'));
    other(
      'W',
      waters.map((a, i) => ({ seq: 0, auth: numbered ? 100 + i : 1, comp: 'HOH', atoms: [a] })),
    );
  }
  return out;
}

function cif(chains: readonly Chain[]): string {
  const l = ['data_model', '_entry.id model', 'loop_', '_entity.id', '_entity.type'];
  for (const c of chains) l.push(`${c.label} ${c.polymer ? 'polymer' : 'non-polymer'}`);
  l.push('loop_');
  for (const f of ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id'])
    l.push(`_atom_site.${f}`);
  for (const f of ['label_entity_id', 'label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id'])
    l.push(`_atom_site.${f}`);
  l.push('_atom_site.pdbx_PDB_model_num');
  let id = 0;
  for (const c of chains)
    for (const r of c.residues)
      for (const a of r.atoms)
        l.push(
          `${c.polymer ? 'ATOM' : 'HETATM'} ${++id} ${a.name[0]} ${a.name} ${r.comp} ${c.label} ${c.label} ${r.seq || '.'} ${a.x} 0 0 ${c.auth} ${r.auth} 1`,
        );
  return `${l.join('\n')}\n`;
}

/**
 * What a ref can come to hold, each telling its atoms by `x`. Left out, as no name tells them: one of several of a name
 * taken out and another put in, waters numbered anew, two chains of one sequence with their letters changed over.
 */
const Changes: Readonly<Record<string, (of: readonly Chain[], r: Random) => readonly Chain[]>> = {
  'read again': (of) => of,
  'residues gone': (of, r) => {
    const p = r.of([0.05, 0.3, 0.7]);
    return of.map((c) => ({ ...c, residues: c.residues.filter(() => !r.chance(p)) })).filter((c) => c.residues.length);
  },
  'atoms gone': (of, r) =>
    of
      .map((c) => {
        const left = c.residues.map((x) => ({ ...x, atoms: x.atoms.filter(() => !r.chance(0.2)) }));
        return { ...c, residues: left.filter((x) => x.atoms.length) };
      })
      .filter((c) => c.residues.length),
  'more of a name': (of, r) =>
    of.map((c) => ({
      ...c,
      residues: c.residues.map((x) =>
        r.chance(0.4) ? { ...x, atoms: r.chance(0.5) ? [atom('C'), ...x.atoms] : [...x.atoms, atom('CA')] } : x,
      ),
    })),
  'hydrogens added': (of) =>
    of.map((c) => ({
      ...c,
      residues: c.residues.map((x) => ({ ...x, atoms: x.atoms.flatMap((a) => [a, atom('H')]) })),
    })),
  'letters changed over': (of) => {
    const polymers = of.filter((c) => c.polymer);
    if (polymers.length < 2) return of;
    const [a, b] = polymers;
    return of.map((c) =>
      c === a ? { ...c, label: b.label, auth: b.auth } : c === b ? { ...c, label: a.label, auth: a.auth } : c,
    );
  },
  'numbered anew': (of, r) => {
    const by = r.of([-2, -1, 1, 3]);
    return of.map((c) => {
      if (!c.polymer) return c;
      const from = r.chance(0.3) ? c.residues.length >> 1 : 0;
      const moved = c.residues.map((x, i) => (i < from ? x : { ...x, seq: x.seq + by, auth: x.auth + by }));
      return { ...c, residues: moved.filter((x, i) => x.seq > 0 && (i < from || !from || i >= from - by)) };
    });
  },
  'a few changed': (of, r) =>
    of.map((c) => ({
      ...c,
      residues: c.residues.map((x) =>
        c.polymer && r.chance(0.1) ? { ...x, comp: 'UNK', atoms: x.atoms.map((a) => atom(a.name)) } : x,
      ),
    })),
  'another order': (of) => [...of].reverse(),
  'another entry': (_, r) => entry(r),
  // other polymers with a ligand and waters named and numbered just the same
  'another entry, its ligand alike': (of, r) =>
    of.some((c) => c.polymer)
      ? of.map((c) => ({
          ...c,
          residues: c.residues.map((x) => ({
            ...x,
            comp: c.polymer ? r.of(Comps) : x.comp,
            atoms: x.atoms.map((a) => atom(a.name)),
          })),
        }))
      : entry(r),
};

async function check(p: StructPluginInternals, structure: string, seed: number, replace: (t: string) => Promise<void>) {
  const run = async (id: string, args: object = {}) => {
    const r = await p.commands.run(id as never, args as never);
    if (!r.ok) throw new Error(`${id}: ${r.message}`);
    return r.value as any;
  };
  const now = () => p.models.scene.structureData(structure)! as Structure;
  const xOf = (s: Structure, e: number) => s.model.atomicConformation.x[e];
  const r = randomOf(seed);
  const made = entry(r);
  await replace(cif(made));
  const atoms = made.flatMap((c) => c.residues.flatMap((x) => x.atoms));
  const target = (x: number) => {
    const s = now();
    for (const unit of s.units)
      for (let i = 0; i < unit.elements.length; i++)
        if (xOf(s, unit.elements[i]) === x) {
          const loci = StructureElement.Loci(s, [{ unit, indices: new Int32Array([i]) as never }]);
          return {
            structures: [structure],
            select: { bundle: StructureElement.Bundle.fromLoci(loci), structureHash: `${s.hashCode}` },
          };
        }
    throw new Error(`no atom ${x}`);
  };
  const xs = (t: any): number[] => {
    const out: number[] = [];
    for (const l of p.targets.resolveLoci(t).loci.values())
      StructureElement.Loci.forEachLocation(l, (at) => void out.push(xOf(at.structure, at.element)));
    return out;
  };
  const pairs = Array.from({ length: 4 }, () => [r.of(atoms).x, r.of(atoms).x] as const).filter(([a, b]) => a !== b);
  const picked = new Map<string, readonly number[]>();
  for (const [a, b] of pairs) {
    const { ref } = await run('measurement.add-distance', { a: target(a), b: target(b) });
    picked.set(ref, [a, b]);
  }
  const [one] = pairs[0] ?? [atoms[0].x];
  const pick = () => run('selection.set', { target: target(one), granularity: 'element' });
  await pick();
  const says = async (all: boolean, where: string, name?: string) => {
    let shown = 0;
    for (const m of await run('measurement.list')) {
      const [a, b] = picked.get(m.ref)!;
      if (m.value === undefined) {
        if (all) throw new Error(`${where}: hidden (${m.why})`);
        continue;
      }
      shown++;
      expect(
        m.points.flatMap((x: any) => xs(x.target)),
        where,
      ).toEqual([a, b]);
      expect(Number.parseFloat(m.value.normalize('NFKC')), where).toBeCloseTo(Math.abs(a - b), 1);
    }
    const kept = p.models.selection.asTarget();
    const at = kept ? xs(kept) : [];
    if (name === undefined || at.length) expect(at, `${where}, selected`).toEqual([one]);
    return shown;
  };
  await says(true, `${seed}: as made`);
  const counts: [string, number, number][] = [];
  for (const [name, change] of Object.entries(Changes)) {
    // back in its own file every measurement is; what the selection lost is picked again
    await replace(cif(made));
    await pick();
    await says(true, `${seed}: back before ${name}`);
    await run('hover.set', { target: target(one), surface: 'command' });
    await replace(cif(change(made, r)));
    counts.push([name, await says(name === 'read again', `${seed}: ${name}`, name), picked.size]);
    const lit = p.models.hover.current.value;
    const at = lit ? xs(lit.target) : [];
    if (at.length) expect(at, `${seed}: ${name}, hovered`).toEqual([one]);
  }
  return counts;
}

/** Runs seeds; answers how many measurements were shown after each change, of how many. */
async function sweep(from: number, to: number) {
  const shown: Record<string, [number, number]> = {};
  for (let seed = from; seed < to; seed++) {
    const p = (await testStructPlugin({
      features: DefaultStructPluginSpec().features!,
      replace: true,
    })) as StructPluginInternals;
    try {
      const first = await p.commands.run('data.load-data', { data: cif(entry(randomOf(1))), format: 'mmcif' } as never);
      if (!first.ok) throw new Error(first.message);
      await p.settle();
      const { data } = p.host.engine.state;
      const raw = [...data.cells.values()].find((c) => typeof (c.transform.params as any)?.data === 'string')!;
      const replace = async (text: string) => {
        const params = { ...(raw.transform.params as object), data: text };
        await p.host.engine.runTask(data.updateTree(data.build().to(raw.transform.ref).update(params)));
        await p.settle();
      };
      for (const [name, n, of] of await check(p, (first.value as LoadResult).structures[0], seed, replace)) {
        shown[name] ??= [0, 0];
        shown[name][0] += n;
        shown[name][1] += of;
      }
    } finally {
      await p.dispose();
    }
  }
  return shown;
}

/** The entry as a PDB file, its sequences in SEQRES: of the file's chain ids it says nothing. */
function pdb(chains: readonly Chain[]): string {
  const l = ['HEADER    X                                       01-JAN-00   1ABC              '];
  for (const c of chains)
    for (let i = 0; c.polymer && i < c.residues.length; i += 13) {
      const names = c.residues.slice(i, i + 13).map((x) => x.comp);
      l.push(
        `SEQRES ${`${i / 13 + 1}`.padStart(3)} ${c.auth} ${`${c.residues.length}`.padStart(4)}  ${names.join(' ')}`,
      );
    }
  let id = 0;
  for (const c of chains) {
    for (const r of c.residues)
      for (const a of r.atoms)
        l.push(
          `${c.polymer ? 'ATOM  ' : 'HETATM'}${`${++id}`.padStart(5)}  ${a.name.padEnd(3)} ${r.comp} ${c.auth}${`${r.auth}`.padStart(4)}    ${a.x.toFixed(3).padStart(8)}   0.000   0.000  1.00  0.00          ${a.name[0].padStart(2)}`,
        );
    if (c.polymer) l.push('TER');
  }
  return [...l, 'END', ''].join('\n');
}

it('an entry as PDB and as mmCIF: each atom right or hidden, one of a ligand or a water alone in its number right', async () => {
  const p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features!,
    replace: true,
  })) as StructPluginInternals;
  try {
    let found = 0;
    for (let seed = 1; seed < 13; seed++) {
      lastX = 0;
      const made = entry(randomOf(seed));
      const load = async (data: string, format: string) => {
        const r = await p.commands.run('data.load-data', { data, format } as never);
        if (!r.ok) throw new Error(r.message);
        await p.settle();
        return p.models.scene.structureData((r.value as LoadResult).structures[0])! as Structure;
      };
      const of = [
        await load(cif(made).replaceAll('model', '1ABC').replace('_1ABC_num', '_model_num'), 'mmcif'),
        await load(pdb(made), 'pdb'),
      ];
      const x = (s: Structure, e: number) => Math.round(s.model.atomicConformation.x[e]);
      for (const [a, b] of [of, [...of].reverse()])
        for (const unit of a.units)
          for (let i = 0; i < unit.elements.length; i++) {
            const is = x(a, unit.elements[i]);
            const loci = StructureElement.Loci(a, [{ unit, indices: new Int32Array([i]) as never }]);
            const there = findPlaces(placesOf(loci, true)!, b);
            const at: number[] = [];
            StructureElement.Loci.forEachLocation(there.loci, (l) => void at.push(x(b, l.element)));
            const chain = made.find((c) => c.residues.some((r) => r.atoms.some((t) => t.x === is)))!;
            const residue = chain.residues.find((r) => r.atoms.some((t) => t.x === is))!;
            // (the PDB reader names the second of a name in a residue "C_1": hidden)
            const name = residue.atoms.find((t) => t.x === is)!.name;
            const alone =
              chain.residues.filter((r) => r.auth === residue.auth).length === 1 &&
              residue.atoms.filter((t) => t.name === name).length === 1;
            if (!there.missing) expect(at, `${seed}`).toEqual([is]);
            else if (!chain.polymer && alone) throw new Error(`${seed}: ${residue.comp} ${residue.auth} hidden`);
            if (!chain.polymer && !there.missing) found++;
          }
    }
    expect(found).toBeGreaterThan(50);
  } finally {
    await p.dispose();
  }
});

it('right or hidden: names, numbers and ids that repeat, over every change of the file', async () => {
  const shown = await sweep(1, 4);
  // not by hiding all of them
  expect(shown['read again'][0]).toBe(shown['read again'][1]);
  for (const name of ['residues gone', 'atoms gone', 'a few changed', 'another order'])
    expect(shown[name][0], name).toBeGreaterThan(0);
  for (const name of ['another entry', 'another entry, its ligand alike']) expect(shown[name][0], name).toBe(0);
});

it('right or hidden, some more of them', { tags: ['medium'] }, async () => {
  await sweep(100, 106);
});

it('right or hidden, many more of them', { tags: ['heavy'] }, async () => {
  await sweep(106, 130);
});
