/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A pick's atoms written as an address that reads back to the same atoms, and its short name (plugin › Selection ›
// Addresses, Words): a residue, an atom, one copy of an assembly's chain, two structures.

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { afterEach, describe, expect, it } from 'vitest';
import { assemblyCif } from '../../features/sequence/_test/copies.js';
import type { LoadResult } from '../../load/types.js';
import type { StructPluginInternals } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { bundleTarget } from '../pick.js';
import type { Target } from '../types.js';
import { parseAddress } from '../address.js';

let p: StructPluginInternals;
afterEach(() => p?.dispose());

async function load(text: string): Promise<string> {
  const r = await p.commands.run('data.load-data', { data: text, format: 'mmcif' } as never);
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  return (r.value as LoadResult).structures[0];
}
/** The exact atoms of a unit as a pick gives them: `ids` in the chain (one atom a residue here). */
function picked(ref: string, unit: number, ids: number[]): Target {
  const s = p.models.scene.structureData(ref)!;
  const u = s.units[unit];
  const loci = StructureElement.Loci(s, [{ unit: u, indices: Int32Array.from(ids) as never }]);
  return bundleTarget(ref, loci);
}
/** The atoms a text reads, as unit and element. */
const atoms = (t: string | Target) =>
  [...p.targets.resolveLoci(t).loci].flatMap(([ref, l]) => {
    const out: string[] = [];
    StructureElement.Loci.forEachLocation(l, (x) => void out.push(`${ref} ${x.unit.id} ${x.element}`));
    return out;
  });

describe('addressOf', () => {
  it('one copy of an assembly’s chain names its copy, and reads back to it alone', async () => {
    p = (await testStructPlugin()) as StructPluginInternals;
    const one = await load(assemblyCif(3, 20));
    const second = picked(one, 1, [11]);
    expect(p.targets.print(second)).toBeUndefined();
    const text = p.targets.addressOf(second)!;
    expect(text).toBe(
      'A (2):12'.replace('2', p.models.scene.structureData(one)!.units[1].conformation.operator.instanceId),
    );
    expect(atoms(text)).toEqual(atoms(second));
    expect(atoms(text)).toHaveLength(1);
    expect(p.targets.nameOf(second)).toMatch(/^ALA 12 · Chain A \(.+\)$/);
    // every copy of it: no copy named
    const all = p.targets.resolveLoci('A:12').target;
    expect(p.targets.addressOf(all)).toBe('A:12');
    // typed with no space, and an atom of it
    const id = p.models.scene.structureData(one)!.units[1].conformation.operator.instanceId;
    expect(atoms(`A(${id}):12.CA`)).toEqual(atoms(second));
  });

  it('two structures: the one it is in is named', async () => {
    p = (await testStructPlugin()) as StructPluginInternals;
    await load(assemblyCif(1, 20));
    const two = await load(assemblyCif(1, 20));
    const t = picked(two, 0, [4]);
    const text = p.targets.addressOf(t)!;
    expect(text).toBe(`@${two}: A:5`);
    expect(atoms(text)).toEqual(atoms(t));
  });

  it('atoms no address tells apart: none', async () => {
    p = (await testStructPlugin()) as StructPluginInternals;
    // two atoms of one name in a residue (alternate places with no id of their own)
    const text = assemblyCif(1, 5).replace(
      /^ATOM 3 .*$/m,
      (l) => `${l}\n${l.replace('ATOM 3 ', 'ATOM 9 ').replace(' 0.0 0.0 ', ' 1.0 0.0 ')}`,
    );
    const one = await load(text);
    expect(p.targets.addressOf(picked(one, 0, [2]))).toBeUndefined();
  });

  it('a copy in an address: with a space or none, alone, before a range', () => {
    p = undefined as never;
    const item = (t: string) => parseAddress(t)?.items[0];
    expect(item('A (ASM-2):12-14')).toMatchObject({ chain: 'A', copy: 'ASM-2' });
    expect(item('A(ASM-2)')).toEqual({ chain: 'A', copy: 'ASM-2' });
    expect(item('A:12')).not.toHaveProperty('copy');
  });
});
