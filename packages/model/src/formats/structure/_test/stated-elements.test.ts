/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { parseLammpsData } from '@molstar/io/reader/lammps/data/parser';
import type { UnitStyle } from '@molstar/io/reader/lammps/schema';
import { parsePrmtop } from '@molstar/io/reader/prmtop/parser';
import { getElementSymbolFromMass } from '@molstar/model/formats/structure/common/element-mass';
import { trajectoryFromLammpsData } from '@molstar/model/formats/structure/lammps-data';
import { topologyFromPrmtop } from '@molstar/model/formats/structure/prmtop';

/** The element of an atom of each type of a LAMMPS data file, from the lines of its Masses section. */
async function elementsOfMasses(masses: string[], units?: UnitStyle) {
  const n = masses.length;
  const atoms = masses.map((_, i) => `${i + 1} 1 ${i + 1} ${i * 5}.0 0.0 0.0`);
  const text = `LAMMPS data file\n\n${n} atoms\n${n} atom types\n\nMasses\n\n${masses.map((m, i) => `${i + 1} ${m}`).join('\n')}\n\nAtoms # bond\n\n${atoms.join('\n')}\n`;
  const parsed = await parseLammpsData(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  const model = (await trajectoryFromLammpsData(parsed.result, units).run()).representative;
  const { type_symbol, _rowCount } = model.atomicHierarchy.atoms;
  return Array.from({ length: _rowCount }, (_, i) => type_symbol.value(i) as string);
}

describe('elements from masses', () => {
  it('are found for the masses files write for atoms', () => {
    const written = {
      H: [1, 1.0, 1.008, 1.00794, 1.01],
      C: [12, 12.01, 12.011, 12.0107],
      N: [14, 14.007, 14.0067, 14.01],
    };
    for (const [symbol, masses] of Object.entries(written)) {
      for (const m of masses) expect(getElementSymbolFromMass(m)).toBe(symbol);
    }
    const others: [number, string][] = [
      [15.9994, 'O'],
      [16, 'O'],
      [28.086, 'SI'],
      [32.065, 'S'],
      [35.453, 'CL'],
      [55.845, 'FE'],
      [56, 'FE'],
      [63.55, 'CU'],
      [65.39, 'ZN'],
      [78.96, 'SE'],
      [195.084, 'PT'],
    ];
    for (const [m, symbol] of others) expect(getElementSymbolFromMass(m)).toBe(symbol);
  });

  it('are not made up for united atoms and beads', () => {
    // CH, CH2, CH3, CH4, C2H4, Martini 3's sizes
    for (const m of [13.019, 14.027, 15.035, 16.043, 28.054, 72, 54, 36]) {
      expect(getElementSymbolFromMass(m)).toBeUndefined();
    }
  });

  it('LAMMPS data: united atoms and beads keep their types', async () => {
    expect(await elementsOfMasses(['12.011', '14.027', '15.035', '72'])).toEqual(['C', '2', '3', '4']);
  });

  it('LAMMPS data: masses that are not atomic give no element', async () => {
    // a bead-spring chain, in its units and opened with the default ones
    expect(await elementsOfMasses(['1', '1.0'], 'lj')).toEqual(['1', '2']);
    expect(await elementsOfMasses(['1', '1.0'])).toEqual(['1', '2']);
    expect(await elementsOfMasses(['12.011'], 'lj')).toEqual(['1']);
    // attograms
    expect(await elementsOfMasses(['12.011'], 'nano')).toEqual(['1']);
    // hydrogens among other atoms are
    expect(await elementsOfMasses(['1', '16'])).toEqual(['H', 'O']);
  });

  it('LAMMPS data: a stated element is taken whatever the mass and units', async () => {
    expect(await elementsOfMasses(['1 # C', '1 # O'], 'lj')).toEqual(['C', 'O']);
  });
});

describe('PRMTOP', () => {
  const parm7 = fs.readFileSync(
    path.resolve(import.meta.dirname, '../../../../../../data/examples/trajectory/protein.parm7'),
    'utf8',
  );
  const numbers = '       1       6       1       1       6       8       7       1       6       1\n';

  async function elements(text: string) {
    const parsed = await parsePrmtop(text).run();
    if (parsed.isError) throw new Error(parsed.message);
    const topology = await topologyFromPrmtop(parsed.result).run();
    return topology.basic.atom_site.type_symbol.toArray() as string[];
  }

  it('atomic numbers give the elements, else the names', async () => {
    expect(parm7).toContain(numbers);
    // atoms H1, CH3, H2, H3, C, ...: zinc, calcium, no element (0), not known (-1: by its name)
    const changed = parm7.replace(
      numbers,
      '      30      20       0      -1       6       8       7       1       6       1\n',
    );
    expect((await elements(changed)).slice(0, 6)).toEqual(['ZN', 'CA', '', 'H', 'C', 'O']);

    const without = parm7.replace('%FLAG ATOMIC_NUMBER', '%FLAG OTHER');
    expect(await elements(without)).toEqual(await elements(parm7));
  });
});
