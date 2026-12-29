/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import { beforeAll, describe, expect, it } from 'vitest';
import { type CountedFile, countedFile, countText } from './count.js';

// Hydrogen isotopes in the selection languages (`properties.md` §2). 3CWH, GLU A 181 and XUL 401: 5 H (on the
// glutamate's carbons) and 10 D, in two residues; 34 atoms.

let file: CountedFile;
beforeAll(async () => {
  file = await countedFile('3cwh-xul-glu181.cif');
});

describe('hydrogen isotopes in selections (3CWH)', () => {
  it('select every hydrogen isotope by keyword or atomic number', () => {
    expect(countText(file, 'pymol', 'hydrogens')).toEqual([15, 2]);
    expect(countText(file, 'vmd', 'atomicnumber 1')).toEqual([15, 2]);
    expect(countText(file, 'jmol', 'elemno=1')).toEqual([15, 2]);
    expect(countText(file, 'mol-script', '(sel.atom.atom-groups :atom-test (= atom.atomic-number 1))')).toEqual([
      15, 2,
    ]);
  });

  it('select H alone (protium) by element symbol', () => {
    expect(countText(file, 'pymol', 'elem H')).toEqual([5, 1]);
    expect(countText(file, 'vmd', 'element H')).toEqual([5, 1]);
    expect(countText(file, 'jmol', 'element=H')).toEqual([5, 1]);
    expect(countText(file, 'mol-script', '(sel.atom.atom-groups :atom-test (= atom.el H))')).toEqual([5, 1]);
  });

  it('select D alone by element symbol', () => {
    expect(countText(file, 'pymol', 'elem D')).toEqual([10, 2]);
    expect(countText(file, 'vmd', 'element D')).toEqual([10, 2]);
  });

  it('VMD hydrogen keeps VMD’s atom-name definition: names starting with H only', () => {
    expect(countText(file, 'vmd', 'hydrogen')).toEqual([5, 1]);
  });

  it('ChimeraX mainchain takes the hydrogens bonded to it, of any isotope', () => {
    // GLU 181 N, CA, C, O, and the D on N and the H on CA
    expect(countText(file, 'chimerax', 'mainchain')).toEqual([6, 1]);
  });

  it('Jmol metal does not select D', () => {
    expect(countText(file, 'jmol', 'metal')).toEqual([0, 0]);
  });
});
