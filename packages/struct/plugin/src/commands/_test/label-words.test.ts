/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Struct*'s words in labels (plugin › Commands, Label words): added by the plugin, so ui's rule writes the structure
// domain's capitals and spellings.

import { nameToLabel } from '@molstar/ui/forms/labels';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await testStructPlugin();
});
afterAll(() => plugin.dispose());

describe("Struct*'s label words", () => {
  it('initialisms in capitals, a word in capitals kept', () => {
    expect(nameToLabel('rmsd')).toBe('RMSD');
    expect(nameToLabel('RMSD')).toBe('RMSD');
    expect(nameToLabel('SASA')).toBe('SASA');
    expect(nameToLabel('sasaRadius')).toBe('SASA radius');
    expect(nameToLabel('RMSDValue')).toBe('RMSD value');
    expect(nameToLabel('pdbId')).toBe('PDB ID');
    expect(nameToLabel('cifFormat')).toBe('CIF format');
    expect(nameToLabel('nmrModels')).toBe('NMR models');
    expect(nameToLabel('emMap')).toBe('EM map');
    expect(nameToLabel('whole_residues')).toBe('Whole residues');
  });

  it("names spelled their own way: PDBe, a 3-10 helix; a color map's molecule types in capitals", () => {
    expect(nameToLabel('pdbeUrl')).toBe('PDBe URL');
    expect(nameToLabel('threeTenHelix')).toBe('3-10 helix');
    expect(nameToLabel('dna')).toBe('DNA');
    expect(nameToLabel('rna')).toBe('RNA');
    expect(nameToLabel('piHelix')).toBe('Pi helix');
    expect(nameToLabel('probeRadiusÅ')).toBe('Probe radius Å');
  });
});
