/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { parseLammpsData } from '@molstar/io/reader/lammps/data/parser';
import { trajectoryFromLammpsData } from '@molstar/model/formats/structure/lammps-data';
import { Structure } from '@molstar/model/model/structure';
import { getQualityProps } from '../util.js';

/** `count` beads of one molecule each along the diagonal of a periodic box of `size` Å (a simulation box) */
async function sparseBox(count: number, size: number) {
  const atoms = Array.from({ length: count }, (_, i) => {
    const p = ((i + 0.5) / count) * size;
    return `${i + 1} ${i + 1} 1 0.0 ${p} ${p} ${p}`;
  });
  const text = [
    'LAMMPS data file',
    '',
    `${count} atoms`,
    '1 atom types',
    '',
    `0.0 ${size} xlo xhi`,
    `0.0 ${size} ylo yhi`,
    `0.0 ${size} zlo zhi`,
    '',
    'Masses',
    '',
    '1 12.0',
    '',
    'Atoms # full',
    '',
    ...atoms,
    '',
  ].join('\n');
  const parsed = await parseLammpsData(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  return Structure.ofModel((await trajectoryFromLammpsData(parsed.result).run()).representative);
}

describe('getQualityProps', () => {
  it('clamps the resolution of a sparse structure by what it holds, not its box', async () => {
    // a few beads in a box of 10,000 Å: its volume would clamp the resolution to 20 Å, nearly nothing drawn
    const structure = await sparseBox(8, 10_000);
    const { resolution } = getQualityProps({ quality: 'auto' }, structure);
    // the quality of 8 elements (`higher`): its own resolution
    expect(resolution).toBe(getQualityProps({ quality: 'higher' }).resolution);
  });
});
