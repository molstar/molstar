/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Structure, type StructureElement, Unit } from '@molstar/model/model/structure';
import { atomId, compId, isHydrogen } from '../util.js';
import { calcValenceModel } from '../valence-model.js';

const examples = path.resolve(import.meta.dirname, '../../../../../../../data/examples');
const ctx = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };

/** 3CWH, GLU A 181 and XUL 401: 5 H (on the glutamate's carbons) and 10 D */
const data = fs.readFileSync(path.join(examples, '3cwh-xul-glu181.cif'), 'utf8');
/** The atom_site rows with their hydrogens of type `from` typed `to` */
const retype = (from: string, to: string) =>
  data.replace(new RegExp(`^((?:ATOM|HETATM) +\\d+ +)${from} `, 'gm'), `$1${to} `);

async function load(cif: string) {
  const parsed = await CIF.parse(cif).run();
  if (parsed.isError) throw new Error(parsed.message);
  return Structure.ofModel((await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative);
}

/** Charge, implicit and total hydrogens and geometry of every heavy atom, by residue and atom name */
async function heavyAtomValences(cif: string) {
  const structure = await load(cif);
  const valences = await calcValenceModel(ctx, structure, {});
  const ret: Record<string, [number, number, number, number]> = {};
  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit)) continue;
    const { charge, implicitH, totalH, idealGeometry } = valences.get(unit.id)!;
    for (let i = 0 as StructureElement.UnitIndex; i < unit.elements.length; i++) {
      if (isHydrogen(unit, i)) continue;
      ret[`${compId(unit, i)} ${atomId(unit, i)}`] = [charge[i], implicitH[i], totalH[i], idealGeometry[i]];
    }
  }
  return ret;
}

describe('valence model with deuterium (3CWH)', () => {
  it('gives the heavy atoms the same valence with D as with H', async () => {
    const allH = await heavyAtomValences(retype('D', 'H'));
    expect(Object.keys(allH)).toHaveLength(19);
    expect(await heavyAtomValences(data)).toEqual(allH);
  });

  it('counts bonded D in totalH (GLU N, XUL O4)', async () => {
    const valences = await heavyAtomValences(data);
    expect(valences['GLU N'][2]).toBe(1);
    expect(valences['XUL O4'][2]).toBe(1);
  });

  it('takes D as explicit hydrogens when the structure has no H: no implicit hydrogens added', async () => {
    const allD = await heavyAtomValences(retype('H', 'D'));
    for (const [, implicitH] of Object.values(allD)) expect(implicitH).toBe(0);
    expect(allD).toEqual(await heavyAtomValences(retype('D', 'H')));
  });
});
