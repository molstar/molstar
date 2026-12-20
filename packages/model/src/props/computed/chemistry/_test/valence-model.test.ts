/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Structure, type StructureElement, Unit } from '@molstar/model/model/structure';
import { atomId, compId, isAnyHydrogen } from '../util.js';
import { calcValenceModel, type ValenceModel } from '../valence-model.js';

const examples = path.resolve(import.meta.dirname, '../../../../../../../data/examples');
const ctx = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };

const load = async (data: string) => {
  const parsed = await CIF.parse(data).run();
  if (parsed.isError) throw new Error(parsed.message);
  const model = (await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative;
  return Structure.ofModel(model);
};

function valenceOf(valences: Map<number, ValenceModel>, unit: Unit.Atomic): ValenceModel {
  const v = valences.get(unit.id);
  if (!v) throw new Error('expected valence model for unit');
  return v;
}

/** Unit and index of the first atom with the given residue and atom name */
function findAtom(structure: Structure, comp: string, atom: string) {
  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit)) continue;
    for (let i = 0 as StructureElement.UnitIndex, il = unit.elements.length; i < il; ++i) {
      if (compId(unit, i) === comp && atomId(unit, i) === atom) return { unit, index: i };
    }
  }
  throw new Error(`atom ${comp} ${atom} not found`);
}

/** Valence values of every non-hydrogen atom, with deuterium and hydrogen both counted as hydrogen */
async function heavyAtomValences(data: string) {
  const structure = await load(data);
  const valences = await calcValenceModel(ctx, structure, {});
  const ret: string[] = [];
  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit)) continue;
    const { charge, implicitH, totalH, idealGeometry } = valenceOf(valences, unit);
    for (let i = 0 as StructureElement.UnitIndex, il = unit.elements.length; i < il; ++i) {
      if (isAnyHydrogen(unit, i)) continue;
      ret.push(`${compId(unit, i)} ${atomId(unit, i)} ${charge[i]} ${implicitH[i]} ${totalH[i]} ${idealGeometry[i]}`);
    }
  }
  return ret;
}

describe('valence model with deuterium', () => {
  const data = fs.readFileSync(path.join(examples, '3cwh-xul-glu181.cif'), 'utf8');

  it('gives the same valence as with the deuterium atoms typed as hydrogen (3CWH)', async () => {
    const asH = data.replace(/^((?:ATOM|HETATM) +\d+) +D /gm, '$1 H ');
    expect(asH).not.toBe(data);
    const expected = await heavyAtomValences(asH);
    expect(expected.length).toBeGreaterThan(0);
    expect(await heavyAtomValences(data)).toEqual(expected);
  });

  it('count bonded deuterium as hydrogen in totalH (GLU 181 N, XUL O4)', async () => {
    const structure = await load(data);
    const valences = await calcValenceModel(ctx, structure, {});
    for (const [comp, atom] of [
      ['GLU', 'N'],
      ['XUL', 'O4'],
    ]) {
      const { unit, index } = findAtom(structure, comp, atom);
      expect(valenceOf(valences, unit).totalH[index]).toBeGreaterThan(0);
    }
  });

  it('count deuterium and explicit hydrogen alike when they are mixed (only atom 2792 typed as H)', async () => {
    // atom 2792 is the GLU 181 backbone N deuterium; the XUL O4 deuterium (DO4) stays D
    const mixed = data.replace(/^((?:ATOM|HETATM) +2792) +D /gm, '$1 H ');
    expect(mixed).not.toBe(data);
    const structure = await load(mixed);
    const valences = await calcValenceModel(ctx, structure, {});
    for (const [comp, atom] of [
      ['GLU', 'N'],
      ['XUL', 'O4'],
    ]) {
      const { unit, index } = findAtom(structure, comp, atom);
      expect(valenceOf(valences, unit).totalH[index]).toBeGreaterThan(0);
    }
  });
});
