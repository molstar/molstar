/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { expect, it } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Structure, StructureElement, StructureProperties, Unit } from '@molstar/model/model/structure';
import { FeaturesBuilder } from '../features.js';
import { HydrophobicAtomProvider } from '../hydrophobic.js';

const examples = path.resolve(import.meta.dirname, '../../../../../../../data/examples');

/** 3CWH, GLU A 181 and XUL 401, with every hydrogen typed D: the glutamate's carbons carry D instead of H */
const data = fs
  .readFileSync(path.join(examples, '3cwh-xul-glu181.cif'), 'utf8')
  .replace(/^((?:ATOM|HETATM) +\d+ +)H /gm, '$1D ');

it('a carbon bonded only to C and D is a hydrophobic atom', async () => {
  const parsed = await CIF.parse(data).run();
  if (parsed.isError) throw new Error(parsed.message);
  const structure = Structure.ofModel(
    (await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative,
  );
  const atoms: string[] = [];
  const loc = StructureElement.Location.create(structure);
  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit)) continue;
    const builder = FeaturesBuilder.create();
    HydrophobicAtomProvider.add(structure, unit, builder);
    const { count, members, offsets } = builder.getFeatures(unit.elements.length);
    loc.unit = unit;
    for (let f = 0; f < count; f++) {
      loc.element = unit.elements[members[offsets[f]]];
      atoms.push(`${StructureProperties.residue.label_comp_id(loc)} ${StructureProperties.atom.label_atom_id(loc)}`);
    }
  }
  // the glutamate's CB and CG; its other carbons and the xylulose's are bonded to O or N
  expect(atoms).toEqual(['GLU CB', 'GLU CG']);
});
