/**
 * Copyright (c) 2019-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { PdbFile } from '@molstar/io/reader/pdb/schema';
import { pdbToMmCif } from './pdb/to-cif.js';
import { Task } from '@molstar/core/task';
import { MmcifFormat } from './mmcif.js';
import { createModels } from './basic/parser.js';
import { Column } from '@molstar/core/data/db';
import { AtomPartialCharge } from './property/partial-charge.js';
import { Model, type Trajectory } from '@molstar/model/model/structure';
import type { ModelFormat } from '../format.js';
import { createBasic } from './basic/schema.js';

export { PdbFormat };

type PdbFormat = ModelFormat<PdbFile>;

namespace PdbFormat {
  export function is(x?: ModelFormat): x is PdbFormat {
    return x?.kind === 'pdb';
  }

  export function create(pdb: PdbFile): PdbFormat {
    return { kind: 'pdb', name: pdb.id || '', data: pdb };
  }
}

export function trajectoryFromPDB(pdb: PdbFile): Task<Trajectory> {
  return Task.create('Parse PDB', async (ctx) => {
    await ctx.update('Converting to mmCIF');
    const cif = await pdbToMmCif(pdb);
    const format = MmcifFormat.fromFrame(cif, undefined, PdbFormat.create(pdb));
    const basic = createBasic(format.data.db, true);
    const models = await createModels(basic, format, ctx);
    const partial_charge = cif.categories['atom_site']?.getField('partial_charge');
    // (only a PDBQT or PQR file has them)
    if (partial_charge) {
      const charges = Column.ofFloatArray(partial_charge.toFloatArray());
      // by each model's own rows, which follow those of the models before (not by `atomSourceIndex`: models of the same
      // atoms share the first's)
      let start = 0;
      for (let i = 0; i < models.frameCount; i++) {
        const model = await Task.resolveInContext(models.getFrameAtIndex(i), ctx);
        const end = start + model.atomicHierarchy.atoms._rowCount;
        AtomPartialCharge.Provider.set(model, {
          data: Model.orderByAtoms(model, Column.window(charges, start, end)),
          type: 'GASTEIGER', // from PDBQT
        });
        start = end;
      }
    }

    return models;
  });
}
