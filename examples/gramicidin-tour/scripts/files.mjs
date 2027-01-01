/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The structure of the scene, by the address the viewer reads it from; here out of the repository, so nothing that is made
// of it needs the network.

import { readFile } from 'node:fs/promises';

export const Structure = 'https://www.ebi.ac.uk/pdbe/entry-files/download/1grm_updated.cif';

/** What a page's table of files is made of (`dataTable`). */
export const structureFile = async () => ({
  address: Structure,
  bytes: new Uint8Array(await readFile(new URL('../../../data/examples/1grm_updated.cif', import.meta.url))),
});
