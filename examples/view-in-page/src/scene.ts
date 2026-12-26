/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createMVSBuilder } from '@molstar/struct-viewer/mount';

/** The residues of the page's table, in the paper's numbers. */
const Contacts = [132, 134, 111];

/** The carrier's pocket with its retinoic acid, the residue `picked` in the table in its color. */
export function carrier(picked?: number) {
  const scene = createMVSBuilder();
  const s = scene.download({ url: 'https://models.rcsb.org/1cbs.bcif' }).parse({ format: 'bcif' }).modelStructure();
  s.component({ selector: 'polymer' }).representation({ type: 'cartoon' }).color({ color: '#b9c4cf' });
  s.component({ selector: 'ligand' }).representation({ type: 'ball_and_stick' }).color({ color: '#d9822b' });
  for (const residue of Contacts) {
    const contact = s.component({ selector: { auth_asym_id: 'A', auth_seq_id: residue } });
    const color = residue === picked ? '#7a2e1d' : '#a89b86';
    contact.representation({ type: 'ball_and_stick' }).color({ color });
  }
  const pocket = [{ label_comp_id: 'REA' }, ...Contacts.map((auth_seq_id) => ({ auth_asym_id: 'A', auth_seq_id }))];
  s.component({ selector: pocket }).focus();
  return scene;
}
