/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import { contentDispositionFilename, tarEntryName, uniqueName } from '../filename';

describe('model server file names', () => {
    it('makes tar entry names safe, with the extension of the encoding', () => {
        expect(tarEntryName('4HHB_HEM_E', 'sdf')).toBe('4HHB_HEM_E.sdf');
        expect(tarEntryName('4HHB_HEM_E.SDF', 'sdf')).toBe('4HHB_HEM_E.sdf');
        expect(tarEntryName('ligand.cif', 'sdf')).toBe('ligand.cif.sdf');
        expect(tarEntryName('../../etc/passwd', 'cif')).toBe('_.._etc_passwd.cif');
        expect(tarEntryName('...hidden', 'cif')).toBe('hidden.cif');
        expect(tarEntryName('Müller "x"\n', 'mol2')).toBe('M_ller__x__.mol2');
        expect(tarEntryName('', 'cif')).toBe('result.cif');
        expect(tarEntryName('.cif', 'cif')).toBe('result.cif');
    });

    it('keeps tar entry names within the 100 bytes of the header, the extension kept', () => {
        const name = tarEntryName('a'.repeat(300), 'bcif');
        expect(name.length).toBe(100);
        expect(name.endsWith('a.bcif')).toBe(true);
    });

    it('makes names unique, ignoring case', () => {
        const used = new Set<string>();
        expect(uniqueName('a.sdf', used)).toBe('a.sdf');
        expect(uniqueName('A.sdf', used)).toBe('A_2.sdf');
        expect(uniqueName('a.sdf', used)).toBe('a_3.sdf');
        expect(uniqueName('a_2.sdf', used)).toBe('a_2_2.sdf');
        expect(uniqueName('b', used)).toBe('b');
        expect(uniqueName('b', used)).toBe('b_2');
        const long = tarEntryName('x'.repeat(200), 'cif');
        expect(uniqueName(long, used)).toBe(long);
        const second = uniqueName(long, used);
        expect(second.length).toBe(100);
        expect(second.endsWith('x_2.cif')).toBe(true);
    });

    it('makes a Content-Disposition file name safe', () => {
        expect(contentDispositionFilename('result 1.tar.gz')).toBe('result 1.tar.gz');
        expect(contentDispositionFilename('a"b\\c\r\nd-ü.cif')).toBe('a_b_c__d-_.cif');
    });
});
