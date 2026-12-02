/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Jose Duarte <jose.duarte@rcsb.org>
 */

import { createSourceMapper } from '../id-mapping';

describe('model server source mapping', () => {
    const legacyMap: [string, string][] = [['pdb-bcif', '/opt/data/models/pdb/${id.substring(1, 3).toLowerCase()}/${id.toLowerCase()}.bcif.gz']];
    const extendedMap: [string, string][] = [['pdb-bcif', '/opt/data/models/pdb/${id.substr(9, 2)}/${id}.bcif.gz']];

    it('keeps current behavior without a normalization', () => {
        const map = createSourceMapper(legacyMap);
        expect(map('pdb-bcif', '4HHB')).toEqual(['/opt/data/models/pdb/hh/4hhb.bcif.gz', undefined]);
        expect(map('PDB-BCIF', '4hhb')).toEqual(['/opt/data/models/pdb/hh/4hhb.bcif.gz', undefined]);
        expect(map('nosuch', '4hhb')).toBeUndefined();

        // ids are not lowercased unless the template does it
        const plain = createSourceMapper([['src', '/data/${id}.cif']]);
        expect(plain('src', 'Foo')).toEqual(['/data/Foo.cif', undefined]);
    });

    it('serves extended storage for legacy and extended requests', () => {
        const map = createSourceMapper(extendedMap, [['PDB-BCIF', 'pdb-extended']]);
        for (const id of ['4hhb', '4HHB', 'pdb_00004hhb', 'PDB_00004HHB']) {
            expect(map('pdb-bcif', id)).toEqual(['/opt/data/models/pdb/hh/pdb_00004hhb.bcif.gz', undefined]);
        }
        expect(map('pdb-bcif', 'pdb_00012abc')![0]).toBe('/opt/data/models/pdb/ab/pdb_00012abc.bcif.gz');
    });

    it('serves legacy storage for legacy and extended requests', () => {
        const map = createSourceMapper(legacyMap, [['pdb-bcif', 'pdb-legacy']]);
        expect(map('pdb-bcif', 'pdb_00004hhb')![0]).toBe('/opt/data/models/pdb/hh/4hhb.bcif.gz');
        expect(map('pdb-bcif', '4HHB')![0]).toBe('/opt/data/models/pdb/hh/4hhb.bcif.gz');
    });

    it('applies normalizations per source and keeps formats', () => {
        const map = createSourceMapper<'cif' | 'bcif'>(
            [['pdb-bcif', '/data/${id}.bcif'], ['pdb-updated', 'https://example.org/${id}_updated.cif', 'cif']],
            [['pdb-bcif', 'pdb-extended']]
        );
        expect(map('pdb-bcif', '1CBS')).toEqual(['/data/pdb_00001cbs.bcif', undefined]);
        expect(map('pdb-updated', '1CBS')).toEqual(['https://example.org/1CBS_updated.cif', 'cif']);
        // ids that are not PDB ids are used as given
        expect(map('pdb-bcif', 'Not-An-Id')).toEqual(['/data/Not-An-Id.bcif', undefined]);
    });

    it('rejects unknown normalizations', () => {
        expect(() => createSourceMapper(legacyMap, [['pdb-bcif', 'pdb-whatever']])).toThrow(/Invalid idNormalization/);
    });
});
