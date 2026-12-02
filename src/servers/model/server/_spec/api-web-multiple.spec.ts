/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import { getMultiQuerySpecFilename, parseMultipleQuerySpec } from '../api-web-multiple';
import { HttpError } from '../errors';
import { webSourceId } from '../jobs';

const options = { maxQueries: 3, defaultSource: 'pdb-bcif' };

function ligand(asym: string, extra: object = {}) {
    return { entryId: '4hhb', query: 'ligand', params: { atom_site: { label_asym_id: asym } }, ...extra };
}

function status(f: () => unknown) {
    try {
        f();
    } catch (e) {
        return e instanceof HttpError ? e.status : 500;
    }
    return 200;
}

describe('model server query-many spec', () => {
    it('passes the encoding on, sdf to ligand queries included', () => {
        const job = parseMultipleQuerySpec(
            { queries: [ligand('E', { filename: '4hhb_E.sdf' }), ligand('G')], encoding: 'SDF', asTarGz: true },
            options,
        );
        expect(job.encoding).toBe('sdf');
        expect(job.asTarGz).toBe(true);
        expect(job.entries.map((e) => [e.sourceId, e.entryId, e.queryDefinition.name, e.filename])).toEqual([
            ['pdb-bcif', '4hhb', 'ligand', '4hhb_E.sdf'],
            ['pdb-bcif', '4hhb', 'ligand', undefined],
        ]);
        expect(job.entries[0].normalizedParams).toEqual({ atom_site: { label_asym_id: 'E' } });
    });

    it('normalizes the params of a query, and says which query is invalid', () => {
        const surroundings = (params: object) => ({ entryId: '1cbs', query: 'residueSurroundings', params });
        const job = parseMultipleQuerySpec({ queries: [surroundings({ atom_site: { label_comp_id: 'REA' } })] }, options);
        expect(job.entries[0].normalizedParams).toEqual({ atom_site: { label_comp_id: 'REA' }, radius: 5 });

        const queries = [ligand('E'), surroundings({ radius: 50 })];
        expect(() => parseMultipleQuerySpec({ queries }, options)).toThrow(/^queries\[1\]: Invalid radius/);
        expect(status(() => parseMultipleQuerySpec({ queries }, options))).toBe(400);
    });

    it('defaults to cif, and a file name forces the download', () => {
        const job = parseMultipleQuerySpec({ queries: [ligand('E')] }, options);
        expect(job).toMatchObject({ encoding: 'cif', asTarGz: false, download: false, filename: undefined });
        expect(parseMultipleQuerySpec({ queries: [ligand('E')], filename: 'x' }, options).download).toBe(true);
    });

    it('refuses a bad spec with 400, before anything is sent', () => {
        expect(status(() => parseMultipleQuerySpec(undefined, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries: {} }, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries: [] }, options))).toBe(400);
        const tooMany = ['E', 'G', 'H', 'J'].map((asym) => ligand(asym));
        expect(status(() => parseMultipleQuerySpec({ queries: tooMany }, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries: [ligand('E')], encoding: 'pdb' }, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries: [null] }, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries: [{ query: 'full' }] }, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries: [{ entryId: '4hhb', query: 'nope' }] }, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries: [ligand('E', { params: 'x' })] }, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries: [ligand('E', { filename: 1 })] }, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries: [ligand('E')], filename: {} }, options))).toBe(400);
    });

    it('refuses ligand formats for other queries', () => {
        const queries = [ligand('E'), { entryId: '4hhb', query: 'atoms' }];
        for (const encoding of ['sdf', 'mol', 'mol2']) {
            expect(status(() => parseMultipleQuerySpec({ queries, encoding }, options))).toBe(400);
        }
        expect(status(() => parseMultipleQuerySpec({ queries, encoding: 'bcif' }, options))).toBe(200);
    });

    it('refuses several mol molecules in one file, not in a tarball', () => {
        const queries = [ligand('E'), ligand('G')];
        expect(status(() => parseMultipleQuerySpec({ queries, encoding: 'mol' }, options))).toBe(400);
        expect(status(() => parseMultipleQuerySpec({ queries, encoding: 'mol', asTarGz: true }, options))).toBe(200);
        expect(status(() => parseMultipleQuerySpec({ queries: [ligand('E')], encoding: 'mol' }, options))).toBe(200);
        expect(status(() => parseMultipleQuerySpec({ queries, encoding: 'sdf' }, options))).toBe(200);
        expect(status(() => parseMultipleQuerySpec({ queries, encoding: 'mol2' }, options))).toBe(200);
    });

    it('refuses the local source, which reads any path or URL', () => {
        const local = { queries: [{ data_source: '_local_', entryId: '/etc/hosts', query: 'full' }] };
        expect(status(() => parseMultipleQuerySpec(local, options))).toBe(400);
        expect(status(() => webSourceId('_local_', 'pdb-bcif'))).toBe(400);
        expect(status(() => webSourceId(['pdb-cif'], 'pdb-bcif'))).toBe(400);
        expect(webSourceId(undefined, 'pdb-bcif')).toBe('pdb-bcif');
        expect(webSourceId('', 'pdb-bcif')).toBe('pdb-bcif');
        expect(webSourceId('pdb-cif', 'pdb-bcif')).toBe('pdb-cif');
    });

    it('names the tarball', () => {
        expect(getMultiQuerySpecFilename('4hhb_ligands')).toBe('4hhb_ligands.tar.gz');
        expect(getMultiQuerySpecFilename('a.TAR.GZ')).toBe('a.TAR.GZ');
        expect(getMultiQuerySpecFilename('a.tgz')).toBe('a.tgz');
        expect(getMultiQuerySpecFilename(undefined, new Date(Date.UTC(2026, 10, 29, 8, 5, 3, 120)))).toBe(
            'result_2026-11-29_08-05-03.tar.gz',
        );
    });
});
