/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import * as path from 'path';
import { ModelServerConfig } from '../../config';
import type { Encoding, QueryName } from '../api';
import { HttpError } from '../errors';
import { createJob, JobEntry } from '../jobs';
import { jobStructures, resolveJob } from '../query';
import { StructureCache } from '../structure-wrapper';
import type { ResultWriter } from '../../utils/writer';

const examples = path.resolve(__dirname, '../../../../../examples');
const input = path.join(examples, '1cbs_full.bcif');

/** Collects the output, by entry for a tarball; checks that an entry is as long as its header says. */
class RecordingWriter implements ResultWriter {
    entries: { name: string; size: number; chunks: Buffer[] }[] = [];
    chunks: Buffer[] = [];
    private current: Buffer[] = this.chunks;

    beginEntry(name: string, size: number) {
        const entry = { name, size, chunks: [] };
        this.entries.push(entry);
        this.current = entry.chunks;
    }

    endEntry() {
        const entry = this.entries[this.entries.length - 1];
        // the name in the comparison: Jest's `expect` takes no message
        expect({ name: entry.name, size: Buffer.concat(entry.chunks).length }).toEqual({ name: entry.name, size: entry.size });
        this.current = this.chunks;
    }

    writeBinary(data: Uint8Array) {
        this.current.push(Buffer.from(data));
        return true;
    }

    writeString(data: string) {
        this.current.push(Buffer.from(data, 'utf8'));
        return true;
    }

    end() {}

    text(entry?: number) {
        return Buffer.concat(entry === void 0 ? this.chunks : this.entries[entry].chunks).toString('utf8');
    }
}

interface Query {
    entryId?: string;
    query: QueryName;
    params?: any;
    filename?: string;
}

function job(queries: Query[], encoding: Encoding, tarball: boolean) {
    const writer = new RecordingWriter();
    const entries = queries.map((q) =>
        JobEntry({
            entryId: q.entryId ?? input,
            queryName: q.query,
            queryParams: q.params || {},
            copyAllCategories: false,
            filename: q.filename,
        }),
    );
    return { writer, job: createJob({ entries, writer, options: { encoding, tarball } }) };
}

function count(text: string, s: string) {
    return text.split(s).length - 1;
}

const rea = { atom_site: { label_comp_id: 'REA' } };

describe('model server queries', () => {
    beforeEach(() => {
        jest.spyOn(console, 'log').mockImplementation(() => {});
        jest.spyOn(console, 'error').mockImplementation(() => {});
    });
    afterEach(() => {
        StructureCache.expireAll();
        jest.restoreAllMocks();
    });

    it('writes a tarball entry per query, named as asked, safely and uniquely, of its size in bytes', async () => {
        const { writer, job: j } = job(
            [
                { query: 'ligand', params: rea, filename: '1cbs_REA' },
                { query: 'ligand', params: rea, filename: '1cbs_REA.cif' },
                { query: 'ligand', params: rea, filename: '../1cbs REA' },
                // the params are echoed in the result: non-ASCII text in an entry
                { query: 'atoms', params: { atom_site: { label_comp_id: 'Müller' } } },
            ],
            'cif',
            true,
        );
        await resolveJob(j);
        expect(writer.entries.map((e) => e.name)).toEqual([
            '1cbs_REA.cif',
            '1cbs_REA_2.cif',
            '_1cbs_REA.cif',
            '4_1cbs_atoms.cif',
        ]);
        expect(writer.text(3)).toContain('Müller');
        expect(writer.entries[3].size).toBeGreaterThan(writer.text(3).length);
    });

    it('writes the ligand formats of query-many, one file per query', async () => {
        const { writer, job: j } = job(
            [
                { query: 'ligand', params: rea, filename: 'a' },
                { query: 'ligand', params: rea, filename: 'b' },
            ],
            'sdf',
            true,
        );
        await resolveJob(j);
        expect(writer.entries.map((e) => e.name)).toEqual(['a.sdf', 'b.sdf']);
        for (let i = 0; i < 2; i++) {
            const sdf = writer.text(i);
            expect(sdf).not.toContain('data_');
            expect(sdf.endsWith('$$$$\n')).toBe(true);
            // no CCD in the tests: the error says what is missing, and the meta information is there once
            expect(sdf).toContain('Chemical Component Dictionary');
            expect(count(sdf, '> <model_server_result.job_id>')).toBe(1);
        }
    });

    it('writes the error of an entry once, and goes on with the next', async () => {
        const { writer, job: j } = job(
            [
                { query: 'ligand', params: rea, entryId: path.join(examples, 'does-not-exist.cif') },
                { query: 'ligand', params: rea },
            ],
            'cif',
            true,
        );
        await resolveJob(j);
        expect(writer.entries.map((e) => e.name)).toEqual(['1_does-not-existcif_ligand.cif', '2_1cbs_ligand.cif']);
        expect(writer.text(0)).toContain('_model_server_error.message');
        expect(count(writer.text(0), '_model_server_result.job_id')).toBe(1);
        expect(writer.text(1)).not.toContain('_model_server_error');
    });

    it('writes the metadata once when a query fails after it', async () => {
        // no CCD: sdf fails once the result and params categories are written
        const { writer, job: j } = job([{ query: 'ligand', params: rea }], 'sdf', false);
        await resolveJob(j);
        const sdf = writer.text();
        expect(count(sdf, '> <model_server_result.job_id>')).toBe(1);
        expect(count(sdf, '> <model_server_params.name>')).toBe(1);
        expect(count(sdf, '> <model_server_error.message>')).toBe(1);
    });

    it('writes a record per query into one sdf file', async () => {
        const { writer, job: j } = job(
            [
                { query: 'ligand', params: rea },
                { query: 'ligand', params: rea },
            ],
            'sdf',
            false,
        );
        await resolveJob(j);
        const sdf = writer.text();
        expect(sdf.endsWith('$$$$\n')).toBe(true);
        expect(count(sdf, '$$$$\n')).toBe(2);
        expect(count(sdf, '> <model_server_result.job_id>')).toBe(2);
    });

    it('refuses ligand formats for other queries before writing anything', async () => {
        const { writer, job: j } = job([{ query: 'ligand', params: rea }, { query: 'full' }], 'sdf', true);
        const error = await resolveJob(j).catch((e) => e);
        expect(error).toBeInstanceOf(HttpError);
        expect(error.status).toBe(400);
        expect(writer.entries).toEqual([]);
        expect(writer.chunks).toEqual([]);
    });

    it('matches atom tests of four and more fields', async () => {
        const atomSite = { label_atom_id: 'C1', auth_atom_id: 'C1', label_comp_id: 'REA', auth_comp_id: 'REA' };
        const { writer, job: j } = job([{ query: 'atoms', params: { atom_site: atomSite } }], 'cif', false);
        await resolveJob(j);
        expect(writer.text()).toMatch(/_model_server_stats\.element_count\s+1\s/);
    });

    it('reuses the structure of the previous entry of the same key', async () => {
        const cacheSize = ModelServerConfig.cacheMaxSizeInBytes;
        ModelServerConfig.cacheMaxSizeInBytes = 0;
        try {
            const { job: j } = job(
                [{ query: 'full' }, { query: 'full' }, { query: 'full', entryId: path.join(examples, '1grm_updated.cif') }],
                'cif',
                false,
            );
            const structures = jobStructures();
            const [a, b, c] = j.entries.map(structures);
            expect(b).toBe(a);
            expect(c).not.toBe(a);
            const [wa, wc] = await Promise.all([a, c]);
            expect(wa.key).not.toBe(wc.key);
            // with the cache off, a new job reads the entry again
            expect(jobStructures()(j.entries[0])).not.toBe(a);
            expect(StructureCache.stats.count).toBe(0);
        } finally {
            ModelServerConfig.cacheMaxSizeInBytes = cacheSize;
        }
    });
});
