/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import { Mat4 } from '../../../mol-math/linear-algebra';
import { ConsoleLogger } from '../../../mol-util/console-logger';
import { now } from '../../../mol-util/now';
import { PerformanceMonitor } from '../../../mol-util/performance-monitor';
import { FileResultWriter, TarballFileResultWriter } from '../utils/writer';
import { Encoding, QueryName, QueryParams } from './api';
import { Job, JobEntry, JobManager } from './jobs';
import { resolveJob } from './query';
import { StructureCache } from './structure-wrapper';

export type Entry<Q extends QueryName = QueryName> = {
    input: string,
    query: Q,
    modelNums?: number[],
    copyAllCategories?: boolean,
    // column major 4x4 transformation matrix, provided as array of 16 float values
    transform?: number[],
    params?: QueryParams<Q>,
    /** The name of the query's file in a tarball (`asTarGz`), as `filename` of a query-many query. */
    filename?: string,
}

export type LocalInput = {
    queries: Entry[],
    output: string,
    binary?: boolean,
    /** Default `bcif` for an output named `.bcif`, `cif` otherwise; `sdf`, `mol` and `mol2` for `ligand` queries. */
    encoding?: Encoding,
    asTarGz?: boolean,
    gzipLevel?: number
}[];

export async function runLocal(input: LocalInput) {
    if (!input.length) {
        ConsoleLogger.error('Local', 'No input');
        return;
    }

    for (const job of input) {
        const binary = /\.bcif/.test(job.output);
        JobManager.add({
            entries: job.queries.map(q => JobEntry({
                entryId: q.input,
                queryName: q.query,
                queryParams: q.params || { },
                modelNums: q.modelNums,
                transform: q.transform as Mat4 ?? Mat4.identity(),
                copyAllCategories: !!q.copyAllCategories,
                filename: q.filename
            })),
            writer: job.asTarGz
                ? new TarballFileResultWriter(job.output, job.gzipLevel)
                : new FileResultWriter(job.output),
            options: {
                outputFilename: job.output,
                binary,
                encoding: job.encoding,
                tarball: job.asTarGz
            }
        });
    }
    JobManager.sort();

    const started = now();

    let job: Job | undefined = JobManager.getNext();
    let key = job.entries[0].key;
    let progress = 0;
    while (job) {
        try {
            await resolveJob(job);
            job.writer.end();
            ConsoleLogger.logId(job.id, 'Query', 'Written.');

            // jobs are sorted by key: the entry is read once for all its jobs, and dropped when the key changes
            if (JobManager.hasNext()) {
                job = JobManager.getNext();
                if (key !== job.entries[0].key) StructureCache.expire(key);
                key = job.entries[0].key;
            } else {
                break;
            }
        } catch (e) {
            ConsoleLogger.errorId(job.id, e);

            if (JobManager.hasNext()) {
                job = JobManager.getNext();
                if (key !== job.entries[0].key) StructureCache.expire(key);
                key = job.entries[0].key;
            } else {
                break;
            }
        }
        ConsoleLogger.log('Progress', `[${++progress}/${input.length}] after ${PerformanceMonitor.format(now() - started)}.`);
    }

    ConsoleLogger.log('Progress', `Done in ${PerformanceMonitor.format(now() - started)}.`);
    StructureCache.expireAll();
}