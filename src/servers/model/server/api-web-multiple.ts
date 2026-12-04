/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import { QueryName, QueryParams, Encoding, Encodings } from './api';
import { HttpError } from './errors';
import { checkEncodingSupported, JobEntry, webSourceId } from './jobs';

export interface MultipleQueryEntry<Name extends QueryName = QueryName> {
    data_source?: string,
    entryId: string,
    query: Name,
    params?: QueryParams<Name>,
    model_nums?: number[],
    copy_all_categories?: boolean,
    /**
     * The name of the query's file in the tarball (`asTarGz`), e.g. `4HHB_HEM_E.sdf`: reduced to `A-Z a-z 0-9 . _ -`,
     * given the encoding's extension and made unique. Default: `<n>_<data block>_<query>.<encoding>`.
     */
    filename?: string
}

export interface MultipleQuerySpec {
    queries: MultipleQueryEntry[],
    /**
     * One for all the queries (default `cif`); `sdf`, `mol` and `mol2` for `ligand` queries only. Without `asTarGz`,
     * an `sdf` or `mol2` file has a record per query; `mol` holds one molecule.
     */
    encoding?: Encoding,
    /** One file per query in a tar.gz archive, instead of one file of a data block per query. */
    asTarGz?: boolean,
    /** Download the (text) result instead of showing it; a tarball is always a download. */
    download?: boolean,
    /** The name of the result, forces the download; a tarball's gets `.tar.gz` unless it ends so. */
    filename?: string
}

/** A query-many spec checked and mapped to the entries of a job. */
export interface MultipleQueryJob {
    entries: JobEntry[],
    encoding: Encoding,
    asTarGz: boolean,
    download: boolean,
    filename?: string
}

function isObject(v: unknown): v is Record<string, unknown> {
    return typeof v === 'object' && v !== null && !Array.isArray(v);
}

function optionalString(value: unknown, what: string) {
    if (value === void 0 || value === null) return void 0;
    if (typeof value !== 'string') throw new HttpError(400, `${what} must be a string.`);
    return value;
}

function getEncoding(value: unknown): Encoding {
    if (value === void 0 || value === null || value === '') return 'cif';
    const encoding = typeof value === 'string' ? value.toLowerCase() : value;
    if (!Encodings.includes(encoding as Encoding)) {
        throw new HttpError(400, `Unsupported encoding '${value}' (supported: ${Encodings.join(', ')}).`);
    }
    return encoding as Encoding;
}

/**
 * Checks a query-many spec and maps it to job entries. A bad spec throws an `HttpError` (400) before anything is
 * sent: once a tarball's first file is out, the request can no longer fail with a status.
 */
export function parseMultipleQuerySpec(
    spec: unknown,
    options: { maxQueries: number; defaultSource: string },
): MultipleQueryJob {
    if (!isObject(spec) || !Array.isArray(spec.queries)) {
        throw new HttpError(400, 'query-many expects { queries: [...] }.');
    }
    const { queries } = spec;
    if (queries.length === 0) throw new HttpError(400, 'query-many expects at least one query.');
    if (queries.length > options.maxQueries) {
        throw new HttpError(400, `query-many queries limit (${options.maxQueries}) exceeded.`);
    }

    const encoding = getEncoding(spec.encoding);
    const entries = queries.map((q, i) => {
        if (!isObject(q)) throw new HttpError(400, `queries[${i}] must be an object.`);
        if (typeof q.entryId !== 'string' || !q.entryId) {
            throw new HttpError(400, `queries[${i}].entryId must be a non-empty string.`);
        }
        if (typeof q.query !== 'string') throw new HttpError(400, `queries[${i}].query must be a string.`);
        if (q.params !== void 0 && q.params !== null && !isObject(q.params)) {
            throw new HttpError(400, `queries[${i}].params must be an object.`);
        }
        try {
            return JobEntry({
                sourceId: webSourceId(q.data_source, options.defaultSource),
                entryId: q.entryId,
                queryName: q.query as QueryName,
                // normalized by `JobEntry`: defaults, types and validation, as for REST
                queryParams: (q.params as QueryParams<QueryName>) || {},
                modelNums: q.model_nums as number[] | undefined,
                copyAllCategories: !!q.copy_all_categories,
                filename: optionalString(q.filename, `queries[${i}].filename`),
            });
        } catch (e) {
            // which query: the spec may have many
            if (e instanceof HttpError && !e.message.startsWith('queries[')) {
                throw new HttpError(e.status, `queries[${i}]: ${e.message}`);
            }
            throw e;
        }
    });
    checkEncodingSupported(entries, encoding, !!spec.asTarGz);

    const filename = optionalString(spec.filename, 'filename') || void 0;
    return {
        entries,
        encoding,
        asTarGz: !!spec.asTarGz,
        // as for a single query: a file name forces the download
        download: !!spec.download || !!filename,
        filename,
    };
}

/** The tarball's name: `filename` with `.tar.gz` unless it ends in `.tar.gz` or `.tgz`, or `result_<UTC time>.tar.gz`. */
export function getMultiQuerySpecFilename(filename?: string, date = new Date()) {
    if (filename) return /\.(tar\.gz|tgz)$/i.test(filename) ? filename : `${filename}.tar.gz`;
    const time = date
        .toISOString()
        .replace(/\.\d+Z$/, '')
        .replace('T', '_')
        .replace(/:/g, '-');
    return `result_${time}.tar.gz`;
}
