/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import * as path from 'path';
import { Column } from '../../../mol-data/db';
import { CifWriter } from '../../../mol-io/writer/cif';
import { Structure, StructureQuery, StructureSelection, Model } from '../../../mol-model/structure';
import { encode_mmCIF_categories } from '../../../mol-model/structure/export/mmcif';
import { Progress } from '../../../mol-task';
import { ConsoleLogger } from '../../../mol-util/console-logger';
import { now } from '../../../mol-util/now';
import { PerformanceMonitor } from '../../../mol-util/performance-monitor';
import { ModelServerConfig as Config } from '../config';
import { createModelPropertiesProviderFromConfig, ModelPropertiesProvider } from '../property-provider';
import { VERSION } from '../version';
import { Job, JobEntry, checkEncodingSupported, isJobCancelled, LocalSourceId } from './jobs';
import { createStructureWrapperFromJobEntry, resolveStructures, StructureWrapper } from './structure-wrapper';
import CifField = CifWriter.Field
import { splitCamelCase } from '../../../mol-util/string';
import { Encoder } from '../../../mol-io/writer/cif/encoder';
import { Encoding } from './api';
import { ComponentBond } from '../../../mol-model-formats/structure/property/bonds/chem_comp';
import { SdfWriter } from '../../../mol-io/writer/sdf';
import { MolWriter } from '../../../mol-io/writer/mol';
import { Mol2Writer } from '../../../mol-io/writer/mol2';
import { MolEncoder } from '../../../mol-io/writer/mol/encoder';
import { Mol2Encoder } from '../../../mol-io/writer/mol2/encoder';
import { ComponentAtom } from '../../../mol-model-formats/structure/property/atoms/chem_comp';
import { Mat4 } from '../../../mol-math/linear-algebra';
import { GlobalModelTransformInfo } from '../../../mol-model/structure/model/properties/global-transform';
import { tarEntryName, uniqueName } from '../utils/filename';

export interface Stats {
    structure: StructureWrapper,
    queryTimeMs: number,
    encodeTimeMs: number,
    resultSize: number
}

let _propertyProvider: ModelPropertiesProvider;
function propertyProvider() {
    if (_propertyProvider) return _propertyProvider;
    _propertyProvider = createModelPropertiesProviderFromConfig() || (() => []);
    return _propertyProvider;
}

export async function resolveJob(job: Job) {
    // before any output: the web API checks it when the request comes, the local API here
    checkEncodingSupported(job.entries, job.responseFormat.encoding, job.responseFormat.tarball);
    if (job.responseFormat.tarball) {
        return resolveMultiFile(job);
    } else {
        return resolveSingleFile(job);
    }
}

const SharedParams = {
    encoderName: `ModelServer ${VERSION}`
};

const SharedLigandWritingParams = {
    ...SharedParams,
    hydrogens: true
};

function createEncoder(job: Job): Encoder {
    switch (job.responseFormat.encoding) {
        case 'bcif':
            return CifWriter.createEncoder({
                ...SharedParams,
                binary: true,
                binaryAutoClassifyEncoding: true
            });
        case 'sdf':
            return SdfWriter.createEncoder({
                ...SharedLigandWritingParams
            });
        case 'mol':
            return MolWriter.createEncoder({
                ...SharedLigandWritingParams
            });
        case 'mol2':
            return Mol2Writer.createEncoder({
                ...SharedLigandWritingParams
            });
        default:
            return CifWriter.createEncoder({
                ...SharedParams,
                binary: false,
                binaryAutoClassifyEncoding: true
            });
    }
}

/**
 * The structure of each entry of a job, the previous entry's reused when an entry has the same key: a query-many
 * of many queries of one entry (its ligands) reads it once, even with the cache off or the entry evicted meanwhile.
 * Only the previous one: a job of many entries holds one structure at a time, not all of them.
 */
export function jobStructures() {
    let key: string | undefined;
    let structure: Promise<StructureWrapper> | undefined;
    return (entry: JobEntry) => {
        if (entry.key !== key || !structure) {
            key = entry.key;
            structure = createStructureWrapperFromJobEntry(entry, propertyProvider());
        }
        return structure;
    };
}

/**
 * Between the entries of a job: lets the event loop reach its I/O (poll) phase, where a client's hang-up is read
 * (`isJobCancelled`) and other requests (the health-check) are answered. Entries of a cached structure do no I/O of
 * their own; two `setImmediate`s, as in `JobRunner.run`.
 */
function yieldToEventLoop() {
    return new Promise<void>((resolve) => setImmediate(() => setImmediate(resolve)));
}

function isLigandEncoding(encoding: Encoding) {
    return encoding === 'sdf' || encoding === 'mol' || encoding === 'mol2';
}

async function resolveSingleFile(job: Job) {
    ConsoleLogger.logId(job.id, 'Query', `Starting (format: ${job.responseFormat.encoding}).`);

    // a ligand encoder holds one molecule: a file of several (sdf, mol2) is the records of an encoder per entry
    const perEntry = isLigandEncoding(job.responseFormat.encoding);
    let encoder = createEncoder(job);
    const structures = jobStructures();

    const headerMap = new Map<string, number>();

    for (let i = 0; i < job.entries.length; i++) {
        const entry = job.entries[i];
        if (i > 0) await yieldToEventLoop();
        if (isJobCancelled(job)) {
            ConsoleLogger.logId(job.id, 'Query', 'Stopped: the client is gone.');
            return;
        }
        if (perEntry && i > 0) encoder = createEncoder(job);
        let hasDataBlock = false;
        try {
            const structure = await structures(entry);
            let header = structure.cifFrame.header.toUpperCase();
            if (headerMap.has(header)) {
                const n = headerMap.get(header)! + 1;
                headerMap.set(header, n);
                header += ' ' + n;
            } else {
                headerMap.set(header, 0);
            }

            encoder.startDataBlock(header);
            hasDataBlock = true;
            await resolveJobEntry(entry, structure, encoder);
        } catch (e) {
            if (job.entries.length === 1) {
                throw e;
            } else {
                if (!hasDataBlock) {
                    createErrorDataBlock(entry, encoder);
                }
                doError(entry, encoder, e);
                ConsoleLogger.errorId(entry.job.id, '' + e);
            }
        }
        if (perEntry) {
            encoder.encode();
            encoder.writeTo(job.writer);
        }
    }

    if (perEntry) return;
    ConsoleLogger.logId(job.id, 'Query', 'Encoding.');
    encoder.encode();
    encoder.writeTo(job.writer);
}

/** The entry's file in a tarball: the requested name or `<n>_<data block>_<query>`, safe, unique in `used`. */
function getFilename(i: number, entry: JobEntry, header: string, encoding: Encoding, used: Set<string>) {
    const name =
        entry.filename ||
        `${i}_${header.toLowerCase()}_${splitCamelCase(entry.queryDefinition.name.replace(/\s/g, '_'), '-').toLowerCase()}`;
    return uniqueName(tarEntryName(name, encoding), used);
}

async function resolveMultiFile(job: Job) {
    ConsoleLogger.logId(job.id, 'Query', 'Starting.');

    const structures = jobStructures();
    const filenames = new Set<string>();
    for (let i = 0; i < job.entries.length; i++) {
        const entry = job.entries[i];
        if (i > 0) await yieldToEventLoop();
        if (isJobCancelled(job)) {
            ConsoleLogger.logId(job.id, 'Query', 'Stopped: the client is gone.');
            return;
        }
        const encoder = createEncoder(job);

        let hasDataBlock = false;
        let header = '';
        try {
            const structure = await structures(entry);
            header = structure.cifFrame.header;
            encoder.startDataBlock(structure.cifFrame.header);
            hasDataBlock = true;
            await resolveJobEntry(entry, structure, encoder);
        } catch (e) {
            if (!hasDataBlock) {
                header = createErrorDataBlock(entry, encoder);
            }
            ConsoleLogger.errorId(entry.job.id, '' + e);
            doError(entry, encoder, e);
        }

        ConsoleLogger.logId(job.id, 'Query', `Encoding ${entry.key}/${entry.queryDefinition.name}`);
        encoder.encode();

        const filename = getFilename(i + 1, entry, header, job.responseFormat.encoding, filenames);
        job.writer.beginEntry(filename, encoder.getSize());
        encoder.writeTo(job.writer);
        job.writer.endEntry();
        ConsoleLogger.logId(job.id, 'Query', `Written ${entry.key}/${entry.queryDefinition.name} as ${filename}`);
    }
}

function createErrorDataBlock(job: JobEntry, encoder: CifWriter.Encoder<any>) {
    let header;
    if (job.sourceId === LocalSourceId) header = path.basename(job.entryId).replace(/[^a-z0-9\-]/gi, '').toUpperCase();
    else header = job.entryId.replace(/[^a-z0-9\-]/gi, '').toUpperCase();
    encoder.startDataBlock(header);
    return header;
}

async function resolveJobEntry(entry: JobEntry, structure: StructureWrapper, encoder: CifWriter.Encoder<any>) {
    ConsoleLogger.logId(entry.job.id, 'Query', `Start ${entry.key}/${entry.queryDefinition.name}.`);

    // one monitor per entry: the entries of concurrent jobs must not share timers
    const perf = new PerformanceMonitor();
    let metaWritten = false;
    try {
        perf.start('query');
        const sourceStructures = await resolveStructures(structure, entry.modelNums);
        if (!sourceStructures.length) throw new Error('Model not available');

        let structures: Structure[] = sourceStructures;

        if (entry.queryDefinition.structureTransform) {
            structures = [];
            for (const s of sourceStructures) {
                structures.push(await entry.queryDefinition.structureTransform(entry.normalizedParams, s));
            }
        }

        const modelNums = entry.modelNums || (structure.models as Model[]).map(m => m.modelNum);
        const queries = structures.map(s => entry.queryDefinition.query(entry.normalizedParams, s, modelNums));
        const result: Structure[] = [];
        for (let i = 0; i < structures.length; i++) {
            const s = StructureSelection.unionStructure(StructureQuery.run(queries[i], structures[i], { timeoutMs: Config.queryTimeoutMs }));
            if (s.elementCount > 0) {
                if (!entry.transform || Mat4.isIdentity(entry.transform)) {
                    result.push(s);
                } else {
                    result.push(Structure.transform(s, entry.transform));
                }
            }
        }
        perf.end('query');

        ConsoleLogger.logId(entry.job.id, 'Query', `Queried ${entry.key}/${entry.queryDefinition.name}.`);

        perf.start('encode');

        encoder.binaryEncodingProvider = getEncodingProvider(structure);

        // TODO: this actually needs to "reversible" in case of error.
        encoder.writeCategory(_model_server_result, entry);
        encoder.writeCategory(_model_server_params, entry);
        metaWritten = true;

        if (entry.queryDefinition.niceName === 'Ligand') {
            if (encoder instanceof MolEncoder || encoder instanceof Mol2Encoder) {
                const atoms = ComponentAtom.Provider.get(structure.models[0]);
                const bonds = ComponentBond.Provider.get(structure.models[0]);
                if (!atoms || !bonds) {
                    throw new Error(
                        `No Chemical Component Dictionary atoms or bonds for ${entry.key}: '${entry.job.responseFormat.encoding}' needs the server's 'wwpdb' custom property source.`,
                    );
                }
                encoder.setComponentAtomData(atoms);
                encoder.setComponentBondData(bonds);
            }
        }
        // TODO propagate data for cif/bcif as well?

        if (!entry.copyAllCategories && entry.queryDefinition.filter) encoder.setFilter(entry.queryDefinition.filter);
        if (result.length > 0) encode_mmCIF_categories(encoder, result, { copyAllCategories: entry.copyAllCategories });
        else ConsoleLogger.logId(entry.job.id, 'Warning', `Empty result for Query ${entry.key}/${entry.queryDefinition.name}`);
        if (entry.transform && !Mat4.isIdentity(entry.transform)) GlobalModelTransformInfo.writeMmCif(encoder, entry.transform);
        if (!entry.copyAllCategories && entry.queryDefinition.filter) encoder.setFilter();
        perf.end('encode');

        const stats: Stats = {
            structure: structure,
            queryTimeMs: perf.time('query'),
            encodeTimeMs: perf.time('encode'),
            resultSize: result.reduce((n, s) => n + s.elementCount, 0)
        };

        encoder.writeCategory(_model_server_stats, stats);
        ConsoleLogger.logId(entry.job.id, 'Query', `Written ${entry.key}/${entry.queryDefinition.name}.`);
        return encoder;
    } catch (e) {
        ConsoleLogger.errorId(entry.job.id, e);
        doError(entry, encoder, e, metaWritten);
    } finally {
        encoder.binaryEncodingProvider = void 0;
    }
}

function getEncodingProvider(structure: StructureWrapper) {
    if (!structure.isBinary) return void 0;
    return CifWriter.createEncodingProviderFromCifFrame(structure.cifFrame);
}

/** Writes the error, and the result and params categories unless the data block has them already (`metaWritten`). */
function doError(entry: JobEntry, encoder: CifWriter.Encoder<any>, e: any, metaWritten = false) {
    if (!metaWritten) {
        encoder.writeCategory(_model_server_result, entry);
        encoder.writeCategory(_model_server_params, entry);
    }
    encoder.writeCategory(_model_server_error, '' + e);
}

const maxTime = Config.queryTimeoutMs;
export function abortingObserver(p: Progress) {
    if (now() - p.root.progress.startedTime > maxTime) {
        p.requestAbort(`Exceeded maximum allowed time for a query (${maxTime}ms)`);
    }
}

function string<T>(name: string, str: (data: T, i: number) => string, isSpecified?: (data: T) => boolean): CifField<number, T> {
    if (isSpecified) {
        return CifField.str(name, (i, d) => str(d, i), { valueKind: (i, d) => isSpecified(d) ? Column.ValueKinds.Present : Column.ValueKinds.NotPresent });
    }
    return CifField.str(name, (i, d) => str(d, i));
}

function int32<T>(name: string, value: (data: T) => number): CifField<number, T> {
    return CifField.int(name, (i, d) => value(d));
}

const _model_server_result_fields: CifField<any, JobEntry>[] = [
    string<JobEntry>('job_id', ctx => '' + ctx.job.id),
    string<JobEntry>('datetime_utc', ctx => ctx.job.datetime_utc),
    string<JobEntry>('server_version', ctx => VERSION),
    string<JobEntry>('query_name', ctx => ctx.queryDefinition.name),
    string<JobEntry>('source_id', ctx => ctx.sourceId),
    string<JobEntry>('entry_id', ctx => ctx.entryId),
];

const _model_server_params_fields: CifField<number, string[]>[] = [
    string<string[]>('name', (ctx, i) => ctx[i][0]),
    string<string[]>('value', (ctx, i) => ctx[i][1])
];

const _model_server_error_fields: CifField<number, string>[] = [
    string<string>('message', (ctx, i) => ctx)
];

const _model_server_stats_fields: CifField<number, Stats>[] = [
    int32<Stats>('io_time_ms', ctx => ctx.structure.info.readTime | 0),
    int32<Stats>('parse_time_ms', ctx => ctx.structure.info.parseTime | 0),
    // int32<Stats>('attach_props_time_ms', ctx => ctx.structure.info.attachPropsTime | 0),
    int32<Stats>('create_model_time_ms', ctx => ctx.structure.info.createModelTime | 0),
    int32<Stats>('query_time_ms', ctx => ctx.queryTimeMs | 0),
    int32<Stats>('encode_time_ms', ctx => ctx.encodeTimeMs | 0),
    int32<Stats>('element_count', ctx => ctx.resultSize | 0),
];

const _model_server_result: CifWriter.Category<JobEntry> = {
    name: 'model_server_result',
    instance: (job) => CifWriter.categoryInstance(_model_server_result_fields, { data: job, rowCount: 1 })
};

const _model_server_error: CifWriter.Category<string> = {
    name: 'model_server_error',
    instance: (message) => CifWriter.categoryInstance(_model_server_error_fields, { data: message, rowCount: 1 })
};

const _model_server_params: CifWriter.Category<JobEntry> = {
    name: 'model_server_params',
    instance(job) {
        const params: string[][] = [];
        for (const k of Object.keys(job.normalizedParams)) {
            params.push([k, JSON.stringify(job.normalizedParams[k])]);
        }
        return CifWriter.categoryInstance(_model_server_params_fields, { data: params, rowCount: params.length });
    }
};

const _model_server_stats: CifWriter.Category<Stats> = {
    name: 'model_server_stats',
    instance: (stats) => CifWriter.categoryInstance(_model_server_stats_fields, { data: stats, rowCount: 1 })
};