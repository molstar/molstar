/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import { VERSION } from '../version';
import { QueryParamInfo, QueryParamType, QueryDefinition, CommonQueryParamsInfo, Encodings, QueryList } from './api';
import { ModelServerConfig as ServerConfig } from '../config';
import { MultipleQuerySpec } from './api-web-multiple';

export const shortcutIconLink = `<link rel='shortcut icon' href='data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAACAAAAAgCAMAAABEpIrGAAAABGdBTUEAALGPC/xhBQAAAAFzUkdCAK7OHOkAAAAnUExURQAAAMIrHrspHr0oH7soILonHrwqH7onILsoHrsoH7soH7woILwpIKgVokoAAAAMdFJOUwAQHzNxWmBHS5XO6jdtAmoAAACZSURBVDjLxZNRCsQgDAVNXmwb9f7nXZEaLRgXloXOhwQdjMYYwpOLw55fBT46KhbOKhmRR2zLcFJQj8UR+HxFgArIF5BKJbEncC6NDEdI5SatBRSDJwGAoiFDONrEJXWYhGMIcRJGCrb1TOtDahfUuQXd10jkFYq0ViIrbUpNcVT6redeC1+b9tH2WLR93Sx2VCzkv/7NjfABxjQHksGB7lAAAAAASUVORK5CYII=' />`;

export function getApiSchema() {
    return {
        openapi: '3.0.0',
        info: {
            version: VERSION,
            title: 'ModelServer',
            description: 'The ModelServer is a service for accessing subsets of macromolecular model data.',
        },
        tags: [
            {
                name: 'General',
            }
        ],
        paths: getPaths(),
        components: {
            parameters: {
                id: {
                    name: 'id',
                    in: 'path',
                    description: 'Id of the entry (i.e. 1tqn).',
                    required: true,
                    schema: {
                        type: 'string',
                    },
                    style: 'simple'
                },
            }
        }
    };
}

function getPaths() {
    const ret: any = {};
    for (const { name, definition } of QueryList) {
        ret[`${ServerConfig.apiPrefix}/v1/{id}/${name}`] = getQueryInfo(definition);
    }

    const queryManySummary =
        'Executes multiple queries at the same time and writes them as separate data blocks, or as the files of a tar.gz archive (asTarGz).';
    const queryManyExample: MultipleQuerySpec = {
        queries: [
            { entryId: '1cbs', query: 'residueInteraction', params: { atom_site: [{ label_comp_id: 'REA' }], radius: 5 } },
            { entryId: '1tqn', query: 'full', copy_all_categories: true }
        ],
        encoding: 'cif',
        asTarGz: false
    };
    const ligandsExample: MultipleQuerySpec = {
        // the four HEM instances of 4hhb, by label_asym_id
        queries: ['E', 'G', 'H', 'J'].map((asym) => ({
            entryId: '4hhb',
            query: 'ligand',
            params: { atom_site: { label_asym_id: asym, label_comp_id: 'HEM' } },
            filename: `4hhb_HEM_${asym}.sdf`,
        })),
        encoding: 'sdf',
        asTarGz: true,
        filename: '4hhb_ligands',
    };
    const specSchema = {
        type: 'object',
        required: ['queries'],
        properties: {
            queries: {
                type: 'array',
                minItems: 1,
                maxItems: ServerConfig.maxQueryManyQueries,
                items: {
                    type: 'object',
                    required: ['entryId', 'query'],
                    properties: {
                        entryId: { type: 'string' },
                        query: { type: 'string', enum: QueryList.map((q) => q.name) },
                        params: { type: 'object', description: `The query's JSON parameters, as in the body of its POST.` },
                        data_source: { type: 'string' },
                        model_nums: { type: 'array', items: { type: 'integer' } },
                        copy_all_categories: { type: 'boolean', default: false },
                        filename: {
                            type: 'string',
                            description:
                                "The name of the query's file in the archive (asTarGz): reduced to A-Z a-z 0-9 . _ -, given the encoding's extension and made unique. Default: <n>_<entry>_<query>.<encoding>.",
                        },
                    },
                },
            },
            encoding: {
                type: 'string',
                enum: [...Encodings],
                default: 'cif',
                description: `One for all the queries; 'sdf', 'mol' and 'mol2' for 'ligand' queries only. Without asTarGz, an sdf or mol2 file has a record per query, a mol file one molecule.`,
            },
            asTarGz: { type: 'boolean', default: false, description: 'One file per query, in a tar.gz archive.' },
            download: { type: 'boolean', default: false },
            filename: {
                type: 'string',
                description: `The name of the result, forces the download; an archive's gets '.tar.gz' unless it ends so.`,
            },
        },
    };
    const queryManyResponses = {
        200: {
            description: 'Separate data blocks with the results, or a tar.gz archive with a file per query (asTarGz)',
            content: {
                'text/plain': {},
                'application/octet-stream': {},
                'application/tar+gzip': {},
            },
        },
        400: { description: 'An invalid spec' },
        503: { description: 'The server is busy (see Retry-After) or shutting down' },
    };
    ret[`${ServerConfig.apiPrefix}/v1/query-many`] = {
        get: {
            tags: ['General'],
            summary: queryManySummary,
            operationId: 'query-many',
            parameters: [{
                name: 'query',
                in: 'query',
                description: 'URI encoded JSON object with the query definition (the same as the body of the POST).',
                required: true,
                schema: {
                    type: 'string',
                },
                example: JSON.stringify(queryManyExample),
                style: 'simple'
            }],
            responses: queryManyResponses
        },
        post: {
            tags: ['General'],
            summary: queryManySummary,
            operationId: 'query-many-post',
            parameters: [],
            requestBody: {
                content: {
                    'application/json': {
                        schema: specSchema,
                        examples: {
                            blocks: { summary: 'Data blocks', value: queryManyExample },
                            ligands: { summary: 'The instances of a ligand, as SDF files in a tar.gz', value: ligandsExample },
                        }
                    }
                }
            },
            responses: queryManyResponses
        }
    };

    return ret;
}

function getQueryInfo(def: QueryDefinition) {
    const jsonExample: any = {};
    def.jsonParams.forEach(p => {
        if (!p.exampleValues || !p.exampleValues.length) return;
        jsonExample[p.name] = p.exampleValues[0];
    });

    return {
        get: {
            tags: ['General'],
            summary: def.description,
            operationId: def.name,
            parameters: [
                { $ref: '#/components/parameters/id' },
                ...def.restParams.map(getParamInfo),
                ...CommonQueryParamsInfo.map(getParamInfo)
            ],
            responses: {
                200: {
                    description: def.description,
                    content: {
                        'text/plain': {},
                        'application/octet-stream': {},
                    }
                }
            }
        },
        post: {
            tags: ['General'],
            summary: def.description,
            operationId: def.name + '-post',
            parameters: [
                { $ref: '#/components/parameters/id' },
                ...CommonQueryParamsInfo.map(getParamInfo)
            ],
            requestBody: {
                content: {
                    'application/json': {
                        schema: { type: 'object' },
                        example: jsonExample
                    }
                }
            },
            responses: {
                200: {
                    description: def.description,
                    content: {
                        'text/plain': {},
                        'application/octet-stream': {},
                    }
                }
            }
        }
    };
}

function getParamInfo(info: QueryParamInfo) {
    return {
        name: info.name,
        in: 'query',
        description: info.description,
        required: !!info.required,
        schema: {
            type: info.type === QueryParamType.String
                ? 'string' : info.type === QueryParamType.Integer
                    ? 'integer'
                    : info.type === QueryParamType.Boolean
                        ? 'boolean'
                        : 'number',
            enum: info.supportedValues ? info.supportedValues : void 0,
            default: info.defaultValue
        },
        style: 'simple'
    };
}