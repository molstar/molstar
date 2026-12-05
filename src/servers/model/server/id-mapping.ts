/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Jose Duarte <jose.duarte@rcsb.org>
 */

import { interpolateIdPath, validateIdPathTemplate } from '../../../mol-util/string';
import { applyIdNormalization, parseIdNormalizations } from '../../common/normalize-id';

/**
 * Creates the function that maps a request's `source` and `id` to `[path or URL, format]` using `sourceMap`.
 * `source` is case-insensitive; returns `undefined` for a source without a `sourceMap` entry.
 *
 * For a source with an `idNormalization` entry, a PDB id of the expected form is rewritten (and lowercased)
 * before interpolation (see `IdNormalization`); any other id, and every id of other sources, is interpolated as given.
 */
export function createSourceMapper<F extends string>(sourceMap: ReadonlyArray<[string, string] | [string, string, F]>, idNormalization: ReadonlyArray<[string, string]> = []) {
    const entries = new Map<string, { pathTemplate: string, format?: F }>();
    for (const [source, path, format] of sourceMap) {
        validateIdPathTemplate(path);
        entries.set(source.toLowerCase(), { pathTemplate: path, format });
    }

    const normalizations = parseIdNormalizations(idNormalization);

    return (source: string, id: string): [string, F] | undefined => {
        const key = source.toLowerCase();
        const entry = entries.get(key);
        if (!entry) return void 0;
        const normalized = applyIdNormalization(id, normalizations.get(key)) ?? id;
        return [interpolateIdPath(entry.pathTemplate, normalized), entry.format as F];
    };
}
