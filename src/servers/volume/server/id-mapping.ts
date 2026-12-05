/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Jose Duarte <jose.duarte@rcsb.org>
 */

import { interpolateIdPath, validateIdPathTemplate } from '../../../mol-util/string';
import { applyIdNormalization, IdNormalization, parseIdNormalizations } from '../../common/normalize-id';

/**
 * Lowercases `id` and applies `normalization`, if any (see `IdNormalization`);
 * ids the normalization does not apply to are only lowercased.
 */
export function normalizeId(id: string, normalization: IdNormalization | undefined): string {
    const lower = id.toLowerCase();
    return applyIdNormalization(lower, normalization) ?? lower;
}

/**
 * Creates the function that maps a request's `type` (source) and `id` to a file path or URL.
 * `type` is case-insensitive; returns `undefined` for a type without an `idMap` entry.
 */
export function createIdToPathMapper(idMap: ReadonlyArray<[string, string]>, idNormalization: ReadonlyArray<[string, string]> = []) {
    const paths = new Map<string, string>();
    for (const [type, path] of idMap) {
        validateIdPathTemplate(path);
        paths.set(type.toLowerCase(), path);
    }

    const normalizations = parseIdNormalizations(idNormalization);

    return (type: string, id: string): string | undefined => {
        const key = type.toLowerCase();
        const path = paths.get(key);
        return path ? interpolateIdPath(path, normalizeId(id, normalizations.get(key))) : void 0;
    };
}
