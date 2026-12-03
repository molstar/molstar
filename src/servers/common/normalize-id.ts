/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Jose Duarte <jose.duarte@rcsb.org>
 */

/**
 * How a request `id` is rewritten before it is interpolated into a path template.
 * - `pdb-extended`: legacy 4-character PDB ids become extended ids (`1ABC` -> `pdb_00001abc`).
 * - `pdb-legacy`: extended ids of the 4-character era become legacy ids (`pdb_00001abc` -> `1abc`).
 * Used by the VolumeServer and ModelServer `idNormalization` config props.
 */
export type IdNormalization = 'pdb-extended' | 'pdb-legacy';
export const IdNormalizations: ReadonlyArray<IdNormalization> = ['pdb-extended', 'pdb-legacy'];

export function isIdNormalization(value: unknown): value is IdNormalization {
    return IdNormalizations.indexOf(value as IdNormalization) >= 0;
}

/** Legacy PDB id: a digit 1-9 followed by 3 alphanumeric characters. */
const LegacyPdbIdRegex = /^[1-9][a-z0-9]{3}$/i;
/** Extended PDB id: `pdb_` followed by 8 alphanumeric characters. */
const ExtendedPdbIdRegex = /^pdb_[a-z0-9]{8}$/i;
/** Prefix shared by all extended ids that have a legacy equivalent. */
const ExtendedLegacyPrefix = 'pdb_0000';

export function isLegacyPdbId(id: string) {
    return LegacyPdbIdRegex.test(id);
}

export function isExtendedPdbId(id: string) {
    return ExtendedPdbIdRegex.test(id);
}

/** `1ABC` -> `pdb_00001abc`; an extended id is lowercased; anything else gives `undefined`. */
export function toExtendedPdbId(id: string): string | undefined {
    if (isExtendedPdbId(id)) return id.toLowerCase();
    if (isLegacyPdbId(id)) return `${ExtendedLegacyPrefix}${id.toLowerCase()}`;
    return void 0;
}

/** `pdb_00001ABC` -> `1abc`; a legacy id is lowercased; an extended id without a legacy equivalent or anything else gives `undefined`. */
export function toLegacyPdbId(id: string): string | undefined {
    if (isLegacyPdbId(id)) return id.toLowerCase();
    if (isExtendedPdbId(id)) {
        const lower = id.toLowerCase();
        if (!lower.startsWith(ExtendedLegacyPrefix)) return void 0;
        const legacy = lower.substring(ExtendedLegacyPrefix.length);
        return isLegacyPdbId(legacy) ? legacy : void 0;
    }
    return void 0;
}

/** The lowercase id `normalization` gives for `id`, or `undefined` when it does not apply (no normalization, or not a PDB id of the expected form). */
export function applyIdNormalization(id: string, normalization: IdNormalization | undefined): string | undefined {
    switch (normalization) {
        case 'pdb-extended': return toExtendedPdbId(id);
        case 'pdb-legacy': return toLegacyPdbId(id);
        default: return void 0;
    }
}

/**
 * Validates `[type, normalization]` pairs and returns them as a map keyed by the lowercased type
 * (a VolumeServer data type or a ModelServer source). Throws on an unknown normalization.
 */
export function parseIdNormalizations(pairs: ReadonlyArray<[string, string]> | undefined, propName = 'idNormalization'): Map<string, IdNormalization> {
    const ret = new Map<string, IdNormalization>();
    if (!pairs) return ret;
    if (!Array.isArray(pairs)) throw new Error(`'${propName}' must be an array of [type, normalization] pairs.`);
    for (const pair of pairs) {
        if (!Array.isArray(pair) || pair.length !== 2 || typeof pair[0] !== 'string') {
            throw new Error(`Invalid '${propName}' entry ${JSON.stringify(pair)}, expected [type, normalization].`);
        }
        const [type, normalization] = pair;
        if (!isIdNormalization(normalization)) {
            throw new Error(`Invalid ${propName} '${normalization}' for type '${type}', expected one of: ${IdNormalizations.join(', ')}.`);
        }
        ret.set(type.toLowerCase(), normalization);
    }
    return ret;
}
