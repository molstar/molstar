/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Jose Duarte <jose.duarte@rcsb.org>
 */

import { applyIdNormalization, isExtendedPdbId, isLegacyPdbId, parseIdNormalizations, toExtendedPdbId, toLegacyPdbId } from '../normalize-id';

describe('PDB ids', () => {
    describe('PDB id recognition', () => {
        it('recognizes legacy ids', () => {
            for (const id of ['1abc', '1ABC', '9zzz', '1a2b']) expect(isLegacyPdbId(id)).toBe(true);
            for (const id of ['0abc', 'abcd', '1ab', '1abcd', '1ab_', 'pdb_00001abc', '']) expect(isLegacyPdbId(id)).toBe(false);
        });

        it('recognizes extended ids', () => {
            for (const id of ['pdb_00001abc', 'PDB_00001ABC', 'pdb_00012abc']) expect(isExtendedPdbId(id)).toBe(true);
            for (const id of ['pdb_1abc', 'pdb_0001abc', 'pdb_000001abc', 'pdb-00001abc', 'xpdb_00001abc', '1abc', 'emd-1234']) expect(isExtendedPdbId(id)).toBe(false);
        });
    });

    describe('conversion', () => {
        it('converts legacy to extended', () => {
            expect(toExtendedPdbId('1ABC')).toBe('pdb_00001abc');
            expect(toExtendedPdbId('1cbs')).toBe('pdb_00001cbs');
            expect(toExtendedPdbId('PDB_00001CBS')).toBe('pdb_00001cbs');
            expect(toExtendedPdbId('pdb_00012abc')).toBe('pdb_00012abc');
            expect(toExtendedPdbId('emd-1234')).toBeUndefined();
        });

        it('converts extended to legacy only for the 4-character era', () => {
            expect(toLegacyPdbId('pdb_00001abc')).toBe('1abc');
            expect(toLegacyPdbId('PDB_00001ABC')).toBe('1abc');
            expect(toLegacyPdbId('1CBS')).toBe('1cbs');
            expect(toLegacyPdbId('pdb_00012abc')).toBeUndefined();
            expect(toLegacyPdbId('pdb_00000abc')).toBeUndefined();
            expect(toLegacyPdbId('emd-1234')).toBeUndefined();
        });

        it('round-trips', () => {
            for (const id of ['1abc', '4hhb', '9zzz']) expect(toLegacyPdbId(toExtendedPdbId(id)!)).toBe(id);
        });
    });

    describe('applyIdNormalization', () => {
        it('gives the normalized id or undefined', () => {
            expect(applyIdNormalization('1ABC', 'pdb-extended')).toBe('pdb_00001abc');
            expect(applyIdNormalization('PDB_00001ABC', 'pdb-legacy')).toBe('1abc');
            expect(applyIdNormalization('1ABC', undefined)).toBeUndefined();
            expect(applyIdNormalization('EMD-1234', 'pdb-extended')).toBeUndefined();
            expect(applyIdNormalization('pdb_00012abc', 'pdb-legacy')).toBeUndefined();
        });
    });

    describe('parseIdNormalizations', () => {
        it('keys by lowercased type', () => {
            const map = parseIdNormalizations([['X-Ray', 'pdb-extended'], ['pdb-bcif', 'pdb-legacy']]);
            expect(map.get('x-ray')).toBe('pdb-extended');
            expect(map.get('pdb-bcif')).toBe('pdb-legacy');
            expect(parseIdNormalizations(undefined).size).toBe(0);
        });

        it('rejects invalid entries', () => {
            expect(() => parseIdNormalizations([['x-ray', 'pdb-whatever']])).toThrow(/Invalid idNormalization/);
            expect(() => parseIdNormalizations([['x-ray'] as any])).toThrow(/Invalid 'idNormalization' entry/);
            expect(() => parseIdNormalizations('x-ray' as any)).toThrow(/must be an array/);
        });
    });
});
