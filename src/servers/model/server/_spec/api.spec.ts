/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import { getQueryByName, normalizeJsonQueryParams, normalizeRestQueryParams, type QueryName } from '../api';
import { HttpError } from '../errors';

function normalize(query: QueryName, params: unknown) {
    return normalizeJsonQueryParams(getQueryByName(query), params);
}

function status(f: () => unknown) {
    try {
        f();
    } catch (e) {
        return e instanceof HttpError ? e.status : 500;
    }
    return 200;
}

const rea = { label_comp_id: 'REA' };

describe('model server JSON query params', () => {
    it('gives absent params their defaults', () => {
        expect(normalize('residueSurroundings', { atom_site: rea })).toEqual({ atom_site: rea, radius: 5 });
        expect(normalize('surroundingLigands', { atom_site: rea, radius: null })).toEqual({
            atom_site: rea,
            radius: 5,
            omit_water: false,
        });
        expect(normalize('assembly', undefined)).toEqual({ name: '1' });
        expect(normalize('assembly', { name: '' })).toEqual({ name: '1' });
        expect(normalize('full', undefined)).toEqual({});
        // no default: absent stays absent
        expect(normalize('residueInteraction', { atom_site: rea, assembly_name: '' })).toEqual({
            atom_site: rea,
            radius: 5,
        });
    });

    it('validates as the REST params are', () => {
        expect(status(() => normalize('residueSurroundings', { atom_site: rea, radius: 50 }))).toBe(400);
        expect(status(() => normalize('symmetryMates', { radius: 0.5 }))).toBe(400);
        expect(status(() => normalize('symmetryMates', { radius: 10 }))).toBe(200);
    });

    it('reads strings as the REST params are, and refuses values of another type', () => {
        expect(normalize('symmetryMates', { radius: ' 3.5 ' })).toEqual({ radius: 3.5 });
        expect(normalize('surroundingLigands', { omit_water: 'true' }).omit_water).toBe(true);
        expect(normalize('surroundingLigands', { omit_water: 'false' }).omit_water).toBe(false);
        expect(normalize('assembly', { name: 2 })).toEqual({ name: '2' });
        expect(normalize('ligand', { atom_site: JSON.stringify(rea) })).toEqual({ atom_site: rea });
        expect(normalize('atoms', { atom_site: [rea, { label_asym_id: 'A' }] }).atom_site).toEqual([
            rea,
            { label_asym_id: 'A' },
        ]);

        expect(status(() => normalize('symmetryMates', { radius: 'abc' }))).toBe(400);
        expect(status(() => normalize('symmetryMates', { radius: ' ' }))).toBe(400);
        expect(status(() => normalize('symmetryMates', { radius: [5] }))).toBe(400);
        expect(status(() => normalize('surroundingLigands', { omit_water: {} }))).toBe(400);
        expect(status(() => normalize('assembly', { name: { id: 1 } }))).toBe(400);
        expect(status(() => normalize('ligand', { atom_site: 5 }))).toBe(400);
        expect(status(() => normalize('ligand', { atom_site: '{' }))).toBe(400);
        expect(status(() => normalize('atoms', { atom_site: [rea, 'A'] }))).toBe(400);
        expect(status(() => normalize('full', 'x'))).toBe(400);
        expect(status(() => normalize('full', []))).toBe(400);
    });

    it('keeps params the query does not define', () => {
        expect(normalize('full', { extra: 1 })).toEqual({ extra: 1 });
    });

    it('leaves normalized REST params unchanged', () => {
        const cases: [QueryName, Record<string, string>][] = [
            ['ligand', { label_comp_id: 'REA', auth_seq_id: '200' }],
            ['residueInteraction', { label_comp_id: 'REA', radius: '4', assembly_name: '1' }],
            ['surroundingLigands', { label_asym_id: 'A', omit_water: 'true' }],
            ['symmetryMates', {}],
            ['assembly', { name: '2' }],
        ];
        for (const [query, params] of cases) {
            const rest = normalizeRestQueryParams(getQueryByName(query), params);
            expect({ query, params: normalize(query, rest) }).toEqual({ query, params: rest });
        }
    });
});
