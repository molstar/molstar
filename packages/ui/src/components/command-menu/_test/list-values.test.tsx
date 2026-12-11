/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, describe, expect, it } from 'vitest';
import type { CommandDefinition } from '../../../commands/types.js';
import { manager, mount } from './fixture.js';

// A command's values as rows (commands §5.6): `listValues` names a select param; the search lists a row per value.

afterEach(() => {
  document.body.innerHTML = '';
});

const place = (listValues?: string): CommandDefinition<object> => ({
  id: 'view.place',
  title: 'Place…',
  category: 'View',
  params: () => ({
    where: PD.Select('beside', [
      ['beside', 'Beside'],
      ['below', 'Below'],
    ]),
    gap: PD.Numeric(2),
  }),
  ...(listValues ? { listValues } : {}),
  run: () => ({}),
});

describe('listValues', () => {
  it('lists a row per value of the select, "<command> · <value>", beside the command’s own row', () => {
    const m = manager([place('where')]);
    const t = mount({ manager: m });
    t.type('place');
    const rows = t.rows();
    expect(rows.some((r) => r.includes('Place…') && !r.includes('·'))).toBe(true);
    t.type('place below');
    expect(t.rows().some((r) => r.includes('Place · Below'))).toBe(true);
    t.type('place beside');
    expect(t.rows().some((r) => r.includes('Place · Beside'))).toBe(true);
    t.dispose();
  });

  it('a row opens the command with its value', () => {
    const m = manager([place('where')]);
    const hit = m.query('place below').matches.find((x) => x.preset);
    expect(hit?.preset?.id).toBe('where=below');
    const r = m.open('view.place', undefined, 'where=below');
    if (r.kind !== 'form') throw new Error('expected a form');
    expect(r.invocation.state.value.values).toMatchObject({ where: 'below' });
  });

  it('lists nothing without it, or for a param that is not a select', () => {
    expect(
      manager([place()])
        .query('place below')
        .matches.some((x) => x.preset),
    ).toBe(false);
    expect(
      manager([place('gap')])
        .query('place gap')
        .matches.some((x) => x.preset),
    ).toBe(false);
  });
});
