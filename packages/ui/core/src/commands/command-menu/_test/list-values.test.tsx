/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, describe, expect, it } from 'vitest';
import type { CommandDefinition } from '../../types.js';
import { sampleManager } from '../_stories/sample.js';
import { manager, mount } from './fixture.js';

// A command's values as rows (commands §5.6): `listValues` names a select param; the search lists a row per value.

afterEach(() => {
  document.body.innerHTML = '';
});

const place = (listValues?: string, extra: Partial<CommandDefinition<object>> = {}): CommandDefinition<object> => ({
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
  ...extra,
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
    const r = m.open('view.place', { preset: hit!.preset!.id });
    if (r.kind !== 'form') throw new Error('expected a form');
    expect(r.invocation.state.value.values).toMatchObject({ where: 'below' });
  });

  it('a bare value finds nothing: its row comes with the command’s words only', () => {
    const m = manager([place('where')]);
    expect(m.query('below').matches.some((x) => x.preset)).toBe(false);
    expect(m.query('place below').matches.some((x) => x.preset)).toBe(true);
  });

  it('lists no row for a value an own preset covers, and its ids never collide with an own preset’s', () => {
    const own = { id: 'where=below', title: 'underneath', values: { where: 'below' } };
    const m = manager([place('where', { presets: () => [own] })]);
    const rows = m.query('place').matches.filter((x) => x.preset);
    const ids = rows.map((x) => x.preset!.id);
    // 'below' is the own preset's alone; 'beside' is the listed value
    expect(ids.filter((i) => i === 'where=below')).toHaveLength(0);
    const m2 = manager([
      place('where', { presets: () => [{ id: 'where=beside', title: 'next to', values: { where: 'x' } }] }),
    ]);
    const all = m2.query('place beside').matches.filter((x) => x.preset);
    expect(new Set(all.map((x) => x.preset!.id)).size).toBe(all.length);
    expect(m2.open('view.place', { preset: 'where=beside' }).kind).toBe('form');
  });

  it('reads the options once per context, not per query', () => {
    let reads = 0;
    const m = manager([
      place('where', {
        params: () => {
          reads++;
          return { where: PD.Select('beside', [['beside', 'Beside']]) };
        },
      }),
    ]);
    m.query('place');
    m.query('place b');
    m.query('place be');
    expect(reads).toBe(1);
  });

  it('a row runs the command with its value when nothing required is left, else opens its form with it', async () => {
    const ran: unknown[] = [];
    const only = place('where', {
      params: () => ({
        where: PD.Select('beside', [
          ['beside', 'Beside'],
          ['below', 'Below'],
        ]),
      }),
      run: (v: any) => {
        ran.push(v.where);
        return {};
      },
    });
    const m = manager([only]);
    const t = mount({ manager: m });
    t.type('place below');
    const row = t.options().find((r) => r.textContent?.includes('Place · Below'))!;
    row.click();
    await new Promise((r) => setTimeout(r, 0));
    expect(ran).toEqual(['below']);
    t.dispose();
    // a required field left: the form opens with the value
    const needs = place('where', {
      params: () => ({
        where: PD.Select('beside', [['below', 'Below']]),
        name: PD.Text(''),
      }),
      fields: {},
      run: (v: any) => {
        ran.push(v.name);
        return {};
      },
    });
    const m2 = manager([needs]);
    const r = m2.open('view.place', {
      preset: m2.query('place below').matches.find((x) => x.preset)!.preset!.id,
    });
    expect(r.kind === 'form' && r.invocation.values()).toMatchObject({ where: 'below' });
    expect(ran).toEqual(['below']);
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

  it('the ValuesAsRows story’s sample: its values read as real ones', () => {
    const t = mount({ manager: sampleManager({ loaded: true }).manager });
    t.type('download sample archive');
    const rows = t.rows().filter((r) => r.includes('Download sample ·'));
    expect(rows.some((r) => r.includes('Download sample · Main archive'))).toBe(true);
    t.type('download sample mirror');
    expect(t.rows().some((r) => r.includes('Download sample · Mirror'))).toBe(true);
    // no word said twice, none misspelt
    for (const r of [...rows, ...t.rows()]) expect(r).not.toMatch(/Archive Archive|Archivee/);
    t.dispose();
  });
});
