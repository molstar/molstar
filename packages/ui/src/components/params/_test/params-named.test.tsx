/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color/color';
import { render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { ParamsForm } from '../params-form.js';

/** An element's accessible name as the accname algorithm reads the two attributes the form uses. */
function nameOf(el: Element): string {
  const ids = el.getAttribute('aria-labelledby');
  if (ids)
    return ids
      .split(/\s+/)
      .map((id) => el.ownerDocument.getElementById(id)?.textContent?.trim() ?? '')
      .join(' ')
      .trim();
  return el.getAttribute('aria-label')?.trim() ?? '';
}

const flush = () => new Promise((r) => setTimeout(r, 0));
const Identity = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1] as any;

describe('ParamsForm: every control is named by its row', () => {
  it('names the control of one field of every editor kind by its row label', async () => {
    const labels = {
      flag: 'Flag',
      count: 'Count',
      level: 'Level',
      sized: 'Sized',
      title: 'Title',
      notes: 'Notes',
      source: 'Source',
      upload: 'Upload',
      uploads: 'Uploads',
      link: 'Link',
      point: 'Point',
      span: 'Span',
      mode: 'Mode',
      strands: 'Strands',
      tint: 'Tint',
      ramp: 'Ramp',
      curve: 'Curve',
      matrix: 'Matrix',
      code: 'Code',
      kind: 'Kind',
      onoff: 'Onoff',
      cond: 'Cond',
      items: 'Items',
      shown: 'Shown',
    };
    const form = new ParamsFormModel({
      flag: PD.Boolean(true),
      count: PD.Numeric(3),
      level: PD.Numeric(0.5, { min: 0, max: 1, step: 0.1 }),
      sized: PD.Numeric(2, { min: 0, max: 10, step: 1 }),
      title: PD.Text('t'),
      notes: PD.Text('', { multiline: true }),
      source: PD.Text('x', { placeholder: 'where' }),
      upload: PD.File(),
      uploads: PD.FileList({ multiple: true }),
      link: PD.Url('https://example.org'),
      point: PD.Vec3([0, 0, 0] as any),
      span: PD.Interval([0, 1], { min: 0, max: 1 }),
      mode: PD.Select('a', [
        ['a', 'Alpha'],
        ['b', 'Beta'],
      ] as [string, string][]),
      strands: PD.MultiSelect(['A'], PD.arrayToOptions(['A', 'B'])),
      tint: PD.Color(Color(0xff0000)),
      ramp: PD.ColorList('viridis' as any),
      curve: PD.LineGraph([
        [0, 0],
        [1, 1],
      ] as any),
      matrix: PD.Mat4(Identity),
      code: PD.Script({ language: 'mol-script', expression: '(sel.grain.all)' } as any),
      kind: PD.MappedStatic('x', { x: PD.Group({ inner: PD.Numeric(1) }), y: PD.Group({}) }),
      onoff: PD.MappedStatic('on', { on: PD.Group({ samples: PD.Numeric(32) }), off: PD.Group({}) }),
      cond: PD.Conditioned<any, any, any>(
        'a',
        { a: PD.Text('a'), b: PD.Numeric(1) },
        (v: any) => (typeof v === 'number' ? 'b' : 'a'),
        (_v: any, c: PropertyKey) => (c === 'b' ? 1 : 'a'),
      ),
      items: PD.ObjectList({ name: PD.Text('c') }, (e) => e.name, { defaultValue: [{ name: 'a' }] }),
      shown: PD.Converted(
        (v: number) => v * 2,
        (v: number) => v / 2,
        PD.Numeric(4),
      ),
    } as any);
    const container = document.createElement('div');
    document.body.append(container);
    render(() => <ParamsForm form={form} units={{ level: 'σ', count: 'nm' }} />, container);
    await flush();

    const controls = [
      ...container.querySelectorAll<HTMLElement>(
        'input:not([hidden]), textarea, select, [role=switch], [role=slider], [role=combobox], button',
      ),
    ].filter((c) => !c.hasAttribute('aria-label') || !/^(About|Add|Edit|Remove)/.test(c.getAttribute('aria-label')!));
    expect(controls.length).toBeGreaterThan(20);
    const unnamed = controls.filter((c) => nameOf(c) === '').map((c) => c.outerHTML);
    expect(unnamed).toEqual([]);
    // Every control is named by the label of its own row (the field it sits in): the label its name is made from is in
    // that field, and the name begins with it. Rows nested in a compound control carry a label of their own (a script's
    // expression, a conditioned value's case) and are named by it.
    const field = '.msui-params-params-form-field';
    const heads = Object.values(labels);
    const nested = ['Expression', 'A'];
    const fieldLabel = (f: Element) => f.querySelector('[id^=msui-field]')!.textContent!.trim();
    const wrong: string[] = [];
    for (const c of controls) {
      const f = c.closest(field)!;
      const own = fieldLabel(f);
      const by = c.getAttribute('aria-labelledby')?.split(/\s+/)[0];
      const named = nameOf(c);
      const ownRow = nested.includes(named) || named.startsWith(own);
      const sameField = !by || document.getElementById(by)?.closest(field) === f;
      if (!ownRow || !sameField) wrong.push(`${named} in the row of ${own}`);
    }
    expect(wrong).toEqual([]);
    // The rows are the declared ones, in order.
    const rows = [...container.querySelectorAll(field)].filter((f) => !f.parentElement!.closest(field));
    expect(rows.map(fieldLabel)).toEqual(heads);
    // A slider and its text field are both named by the label, with or without a unit.
    for (const h of ['Level', 'Sized', 'Count'])
      expect(controls.filter((c) => nameOf(c) === h).length, h).toBe(h === 'Count' ? 1 : 2);
    // Every row but an object list's (it has actions: its items' own forms are named when opened) has a control.
    for (const f of [...container.querySelectorAll(field)].filter((x) => fieldLabel(x) !== 'Items'))
      expect(
        controls.some((c) => f.contains(c)),
        fieldLabel(f),
      ).toBe(true);
    container.remove();
  });
});
