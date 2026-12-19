/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Forms of one section on one pair of columns (styles §5, `FormGroup`): each form a subgrid of the group's columns.
// jsdom lays nothing out: the rules are held as text, the sample as elements.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render, Show } from '../../../dom/index.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { state } from '../../../state.js';
import { Select } from '../../select/select.js';
import { Row } from '../extra-controls.js';
import { FormGroup, NumberField, ParamsForm } from '../params-form.js';

afterEach(() => {
  document.body.innerHTML = '';
});

describe('FormGroup', () => {
  it('an own row’s end is after its value, at the value column’s end, never shrunk; its note still under the value', () => {
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '../_generated/params-form.module.css.ts'));
    const box = document.createElement('div');
    document.body.append(box);
    try {
      render(
        () => (
          <FormGroup>
            <Row head="Width" note="Half at the ends." end={<button type="button" aria-label="Reset" />}>
              <b>2</b>
            </Row>
          </FormGroup>
        ),
        box,
      );
      flush();
      const row = box.querySelector('[data-field]')!;
      expect([...row.children].map((c) => c.textContent)).toEqual(['Width', '2', 'Half at the ends.']);
      const control = row.children[1];
      const end = control.querySelector<HTMLElement>('[data-row-end]')!;
      // after the value, in its column
      expect(control.lastElementChild).toBe(end);
      expect(end.querySelector('[aria-label="Reset"]')).not.toBeNull();
      const style = getComputedStyle(end);
      expect(style.flexShrink).toBe('0');
      expect(style.marginInlineStart).toBe('auto');
      // the end's controls are the row's: the note describes them
      const id = row.children[2].id;
      expect(end.querySelector('button')!.getAttribute('aria-describedby')).toBe(id);
    } finally {
      remove();
    }
  });

  it('an own row in it is on the forms’ inset, its note a line of the row, under the value', () => {
    const box = document.createElement('div');
    document.body.append(box);
    render(
      () => (
        <FormGroup>
          <Row head="Width" note="Half at the ends.">
            <b>2</b>
          </Row>
        </FormGroup>
      ),
      box,
    );
    flush();
    const row = box.querySelector('[data-field]')!;
    // the label, the value, then the note: never in the value's own line
    expect([...row.children].map((c) => c.textContent)).toEqual(['Width', '2', 'Half at the ends.']);
    expect(row.children[2].className).toBe('msui-params-params-form-fieldNote');
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/params-form.module.css.ts'), 'utf8');
    const flat = css.replace(/\s+/g, ' ').replaceAll('msui-params-params-form-', '');
    expect(flat).toContain('& > .row, & > .part > .row { padding-inline: var(--msui-inner); }');
    // in the narrow form every line under a row starts where its value does (measured in `row-columns.browser.ts`)
    expect(flat).toMatch(
      /@container \(width < 220px\) \{ \.field > :is\(\.fieldError, \.fieldNote\), \.row > \.fieldNote \{ grid-column: 1 \/ -1;/,
    );
  });

  it('an own row’s note describes its controls, also one drawn later, beside what they have; not a list one floats', async () => {
    const box = document.createElement('div');
    document.body.append(box);
    const more = state(false);
    const options = ['a', 'b'].map((v) => [v, v] as const);
    const dispose = render(
      () => (
        <Row head="Width" note="Half at the ends.">
          <NumberField value={2} unit="Å" aria-label="Width" onChange={() => {}} />
          <Select options={options} value="a" aria-label="Ends" />
          <Show when={more}>{() => <button type="button" data-later="" />}</Show>
        </Row>
      ),
      box,
    );
    more.set(true);
    box.querySelector<HTMLElement>('[aria-haspopup]')!.click();
    flush();
    await Promise.resolve();
    const id = [...box.querySelectorAll('[id]')].find((e) => e.textContent === 'Half at the ends.')!.id;
    const of = (s: string) => box.querySelector(s)!.getAttribute('aria-describedby')?.split(' ');
    expect(of('input')).toEqual([expect.stringMatching(/number-unit/), id]);
    expect([of('[aria-haspopup]'), of('[data-later]')]).toEqual([[id], [id]]);
    expect(of('[role="option"]')).toBeUndefined();
    dispose();
  });

  it('holds the forms as its direct children; its CSS makes them subgrids of its two columns', () => {
    const box = document.createElement('div');
    document.body.append(box);
    const a = new ParamsFormModel({ ambient: PD.Numeric(0.4) }, { ambient: 0.4 });
    const b = new ParamsFormModel({ exposureOfTheScene: PD.Numeric(1) }, { exposureOfTheScene: 1 });
    render(
      () => (
        <FormGroup>
          <ParamsForm form={a} />
          <ParamsForm form={b} />
        </FormGroup>
      ),
      box,
    );
    flush();
    const group = box.firstElementChild!;
    expect(group.className).toBe('msui-params-params-form-group');
    expect([...group.children].map((c) => c.className)).toEqual([
      'msui-params-params-form-form',
      'msui-params-params-form-form',
    ]);
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/params-form.module.css.ts'), 'utf8');
    const at = css.indexOf('.msui-params-params-form-group {');
    const rule = css.slice(at, css.indexOf('\n}', at));
    expect(rule).toContain('grid-template-columns: fit-content(50%) minmax(0, 1fr)');
    const flat = rule.replace(/\s+/g, ' ');
    // the group is the forms' size container; a form in it is none, or its subgrid would be laid out alone (Chrome:
    // every label over its value)
    expect(flat).toContain('container-type: inline-size');
    // a form in the group or in a part of it (`FormGroupSection`) is a subgrid with no containment of its own
    const form = flat.slice(flat.indexOf('& > .msui-params-params-form-form,'));
    const forms = form.slice(0, form.indexOf('}'));
    expect(forms).toContain('& > .msui-params-params-form-part > .msui-params-params-form-form {');
    expect(forms).toContain('container-type: normal');
    expect(forms).toContain('grid-template-columns: subgrid');
    // a part is on the group's columns too, any child of it across both
    const part = flat.slice(flat.indexOf('& > .msui-params-params-form-part {'));
    expect(part).toContain('grid-template-columns: subgrid');
    expect(part).toContain('& > * { grid-column: 1 / -1; }');
  });
});
