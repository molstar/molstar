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
import { flush, render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { Row } from '../extra-controls.js';
import { FormGroup, ParamsForm } from '../params-form.js';

afterEach(() => {
  document.body.innerHTML = '';
});

describe('FormGroup', () => {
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
