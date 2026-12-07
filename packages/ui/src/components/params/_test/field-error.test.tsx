/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The params form's field error (visual-language B9): `aria-invalid` and one line under the field.

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { ParamsForm } from '../params-form.js';
import { classes } from '../_generated/params-form.module.css.js';

const flush = () => new Promise((r) => setTimeout(r, 0));

function mount(form: ParamsFormModel<any>) {
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(() => <ParamsForm form={form} />, container);
  return { container, dispose };
}

const params = {
  id: PD.Text('1cbs', { label: 'Entry' }),
  source: PD.Select('archive', [
    ['archive', 'Archive'],
    ['afdb', 'AlphaFold DB'],
  ]),
  view: PD.Group({ radius: PD.Numeric(5, { min: 0, max: 20 }) }, { isFlat: true }),
};

describe('the field error', () => {
  it('marks the control aria-invalid and writes one line under its row, then clears both', async () => {
    const form = new ParamsFormModel(params);
    const { container, dispose } = mount(form);
    const input = container.querySelector('input') as HTMLInputElement;
    expect(input.getAttribute('aria-invalid')).toBeNull();
    expect(container.querySelector(`.${classes.fieldError}`)).toBeNull();

    form.setError('id', 'An id is 4 characters: 1cbs.');
    await flush();
    const line = container.querySelector(`.${classes.fieldError}`) as HTMLElement;
    expect(line.textContent).toBe('An id is 4 characters: 1cbs.');
    expect(line.hidden).toBe(false);
    expect(input.getAttribute('aria-invalid')).toBe('true');
    expect(input.getAttribute('aria-describedby')).toBe(line.id);
    // Under its own row, in its field: the row first, the line next.
    const field = line.parentElement as HTMLElement;
    expect(field.classList.contains(classes.field)).toBe(true);
    expect(field.firstElementChild?.nextElementSibling).toBe(line);
    expect(field.contains(input)).toBe(true);
    // Other fields stay as they were.
    expect(container.querySelectorAll('[aria-invalid="true"]').length).toBe(1);

    form.setError('id', undefined);
    await flush();
    expect(line.hidden).toBe(true);
    expect(input.getAttribute('aria-invalid')).toBeNull();
    expect(input.getAttribute('aria-describedby')).toBeNull();
    expect(form.errors.value).toEqual({});
    dispose();
    container.remove();
  });

  it('works for a select and for a field inside a group, by its path', async () => {
    const form = new ParamsFormModel(params);
    const { container, dispose } = mount(form);
    form.setError('source', 'AlphaFold DB has no 1cbs.');
    form.setError('view/radius', 'At most 20 Å.');
    await flush();
    // Every control its label names (a number: its slider and its field), in the two fields only.
    const invalid = [...container.querySelectorAll('[aria-invalid="true"]')];
    const owners = new Set(
      invalid.map((c) => c.closest(`.${classes.field}`)?.querySelector(`.${classes.fieldError}`)?.textContent),
    );
    expect([...owners]).toEqual(['AlphaFold DB has no 1cbs.', 'At most 20 Å.']);
    const lines = [...container.querySelectorAll(`.${classes.fieldError}`)].map((l) => l.textContent);
    expect(lines).toEqual(['AlphaFold DB has no 1cbs.', 'At most 20 Å.']);
    dispose();
    container.remove();
  });

  it('a form with no errors makes no error lines (nothing added to every row)', async () => {
    const form = new ParamsFormModel(params);
    const { container, dispose } = mount(form);
    form.setError('id', '');
    await flush();
    expect(container.querySelector(`.${classes.fieldError}`)).toBeNull();
    expect(form.errors.value).toEqual({});
    dispose();
    container.remove();
  });

  it('a control drawn again after the error was set is marked too', async () => {
    const form = new ParamsFormModel(params);
    const { container, dispose } = mount(form);
    form.setError('id', 'Not an id.');
    await flush();
    const input = container.querySelector('input') as HTMLInputElement;
    const field = input.closest(`.${classes.field}`) as HTMLElement;
    // A redraw (a choice's params, a list's item): a new control named by the same label, in the field.
    const redrawn = document.createElement('input');
    redrawn.setAttribute('aria-labelledby', input.getAttribute('aria-labelledby')!);
    input.replaceWith(redrawn);
    await flush();
    expect(redrawn.getAttribute('aria-invalid')).toBe('true');
    expect(redrawn.getAttribute('aria-describedby')).toBe(field.querySelector(`.${classes.fieldError}`)!.id);
    // Cleared: unmarked, and nothing watches the field any more.
    form.setError('id', undefined);
    await flush();
    expect(redrawn.getAttribute('aria-invalid')).toBeNull();
    const later = document.createElement('input');
    later.setAttribute('aria-labelledby', input.getAttribute('aria-labelledby')!);
    redrawn.replaceWith(later);
    await flush();
    expect(later.getAttribute('aria-invalid')).toBeNull();
    dispose();
    container.remove();
  });
});
