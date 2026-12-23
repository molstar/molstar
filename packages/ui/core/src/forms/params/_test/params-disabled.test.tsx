/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../params-form.js';
import { ParamsForm } from '../params-form.js';

const flush = () => new Promise((r) => setTimeout(r, 0));

const params = {
  name: PD.Text('A', { label: 'Name' }),
  quality: PD.Select('auto', PD.arrayToOptions(['auto', 'high']), { label: 'Quality' }),
  detail: PD.Group({ level: PD.Numeric(2, {}, { label: 'Level' }) }, { label: 'Detail', isExpanded: true }),
};

function mount(form: ParamsFormModel<any>, changes = false) {
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={form} changes={changes} />, container);
  return container;
}

/** The controls of the row labelled `label` (its field is a block of the label and the controls). */
const controls = (c: HTMLElement, label: string) => {
  const text = [...c.querySelectorAll('span')].find((s) => s.textContent === label && s.id);
  const row = text!.closest('[data-field]')!;
  return [...row.querySelectorAll<HTMLInputElement | HTMLButtonElement>('input, button')].filter(
    (e) => !row.querySelector('.msui-field-label')?.contains(e),
  );
};
const reasonOf = (c: HTMLElement, el: Element) =>
  (el.getAttribute('aria-describedby') ?? '')
    .split(/\s+/)
    .map((id) => document.getElementById(id)?.textContent)
    .join('');

describe('a disabled form or field, with its reason', () => {
  it('disables the controls of one field and says why, readable by assistive tech', async () => {
    const form = new ParamsFormModel(params);
    const container = mount(form);
    await flush();
    expect(controls(container, 'Name')[0].disabled).toBe(false);
    form.disable('name', 'The name is taken from the file.');
    await flush();
    const [input] = controls(container, 'Name');
    expect(input.disabled).toBe(true);
    expect(reasonOf(container, input)).toBe('The name is taken from the file.');
    // The other fields are untouched.
    expect(controls(container, 'Quality')[0].disabled).toBe(false);
    form.disable('name', undefined);
    await flush();
    expect(input.disabled).toBe(false);
    expect(input.hasAttribute('aria-describedby')).toBe(false);
  });

  it('notes where a row’s value is without disabling it', async () => {
    const form = new ParamsFormModel(params);
    const container = mount(form);
    form.note('name', 'Loading…');
    await flush();
    const line = container.querySelector<HTMLElement>('[role="status"]')!;
    expect(line.textContent).toBe('Loading…');
    expect(controls(container, 'Name')[0].disabled).toBe(false);
    form.note('name', undefined);
    await flush();
    expect(line.hidden).toBe(true);
  });

  it('disables every field of the form, reading one reason at its top, and a group’s rows with the group', async () => {
    const form = new ParamsFormModel(params);
    const container = mount(form);
    form.disable('', 'Loading…');
    await flush();
    for (const label of ['Name', 'Quality', 'Level']) {
      const [first] = controls(container, label);
      expect(first.disabled, label).toBe(true);
      expect(reasonOf(container, first), label).toBe('Loading…');
    }
    form.disable('', undefined);
    form.disable('detail', 'Detail follows the quality.');
    await flush();
    expect(controls(container, 'Name')[0].disabled).toBe(false);
    const [level] = controls(container, 'Level');
    expect(level.disabled).toBe(true);
    expect(reasonOf(container, level)).toBe('Detail follows the quality.');
  });

  it('keeps a disabled row from being put back to its default', async () => {
    const form = new ParamsFormModel(params);
    form.set('name', 'B');
    const container = mount(form, true);
    form.disable('name', 'Locked.');
    container.querySelector<HTMLButtonElement>('[aria-label="Use default for Name"]')!.click();
    expect(form.values.value.name).toBe('B');
  });

  it('disables the changed mark of a disabled row and describes it by the reason', async () => {
    const form = new ParamsFormModel(params);
    form.set('name', 'B');
    const container = mount(form, true);
    form.disable('name', 'Locked.');
    await flush();
    const mark = container.querySelector<HTMLButtonElement>('[aria-label="Use default for Name"]')!;
    expect(mark.disabled).toBe(true);
    expect(reasonOf(container, mark)).toBe('Locked.');
    form.disable('name', undefined);
    await flush();
    expect(mark.disabled).toBe(false);
    expect(mark.hasAttribute('aria-describedby')).toBe(false);
  });

  it('disables controls drawn after the row was disabled (a mapped case’s params, a mark that appears)', async () => {
    const mapped = {
      shape: PD.MappedStatic(
        'a',
        {
          a: PD.Group({ x: PD.Numeric(1, {}, { label: 'X' }) }),
          b: PD.Group({ y: PD.Numeric(2, {}, { label: 'Y' }) }),
        },
        { label: 'Shape' },
      ),
      size: PD.Numeric(1, {}, { label: 'Size' }),
    };
    const form = new ParamsFormModel(mapped);
    form.fold('/shape#params').set(true);
    const container = mount(form, true);
    form.disable('shape', 'Shape is fixed.');
    form.disable('size', 'Size is fixed.');
    await flush();
    form.set('shape', { name: 'b', params: { y: 5 } });
    form.set('size', 3);
    await flush();
    await flush();
    const y = controls(container, 'Y')[0];
    expect(y.disabled).toBe(true);
    expect(reasonOf(container, y)).toBe('Shape is fixed.');
    // The size's mark appeared after it was disabled.
    const mark = container.querySelector<HTMLButtonElement>('[aria-label="Use default for Size"]')!;
    expect(mark.disabled).toBe(true);
  });
});
