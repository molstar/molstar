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
import { ParamsFormModel } from '../../../forms/params-form.js';
import { ParamsForm } from '../params-form.js';

const flush = () => new Promise((r) => setTimeout(r, 0));

const params = {
  name: PD.Text('A', {}, { label: 'Name' }),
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
    (e) => !row.querySelector('.msui-params-params-form-label')?.contains(e),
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
});
