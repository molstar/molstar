/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../params-form.js';
import { fieldNamed } from './named.js';
import { ParamsForm } from '../params-form.js';

const params = {
  theme: PD.Select('strand-id', [
    ['strand-id', 'Strand ID'],
    ['map', 'Map'],
    ['confidence', 'confidence'],
  ]),
  shape: PD.MappedStatic('ball', { ball: PD.Group({}), sheet: PD.Group({}) }, { label: 'Shape' }),
};

function listed(props: Partial<Parameters<typeof ParamsForm>[0]>, label: string) {
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={new ParamsFormModel(params)} {...props} />, container);
  fieldNamed(container, label)!.click();
  return {
    container,
    options: [...container.querySelectorAll('[role=listbox] [role=option]')].map((o) => o.textContent?.trim()),
  };
}

describe("a select's choices with their own `when`", () => {
  it('lists the choices that apply, and not the others, for a select and a choice', () => {
    // Map and confidence need a model from Predictor; the sheet shape needs a body.
    const choiceWhen = (path: string, [value]: PD.SelectOption<any>) =>
      path === 'theme' ? value === 'strand-id' : value !== 'sheet';
    expect(listed({ choiceWhen }, 'Theme').options).toEqual(['Strand ID']);
    expect(listed({ choiceWhen }, 'Shape').options).toEqual(['Ball']);
  });

  it('names the current choice on the field even where it no longer applies', () => {
    const { container } = listed({ choiceWhen: (_, [value]) => value !== 'strand-id' }, 'Theme');
    expect(fieldNamed(container, 'Theme')!.textContent).toContain('Strand ID');
    expect([...container.querySelectorAll('[role=option]')].map((o) => o.textContent?.trim())).toEqual([
      'Map',
      'confidence',
    ]);
  });

  it('lists every choice when none has a `when`', () => {
    expect(listed({}, 'Theme').options).toEqual(['Strand ID', 'Map', 'confidence']);
    expect(listed({ choiceWhen: () => true }, 'Theme').options).toEqual(['Strand ID', 'Map', 'confidence']);
  });

  it('draws no row for a select, a choice or a conditioned param none of whose choices applies', () => {
    const container = document.createElement('div');
    document.body.append(container);
    const form = new ParamsFormModel({ ...params, name: PD.Text('x', { label: 'Name' }) });
    render(() => <ParamsForm form={form} choiceWhen={() => false} />, container);
    expect(fieldNamed(container, 'Theme')).toBeNull();
    expect(fieldNamed(container, 'Shape')).toBeNull();
    // The rest of the form is drawn.
    expect(container.querySelector('input')).not.toBeNull();
    expect(container.textContent).not.toContain('Theme');
  });
});

describe("a select's unavailable choices (`ParamsFormModel.disableChoices`)", () => {
  it('lists them greyed with their reason, for a select and a choice; a press picks nothing', () => {
    const container = document.createElement('div');
    document.body.append(container);
    const form = new ParamsFormModel(params);
    form.disableChoices('theme', new Map([['map', 'Needs a model from Predictor']]));
    form.disableChoices('shape', new Map([['sheet', 'Needs a body']]));
    render(() => <ParamsForm form={form} />, container);
    const option = (label: string) =>
      [...container.querySelectorAll<HTMLElement>('[role=listbox] [role=option]')].find((o) =>
        o.textContent?.startsWith(label),
      )!;
    fieldNamed(container, 'Theme')!.click();
    expect(option('Map').getAttribute('aria-disabled')).toBe('true');
    expect(option('Map').getAttribute('data-tip')).toBe('Needs a model from Predictor');
    expect(option('confidence').hasAttribute('aria-disabled')).toBe(false);
    option('Map').click();
    expect(form.values.value.theme).toBe('strand-id');
    option('confidence').click();
    expect(form.values.value.theme).toBe('confidence');
    fieldNamed(container, 'Shape')!.click();
    expect(option('Sheet').getAttribute('data-tip')).toBe('Needs a body');
    // Cleared: every choice can be picked again.
    form.disableChoices('shape', undefined);
    expect(form.choicesDisabled('shape').value?.get('sheet')).toBeUndefined();
    expect(form.choicesDisabled('theme').value?.get('map')).toBe('Needs a model from Predictor');
  });

  it('follows `disableChoices` while the list is open', () => {
    const container = document.createElement('div');
    document.body.append(container);
    const form = new ParamsFormModel(params);
    render(() => <ParamsForm form={form} />, container);
    fieldNamed(container, 'Theme')!.click();
    const map = () =>
      [...container.querySelectorAll<HTMLElement>('[role=listbox] [role=option]')].find((o) =>
        o.textContent?.startsWith('Map'),
      )!;
    expect(map().hasAttribute('aria-disabled')).toBe(false);
    form.disableChoices('theme', new Map([['map', 'Needs a model from Predictor']]));
    flush();
    expect(map().getAttribute('aria-disabled')).toBe('true');
    form.disableChoices('theme', undefined);
    flush();
    expect(map().hasAttribute('aria-disabled')).toBe(false);
  });
});
