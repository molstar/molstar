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
import { fieldNamed } from './named.js';
import { ParamsForm } from '../params-form.js';

const params = {
  theme: PD.Select('chain-id', [
    ['chain-id', 'Chain ID'],
    ['pae', 'PAE'],
    ['plddt', 'pLDDT'],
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
    // PAE and pLDDT need a model from AlphaFold; the sheet shape needs a polymer.
    const choiceWhen = (path: string, [value]: PD.SelectOption<any>) =>
      path === 'theme' ? value === 'chain-id' : value !== 'sheet';
    expect(listed({ choiceWhen }, 'Theme').options).toEqual(['Chain ID']);
    expect(listed({ choiceWhen }, 'Shape').options).toEqual(['Ball']);
  });

  it('names the current choice on the field even where it no longer applies', () => {
    const { container } = listed({ choiceWhen: (_, [value]) => value !== 'chain-id' }, 'Theme');
    expect(fieldNamed(container, 'Theme')!.textContent).toContain('Chain ID');
    expect([...container.querySelectorAll('[role=option]')].map((o) => o.textContent?.trim())).toEqual([
      'PAE',
      'pLDDT',
    ]);
  });

  it('lists every choice when none has a `when`', () => {
    expect(listed({}, 'Theme').options).toEqual(['Chain ID', 'PAE', 'pLDDT']);
    expect(listed({ choiceWhen: () => true }, 'Theme').options).toEqual(['Chain ID', 'PAE', 'pLDDT']);
  });

  it('draws no row for a select, a choice or a conditioned param none of whose choices applies', () => {
    const container = document.createElement('div');
    document.body.append(container);
    const form = new ParamsFormModel({ ...params, name: PD.Text('x', {}, { label: 'Name' }) });
    render(() => <ParamsForm form={form} choiceWhen={() => false} />, container);
    expect(fieldNamed(container, 'Theme')).toBeNull();
    expect(fieldNamed(container, 'Shape')).toBeNull();
    // The rest of the form is drawn.
    expect(container.querySelector('input')).not.toBeNull();
    expect(container.textContent).not.toContain('Theme');
  });
});
