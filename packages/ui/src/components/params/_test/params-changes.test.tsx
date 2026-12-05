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
  opacity: PD.Numeric(1, { min: 0, max: 1, step: 0.1 }, { label: 'Opacity' }),
  quality: PD.Group(
    { samples: PD.Numeric(32, {}, { label: 'Samples' }), bias: PD.Numeric(0.5, {}, { label: 'Bias' }) },
    { label: 'Quality' },
  ),
};

function mount(form: ParamsFormModel<any>, changes = true) {
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={form} changes={changes} />, container);
  return container;
}
const mark = (c: HTMLElement, label: string) =>
  c.querySelector<HTMLButtonElement>(`button[aria-label="Use default for ${label}"]`);
const head = (c: HTMLElement) => c.querySelector('button[aria-expanded]')!.closest('.msui-params-params-form-row')!;

describe('"N changed" and the changed mark', () => {
  it('heads a group with how many of its params differ, and clears it at zero', async () => {
    const form = new ParamsFormModel(params);
    const container = mount(form);
    expect(container.textContent).not.toContain('changed');
    form.set('quality', { samples: 16, bias: 0.5 });
    await flush();
    expect(head(container).textContent).toContain('1 changed');
    form.set('quality', { samples: 16, bias: 0.1 });
    await flush();
    expect(head(container).textContent).toContain('2 changed');
    form.set('quality', { samples: 32, bias: 0.5 });
    await flush();
    expect(head(container).textContent).not.toContain('changed');
  });

  it('marks a row that differs, and Use default restores the default and clears the mark', () => {
    const form = new ParamsFormModel(params);
    form.fold('/quality#open').set(true);
    const container = mount(form);
    expect(mark(container, 'Opacity')).toBeNull();
    form.set('opacity', 0.4);
    form.set('quality', { samples: 8, bias: 0.5 });
    const opacity = mark(container, 'Opacity');
    expect(opacity).not.toBeNull();
    expect(mark(container, 'Samples')).not.toBeNull();
    expect(mark(container, 'Bias')).toBeNull();
    opacity!.click();
    expect(form.values.value.opacity).toBe(1);
    expect(mark(container, 'Opacity')).toBeNull();
    mark(container, 'Samples')!.click();
    expect(form.values.value.quality).toEqual({ samples: 32, bias: 0.5 });
    expect(container.querySelectorAll('[aria-label^="Use default"]').length).toBe(0);
  });

  it('draws neither without `changes`', () => {
    const form = new ParamsFormModel(params);
    form.set('opacity', 0.4);
    const container = mount(form, false);
    expect(container.querySelectorAll('[aria-label^="Use default"]').length).toBe(0);
  });
});
