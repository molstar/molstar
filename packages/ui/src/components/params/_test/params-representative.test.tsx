/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { DomProbe, flush, render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { ParamsForm } from '../params-form.js';

// The form's performance representative (packages.md, The params form): a representation's full form, about 60 params at
// three levels (the top, a group, a group in it), renders, and an edit re-renders the changed field only.

let rendered = 0;
beforeEach(() => {
  rendered = 0;
  DomProbe.on = (kind) => {
    if (kind === 'render') rendered++;
  };
});
afterEach(() => {
  DomProbe.on = undefined;
});

const numbers = (n: number, prefix: string): PD.Params =>
  Object.fromEntries(
    Array.from({ length: n }, (_, i) => [`${prefix}${i}`, PD.Numeric(i, { min: 0, max: 100, step: 1 })]),
  );

const params: PD.Params = {
  ...numbers(12, 'top'),
  ...Object.fromEntries(
    ['quality', 'lighting', 'material', 'outline'].map((g) => [
      g,
      PD.Group(
        { ...numbers(8, `${g}-`), nested: PD.Group(numbers(5, `${g}-n`), { isExpanded: true }) },
        { isExpanded: true },
      ),
    ]),
  ),
};

function mount(changes: boolean) {
  const form = new ParamsFormModel(params);
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={form} changes={changes} />, container);
  flush();
  return { form, container };
}

describe('a representation’s full form', () => {
  it('draws about 60 params at three levels', () => {
    const { container } = mount(true);
    expect(container.querySelectorAll('input[type=text]').length).toBe(12 + 4 * (8 + 5));
  });

  it('re-renders the changed field only: one render for an edit at the top, in a group, in the group in it', () => {
    const { form, container } = mount(false);
    flush();
    const edit = (step: () => void) => {
      const before = rendered;
      step();
      flush();
      return rendered - before;
    };
    expect(edit(() => form.set('top3', 50))).toBe(1);
    expect(edit(() => form.set('quality', { ...(form.values.value.quality as object), 'quality-2': 7 } as any))).toBe(
      1,
    );
    const lighting = form.values.value.lighting as any;
    expect(edit(() => form.set('lighting', { ...lighting, nested: { ...lighting.nested, 'lighting-n1': 9 } }))).toBe(1);
    expect(container.querySelectorAll('input[type=text]').length).toBe(12 + 4 * (8 + 5));
  });

  it('with changed marks on, an edit also renders the heads of the groups holding it, and no row else', () => {
    const { form } = mount(true);
    const before = rendered;
    const lighting = form.values.value.lighting as any;
    form.set('lighting', { ...lighting, nested: { ...lighting.nested, 'lighting-n1': 9 } });
    flush();
    // The field, and the "N changed" of the two groups around it.
    expect(rendered - before).toBe(3);
    // The same edit back: the same.
    const again = rendered;
    form.useDefault('lighting/nested/lighting-n1');
    flush();
    expect(rendered - again).toBe(3);
  });
});
