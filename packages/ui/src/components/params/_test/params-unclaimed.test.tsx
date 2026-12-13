/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it, vi } from 'vitest';
import { render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { ParamsForm, ParamsEditors } from '../params-form.js';

function mount(form: ParamsFormModel<any>, props: Partial<Parameters<typeof ParamsForm>[0]> = {}) {
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={form} {...props} />, container);
  return container;
}

/** A type the form draws no control for (an extension's). */
const alien = (value: unknown, label = 'Source') =>
  ({ type: 'node-ref', defaultValue: value, label }) as unknown as PD.Any;

describe('a param no editor claims (EC-248)', () => {
  it('shows its value read-only, never "unsupported", and the rest of the form works', () => {
    const form = new ParamsFormModel({ source: alien({ id: 'a1' }), name: PD.Text('x', { label: 'Name' }) });
    const container = mount(form);
    expect(container.textContent).not.toContain('unsupported');
    expect(container.textContent).not.toContain('node-ref');
    expect(container.textContent).toContain('{"id":"a1"}');
    expect(container.querySelector('button')).toBeNull();
    const input = container.querySelector('input') as HTMLInputElement;
    input.value = 'y';
    input.dispatchEvent(new Event('change', { bubbles: true }));
    expect(form.values.value.name).toBe('y');
  });

  it('offers "Open where it lives" when the host knows where, and runs it with the path', () => {
    const open = vi.fn();
    const elsewhere = vi.fn((path: string) => (path === 'view/source' ? open : undefined));
    const form = new ParamsFormModel({
      view: PD.Group({ source: alien('s-102') }, { isExpanded: true }),
      other: alien('x', 'Other'),
    });
    const container = mount(form, { elsewhere });
    const buttons = [...container.querySelectorAll('button')].filter((b) => b.textContent === 'Open where it lives');
    expect(buttons.length).toBe(1);
    expect(buttons[0].getAttribute('aria-label')).toBe('Open where Source lives');
    buttons[0].click();
    expect(open).toHaveBeenCalledTimes(1);
    expect(elsewhere).toHaveBeenCalledWith('view/source', expect.objectContaining({ type: 'node-ref' }));
  });

  it('gives way to an editor registered for its type', () => {
    const editors = new ParamsEditors();
    editors.register({ type: 'node-ref' }, () => <span data-editor="node">pick</span>);
    const container = mount(new ParamsFormModel({ source: alien('s-102') }), { editors });
    expect(container.querySelector('[data-editor=node]')).not.toBeNull();
    expect(container.textContent).not.toContain('s-102');
  });
});
