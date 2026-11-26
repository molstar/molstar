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
import { type ParamEditor, ParamsEditors, ParamsForm } from '../params-form.js';

function mount(form: ParamsFormModel<any>, props: Partial<Parameters<typeof ParamsForm>[0]> = {}) {
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={form} {...props} />, container);
  return container;
}

/** An editor: a button naming its key, setting the value to its key. */
const editor =
  (key: string): ParamEditor =>
  ({ binding, labelId }) => (
    <button type="button" data-editor={key} aria-labelledby={labelId} onClick={() => binding.set(key)}>
      {key}
    </button>
  );

describe('ParamsEditors', () => {
  const params = {
    size: PD.Numeric(1, {}, { label: 'Size' }),
    palette: PD.Text('', {}, { label: 'Palette' }),
    theme: PD.Text('', {}, { label: 'Theme' }),
  };
  const describe_ = (path: string) =>
    path === 'palette'
      ? { format: 'color' }
      : path === 'theme'
        ? { provider: 'color-theme:pae', format: 'color' }
        : undefined;

  it('replaces the default control of a row by the editor of its type, its format and its provider, in that order', () => {
    const editors = new ParamsEditors();
    editors.register({ type: 'number' }, editor('type'));
    editors.register({ format: 'color' }, editor('format'));
    editors.register({ provider: 'color-theme:pae' }, editor('provider'));
    const form = new ParamsFormModel(params);
    const container = mount(form, { editors, describe: describe_ });
    const drawn = (key: string) => container.querySelector<HTMLElement>(`[data-editor=${key}]`);
    // size by type, palette by format, theme by provider (it has a format too: the provider comes first).
    expect(container.querySelectorAll('[data-editor]').length).toBe(3);
    expect(drawn('type')?.getAttribute('aria-labelledby')).toBeTruthy();
    expect(container.querySelector('input')).toBeNull();
    for (const key of ['type', 'format', 'provider']) drawn(key)!.click();
    expect(form.values.value).toEqual({ size: 'type', palette: 'format', theme: 'provider' });
    // The row's label stays the editor's name.
    expect(container.textContent).toContain('Theme');
  });

  it('draws the default control where no editor matches, and after an editor is unregistered', () => {
    const editors = new ParamsEditors();
    const off = editors.register({ type: 'number' }, editor('type'));
    expect(editors.find({ type: 'text' })).toBeUndefined();
    off();
    expect(editors.find({ type: 'number' })).toBeUndefined();
    const container = mount(new ParamsFormModel(params), { editors });
    expect(container.querySelector('[data-editor]')).toBeNull();
    expect(container.querySelectorAll('input').length).toBeGreaterThan(0);
  });

  it('draws the row itself when its editor throws, with one warning (EC-250)', () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const editors = new ParamsEditors();
    editors.register({ type: 'number' }, () => {
      throw new Error('broken');
    });
    const container = mount(new ParamsFormModel({ size: params.size }), { editors });
    expect(warn).toHaveBeenCalledTimes(1);
    expect(container.querySelector('input')).not.toBeNull();
  });
});
