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

const params = {
  top: PD.Numeric(1, {}, { label: 'Top' }),
  one: PD.Group(
    {
      a: PD.Numeric(2, {}, { label: 'A' }),
      two: PD.Group(
        {
          b: PD.Numeric(3, {}, { label: 'B' }),
          three: PD.Group(
            {
              c: PD.Numeric(4, {}, { label: 'C' }),
              four: PD.Group(
                {
                  d: PD.Numeric(5, {}, { label: 'D' }),
                  five: PD.Group(
                    {
                      e: PD.Numeric(6, {}, { label: 'E' }),
                      six: PD.Group({ f: PD.Numeric(7, {}, { label: 'F' }) }, { label: 'Six' }),
                    },
                    { label: 'Five', isExpanded: true },
                  ),
                },
                { label: 'Four', isExpanded: true },
              ),
            },
            { label: 'Three' },
          ),
        },
        { label: 'Two', isExpanded: true },
      ),
    },
    { label: 'One', isExpanded: true },
  ),
};

function mount(form: ParamsFormModel<any>) {
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={form} />, container);
  return container;
}
const button = (c: HTMLElement, text: string) =>
  [...c.querySelectorAll('button')].find((b) => b.textContent?.trim() === text) as HTMLButtonElement | undefined;
const labels = (c: HTMLElement) => [...c.querySelectorAll('input')].map((i) => i.getAttribute('aria-labelledby'));
const has = (c: HTMLElement, text: string) =>
  [...c.querySelectorAll('[id^=msui-field]')].some((e) => e.textContent === text);

describe('paging past two levels (EC-251)', () => {
  it('folds two levels in place and opens the third as a page with a way back', () => {
    const form = new ParamsFormModel(params);
    const container = mount(form);
    // One and Two are folds in place; Three is a row that opens a page, its rows not drawn.
    expect(button(container, 'One')).toBeDefined();
    expect(button(container, 'Two')).toBeDefined();
    expect(container.querySelectorAll('button[aria-expanded]').length).toBe(2);
    expect(has(container, 'B')).toBe(true);
    expect(has(container, 'C')).toBe(false);
    const three = button(container, 'Three')!;
    expect(three).toBeDefined();
    expect(three.hasAttribute('aria-expanded')).toBe(false);

    three.click();
    expect(form.pages.value).toEqual(['one/two/three']);
    // The page: a way back, its title, its rows; the form's own rows are gone.
    expect(button(container, 'Back')).toBeDefined();
    expect(container.querySelector('[role=heading]')?.textContent).toBe('Three');
    expect(has(container, 'C')).toBe(true);
    expect(has(container, 'Top')).toBe(false);

    // Edits on the page are the form's.
    const input = container.querySelector('input') as HTMLInputElement;
    input.value = '9';
    input.dispatchEvent(new Event('change', { bubbles: true }));
    expect((form.values.value.one as any).two.three.c).toBe(9);

    // Inside the page the nesting starts over: Four and Five fold in place, Six opens a page on top, its way back naming
    // the page it came from.
    expect(has(container, 'D')).toBe(true);
    expect(has(container, 'F')).toBe(false);
    button(container, 'Six')!.click();
    expect(form.pages.value).toEqual(['one/two/three', 'one/two/three/four/five/six']);
    expect(button(container, 'Back to Three')).toBeDefined();
    expect(has(container, 'F')).toBe(true);
    button(container, 'Back to Three')!.click();
    expect(has(container, 'C')).toBe(true);
    button(container, 'Back')!.click();
    expect(form.pages.value).toEqual([]);
    expect(has(container, 'Top')).toBe(true);
    expect(labels(container).length).toBeGreaterThan(0);
    expect(button(container, 'Back')).toBeUndefined();
  });

  it('moves the focus to Back on opening a page, and back to the row that opened it on Back', async () => {
    const form = new ParamsFormModel(params);
    const container = mount(form);
    const tick = () => new Promise((r) => setTimeout(r, 0));
    const three = button(container, 'Three')!;
    three.focus();
    three.click();
    await tick();
    const back = button(container, 'Back')!;
    expect(document.activeElement).toBe(back);
    // The chevron is decoration.
    expect(back.querySelector('svg')?.getAttribute('aria-hidden')).toBe('true');
    back.click();
    await tick();
    expect(form.pages.value).toEqual([]);
    expect(document.activeElement).toBe(button(container, 'Three'));
    expect(document.activeElement?.getAttribute('data-page-path')).toBe('one/two/three');
  });

  it('names "N changed" beside the preset on a paged group’s link, and on a fold’s head', async () => {
    const material = PD.Group(
      { metal: PD.Numeric(0, {}, { label: 'Metal' }), rough: PD.Numeric(1, {}, { label: 'Rough' }) },
      {
        label: 'Material',
        presets: [
          [{ metal: 0, rough: 1 }, 'Matte'],
          [{ metal: 1, rough: 0.6 }, 'Metallic'],
        ],
      },
    );
    const form = new ParamsFormModel({
      outer: PD.Group({ inner: PD.Group({ material }, { isExpanded: true }) }, { isExpanded: true }),
      material,
    });
    const container = document.createElement('div');
    document.body.append(container);
    render(() => <ParamsForm form={form} changes />, container);
    form.set('material', { metal: 1, rough: 0.6 });
    form.set('outer', { inner: { material: { metal: 1, rough: 0.6 } } });
    await new Promise((r) => setTimeout(r, 0));
    const metaOf = (title: string) => button(container, title)!.closest('[class*=row]')!.textContent;
    // The fold at the top level: the preset it matches and what differs from the defaults.
    expect(metaOf('Material')).toContain('Metallic · 2 changed');
    // The same group three deep: a page link, its head the same.
    expect(
      container.querySelector('[data-page-path="outer/inner/material"]')!.closest('[class*=row]')!.textContent,
    ).toContain('Metallic · 2 changed');
  });
});
