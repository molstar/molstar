/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { state } from '../../../state.js';
import { showPopovers } from '../../../testing/popovers.js';
import { fieldNamed } from '../../params/_test/named.js';
import { ParamsForm } from '../../params/params-form.js';
import { OptionList, SearchFrom, Select, type SelectOption } from '../select.js';

// Options with groups (Mol*'s categories): the ungrouped first, then each group a fold, the current option's open; the
// heads set apart from the options; a long list searchable. One pattern: a Select and a form's select (a Color theme).

afterEach(() => {
  document.body.innerHTML = '';
});

const options: SelectOption[] = [
  ['uniform', 'Uniform'],
  ['element-symbol', 'Element Symbol', 'Grain Property'],
  ['strand-id', 'Strand Id', 'Strand Property'],
  ['entity-id', 'Entity Id', 'Strand Property'],
];

describe('an option list with groups', () => {
  it('folds the groups, the current option’s open; a head opens its group', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    const pick = vi.fn();
    render(
      () => <OptionList options={options} value={state('strand-id')} onPick={pick} onClose={() => {}} />,
      container,
    );
    const heads = [...container.querySelectorAll<HTMLButtonElement>('[data-group-head]')];
    expect(heads.map((h) => h.textContent)).toEqual(['Grain Property', 'Strand Property']);
    expect(heads.map((h) => h.getAttribute('aria-expanded'))).toEqual(['false', 'true']);
    const shown = () =>
      [...container.querySelectorAll('[role="option"]')]
        .filter((o) => !o.closest('[hidden]'))
        .map((o) => o.textContent);
    expect(shown()).toEqual(['Uniform', 'Strand Id', 'Entity Id']);
    heads[0].click();
    expect(shown()).toEqual(['Uniform', 'Element Symbol', 'Strand Id', 'Entity Id']);
    expect(heads[0].getAttribute('aria-expanded')).toBe('true');
    container.querySelectorAll<HTMLButtonElement>('[role="option"]')[1].click();
    expect(pick).toHaveBeenCalledWith('element-symbol');
  });

  it('focuses the current option when the groups interleave with the loose options', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <OptionList
          options={[
            ['grain', 'Grain', 'Grain Property'],
            ['uniform', 'Uniform'],
            ['strand', 'Strand', 'Strand Property'],
          ]}
          value={state('uniform')}
          onPick={() => {}}
          onClose={() => {}}
        />
      ),
      container,
    );
    await Promise.resolve();
    expect(document.activeElement?.textContent).toBe('Uniform');
  });
});

/** A theme list as long as a Color theme's: three categories of five, and one loose option. */
const themes: SelectOption[] = [
  ['uniform', 'Uniform'],
  ...['Element Symbol', 'Grain Id', 'Occupancy', 'Partial Charge', 'Uncertainty'].map(
    (l) => [l.toLowerCase().replace(/ /g, '-'), l, 'Grain Property'] as const,
  ),
  ...['Strand Id', 'Entity Id', 'Entity Source', 'Model Index', 'Polymer Strand Id'].map(
    (l) => [l.toLowerCase().replace(/ /g, '-'), l, 'Strand Property'] as const,
  ),
  ...['Hydrophobicity', 'Bead Name', 'Secondary Structure', 'Sequence Id', 'Bead Charge'].map(
    (l) => [l.toLowerCase().replace(/ /g, '-'), l, 'Bead Property'] as const,
  ),
];

describe('a grouped select, in a Select and in a form', () => {
  let removePopoverStyle: () => void;
  beforeAll(() => {
    removePopoverStyle = showPopovers();
  });
  afterAll(() => removePopoverStyle());
  const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/select.module.css.ts'), 'utf8');
  const rule = (selector: string) => {
    const at = css.indexOf(selector);
    expect(at, selector).toBeGreaterThanOrEqual(0);
    return css.slice(css.indexOf('{', at), css.indexOf('}', at));
  };

  /** The open list of each consumer: a Select's, and a params form's (its row's field pressed). */
  const consumers = () => {
    const a = document.createElement('div');
    const b = document.createElement('div');
    document.body.append(a, b);
    render(() => <Select options={themes} value="strand-id" aria-label="Color theme" />, a);
    a.querySelector<HTMLButtonElement>('button')!.click();
    const opts = themes.map(([v, l, g]) => (g ? [v, l, g] : [v, l]) as [string, string] | [string, string, string]);
    render(
      () => (
        <ParamsForm
          form={new ParamsFormModel({ colorTheme: PD.Select('strand-id', opts, { label: 'Color theme' }) })}
          labels={{ search: 'Find' }}
        />
      ),
      b,
    );
    fieldNamed(b, 'Color theme')!.click();
    flush();
    return [a, b];
  };
  const shown = (box: Element) =>
    [...box.querySelectorAll('[role="option"]')].filter((o) => !o.closest('[hidden]')).map((o) => o.textContent);

  it('sets the heads apart: small capitals, a rule above each group, the options indented under it', () => {
    for (const box of consumers()) {
      expect([...box.querySelectorAll('[data-group-head]')].map((h) => h.textContent)).toEqual([
        'Grain Property',
        'Strand Property',
        'Bead Property',
      ]);
    }
    expect(rule('.msui-select-groupHead {')).toContain('text-transform: uppercase');
    expect(rule('.msui-select-groupHead {')).toContain('font-size: var(--msui-text-xs)');
    expect(rule('& + &')).toContain('box-shadow: 0 -1px 0 var(--msui-line)');
    expect(rule('& > .msui-select-option')).toContain('padding-inline-start');
  });

  it('searches a long list: a field above the listbox, the matches with their groups open, Enter picks the first', async () => {
    expect(themes.length).toBeGreaterThanOrEqual(SearchFrom);
    const boxes = consumers();
    for (const box of boxes) {
      const field = box.querySelector<HTMLInputElement>('input')!;
      expect(field, 'a search field').toBeTruthy();
      field.focus();
      expect(field.closest('[role="listbox"]'), 'outside the listbox').toBeNull();
      // its words the app's: the default, or the form's labels
      expect(field.placeholder).toBe(box === boxes[0] ? 'Search' : 'Find');
      const type = (q: string) => {
        field.value = q;
        field.dispatchEvent(new Event('input', { bubbles: true }));
        flush();
      };
      const groups = () =>
        [...box.querySelectorAll<HTMLElement>('[role="group"]')].map((g) => (g.hidden ? 'out' : 'in'));
      // by group: all of it, open though it was closed
      type('strand prop');
      expect(shown(box)).toEqual(['Strand Id', 'Entity Id', 'Entity Source', 'Model Index', 'Polymer Strand Id']);
      // by label, across groups: the groups without a match out
      type('charge');
      expect(shown(box)).toEqual(['Partial Charge', 'Bead Charge']);
      expect(groups()).toEqual(['in', 'out', 'in']);
      field.focus();
      field.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true }));
      expect(document.activeElement?.textContent).toBe('Partial Charge');
      // a letter typed in the list goes to the field
      document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: 'h', bubbles: true }));
      expect(document.activeElement).toBe(field);
      field.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
      flush();
      expect(box.querySelector('[role="listbox"]'), 'picked: closed').toBeNull();
      expect(box.textContent).toContain('Partial Charge');
    }
  });

  it('keeps a short list as it is: no search', () => {
    const box = document.createElement('div');
    document.body.append(box);
    render(() => <OptionList options={options} value={state('strand-id')} onPick={() => {}} onClose={() => {}} />, box);
    expect(box.querySelector('input')).toBeNull();
  });
});
