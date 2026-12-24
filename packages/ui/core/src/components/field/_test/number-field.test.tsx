/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { NumberField, type NumberFieldProps } from '../number-field.js';

const flush = () => new Promise((r) => setTimeout(r, 0));

function mount(view: () => Node) {
  const container = document.createElement('div');
  document.body.append(container);
  render(view, container);
  return container;
}
const type = (input: HTMLInputElement, text: string) => {
  input.value = text;
  input.dispatchEvent(new Event('change', { bubbles: true }));
};

describe('NumberField Enter (the shared number input)', () => {
  it('Enter commits the typed number once, with no change event; the change after it adds nothing', () => {
    const value = state<number | undefined>(1);
    const set: number[] = [];
    const container = mount(() => (
      <NumberField
        value={value}
        min={0}
        max={50}
        aria-label="X"
        onChange={(v) => {
          set.push(v);
          value.set(v);
        }}
      />
    ));
    const input = container.querySelector('input') as HTMLInputElement;
    input.value = '30';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
    expect(set).toEqual([30]);
    input.dispatchEvent(new Event('change', { bubbles: true }));
    expect(set).toEqual([30]);
    // typing again after: the next change applies
    input.value = '31';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    input.dispatchEvent(new Event('change', { bubbles: true }));
    expect(set).toEqual([30, 31]);
  });
});

describe('NumberField (outside a params form)', () => {
  it('commits a typed number held to its bounds and step, and follows the value it is given', async () => {
    const value = state<number | undefined>(1.5);
    const set: number[] = [];
    const container = mount(() => (
      <NumberField
        value={value}
        min={0}
        max={5}
        step={0.25}
        aria-label="Level"
        onChange={(v) => {
          set.push(v);
          value.set(v);
        }}
      />
    ));
    const input = container.querySelector('input') as HTMLInputElement;
    expect(input.getAttribute('aria-label')).toBe('Level');
    expect(input.value).toBe('1.50');
    type(input, '2,5');
    expect(set).toEqual([2.5]);
    type(input, '9');
    expect(set).toEqual([2.5, 5]);
    // Text that is no number goes back to the value; nothing is committed.
    type(input, 'abc');
    expect(set).toEqual([2.5, 5]);
    expect(input.value).toBe('5.00');
    value.set(0.5);
    await flush();
    expect(input.value).toBe('0.50');
  });

  it('writes its unit after the field, outside it, read with the value, and keeps its place when it is empty', async () => {
    const unit = state('σ');
    const container = mount(() => <NumberField value={3} unit={unit} aria-label="Level" onChange={() => {}} />);
    const input = container.querySelector('input') as HTMLInputElement;
    const unitEl = container.querySelector('[aria-hidden=true]') as HTMLElement;
    expect(unitEl.textContent).toBe('σ');
    expect(input.contains(unitEl)).toBe(false);
    expect(input.getAttribute('aria-describedby')).toBe(unitEl.id);
    unit.set('');
    await flush();
    expect(unitEl.textContent).toBe('');
    expect(container.querySelector('[aria-hidden=true]')).toBe(unitEl);
  });

  it('empty, shows its placeholder as one: never a value, nothing committed; a number reads as the field’s', async () => {
    const value = state<number | undefined>(undefined);
    const placeholder = state<number | string | undefined>(1.5);
    const set: number[] = [];
    const container = mount(() => (
      <NumberField value={value} step={0.25} placeholder={placeholder} aria-label="X" onChange={(v) => set.push(v)} />
    ));
    const input = container.querySelector('input') as HTMLInputElement;
    expect([input.placeholder, input.value]).toEqual(['1.50', '']);
    type(input, '');
    input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
    expect([set, input.value]).toEqual([[], '']);
    placeholder.set('auto');
    value.set(2);
    await flush();
    expect([input.placeholder, input.value]).toEqual(['auto', '2.00']);
    placeholder.set(undefined);
    await flush();
    expect(input.hasAttribute('placeholder')).toBe(false);
  });

  describe('emptied', () => {
    function setup(props: Partial<NumberFieldProps>, take?: (value: State<number | undefined>) => void) {
      const value = state<number | undefined>(2);
      const calls: string[] = [];
      const container = mount(() => (
        <NumberField
          value={value}
          placeholder="auto"
          aria-label="X"
          onChange={(v) => (calls.push(`${v}`), value.set(v))}
          onClear={take && (() => (calls.push('clear'), take(value)))}
          {...props}
        />
      ));
      const input = container.querySelector('input') as HTMLInputElement;
      const draft = (text: string) => {
        input.value = text;
        input.dispatchEvent(new Event('input', { bubbles: true }));
      };
      const key = (k: string) => {
        const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true });
        input.dispatchEvent(e);
        return e;
      };
      const change = () => input.dispatchEvent(new Event('change', { bubbles: true }));
      return { value, calls, input, draft, key, change };
    }

    it('without `onClear`: nothing committed, the old value back, at Escape too', () => {
      const f = setup({});
      f.draft('');
      f.change();
      expect([f.calls, f.input.value, f.value.value]).toEqual([[], '2', 2]);
      f.draft('');
      expect(f.key('Escape').defaultPrevented).toBe(true);
      f.change();
      expect([f.calls, f.input.value, f.value.value]).toEqual([[], '2', 2]);
    });

    it('with it: told once a commit (Enter then its change, or a blur), and empty until the value changes', async () => {
      const f = setup({}, (v) => v.set(undefined));
      f.draft(' ');
      f.key('Enter');
      f.change();
      await flush();
      expect([f.calls, f.input.value]).toEqual([['clear'], '']);
      // empty already: an Enter, a blur
      f.key('Enter');
      f.change();
      f.draft('');
      f.change();
      expect(f.calls).toEqual(['clear']);
      f.value.set(3);
      await flush();
      expect(f.input.value).toBe('3');
      f.input.focus();
      f.input.blur();
      expect(f.calls).toEqual(['clear']);
      f.draft('');
      f.change();
      expect(f.calls).toEqual(['clear', 'clear']);
      // a number typed after is a number; text that is none goes back
      f.draft('5');
      f.change();
      f.draft('abc');
      f.change();
      expect([f.calls, f.input.value]).toEqual([['clear', 'clear', '5'], '5']);
    });

    it('refused, or back to a default: shows what is held', () => {
      const refused = setup({}, () => {});
      refused.draft('');
      refused.change();
      expect([refused.calls, refused.input.value]).toEqual([['clear'], '2']);
      const back = setup({ step: 0.5 }, (v) => v.set(12));
      back.draft('');
      back.change();
      expect(back.input.value).toBe('12.0');
    });

    it('Escape puts the value back and tells nothing, the key the field’s while it holds a draft; disabled, nothing', async () => {
      const f = setup({}, (v) => v.set(undefined));
      f.draft('');
      expect(f.input.getAttribute('data-msui-escape')).toBe('own');
      expect(f.key('Escape').defaultPrevented).toBe(true);
      f.change();
      expect([f.calls, f.input.value, f.input.hasAttribute('data-msui-escape')]).toEqual([[], '2', false]);
      // no draft: an overlay's; a half-typed number or text that is none: the field's
      expect(f.key('Escape').defaultPrevented).toBe(false);
      for (const text of ['7', '1e']) {
        f.draft(text);
        expect(f.input.getAttribute('data-msui-escape')).toBe('own');
        expect(f.key('Escape').defaultPrevented).toBe(true);
        expect(f.input.value).toBe('2');
      }
      f.change();
      expect(f.calls).toEqual([]);
      // a value set from elsewhere over the draft: the claim goes with it
      f.draft('');
      f.value.set(4);
      await flush();
      expect([f.input.value, f.input.hasAttribute('data-msui-escape')]).toEqual(['4', false]);
      const off = setup({ disabled: true }, (v) => v.set(undefined));
      off.draft('');
      off.change();
      expect([off.calls, off.input.value]).toEqual([[], '2']);
    });
  });

  it('can be disabled', () => {
    const container = mount(() => <NumberField value={1} disabled aria-label="Level" onChange={() => {}} />);
    expect((container.querySelector('input') as HTMLInputElement).disabled).toBe(true);
  });
});
