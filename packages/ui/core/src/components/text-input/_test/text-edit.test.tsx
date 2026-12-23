/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A text's edit (field §3): typing begins it, Enter or leaving the field commits one step, Escape gives the text back.

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { TextInput } from '../text-input.js';

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.innerHTML = '';
});

function mount(options: { late?: boolean } = {}) {
  const text = state('Low tide');
  const disabled = state(false);
  const log: string[] = [];
  const pending: (() => void)[] = [];
  const put = (v: string) => (options.late ? void pending.push(() => text.set(v)) : text.set(v));
  let before = '';
  const outer: string[] = [];
  const host = document.body.appendChild(document.createElement('div'));
  host.addEventListener('keydown', (e) => outer.push(e.key));
  dispose = render(
    () => (
      <TextInput
        value={text}
        disabled={disabled}
        onInput={(v) => {
          log.push(v);
          put(v);
        }}
        onSubmit={(v) => log.push(`submit ${v}`)}
        gesture={{
          begin: () => {
            log.push('begin');
            before = text.value;
          },
          commit: () => log.push('commit'),
          cancel: () => {
            log.push('cancel');
            put(before);
          },
        }}
      />
    ),
    host,
  );
  const input = host.querySelector('input')!;
  const type = (v: string) => {
    input.value = v;
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
  };
  const key = (k: string, init: KeyboardEventInit = {}) => {
    input.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init }));
    flush();
  };
  const said = () => log.splice(0);
  return { text, disabled, input, type, key, said, outer, pending };
}

describe('TextInput with a gesture', () => {
  it('typing is one edit, live; leaving the field commits it', () => {
    const t = mount();
    t.input.focus();
    t.type('Low');
    // a key of the text's own (select all) ends nothing
    t.key('Meta');
    t.type('High');
    expect(t.text.value).toBe('High');
    expect(t.said()).toEqual(['begin', 'Low', 'High']);
    t.input.blur();
    expect(t.said()).toEqual(['commit']);
    t.input.focus();
    t.input.blur();
    expect(t.said()).toEqual([]);
  });

  it('Enter commits, then submits; what is typed after it is the next edit', () => {
    const t = mount();
    t.input.focus();
    t.type('High');
    t.key('Enter', { isComposing: true });
    expect(t.said()).toEqual(['begin', 'High']);
    t.key('Enter');
    expect(t.said()).toEqual(['commit', 'submit High']);
    t.type('Higher');
    t.input.blur();
    expect(t.said()).toEqual(['begin', 'Higher', 'commit']);
  });

  it('Escape gives the text back and is heard by nothing else; the next one is not the field’s', () => {
    const t = mount();
    t.input.focus();
    t.type('High');
    // the key that ends a composition is the composition's
    t.key('Escape', { isComposing: true });
    expect(t.text.value).toBe('High');
    t.outer.length = 0;
    t.key('Escape');
    expect([t.text.value, t.input.value, t.outer]).toEqual(['Low tide', 'Low tide', []]);
    expect(t.said()).toEqual(['begin', 'High', 'cancel']);
    expect(document.activeElement).toBe(t.input);
    t.key('Escape');
    expect(t.outer).toEqual(['Escape']);
    // typing goes on: an edit again
    t.type('Ebb');
    t.input.blur();
    expect([t.text.value, t.said()]).toEqual(['Ebb', ['begin', 'Ebb', 'commit']]);
  });

  it('text typed back to what it was is no step, and leaves Escape alone', () => {
    const t = mount();
    t.input.focus();
    t.type('Low');
    t.type('Low tide');
    expect(t.said()).toEqual(['begin', 'Low', 'Low tide', 'cancel']);
    t.key('Escape');
    expect(t.outer).toEqual(['Escape']);
    t.input.blur();
    expect(t.said()).toEqual([]);
  });

  it('text put in without the focus is a step of its own; a field disabled or gone while typed in commits', () => {
    const t = mount();
    t.type('Dropped');
    expect(t.said()).toEqual(['begin', 'Dropped', 'commit']);
    t.input.focus();
    t.type('High');
    t.disabled.set(true);
    flush();
    expect(t.said()).toEqual(['begin', 'High', 'commit']);
    t.disabled.set(false);
    flush();
    t.input.focus();
    t.type('Ebb');
    dispose!();
    dispose = undefined;
    expect(t.said()).toEqual(['begin', 'Ebb', 'commit']);
  });

  it('a host that answers late takes nothing typed away', () => {
    const t = mount({ late: true });
    t.input.focus();
    t.type('H');
    t.type('Hi');
    t.pending.shift()!();
    flush();
    expect(t.input.value).toBe('Hi');
    t.input.blur();
    t.pending.shift()!();
    flush();
    expect([t.input.value, t.text.value]).toEqual(['Hi', 'Hi']);
  });
});
