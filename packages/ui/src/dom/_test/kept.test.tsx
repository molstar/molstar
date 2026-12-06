/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, Kept, onActive, onCleanup, render, ViewScope } from '../index.js';

// A kept part (dom §1): built once, then shown and hidden, paused while hidden.

afterEach(() => {
  document.body.innerHTML = '';
});

function mount(fn: () => Node, parent?: ViewScope) {
  const host = document.createElement('div');
  document.body.append(host);
  const dispose = render(fn, host, parent);
  return { host, dispose };
}

const keptBox = (host: Element) => host.querySelector<HTMLElement>('[data-msui-kept]')!;

describe('Kept', () => {
  it('builds nothing until `when` first holds, then once: shown as `display: contents`, hidden as `none`', () => {
    const when = new State(false);
    let builds = 0;
    const { host, dispose } = mount(() => (
      <div>
        <Kept when={when}>
          {() => {
            builds++;
            return <input data-draft="" />;
          }}
        </Kept>
      </div>
    ));
    expect(builds).toBe(0);
    expect(keptBox(host).style.display).toBe('none');
    expect(host.querySelector('[data-draft]')).toBeNull();
    when.set(true);
    expect(builds).toBe(1);
    expect(keptBox(host).style.display).toBe('contents');
    const input = host.querySelector<HTMLInputElement>('[data-draft]')!;
    input.value = 'draft';
    when.set(false);
    expect(keptBox(host).style.display).toBe('none');
    when.set(true);
    expect(builds).toBe(1);
    expect(host.querySelector('[data-draft]')).toBe(input);
    expect(input.value).toBe('draft');
    dispose();
  });

  it('pauses its content while hidden: no binding listens, `onActive` told; shown again, the current values', () => {
    const when = new State(true);
    const label = new State('a');
    const told: boolean[] = [];
    const { host, dispose } = mount(() => (
      <Kept when={when}>
        {() => {
          onActive((a) => told.push(a));
          return <b>{label}</b>;
        }}
      </Kept>
    ));
    const b = host.querySelector('b')!;
    when.set(false);
    label.set('b');
    flush();
    expect(b.textContent).toBe('a');
    expect(label.observed).toBe(false);
    when.set(true);
    expect(b.textContent).toBe('b');
    expect(told).toEqual([true, false, true]);
    dispose();
  });

  it('paused with the scope it was made in, while shown', () => {
    const outer = new ViewScope();
    const label = new State('a');
    const { host, dispose } = mount(() => <Kept when={true}>{() => <b>{label}</b>}</Kept>, outer);
    outer.setActive(false);
    label.set('b');
    flush();
    expect(host.querySelector('b')!.textContent).toBe('a');
    outer.setActive(true);
    expect(host.querySelector('b')!.textContent).toBe('b');
    dispose();
    outer.dispose();
  });

  it('a `when` turning false during the build: the build finishes, then the part hides, paused', () => {
    const when = new State(false);
    const label = new State('a');
    const { host, dispose } = mount(() => (
      <Kept when={when}>
        {() => {
          when.set(false);
          return (
            <p>
              <b>{label}</b>
              <i>after</i>
            </p>
          );
        }}
      </Kept>
    ));
    when.set(true);
    flush();
    expect(host.querySelector('i')).not.toBeNull();
    expect(keptBox(host).style.display).toBe('none');
    label.set('b');
    flush();
    expect(label.observed).toBe(false);
    when.set(true);
    expect(host.querySelector('b')!.textContent).toBe('b');
    expect(keptBox(host).style.display).toBe('contents');
    dispose();
  });

  it('hidden by a key inside it: the focus goes to `returnFocus` (dom §7)', () => {
    const when = new State(true);
    let opener!: HTMLButtonElement;
    const { host, dispose } = mount(() => (
      <div>
        <button type="button" ref={(b: HTMLButtonElement) => (opener = b)}>
          Open
        </button>
        <Kept when={when} returnFocus={() => opener}>
          {() => (
            <button type="button" data-done="" onKeyDown={(e: KeyboardEvent) => e.key === 'Escape' && when.set(false)}>
              Done
            </button>
          )}
        </Kept>
      </div>
    ));
    const done = host.querySelector<HTMLElement>('[data-done]')!;
    done.focus();
    done.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(keptBox(host).style.display).toBe('none');
    expect(document.activeElement).toBe(opener);
    dispose();
  });

  it('with no `returnFocus`, the focus goes to its nearest focusable ancestor', () => {
    const when = new State(true);
    const { host, dispose } = mount(() => (
      <div role="group" tabIndex={-1} data-group="">
        <Kept when={when}>
          {() => (
            <button type="button" data-done="" onKeyDown={(e: KeyboardEvent) => e.key === 'Escape' && when.set(false)}>
              Done
            </button>
          )}
        </Kept>
      </div>
    ));
    const done = host.querySelector<HTMLElement>('[data-done]')!;
    done.focus();
    done.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(document.activeElement).toBe(host.querySelector('[data-group]'));
    dispose();
  });

  it('disposed with the scope it was made in, built or not', () => {
    let cleanups = 0;
    const a = mount(() => (
      <Kept when={true}>
        {() => {
          onCleanup(() => cleanups++);
          return <b />;
        }}
      </Kept>
    ));
    a.dispose();
    expect(cleanups).toBe(1);
    const when = new State(false);
    const b = mount(() => <Kept when={when}>{() => <b />}</Kept>);
    b.dispose();
    expect(when.observed).toBe(false);
  });
});
