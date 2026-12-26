/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A row's async state (styles §8.5): `Pending` counts a key's work from the press until it settles, a `Button`'s
// `busy` draws it (marked and inert at once, a spinner in the icon's place after a wait, a row state), a `Tree` row's `working` says it.

import { describe, expect, it, vi } from 'vitest';
import { flush, Kept, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { Tree } from '../../tree/tree.js';
import { Button } from '../button.js';
import { Pending } from '../pending.js';

const deferred = () => {
  let settle!: (ok: boolean) => void;
  const promise = new Promise<void>((go, no) => {
    settle = (ok) => (ok ? go() : no(new Error('refused')));
  });
  return { promise, settle };
};

describe('Pending', () => {
  it('a key is busy from the run until its promise settles, either way; two runs until both; a value at once', async () => {
    const p = new Pending<string>();
    const busy = p.busy('a');
    expect(p.busy('a')).toBe(busy);
    const one = deferred();
    const two = deferred();
    const r1 = p.run('a', () => one.promise);
    p.run('a', () => two.promise).catch(() => {});
    expect(r1).toBe(one.promise);
    expect(busy.value).toBe(true);
    expect(p.busy('b').value).toBe(false);
    one.settle(true);
    await one.promise;
    expect(busy.value).toBe(true);
    two.settle(false);
    await two.promise.catch(() => {});
    await Promise.resolve();
    expect(busy.value).toBe(false);
    expect(p.run('a', () => 3)).toBe(3);
    expect(busy.value).toBe(false);
    expect(() =>
      p.run('a', () => {
        throw new Error('at once');
      }),
    ).toThrow('at once');
    expect(busy.value).toBe(false);
  });

  it('keep lets go of the keys not shown, never one still busy', () => {
    const p = new Pending<string>();
    const gone = p.busy('gone');
    const running = deferred();
    p.run('running', () => running.promise);
    p.keep(new Set());
    expect(p.busy('gone')).not.toBe(gone);
    expect(p.busy('running').value).toBe(true);
  });

  it('a held key outlives keep: a reader outside the rows sees its later run; released, it goes', async () => {
    const p = new Pending<string>();
    const release = p.hold('header');
    const busy = p.busy('header');
    p.keep(new Set());
    const work = deferred();
    p.run('header', () => work.promise);
    expect(busy.value).toBe(true);
    work.settle(true);
    await work.promise;
    await Promise.resolve();
    expect(busy.value).toBe(false);
    release();
    p.keep(new Set());
    expect(p.busy('header')).not.toBe(busy);
  });

  it('a release is once: a second call leaves another reader’s hold', () => {
    const p = new Pending<string>();
    const one = p.hold('header');
    p.hold('header');
    const busy = p.busy('header');
    one();
    one();
    p.keep(new Set());
    expect(p.busy('header')).toBe(busy);
  });
});

describe('a busy control in a list row and a tree row', () => {
  it('inert, aria-busy and a row state at once, a spinner in the icon’s place after a wait (the icon kept, hidden); the tree row aria-busy', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] });
    const p = new Pending<string>();
    const work = deferred();
    let runs = 0;
    const container = document.createElement('div');
    document.body.append(container);
    const eye = (key: string) => (
      <Button
        variant="ghost"
        size="xs"
        icon="eye"
        title={`Show ${key}`}
        busy={p.busy(key)}
        onClick={() => {
          runs++;
          void p.run(key, () => work.promise);
        }}
      />
    );
    const dispose = render(
      () => (
        <>
          <div>{eye('list')}</div>
          <Tree
            rows={state([{ id: 'tree' }])}
            rowKey={(r) => r.id}
            level={() => 0}
            render={(r) => ({ label: r.id, trailing: eye(r.id), working: p.busy(r.id) })}
            aria-label="Scene"
          />
        </>
      ),
      container,
    );
    flush();
    const button = (key: string) => container.querySelector<HTMLButtonElement>(`button[aria-label="Show ${key}"]`)!;
    const says = (key: string) => {
      const b = button(key);
      return {
        busy: b.getAttribute('aria-busy'),
        // inert to a press, focusable: never native `disabled` (it drops a keyboard's focus to the body)
        disabled: [b.disabled, b.getAttribute('aria-disabled')],
        rowState: b.hasAttribute('data-row-state'),
        spinner: !!b.querySelector('.msui-working-spinner'),
        iconHidden: !!b.querySelector('[data-spinner="slot"] > svg'),
      };
    };
    const idle = { busy: null, disabled: [false, null], rowState: false, spinner: false, iconHidden: false };
    const pressed = { busy: 'true', disabled: [false, 'true'], rowState: true, spinner: false, iconHidden: false };
    const busy = { ...pressed, spinner: true, iconHidden: true };
    const treeRow = () => container.querySelector<HTMLElement>('[role="treeitem"]')!;
    try {
      expect([says('list'), says('tree')]).toEqual([idle, idle]);
      // a keyboard's press: the focus stays on the control through the work, and a second press does nothing
      button('list').focus();
      button('list').click();
      button('tree').click();
      flush();
      expect([says('list'), says('tree')]).toEqual([pressed, pressed]);
      vi.advanceTimersByTime(150);
      flush();
      expect([says('list'), says('tree')]).toEqual([busy, busy]);
      expect(document.activeElement).toBe(button('list'));
      button('list').click();
      flush();
      expect(runs).toBe(2);
      expect(treeRow().getAttribute('aria-busy')).toBe('true');
      work.settle(true);
      await work.promise;
      await Promise.resolve();
      flush();
      // takes a press again; the spinner, once shown, a while more
      expect(says('list')).toEqual({ ...idle, rowState: true, spinner: true, iconHidden: true });
      vi.advanceTimersByTime(400);
      flush();
      expect([says('list'), says('tree')]).toEqual([idle, idle]);
      expect(document.activeElement).toBe(button('list'));
      expect(treeRow().hasAttribute('aria-busy')).toBe(false);
    } finally {
      dispose();
      container.remove();
    }
  });
});

describe('a paused button', () => {
  it('follows nothing of its action, and is drawn as it is now once it shows', () => {
    const on = state(true);
    const busy = state(false);
    const shown = state(true);
    const host = document.createElement('div');
    const dispose = render(
      () => (
        <Kept when={shown}>
          {() => <Button icon="x" rowState={on} action={{ label: 'Eye', on, busy, run: () => {} }} />}
        </Kept>
      ),
      host,
    );
    const button = host.querySelector('button')!;
    expect(busy.observed).toBe(true);
    shown.set(false);
    flush();
    expect([on.observed, busy.observed]).toEqual([false, false]);
    busy.set(true);
    expect(button.hasAttribute('aria-busy')).toBe(false);
    shown.set(true);
    flush();
    expect(button.getAttribute('aria-busy')).toBe('true');
    dispose();
    expect([on.observed, busy.observed]).toEqual([false, false]);
  });
});
