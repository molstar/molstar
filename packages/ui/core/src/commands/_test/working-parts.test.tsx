/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Each part that takes an action, at work (action §5): answered before the work starts, the paint held; a spinner after
// a wait; the focus kept. The same for a command, an own action with a promise, and a value on its way.

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { Action } from '../../components/action/action.js';
import { ActionFooter } from '../../components/action-footer/action-footer.js';
import { ActionToolbar, Button } from '../../components/button/button.js';
import { Pending } from '../../components/button/pending.js';
import { openMenu } from '../../components/context-menu/context-menu.js';
import { Switch } from '../../components/switch/switch.js';
import { Toolbar } from '../../components/toolbar/toolbar.js';
import { SwitchRow } from '../../components/view/switch-row.js';
import { flush, render } from '../../dom/index.js';
import { CommandManager } from '../manager.js';
import { Transactions, type TxSent } from '../transactions.js';

const undo: (() => void)[] = [];
beforeEach(() => {
  vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] });
});
afterEach(() => {
  for (const f of undo.splice(0)) f();
  vi.useRealTimers();
  document.body.innerHTML = '';
});

const host = (draw: () => unknown) => {
  const el = document.createElement('div');
  document.body.append(el);
  undo.push(render(draw as never, el));
  flush();
  return el;
};
/** Microtasks, then what they set drawn. */
const settle = async () => {
  for (let i = 0; i < 40; i++) await Promise.resolve();
  flush();
};
const held = <T = void>() => {
  let done!: (v: T) => void;
  const promise = new Promise<T>((r) => (done = r));
  return { promise, done };
};
const spinner = (el: Element) => el.querySelector('.msui-working-spinner');

type Source = CommandManager<any> | undefined;
const parts: Record<string, (action: Action, source: Source) => HTMLElement> = {
  'a button with an icon': (a, s) => host(() => <Button action={a} source={s} />).querySelector('button')!,
  'a button of words alone': (a, s) =>
    host(() => <Button action={{ ...a, icon: undefined } as Action} source={s} labelled />).querySelector('button')!,
  "a block's toolbar": (a, s) =>
    host(() => <ActionToolbar label="T" actions={[{ id: 'a', ...a }]} source={s} />).querySelector('button')!,
  "a toolbar's button": (a, s) =>
    host(() => <Toolbar source={s} groups={[{ id: 'g', label: 'G', items: [{ id: 'a', ...a }] }]} />).querySelector(
      'button',
    )!,
  "a footer's": (a, s) => host(() => <ActionFooter action={a} source={s} />).querySelector('button')!,
  "a footer's lesser": (a, s) => host(() => <ActionFooter secondary={a} source={s} />).querySelector('button')!,
  'a switch': (a, s) => host(() => <Switch action={a} source={s} />).querySelector('button')!,
  "a row's switch": (a, s) =>
    host(() => <SwitchRow label="Row" action={a} source={s} />).querySelector('[role="switch"]')!,
};

describe('a press is answered before its work, by every part', () => {
  for (const [name, mount] of Object.entries(parts)) {
    const answers = async (action: Action, source: Source, paint: { done(): void }, ran: () => boolean) => {
      const b = mount(action, source);
      b.focus();
      b.click();
      flush();
      const now = () => [b.getAttribute('aria-busy'), b.getAttribute('aria-disabled'), !!spinner(b), ran()];
      expect(now()).toEqual(['true', 'true', false, false]);
      vi.advanceTimersByTime(150);
      flush();
      expect(now()).toEqual(['true', 'true', true, false]);
      paint.done();
      await settle();
      expect(ran()).toBe(true);
      expect(document.activeElement).toBe(b);
      return b;
    };

    it(`${name}: a command`, async () => {
      const paint = held();
      const work = held();
      const run = vi.fn(async () => {
        await work.promise;
        return {};
      });
      const manager = new CommandManager<object>({ context: new State<object>({}), painted: () => paint.promise });
      manager.register([{ id: 'go', title: 'Go', category: 'T', icon: 'play', run }]);
      const told: string[] = [];
      manager.outcomes.subscribe((o) => told.push(o.kind));
      const b = await answers({ command: 'go' }, manager, paint, () => run.mock.calls.length > 0);
      // the second press runs nothing, and is said
      b.click();
      expect(told).toEqual(['blocked']);
      work.done();
      await settle();
      expect([b.getAttribute('aria-busy'), b.getAttribute('aria-disabled')]).toEqual([null, null]);
      expect(run).toHaveBeenCalledTimes(1);
      vi.advanceTimersByTime(400);
      flush();
      expect(spinner(b)).toBeNull();
    });

    it(`${name}: a returned promise`, async () => {
      const paint = held();
      const work = held();
      const run = vi.fn(() => work.promise);
      const action = new Pending().action('go', { label: 'Go', icon: 'play', run }, () => paint.promise);
      const b = await answers(action, undefined, paint, () => run.mock.calls.length > 0);
      b.click();
      work.done();
      await settle();
      expect(b.hasAttribute('aria-busy')).toBe(false);
      expect(run).toHaveBeenCalledTimes(1);
    });
  }

  it('the spinner lies in the icon’s box, or over the words', () => {
    const busy = { label: 'Go', busy: new State(true), run: () => {} };
    const icon = parts['a button with an icon']({ ...busy, icon: 'play' }, undefined);
    const words = parts['a button of words alone'](busy, undefined);
    vi.advanceTimersByTime(150);
    flush();
    expect(spinner(icon)!.parentElement!.dataset.spinner).toBe('slot');
    expect(spinner(words)!.parentElement).toBe(words);
    expect(words.dataset.spinner).toBe('over');
    expect(words.textContent).toBe('Go');
  });

  it('how far it is: the spinner a ring filled so far', async () => {
    const manager = new CommandManager<object>({ context: new State<object>({}) });
    let tell!: (current: number) => void;
    manager.register([
      {
        id: 'go',
        title: 'Go',
        category: 'T',
        run: (_a, _c, _s, o) => {
          tell = (current) => o?.onProgress?.({ current, max: 4 });
          return new Promise(() => {});
        },
      },
    ]);
    const b = parts['a button of words alone']({ command: 'go' }, manager);
    b.click();
    await settle();
    tell(1);
    vi.advanceTimersByTime(150);
    flush();
    expect((spinner(b) as HTMLElement).style.getPropertyValue('--msui-progress')).toBe('25%');
  });

  it('a menu closes on a pick; opened meanwhile, its row is at work and inert', async () => {
    const run = vi.fn(() => new Promise<never>(() => {}));
    const manager = new CommandManager<object>({ context: new State<object>({}) });
    manager.register([{ id: 'go', title: 'Go', category: 'T', icon: 'play', run }]);
    const root = host(() => null);
    const open = () => {
      openMenu({ x: 0, y: 0 }, [{ id: 'a', command: 'go' }], { root, source: manager });
      return root.querySelector<HTMLElement>('[role="menuitem"]');
    };
    open()!.click();
    await settle();
    expect(root.querySelector('[role="menuitem"]')).toBeNull();
    const row = open()!;
    vi.advanceTimersByTime(150);
    flush();
    expect([row.getAttribute('aria-busy'), row.getAttribute('aria-disabled'), !!spinner(row)]).toEqual([
      'true',
      'true',
      true,
    ]);
    row.click();
    expect(root.contains(row)).toBe(true);
    expect(run).toHaveBeenCalledTimes(1);
  });
});

describe('a value on its way (commands §4.8), by a switch and an eye', () => {
  it('stands at what was asked, marked, before it is sent; pressed again turns back; failed, says why', async () => {
    const paint = held();
    const read = new State(false);
    const sends: boolean[] = [];
    let answer = held<TxSent>();
    const tx = new Transactions({ endGesture: () => {}, painted: () => paint.promise });
    const action = tx.action(
      { label: 'Show', icon: 'eye' },
      {
        key: 'k',
        read,
        send: (v) => {
          sends.push(v);
          return answer.promise.then((r) => {
            if (r.ok) read.set(v);
            return r;
          });
        },
      },
    );
    const row = host(() => <SwitchRow label="Row" description="What it is" action={action} />);
    const knob = row.querySelector<HTMLElement>('[role="switch"]')!;
    const eye = parts['a button with an icon'](action, undefined);
    const says = () => [
      knob.getAttribute('aria-checked'),
      eye.getAttribute('aria-pressed'),
      knob.getAttribute('aria-busy'),
      eye.getAttribute('aria-disabled'),
    ];
    knob.click();
    flush();
    expect([says(), sends]).toEqual([['true', 'true', 'true', null], []]);
    // back before it was sent: nothing is
    eye.click();
    flush();
    expect(says()).toEqual(['false', 'false', 'true', null]);
    paint.done();
    await settle();
    expect([says(), sends]).toEqual([['false', 'false', null, null], []]);
    knob.click();
    await settle();
    answer.done({ ok: false, message: 'No server.' });
    await settle();
    expect(says()).toEqual(['false', 'false', null, null]);
    expect(row.textContent).toContain('No server.');
    expect(eye.getAttribute('data-tip')).toBe('No server.');
    expect(eye.getAttribute('aria-description')).toBe('No server.');
    answer = held();
    knob.click();
    await settle();
    expect(row.textContent).toContain('What it is');
    answer.done({ ok: true });
    await settle();
    expect(says()).toEqual(['true', 'true', null, null]);
  });
});
