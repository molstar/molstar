/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every field that a press or a drag changes (field §3): one step a drag, the value before put back by Escape, a lost
// pointer and the field's removal, a key held one step; with the form's transactions and without them.

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { Transactions } from '../../../commands/transactions.js';
import { flushFrame, render } from '../../../dom/index.js';
import { showPopovers } from '../../../testing/popovers.js';
import { pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { ParamsFormModel } from '../../params-form.js';
import { ParamsForm } from '../params-form.js';

let hidePopovers = () => {};
beforeAll(() => {
  stubPointerCapture();
  hidePopovers = showPopovers();
});
afterAll(() => hidePopovers());
afterEach(() => {
  document.body.innerHTML = '';
});

const tick = () => new Promise((r) => setTimeout(r, 0));
const Box = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;

/** A drag of one field: where it is pressed, how it moves. */
interface Drag {
  readonly param: PD.Any;
  /** What is pressed (after what opens it). */
  target(container: HTMLElement): Promise<Element> | Element;
  move(el: Element, i: number): void;
}

const slide = (el: Element, v: number) => {
  (el as HTMLInputElement).value = String(v);
  el.dispatchEvent(new Event('input', { bubbles: true }));
};
const opened = async (container: HTMLElement, selector: string) => {
  container.querySelector<HTMLElement>('[aria-haspopup=dialog]')!.click();
  await tick();
  const el = document.querySelector<HTMLElement>(selector)!;
  el.getBoundingClientRect = Box;
  return el;
};

const Drags: Record<string, Drag> = {
  number: {
    param: PD.Numeric(50, { min: 0, max: 100, step: 1 }),
    target: (c) => c.querySelector('input[type=range]')!,
    move: (el, i) => slide(el, 50 + i),
  },
  interval: {
    param: PD.Interval([20, 60], { min: 0, max: 100, step: 1 }),
    target: (c) => c.querySelector('input[type=range]')!,
    move: (el, i) => slide(el, 20 + i),
  },
  color: {
    param: PD.Color(0x3362b2 as never),
    target: (c) => opened(c, '[role=dialog] [aria-hidden=true]:has(> span)'),
    move: (el, i) => void el.dispatchEvent(pointer('pointermove', { x: 10 + 10 * i, y: 40 })),
  },
  'line graph': {
    param: PD.LineGraph([Vec2.create(0, 0), Vec2.create(0.5, 0.5), Vec2.create(1, 1)]),
    target: async (c) => {
      const svg = await opened(c, '[role=dialog] svg[viewBox="0 0 240 96"]');
      return svg.querySelectorAll('circle')[1];
    },
    move: (el, i) => void el.dispatchEvent(pointer('pointermove', { x: 50 + i, y: 20 })),
  },
};

async function setup(d: Drag, transactions: boolean) {
  const initial = { field: d.param.defaultValue };
  const ends: string[] = [];
  const changes: unknown[] = [];
  const tx = new Transactions({ endGesture: (_g, o) => ends.push(o.discard ? 'discard' : 'step') });
  const committed = new State<{ field: unknown }>(initial);
  const form = new ParamsFormModel({ field: d.param }, initial as never, {
    ...(transactions
      ? {
          transactions: {
            begin: () =>
              tx.begin<unknown>({
                key: 'field',
                read: derive(committed, (v) => v.field),
                send: async (value) => {
                  committed.set({ field: value });
                  return { ok: true };
                },
              }),
          },
        }
      : {}),
    onChange: (v) => changes.push((v as { field: unknown }).field),
  });
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(() => <ParamsForm form={form} />, container);
  const target = await d.target(container);
  const settled = async () => {
    flushFrame();
    await tx.idle();
    await tick();
  };
  return { form, ends, changes, committed, target, dispose, settled, value: () => form.values.value.field as unknown };
}

const down = () => pointer('pointerdown', { x: 50, y: 50 });
const up = (at = { x: 53, y: 20 }) => pointer('pointerup', at);
const escape = () => new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });

describe.each(Object.entries(Drags))('a drag of a %s field', (_name, d) => {
  it('is one step, however many moves', async () => {
    const s = await setup(d, true);
    s.target.dispatchEvent(down());
    for (let i = 1; i <= 3; i++) {
      d.move(s.target, i);
      flushFrame();
      await tick();
    }
    s.target.dispatchEvent(up());
    s.target.dispatchEvent(new Event('change', { bubbles: true }));
    await s.settled();
    expect(s.value()).not.toEqual(d.param.defaultValue);
    expect(s.committed.value.field).toEqual(s.value());
    expect(s.ends).toEqual(['step']);
  });

  it.each(['with transactions', 'without'])(
    'Escape puts the value before back, and the rest of the drag changes nothing (%s)',
    async (how) => {
      const s = await setup(d, how === 'with transactions');
      s.target.dispatchEvent(down());
      d.move(s.target, 1);
      flushFrame();
      await tick();
      const e = escape();
      let heard = 0;
      const outside = () => heard++;
      document.addEventListener('keydown', outside);
      s.target.dispatchEvent(e);
      document.removeEventListener('keydown', outside);
      await s.settled();
      expect(s.value()).toEqual(d.param.defaultValue);
      // the hand still on it: neither a move, nor the release, is an edit
      d.move(s.target, 3);
      flushFrame();
      await tick();
      s.target.dispatchEvent(up());
      s.target.dispatchEvent(new Event('change', { bubbles: true }));
      await s.settled();
      expect(s.value()).toEqual(d.param.defaultValue);
      expect(s.ends).toEqual(how === 'with transactions' ? ['discard'] : []);
      // the key was the drag's: nothing else (an overlay, the app's ladder) heard it
      expect(e.defaultPrevented).toBe(true);
      expect(heard).toBe(0);
    },
  );

  it.each(['with transactions', 'without'])('a pointer lost puts the value before back (%s)', async (how) => {
    const s = await setup(d, how === 'with transactions');
    s.target.dispatchEvent(down());
    d.move(s.target, 1);
    flushFrame();
    await tick();
    d.move(s.target, 2);
    s.target.dispatchEvent(pointer('pointercancel', { x: 55, y: 20 }));
    await s.settled();
    expect(s.value()).toEqual(d.param.defaultValue);
    expect(s.ends).toEqual(how === 'with transactions' ? ['discard'] : []);
  });

  it('a release that never came: the next move with no button held puts the value before back', async () => {
    const s = await setup(d, true);
    s.target.dispatchEvent(down());
    d.move(s.target, 1);
    flushFrame();
    await tick();
    s.target.dispatchEvent(pointer('pointermove', { x: 58, y: 20 }, 0));
    await s.settled();
    expect(s.value()).toEqual(d.param.defaultValue);
    expect(s.ends).toEqual(['discard']);
  });

  it('removed in the middle of it, the value before is put back', async () => {
    const s = await setup(d, true);
    s.target.dispatchEvent(down());
    d.move(s.target, 1);
    flushFrame();
    await tick();
    s.dispose();
    await s.settled();
    expect(s.committed.value.field).toEqual(d.param.defaultValue);
    expect(s.ends).toEqual(['discard']);
  });

  it('a press that moves nothing is no step', async () => {
    const s = await setup(d, true);
    if (_name === 'color') return; // a press on a palette is a pick
    s.target.dispatchEvent(down());
    s.target.dispatchEvent(up({ x: 50, y: 50 }));
    await s.settled();
    expect(s.value()).toEqual(d.param.defaultValue);
    expect(s.ends).toEqual([]);
  });

  it('is set once a frame', async () => {
    const s = await setup(d, false);
    s.target.dispatchEvent(down());
    flushFrame();
    s.changes.length = 0;
    for (let i = 1; i <= 5; i++) d.move(s.target, i);
    flushFrame();
    expect(s.changes).toHaveLength(1);
    s.dispose();
  });
});

describe('a key held on a slider', () => {
  it.each(['number', 'interval'])('%s: one step from its press to its release', async (name) => {
    const s = await setup(Drags[name], true);
    const key = (type: string, repeat = false) =>
      s.target.dispatchEvent(new KeyboardEvent(type, { key: 'ArrowRight', bubbles: true, repeat }));
    for (let i = 1; i <= 3; i++) {
      key('keydown', i > 1);
      Drags[name].move(s.target, i);
      flushFrame();
      await tick();
    }
    key('keyup');
    await s.settled();
    expect(s.ends).toEqual(['step']);
    key('keydown');
    Drags[name].move(s.target, 4);
    key('keyup');
    await s.settled();
    expect(s.ends).toEqual(['step', 'step']);
  });
});
