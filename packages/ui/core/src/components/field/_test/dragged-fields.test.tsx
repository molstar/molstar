/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every field of the library that a press or a drag changes, one table (field §3): live while dragged, one step, none
// when cancelled, and right with a host that answers two frames late. The form's own rows are `params-drags.test.tsx`.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { type Child, flush, flushFrame, render } from '../../../dom/index.js';
import { ParamsForm } from '../../../forms/params/params-form.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { state } from '../../../state.js';
import { pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { LateHost } from '../../../testing/late-host.js';
import { ColorPicker } from '../../color/color-picker.js';
import { PlaybackBar } from '../../playback/playback-bar.js';
import { TimelineRow } from '../../playback/timeline-row.js';
import { TransferFunction, type TransferPoint } from '../../transfer-function/transfer-function.js';
import { ChoiceRow } from '../choice-row.js';
import { Interval } from '../interval.js';
import { NumberField } from '../number-field.js';
import { Slider } from '../slider.js';

beforeAll(() => stubPointerCapture());
beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] }));
const mounted: (() => void)[] = [];
afterEach(() => {
  for (const dispose of mounted.splice(0)) dispose();
  vi.useRealTimers();
  document.body.innerHTML = '';
});

interface Field {
  readonly initial: unknown;
  view(h: LateHost<any>, gesture: boolean): Child;
  /** What is pressed. */
  target(el: HTMLElement): Element;
  /** Moved to the i-th place (0: where the value is at first). */
  move(el: Element, i: number): void;
  /** The value at the i-th place. */
  at(i: number): unknown;
  /** The place a range's knob shows; none: it has no knob of its own. */
  knob?: boolean;
  /** It takes no gesture: a seek, each told as it is. */
  seeks?: boolean;
}
const g = (h: LateHost<any>, on: boolean) => (on ? { gesture: h.gesture } : {});
const range =
  (n = 0) =>
  (el: HTMLElement) =>
    el.querySelectorAll<HTMLInputElement>('[type=range]')[n];
const slide = (to: (i: number) => number) => (el: Element, i: number) => {
  (el as HTMLInputElement).value = String(to(i));
  el.dispatchEvent(new Event('input', { bubbles: true }));
};
const Points: TransferPoint[] = [
  { x: 0, alpha: 0, color: 0xff0000 },
  { x: 50, alpha: 0.5, color: 0x00ff00 },
  { x: 100, alpha: 1, color: 0x0000ff },
];
const box = (el: HTMLElement) => {
  el.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
  return el;
};

const Fields: Record<string, Field> = {
  Slider: {
    initial: 50,
    view: (h, on) => <Slider value={h.value} min={0} max={100} step={1} onChange={h.set} {...g(h, on)} />,
    target: range(),
    move: slide((i) => 50 + i),
    at: (i) => 50 + i,
    knob: true,
  },
  'Interval, from': {
    initial: [20, 60],
    view: (h, on) => (
      <Interval value={h.value} min={0} max={100} step={1} ends={['from', 'to']} onChange={h.set} {...g(h, on)} />
    ),
    target: range(0),
    move: slide((i) => 20 + i),
    at: (i) => [20 + i, 60],
    knob: true,
  },
  'Interval, to': {
    initial: [20, 60],
    view: (h, on) => (
      <Interval value={h.value} min={0} max={100} step={1} ends={['from', 'to']} onChange={h.set} {...g(h, on)} />
    ),
    target: range(1),
    move: slide((i) => 60 + i),
    at: (i) => [20, 60 + i],
    knob: true,
  },
  'ColorPicker, greys': {
    initial: 0x808080,
    view: (h, on) => <ColorPicker value={h.value} onChange={h.set} {...g(h, on)} />,
    target: (el) => box(el.querySelectorAll<HTMLElement>('[aria-hidden=true]:has(> span)')[1]),
    move: (el, i) => void el.dispatchEvent(pointer('pointermove', { x: 50 + 10 * i, y: 50 })),
    at: (i) => [0x808080, 0x999999, 0xb3b3b3, 0xcccccc][i],
  },
  'TransferFunction, a point': {
    initial: Points,
    view: (h, on) => (
      <TransferFunction
        stats={{ min: 0, max: 100, mean: 50, sigma: 10 }}
        points={h.value}
        onChange={h.set}
        {...g(h, on)}
      />
    ),
    target: (el) => {
      const point = el.querySelector<HTMLElement>('[data-point="1"]')!;
      box(point.closest<HTMLElement>('[data-tip^="Drag a point"]')!);
      return point;
    },
    move: (el, i) => void el.dispatchEvent(pointer('pointermove', { x: 50 + i, y: 50 })),
    at: (i) => [Points[0], { ...Points[1], x: 50 + i }, Points[2]],
  },
  'TimelineRow, frames': {
    initial: 5,
    view: (h) => (
      <TimelineRow model={{ playing: state(false), index: h.value, count: state(20), seek: h.set, togglePlay() {} }} />
    ),
    target: range(),
    move: slide((i) => 5 + i),
    at: (i) => 5 + i,
    knob: true,
    seeks: true,
  },
  'PlaybackBar, frames': {
    initial: 5,
    view: (h) => (
      <PlaybackBar
        frames
        sequence={
          {
            index: h.value,
            count: state(20),
            playing: state(false),
            goTo: h.set,
            next() {},
            previous() {},
            togglePlay() {},
          } as never
        }
      />
    ),
    target: range(),
    move: slide((i) => 5 + i),
    at: (i) => 5 + i,
    knob: true,
    seeks: true,
  },
};

function mount(f: Field, late: number, gesture = !f.seeks) {
  const h = new LateHost<any>(f.initial, late);
  const el = document.createElement('div');
  document.body.append(el);
  mounted.push(render(() => f.view(h, gesture), el));
  flush();
  const target = f.target(el);
  const press = () => target.dispatchEvent(pointer('pointerdown', { x: 50, y: 50 }));
  const release = () => {
    const at = { x: Number.NaN, y: 50 };
    // a dragged element takes the release's place too: the last one moved to
    at.x = last;
    target.dispatchEvent(pointer('pointerup', at));
    target.dispatchEvent(new Event('change', { bubbles: true }));
  };
  let last = 50;
  const listen = (e: Event) => void (last = (e as PointerEvent).clientX);
  target.addEventListener('pointermove', listen);
  const knob = () => (f.knob ? Number((target as HTMLInputElement).value) : undefined);
  const knobAt = (i: number) => {
    if (!f.knob) return undefined;
    const v = f.at(i);
    return Array.isArray(v) ? v[target === el.querySelectorAll('[type=range]')[0] ? 0 : 1] : v;
  };
  return { h, el, target, press, release, knob, knobAt };
}
const escape = () => new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });

describe.each(Object.entries(Fields))('%s', (_name, f) => {
  it('live while dragged, one step', () => {
    const { h, target, press, release } = mount(f, 0);
    press();
    for (const i of [1, 2, 3]) {
      f.move(target, i);
      h.frame();
      expect(h.value.value).toEqual(f.at(i));
    }
    release();
    h.frame();
    expect(h.value.value).toEqual(f.at(3));
    if (!f.seeks) expect([h.steps, h.cancels]).toEqual([1, 0]);
  });

  it('cancelled: no step, the value before', () => {
    const { h, target, press, release, knob, knobAt } = mount(f, 0);
    press();
    f.move(target, 1);
    h.frame();
    target.dispatchEvent(escape());
    f.move(target, 3);
    h.frame();
    release();
    h.frame();
    expect(h.value.value).toEqual(f.at(0));
    expect(knob()).toEqual(knobAt(0));
    if (!f.seeks) expect([h.steps, h.cancels]).toEqual([0, 1]);
  });

  it('a host two frames late: there and back ends where it was let go, the knob there meanwhile', () => {
    const { h, target, press, release, knob, knobAt } = mount(f, 2);
    press();
    // there and back before the host has the first
    for (const i of [1, 2, 0]) {
      f.move(target, i);
      h.frame();
      expect(knob()).toEqual(knobAt(i));
    }
    release();
    expect(knob()).toEqual(knobAt(0));
    h.frame(4);
    expect(h.value.value).toEqual(f.at(0));
    expect(knob()).toEqual(knobAt(0));
  });

  it('a host two frames late: Escape before it answered puts the value before back', () => {
    for (const gesture of f.seeks ? [false] : [true, false]) {
      const { h, target, press, release, knob, knobAt } = mount(f, 2, gesture);
      press();
      f.move(target, 2);
      h.frame();
      target.dispatchEvent(escape());
      release();
      h.frame(4);
      expect(h.value.value).toEqual(f.at(0));
      expect(knob()).toEqual(knobAt(0));
    }
  });

  if (f.knob)
    it('a host two frames late: quick arrows each count', () => {
      const { h, target, knob, knobAt } = mount(f, 2);
      const input = target as HTMLInputElement;
      for (let i = 1; i <= 3; i++) {
        target.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true }));
        // the browser's own step: from where the knob stands
        input.value = String(Number(input.value) + 1);
        input.dispatchEvent(new Event('input', { bubbles: true }));
        target.dispatchEvent(new KeyboardEvent('keyup', { key: 'ArrowRight', bubbles: true }));
        input.dispatchEvent(new Event('change', { bubbles: true }));
      }
      expect(knob()).toEqual(knobAt(3));
      h.frame(4);
      expect(h.value.value).toEqual(f.at(3));
      expect(knob()).toEqual(knobAt(3));
    });

  if (f.knob)
    it('a host that refuses, or is written elsewhere: the knob shows what it has', () => {
      const { h, target, press, release, knob, knobAt } = mount(f, 1000);
      press();
      f.move(target, 2);
      h.frame();
      release();
      expect(knob()).toEqual(knobAt(2));
      vi.advanceTimersByTime(2000);
      expect(knob()).toEqual(knobAt(0));
      press();
      f.move(target, 2);
      h.frame();
      release();
      h.value.set(f.at(1));
      flush();
      expect(knob()).toEqual(knobAt(1));
    });
});

describe('two fingers on an interval', () => {
  const touch = (type: string, id: number) =>
    new PointerEvent(type, {
      bubbles: true,
      cancelable: true,
      pointerId: id,
      pointerType: 'touch',
      button: 0,
      buttons: type === 'pointerup' ? 0 : 1,
    });
  it('the edit is the first finger’s: the second knob waits, stays where it is, and drags once the first let go', () => {
    const { h, el } = mount(Fields['Interval, from'], 0);
    const [lo, hi] = el.querySelectorAll<HTMLInputElement>('[type=range]');
    const to = (r: HTMLInputElement, v: number) => {
      r.value = String(v);
      r.dispatchEvent(new Event('input', { bubbles: true }));
      h.frame();
    };
    lo.dispatchEvent(touch('pointerdown', 1));
    to(lo, 25);
    hi.dispatchEvent(touch('pointerdown', 2));
    to(hi, 80);
    expect([h.value.value, hi.value]).toEqual([[25, 60], '60']);
    hi.dispatchEvent(touch('pointerup', 2));
    hi.dispatchEvent(new Event('change', { bubbles: true }));
    expect([h.steps, h.cancels]).toEqual([0, 0]);
    to(lo, 30);
    lo.dispatchEvent(touch('pointerup', 1));
    expect([h.value.value, h.steps, h.cancels]).toEqual([[30, 60], 1, 0]);
    hi.dispatchEvent(touch('pointerdown', 2));
    to(hi, 80);
    hi.dispatchEvent(touch('pointerup', 2));
    expect([h.value.value, h.steps, h.cancels]).toEqual([[30, 80], 2, 0]);
  });
});

describe('a host that throws', () => {
  it('at the last value: the edit is let go, Escape is the app’s again, and the error reaches the app', () => {
    for (const f of [Fields.Slider, Fields['ColorPicker, greys']]) {
      const { h, target, press, release } = mount(f, 0);
      const errors: unknown[] = [];
      const onError = (e: ErrorEvent) => {
        e.preventDefault();
        errors.push(e.error);
      };
      window.addEventListener('error', onError);
      press();
      const set = vi.spyOn(h.value, 'set').mockImplementation(() => {
        throw new Error('no room');
      });
      f.move(target, 2);
      release();
      set.mockRestore();
      window.removeEventListener('error', onError);
      expect(errors.map(String)).toContain('Error: no room');
      expect(h.steps).toBe(1);
      const e = escape();
      document.body.dispatchEvent(e);
      expect(e.defaultPrevented).toBe(false);
    }
  });
});

describe('an item of a list', () => {
  it('a slider in it dragged is one edit of the list’s row, a cancel puts the item back', async () => {
    const list = PD.ObjectList(
      { angle: PD.Numeric(10, { min: 0, max: 100, step: 1 }) },
      (o: { angle: number }) => `Item ${o.angle}`,
      { defaultValue: [{ angle: 10 }] },
    );
    const log: string[] = [];
    let value: unknown = [{ angle: 10 }];
    const form = new ParamsFormModel({ list }, { list: [{ angle: 10 }] } as never, {
      transactions: {
        begin: () => {
          log.push('begin');
          const base = value;
          const tx = {
            phase: 'open',
            base,
            value,
            committed: base,
            update(v: unknown) {
              value = v;
              tx.value = v;
              log.push('update');
            },
            commit: async () => {
              log.push('commit');
              tx.phase = 'settled';
              tx.committed = value;
              end({ ok: true });
              return { ok: true };
            },
            cancel: async () => {
              log.push('cancel');
              tx.phase = 'cancelled';
              value = base;
              const o = { ok: false, reason: '' };
              end(o);
              return o;
            },
            outcome: new Promise((r) => (end = r)),
          };
          return tx as never;
        },
      },
    });
    let end!: (o: unknown) => void;
    const el = document.createElement('div');
    document.body.append(el);
    mounted.push(render(() => <ParamsForm form={form} />, el));
    flush();
    el.querySelector<HTMLElement>('button[data-tip^=Edit], button[title^=Edit], button[aria-label^=Edit]')!.click();
    flush();
    const input = el.querySelector<HTMLInputElement>('[type=range]')!;
    const drag = (places = [20, 30, 40]) => {
      input.dispatchEvent(pointer('pointerdown', { x: 0, y: 0 }));
      for (const v of places) {
        input.value = String(v);
        input.dispatchEvent(new Event('input', { bubbles: true }));
        flushFrame();
        flush();
      }
    };
    drag();
    input.dispatchEvent(pointer('pointerup', { x: 0, y: 0 }));
    expect(log).toEqual(['begin', 'update', 'update', 'update', 'commit']);
    expect(value).toEqual([{ angle: 40 }]);
    // (the list's row was loaded with it, as its owner does)
    form.load({ list: value } as never);
    flush();
    log.length = 0;
    drag([50, 60]);
    input.dispatchEvent(escape());
    await Promise.resolve();
    flush();
    expect(log.at(-1)).toBe('cancel');
    expect(log.filter((l) => l === 'begin')).toHaveLength(1);
    expect([value, (form.values.value as { list: unknown }).list]).toEqual([[{ angle: 40 }], [{ angle: 40 }]]);
  });
});

describe('an app’s own fields', () => {
  const show = (view: () => Child) => {
    const el = document.createElement('div');
    document.body.append(el);
    mounted.push(render(view, el));
    flush();
    return el;
  };
  const described = (input: Element) =>
    (input.getAttribute('aria-describedby') ?? '')
      .split(' ')
      .map((id) => document.getElementById(id)?.textContent)
      .join('');

  it('every typed number says its unit', () => {
    const el = show(() => (
      <>
        <Slider value={1} min={0} max={2} unit="Å" onChange={() => {}} />
        <Interval value={[1, 2]} unit="Å" ends={['from', 'to']} onChange={() => {}} />
        <NumberField value={1} unit="Å" onChange={() => {}} />
      </>
    ));
    const typed = [...el.querySelectorAll('[type=text]')];
    expect(typed.map(described)).toEqual(['Å', 'Å', 'Å', 'Å']);
  });

  it('an interval: out as a whole, named as a group', () => {
    const off = state(true);
    const el = show(() => (
      <>
        <span id="label">Range</span>
        {[{ min: 0, max: 9 }, {}].map((bounds) => (
          <Interval
            value={[1, 2]}
            ends={['from', 'to']}
            onChange={() => {}}
            disabled={off}
            aria-labelledby="label"
            {...bounds}
          />
        ))}
      </>
    ));
    const inputs = () => [...el.querySelectorAll('input')].map((i) => i.disabled);
    expect(inputs()).toEqual([true, true, true, true]);
    off.set(false);
    flush();
    expect(inputs()).toEqual([false, false, false, false]);
    expect(el.querySelectorAll('[role=group][aria-labelledby=label]')).toHaveLength(2);
  });

  it('a choice: its help beside its label, out as a whole, several values shown as none', () => {
    const off = state(false);
    const several = state(true);
    const picks: string[] = [];
    const el = show(() => (
      <ChoiceRow
        label="Method"
        help={<button type="button">?</button>}
        options={[
          ['a', 'Align'],
          ['b', 'Fit'],
        ]}
        value={state<string | undefined>('b')}
        onChange={(v) => picks.push(v)}
        disabled={off}
        several={several}
      />
    ));
    const label = el.querySelector('[data-field] > span')!;
    expect([label.textContent, !!label.querySelector('button')]).toEqual(['Method?', true]);
    const button = el.querySelector<HTMLButtonElement>('[aria-haspopup=listbox]')!;
    expect([button.textContent, button.getAttribute('aria-description')]).toEqual(['—', 'Several values']);
    button.click();
    flush();
    const options = [...document.querySelectorAll<HTMLElement>('[role=option]')];
    expect(options.filter((o) => o.getAttribute('aria-selected') === 'true')).toEqual([]);
    options[1].click();
    flush();
    expect(picks).toEqual(['b']);
    several.set(false);
    off.set(true);
    flush();
    expect([button.textContent, button.hasAttribute('aria-description'), button.disabled]).toEqual([
      'Fit',
      false,
      true,
    ]);
  });
});
