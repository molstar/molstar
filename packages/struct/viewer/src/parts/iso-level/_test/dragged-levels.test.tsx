/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The viewer's own dragged fields (ui field §3), as the library's in its `dragged-fields.test.tsx`: live while dragged,
// one step, none when cancelled, right with a host that answers two frames late.

import { flush, render } from '@molstar/ui/dom';
import { derive } from '@molstar/core/reactive';
import { pointer, stubPointerCapture } from '@molstar/ui/testing/gestures';
import { LateHost } from '@molstar/ui/testing/late-host';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { type LayerItem, LayerListModel } from '../../layer-row/layer-list-model.js';
import { LayerRow } from '../../layer-row/layer-row.js';
import { IsoLevelControl } from '../iso-level.js';

beforeAll(() => stubPointerCapture());
const mounted: (() => void)[] = [];
beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] }));
afterEach(() => {
  for (const dispose of mounted.splice(0)) dispose();
  vi.useRealTimers();
  document.body.innerHTML = '';
});

interface Dragged {
  view(h: LateHost<number>): Node;
  target(el: HTMLElement): HTMLElement;
  move(el: HTMLElement, value: number): void;
}

const Fields: Record<string, Dragged> = {
  'IsoLevelControl, a marker': {
    view: (h) =>
      (
        <IsoLevelControl
          stats={{ min: 0, max: 100, mean: 50, sigma: 10 }}
          levels={derive(h.value, (value) => [{ id: 'a', label: 'A', value }])}
          onChange={(_id, v) => h.set(v)}
          gesture={h.gesture}
        />
      ) as Node,
    target: (el) => {
      const plot = el
        .querySelector<HTMLElement>('[data-level]')!
        .closest<HTMLElement>('[data-tip="Drag to move a level"]')!;
      plot.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 48 }) as DOMRect;
      return plot;
    },
    move: (el, v) => void el.dispatchEvent(pointer('pointermove', { x: v, y: 10 })),
  },
  'LayerRow, an amount': {
    view: (h) => {
      const model = new LayerListModel(
        derive(h.value, (v): readonly LayerItem[] => [
          { ref: 'a', kind: 'transparency', where: 'Chain A', value: v / 100, order: 0 } as never,
        ]),
        {
          edit: () => {
            h.gesture.begin();
            return {
              phase: 'open',
              update: (v: unknown) => h.set(Math.round((v as number) * 100)),
              commit: async () => h.gesture.commit(),
              cancel: async () => h.gesture.cancel(),
            };
          },
        } as never,
      );
      return (<LayerRow model={model} layer="a" />) as Node;
    },
    target: (el) => el.querySelector<HTMLInputElement>('[type=range]')!,
    move: (el, v) => {
      (el as HTMLInputElement).value = String(v);
      el.dispatchEvent(new Event('input', { bubbles: true }));
    },
  },
};

describe.each(Object.entries(Fields))('%s', (_name, f) => {
  const mount = (late: number) => {
    const h = new LateHost<number>(50, late);
    const el = document.createElement('div');
    document.body.append(el);
    mounted.push(render(() => f.view(h), el));
    flush();
    const target = f.target(el);
    return {
      h,
      to(v: number) {
        f.move(target, v);
        h.frame();
      },
      press: () => target.dispatchEvent(pointer('pointerdown', { x: 50, y: 10 })),
      release: (v: number) => target.dispatchEvent(pointer('pointerup', { x: v, y: 10 })),
      escape: () =>
        target.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true })),
    };
  };

  it('live while dragged, one step; cancelled, none and the value before', () => {
    const { h, to, press, release, escape } = mount(0);
    press();
    for (const v of [51, 55, 60]) {
      to(v);
      expect(h.value.value).toBeCloseTo(v, 5);
    }
    release(60);
    h.frame();
    expect([h.value.value, h.steps, h.cancels]).toEqual([60, 1, 0]);
    h.steps = 0;
    press();
    to(70);
    escape();
    to(80);
    release(80);
    h.frame();
    expect([h.value.value, h.steps, h.cancels]).toEqual([60, 0, 1]);
  });

  it('a host two frames late: there and back ends where it was let go; Escape before it answered, the value before', () => {
    const { h, to, press, release, escape } = mount(2);
    press();
    for (const v of [60, 70, 50]) to(v);
    release(50);
    h.frame(4);
    expect(h.value.value).toBe(50);
    press();
    to(70);
    escape();
    release(70);
    h.frame(4);
    expect(h.value.value).toBe(50);
  });
});
