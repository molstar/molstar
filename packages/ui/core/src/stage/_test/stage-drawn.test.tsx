/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { stubResizeObserver } from '../../shell/_test/fixture.js';
import { Stage } from '../stage.js';
import { type DrawnRaise, raiseDrawn, type RowBox, type StageDrawn } from '../stage-drawn.js';
import { StageModel } from '../stage-model.js';

// What the canvas draws at its bottom edge stays clear of the bottom row (stage §2): a pure rule, and the stage telling it.

const drawn: StageDrawn = { left: { width: 82, height: 82 }, middle: { width: 120, height: 42 } };
const box = (left: number, right: number, bottom = 8, top = 40, status = false): RowBox => ({
  left,
  right,
  bottom,
  top,
  status,
});

describe('raiseDrawn', () => {
  it('nothing over it: it stays on the edge', () => {
    expect(raiseDrawn(drawn, 1000, [box(700, 992), box(90, 300, 8, 40, true)])).toEqual({
      left: 0,
      middle: 0,
      right: 0,
    });
  });

  it('a bar over the middle raises the scale line alone, one over the left corner the axes too', () => {
    expect(raiseDrawn(drawn, 1000, [box(500, 992)])).toEqual({ left: 0, middle: 40, right: 0 });
    expect(raiseDrawn(drawn, 390, [box(8, 382)])).toEqual({ left: 40, middle: 40, right: 0 });
  });

  it('the status stands beside the axes and raises nothing there; above a bar, it raises the scale line past itself', () => {
    const row = [box(90, 382, 48, 108, true), box(8, 382)];
    expect(raiseDrawn(drawn, 390, row)).toEqual({ left: 40, middle: 108, right: 0 });
  });

  it('a gap it does not fit in is passed', () => {
    expect(raiseDrawn({ middle: { width: 100, height: 42 } }, 400, [box(8, 392, 60, 80)]).middle).toBe(0);
    expect(raiseDrawn({ middle: { width: 100, height: 42 } }, 400, [box(8, 392), box(8, 392, 60, 80)]).middle).toBe(80);
  });
});

describe('the stage', () => {
  let dispose = () => {};
  afterEach(() => {
    dispose();
    document.body.innerHTML = '';
  });

  it('starts the status past what is drawn at the left, and tells how far up the rest goes once it changed', () => {
    const sizes = stubResizeObserver();
    vi.stubGlobal('matchMedia', () => ({ matches: false }));
    const model = new StageModel({ empty: false });
    const shown = new State<StageDrawn>(drawn);
    const told: DrawnRaise[] = [];
    const container = document.createElement('div');
    document.body.append(container);
    const stop = render(
      () => (
        <Stage
          model={model}
          canvas={<div />}
          status={<span>Loaded</span>}
          corner={<div data-tools="">tools</div>}
          drawn={shown}
          onDrawnRaise={(r) => told.push(r)}
        />
      ),
      container,
    );
    dispose = () => {
      stop();
      model.dispose();
    };
    flush();
    const root = container.querySelector<HTMLElement>('[data-msui-stage]')!;
    expect(root.style.getPropertyValue('--msui-stage-drawn-left')).toBe('82px');
    const rect = (el: Element, left: number, top: number, right: number, bottom: number) => {
      el.getBoundingClientRect = () =>
        ({ left, top, right, bottom, width: right - left, height: bottom - top }) as DOMRect;
    };
    rect(root, 100, 0, 490, 400);
    const tools = root.querySelector('[data-tools]')!.parentElement!;
    rect(tools, 108, 360, 482, 392);
    sizes.resize(root, { width: 390, height: 400 });
    sizes.resize(tools, { width: 374, height: 32 });
    flush();
    expect(told).toEqual([{ left: 40, middle: 40, right: 0 }]);
    // the same again is not told
    sizes.resize(tools, { width: 374, height: 32 });
    expect(told).toHaveLength(1);
    // nothing drawn: nothing raised, the status back on the edge
    shown.set({});
    flush();
    expect(told.at(-1)).toEqual({ left: 0, middle: 0, right: 0 });
    expect(root.style.getPropertyValue('--msui-stage-drawn-left')).toBe('0px');
  });
});
