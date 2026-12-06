/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { DomHost, flush, render } from '../../dom/index.js';
import { Stage } from '../stage.js';
import { bottomLift, StageModel } from '../stage-model.js';

// The overlay boxes (stage §2): what the app draws over the canvas itself (a scale bar) is declared on the model, and
// the bottom row moves up clear of it at every width, compact included. jsdom lays nothing out: the parts' boxes are
// given, the lift is the custom property the stage writes and the rule its generated CSS holds.

const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/stage.module.css.ts'), 'utf8');

describe('bottomLift', () => {
  const part = (left: number, top: number, right: number, bottom: number) => ({ left, top, right, bottom });
  it('lifts a part above a box under it, a gap clear; none beside it or already above it', () => {
    const box = { x: 140, y: 350, width: 100, height: 30 };
    expect(bottomLift([part(8, 340, 300, 368)], [box])).toBe(368 - 350 + 4);
    expect(bottomLift([part(250, 340, 300, 368)], [box])).toBe(0);
    expect(bottomLift([part(8, 300, 300, 330)], [box])).toBe(0);
    // an empty part (no message) needs none
    expect(bottomLift([part(8, 368, 300, 368)], [box])).toBe(0);
  });

  it('a lift that brings a part onto a box higher up lifts again', () => {
    const boxes = [
      { x: 0, y: 360, width: 100, height: 20 },
      { x: 0, y: 330, width: 100, height: 20 },
    ];
    // first above the low box (370 - 360 + 4 = 14: the part at 346..356, on the high one), then above it
    expect(bottomLift([part(10, 360, 90, 370)], boxes)).toBe(370 - 330 + 4);
  });
});

describe('the model’s overlay boxes', () => {
  it('declared by id, taken back by undefined; an equal box set anew changes nothing', () => {
    const model = new StageModel();
    const seen: number[] = [];
    model.overlayBoxes.subscribe((b) => seen.push(b.length));
    model.setOverlayBox('scale', { x: 1, y: 2, width: 3, height: 4 });
    model.setOverlayBox('scale', { x: 1, y: 2, width: 3, height: 4 });
    expect(model.overlayBoxes.value).toEqual([{ x: 1, y: 2, width: 3, height: 4 }]);
    model.setOverlayBox('scale', undefined);
    model.setOverlayBox('scale', undefined);
    expect(model.overlayBoxes.value).toEqual([]);
    expect(seen.filter((n) => n === 1)).toHaveLength(1);
    model.dispose();
  });
});

describe('the bottom row keeps clear of them', () => {
  beforeEach(() => vi.stubGlobal('matchMedia', () => ({ matches: false })));
  let dispose: (() => void) | undefined;
  afterEach(() => {
    dispose?.();
    document.body.innerHTML = '';
  });

  it('compact: a box under the notice moves the bottom row up clear of it; taken back, the row comes down', () => {
    const frames: (() => void)[] = [];
    vi.spyOn(DomHost, 'requestAnimationFrame').mockImplementation((fn) => frames.push(() => fn(0)));
    const frame = () => {
      while (frames.length) frames.shift()!();
    };
    const model = new StageModel({ empty: false });
    model.setSize(380, 400);
    const container = document.createElement('div');
    document.body.append(container);
    const stop = render(
      () => (
        <Stage
          model={model}
          canvas={<div />}
          status={<span data-notice="">Selection cleared · Restore</span>}
          corner={<span data-tools="">tools</span>}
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
    expect(root.hasAttribute('data-compact')).toBe(true);
    // the boxes as laid out: the stage at 0,0 380×400, the notice on its own line above the toolbar, the tools at the
    // right; each moved up by the lift written (as the CSS would)
    const lift = () => Number.parseFloat(root.style.getPropertyValue('--msui-stage-clear-lift') || '0');
    const rect = (l: number, t: number, r: number, b: number) => () =>
      ({ left: l, right: r, top: t - lift(), bottom: b - lift(), width: r - l, height: b - t }) as DOMRect;
    root.getBoundingClientRect = rect(0, 0, 380, 400);
    const notice = container.querySelector<HTMLElement>('[data-notice]')!;
    notice.getBoundingClientRect = rect(8, 340, 300, 368);
    (container.querySelector<HTMLElement>('[data-tools]')!.parentElement as HTMLElement).getBoundingClientRect = rect(
      334,
      352,
      374,
      392,
    );
    // the scale bar under the notice, at the bottom centre
    model.setOverlayBox('scale', { x: 140, y: 350, width: 100, height: 30 });
    frame();
    expect(lift()).toBe(368 - 350 + 4);
    // the notice clear of the box now: its bottom a gap above the box's top
    expect(notice.getBoundingClientRect().bottom).toBeLessThanOrEqual(350 - 4);
    // the bottom row's rule takes the lift
    expect(css).toMatch(/\.msui-stage-bottom \{[^}]*bottom: calc\([^;]*var\(--msui-stage-clear-lift, 0px\)\);/);
    model.setOverlayBox('scale', undefined);
    frame();
    expect(root.style.getPropertyValue('--msui-stage-clear-lift')).toBe('');
  });
});
