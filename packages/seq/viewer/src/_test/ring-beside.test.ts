// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A ring beside the linear section it leads in the viewer (_spec/README.md "Behaviors", The window): the browser's
// events (pointermove, pointerdown, pointerup, click) on the canvas; a press on the ring's band centres the window
// there, a drag on its arc pans it, its ends resize it, the follower's viewport moved with it and nothing selected; the
// keyboard as the window's; a stacked ring keeps its press (a selection).

import { createSeqSpec } from '@molstar/seq-core/lang';
import type { RingPlacement } from '@molstar/seq-core/render';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { RecordingContext } from '../canvas/_test/recording.js';
import { viewerItem } from '../config.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const Ring = '/views/v/ring';
const Detail = '/views/v/detail';
const Length = 600;

/** A cyclic construct as a ring (beside its detail, or stacked) and a detail of three tracks following it. */
function spec(beside: boolean) {
  const b = createSeqSpec({ title: 'beside' });
  const c = b.data.sequence('c', { alphabet: 'dna', letters: 'ACGT'.repeat(Length / 4), cyclic: true });
  const f = b.data.ranges('f', {
    target: c,
    rows: { start: [0, 300], end: [600, 320], id: ['all', 'site'], label: ['all', 'site'] },
  });
  b.views.view('v', (v) => {
    const ring = v.section('ring', { of: c, layout: 'rings', ...(beside ? { beside: 'start' as const } : {}) });
    ring.track('f').layer('f', { type: 'ranges', data: f });
    const d = v.section('detail', { of: c, follow: ring });
    d.track('f').layer('f', { type: 'ranges', data: f });
    d.track('l').layer('l', { type: 'letters' });
    d.track('r').layer('r', { type: 'ruler' });
  });
  return b.build();
}

let frames: Frames;
const viewers: SeqViewer[] = [];
beforeEach(() => {
  frames = installFrames();
  vi.stubGlobal(
    'ResizeObserver',
    class {
      observe() {}
      unobserve() {}
      disconnect() {}
    },
  );
  vi.spyOn(HTMLElement.prototype, 'clientWidth', 'get').mockReturnValue(640);
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation(function (this: HTMLCanvasElement) {
    return ((this as any).__ctx ??= new RecordingContext());
  });
});
afterEach(() => {
  for (const v of viewers.splice(0)) v.retire();
  frames.restore();
  document.body.textContent = '';
});

async function mount(beside = true) {
  const target = document.createElement('div');
  document.body.appendChild(target);
  const v = createSeqViewer(
    { ...DefaultSeqViewerSpec(), ui: { canvas: true }, config: [[viewerItem('view.jumpMs'), 0]] },
    target,
  );
  viewers.push(v);
  await v.load(spec(beside));
  await v.settle();
  frames.flush();
  v.view.setRange(Ring, 100, 160);
  frames.flush();
  const container = target.querySelector<HTMLElement>('[role="application"]')!;
  const canvas = container.querySelector('canvas')!;
  let captured: Element | undefined;
  container.setPointerCapture = () => {
    captured = container;
  };
  container.hasPointerCapture = () => captured === container;
  container.releasePointerCapture = () => {
    captured = undefined;
  };
  const pointer = (type: string, el: Element, p: { x: number; y: number }) =>
    el.dispatchEvent(
      new PointerEvent(type, {
        clientX: p.x,
        clientY: p.y,
        bubbles: true,
        cancelable: true,
        button: 0,
        buttons: type === 'pointerup' ? 0 : 1,
        pointerId: 1,
        pointerType: 'mouse',
      }),
    );
  /** A gesture as the browser sends it: move, down, the moves, up, click (on what holds the capture). */
  const gesture = (...at: { x: number; y: number }[]) => {
    pointer('pointermove', canvas, at[0]);
    pointer('pointerdown', canvas, at[0]);
    for (const p of at.slice(1)) pointer('pointermove', captured ?? canvas, p);
    const t = captured ?? canvas;
    const last = at[at.length - 1];
    pointer('pointerup', t, last);
    captured = undefined;
    t.dispatchEvent(
      new MouseEvent('click', { clientX: last.x, clientY: last.y, bubbles: true, cancelable: true, detail: 1 }),
    );
    frames.flush();
  };
  const ring = () => v.frame!.layout.sections.find((s) => s.section.address === Ring)!.placement as RingPlacement;
  /** The page point of a unit on the ring, half way down its rings. */
  const on = (unit: number) => {
    const p = ring();
    p.warp.map(p.frameX(unit), p.depth / 2);
    return { x: p.warp.px, y: p.warp.py };
  };
  return { v, gesture, on };
}

const windowOf = (v: SeqViewer, section: string) => {
  const w = v.view.get(section)!;
  return [w.start, w.end];
};

describe('a ring beside its follower: the window’s press and drag', () => {
  it('a press on the band outside the window centres it there; the follower moves; nothing is selected', async () => {
    const { v, gesture, on } = await mount();
    gesture(on(400));
    const [s, e] = windowOf(v, Ring);
    expect((s + e) / 2).toBeCloseTo(400, 0);
    expect(e - s).toBeCloseTo(60, 6);
    const d = v.frame!.layout.sections.find((x) => x.section.address === Detail)!;
    expect(d.axis!.u0).toBeCloseTo(s, 0);
    expect(d.axis!.u1).toBeCloseTo(e, 0);
    expect(v.selection.value.value.shown.parts.length).toBe(0);
  });

  it('a drag on the arc pans it; a drag of its end resizes it about the other; Esc puts it back', async () => {
    const { v, gesture, on } = await mount();
    gesture(on(130), on(150), on(180));
    let [s, e] = windowOf(v, Ring);
    expect(s).toBeCloseTo(150, 0);
    expect(e).toBeCloseTo(210, 0);
    gesture(on(210), on(240), on(260));
    [s, e] = windowOf(v, Ring);
    expect(s).toBeCloseTo(150, 0);
    expect(e).toBeCloseTo(260, 0);
    const d = v.frame!.layout.sections.find((x) => x.section.address === Detail)!;
    expect(d.axis!.u1).toBeCloseTo(260, 0);
    expect(v.selection.value.value.shown.parts.length).toBe(0);
    // a press outside centred it; Esc during the drag puts it back where the press found it
    const before = windowOf(v, Ring);
    const a = on(400);
    expect(v.input.down(a.x, a.y)).toBe(true);
    expect(windowOf(v, Ring)[0]).toBeCloseTo(345, 0);
    expect(v.input.key({ key: 'Escape' })).toBe(true);
    v.input.up();
    expect(windowOf(v, Ring)).toEqual(before);
  });

  it('a px pan on the follower moves its viewport by the px over its own data width (the view’s less the ring’s)', async () => {
    const { v } = await mount();
    const d = v.frame!.layout.sections.find((x) => x.section.address === Detail)!;
    const width = d.axis!.width;
    expect(v.view.get(Detail)!.width).toBeCloseTo(width, 6);
    const [s0, e0] = windowOf(v, Detail);
    const box = d.tracks[1].box;
    expect(v.input.wheel(box.x + box.width / 2, box.y + 2, { deltaX: 100, deltaY: 0, deltaMode: 0 })).toBe(true);
    frames.flush();
    const [s1, e1] = windowOf(v, Detail);
    expect(e1 - s1).toBeCloseTo(e0 - s0, 6);
    expect(s1 - s0).toBeCloseTo((100 * (e0 - s0)) / width, 3);
  });

  it('the keyboard as the window’s: its slider’s steps move it', async () => {
    const { v } = await mount();
    await v.execute('window.pan-on', { section: Ring });
    frames.flush();
    const [s, e] = windowOf(v, Ring);
    expect(s).toBeGreaterThan(100);
    expect(e - s).toBeCloseTo(60, 6);
  });

  it('a stacked ring keeps its press: a drag along its band selects an arc, the window kept', async () => {
    const { v, gesture, on } = await mount(false);
    gesture(on(300), on(310), on(330));
    expect(windowOf(v, Ring)).toEqual([100, 160]);
    expect(v.selection.value.value.shown.parts.length).toBeGreaterThan(0);
  });
});
