// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import { pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { GraphBench } from '../_stories/graph-bench.js';
import { zoomModel } from '../zoom-model.js';

// The story `Components/Zoom/Graph` (zoom §1): 200 nodes in a zoomable drawing, axe clean; a click on a node selects
// it; the node with `data-msui-grab` drags itself, the view stays.

beforeEach(() => {
  stubPointerCapture();
  vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(
    () =>
      ({
        left: 0,
        top: 0,
        width: 420,
        height: 360,
        right: 420,
        bottom: 360,
        x: 0,
        y: 0,
        toJSON: () => ({}),
      }) as DOMRect,
  );
});
afterEach(() => {
  document.body.innerHTML = '';
});

async function mount() {
  const model = zoomModel();
  const host = document.createElement('div');
  document.body.append(host);
  render(() => <GraphBench model={model} />, host);
  await Promise.resolve();
  const node = (i: number) => host.querySelector<SVGCircleElement>(`[data-node="${i}"]`)!;
  return { host, model, node };
}

describe('Components/Zoom/Graph', () => {
  it('200 nodes in a named drawing, fitted, axe clean', async () => {
    const t = await mount();
    expect(t.host.querySelectorAll('[data-node]')).toHaveLength(200);
    expect(t.host.querySelector('[role=group]')!.getAttribute('aria-label')).toBe('Graph');
    expect(t.host.querySelector('svg')!.getAttribute('viewBox')).not.toBeNull();
    expect(await axeViolations(t.host)).toBe('');
  });

  it('a click on a node selects it; again, unselects it', async () => {
    const t = await mount();
    t.node(7).dispatchEvent(pointer('pointerdown', { x: 100, y: 100 }));
    t.node(7).dispatchEvent(pointer('pointerup', { x: 101, y: 100 }));
    t.node(7).dispatchEvent(new MouseEvent('click', { bubbles: true }));
    flush();
    expect(t.node(7).hasAttribute('data-selected')).toBe(true);
    t.node(7).dispatchEvent(new MouseEvent('click', { bubbles: true }));
    flush();
    expect(t.node(7).hasAttribute('data-selected')).toBe(false);
  });

  it('the grab node drags itself in the drawing’s units; the view stays', async () => {
    const t = await mount();
    const before = { ...t.model.transform.value };
    const grab = t.node(0);
    const cx = Number(grab.getAttribute('cx'));
    grab.dispatchEvent(pointer('pointerdown', { x: 100, y: 100 }));
    grab.dispatchEvent(pointer('pointermove', { x: 100 + 10 * before.k, y: 100 }));
    grab.dispatchEvent(pointer('pointerup', { x: 100 + 10 * before.k, y: 100 }));
    flush();
    expect(Number(grab.getAttribute('cx'))).toBeCloseTo(cx + 10, 9);
    expect({ ...t.model.transform.value }).toEqual(before);
  });
});
