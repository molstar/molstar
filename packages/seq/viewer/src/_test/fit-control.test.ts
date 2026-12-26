// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The fit control over the canvas (_spec/composition.md "Composition", The fit control): there only while the view is
// zoomed, one a scroll group, at the rail's end; its press shows the whole and gives the focus back; a frame that
// moves nothing writes nothing. And a navigator's own, when a host asks for it.

import { createSeqSpec, stripNavigator } from '@molstar/seq-core/lang';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { RecordingContext } from '../canvas/_test/recording.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { loadFitControl } from '../mount-fit-control.js';
import { mountNavigator } from '../mount-navigator.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { installFrames, type Frames } from './frames.js';

const A = '/views/v/a';
const Name = 'Show the whole sequence (0)';

let frames: Frames;
let viewer: SeqViewer | undefined;

beforeEach(() => {
  frames = installFrames();
  vi.spyOn(HTMLElement.prototype, 'clientWidth', 'get').mockReturnValue(600);
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation(function (this: HTMLCanvasElement) {
    return ((this as any).__ctx ??= new RecordingContext());
  });
});

afterEach(() => {
  viewer?.retire();
  viewer = undefined;
  frames.restore();
  document.body.replaceChildren();
});

function spec() {
  const b = createSeqSpec();
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSV'.repeat(30) });
  b.views.view('v', (v) => {
    const a = v.section('a', { of: p });
    a.track('ruler').layer('ruler', { type: 'ruler' });
    a.track('letters').layer('letters', { type: 'letters' });
    // the same axis: one scroll group with the first
    v.section('b', { of: p }).track('letters').layer('letters', { type: 'letters' });
    v.navigator('strip', stripNavigator(a));
  });
  return b.build();
}

async function make() {
  const target = document.createElement('div');
  document.body.append(target);
  const { fitControl } = DefaultSeqViewerSpec().ui!;
  const v = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: { canvas: true, fitControl } }, target);
  viewer = v;
  await v.load(spec());
  await v.settle();
  frames.flush();
  return { v, target };
}

const shown = (root: HTMLElement) =>
  [...root.querySelectorAll<HTMLElement>('.seq-fit-control')].filter((e) => !e.hidden);

describe('the fit control', () => {
  it('one a scroll group while zoomed, at the rail’s end; its press shows the whole', async () => {
    const { v, target } = await make();
    expect(shown(target)).toEqual([]);
    v.view.setRange(A, 100, 130);
    v.draw();
    await loadFitControl();
    const [el, ...rest] = shown(target);
    expect(rest).toEqual([]);
    const button = el.querySelector('button')!;
    expect(button.getAttribute('aria-label') ?? button.title).toBe(Name);
    expect(button.textContent).toBe('');
    const rail = v.frame!.layout.sections[0].rail!;
    expect(Number.parseFloat(el.style.left)).toBeCloseTo(rail.x + rail.width + rail.inset);
    // over the ruler, clear of the rail's own row (the window's grip)
    expect(Number.parseFloat(el.style.top)).toBeLessThan(rail.y);
    // a frame that moves nothing writes nothing
    const writes = vi.spyOn(Object, 'assign');
    v.draw();
    expect(writes.mock.calls.some(([t]) => t === el.style)).toBe(false);
    writes.mockRestore();
    button.focus();
    button.click();
    v.draw();
    expect(v.view.isFitted(A)).toBe(true);
    expect(shown(target)).toEqual([]);
    expect(document.activeElement).toBe(target.querySelector('[role="application"]'));
    // Back is where it was
    v.view.back();
    expect(v.view.get(A)).toMatchObject({ start: 100, end: 130 });
    v.retire();
    viewer = undefined;
    expect(target.querySelector('.seq-fit-control')).toBeNull();
  });

  it('a host’s navigator takes one of its own when asked, beside its slider', async () => {
    const { v } = await make();
    const el = document.createElement('div');
    document.body.append(el);
    const off = mountNavigator(el, v, 'strip', { fitControl: true });
    expect(shown(el)).toEqual([]);
    v.view.setRange(A, 100, 130);
    v.draw();
    await loadFitControl();
    const button = shown(el)[0].querySelector('button')!;
    expect(button.closest('[role="slider"]')).toBeNull();
    button.click();
    v.draw();
    expect(v.view.isFitted(A)).toBe(true);
    expect(shown(el)).toEqual([]);
    off();
    expect(el.childNodes.length).toBe(0);
  });
});
