// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A view shown at another size than it is laid out (a CSS transform around it): what is pointed at is found in the
// view's own px, and what is placed by the window from them lands over it (_spec/behaviors.md "Input").

import { createSeqSpec, stripNavigator } from '@molstar/seq-core/lang';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { RecordingContext } from '../canvas/_test/recording.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { headerGestures } from '../header-gestures.js';
import { contextMenuPort } from '../header-menu-dom.js';
import type { HeaderMenu } from '../header-entries.js';
import { type HoverCardPlace, placeCard } from '../hover-card.js';
import { cardDomPort } from '../hover-card-dom.js';
import { mountNavigator } from '../mount-navigator.js';
import { ReadoutLinePx } from '../navigator.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { installFrames, type Frames } from './frames.js';

/** Half size: the window's px are half the view's. */
const Scale = 0.5;
const Left = 40;
const Top = 30;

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
  vi.restoreAllMocks();
  document.body.replaceChildren();
});

/** `el`, laid out `width` × `height`, drawn at `Scale` with its corner at (`Left`, `Top`) of the window. */
function scaled(el: HTMLElement, width = 600, height = 200) {
  Object.defineProperty(el, 'offsetWidth', { configurable: true, value: width });
  Object.defineProperty(el, 'offsetHeight', { configurable: true, value: height });
  vi.spyOn(el, 'getBoundingClientRect').mockReturnValue(new DOMRect(Left, Top, width * Scale, height * Scale));
}

/** An event at the view's own (`x`, `y`). */
const at = (type: string, x: number, y: number, init: MouseEventInit = {}) =>
  new MouseEvent(type, {
    clientX: Left + x * Scale,
    clientY: Top + y * Scale,
    bubbles: true,
    cancelable: true,
    ...init,
  });

function spec() {
  const b = createSeqSpec();
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSV'.repeat(30) });
  b.views.view('v', (v) => {
    const s = v.section('protein', { of: p });
    s.track('letters').layer('letters', { type: 'letters' });
    v.navigator('strip', stripNavigator(s));
  });
  return b.build();
}

async function loaded(ui: ReturnType<typeof DefaultSeqViewerSpec>['ui'], target?: HTMLElement) {
  viewer = createSeqViewer({ ...DefaultSeqViewerSpec(), ui }, target);
  await viewer.load(spec());
  if (!target) viewer.resize(600);
  await viewer.settle();
  frames.flush();
  return viewer;
}

describe('a view shown at half size', () => {
  it('the canvas picks what is under the pointer', async () => {
    const target = document.body.appendChild(document.createElement('div'));
    const v = await loaded({ canvas: true }, target);
    const canvas = target.querySelector<HTMLElement>('[role="application"]')!;
    scaled(canvas);
    const move = vi.spyOn(v.input, 'move');
    canvas.dispatchEvent(at('pointermove', 300, 18));
    expect(move.mock.calls[0].slice(0, 2)).toEqual([300, 18]);
    expect(v.hover.active).toBe(true);
  });

  it('the navigator', async () => {
    const v = await loaded(undefined);
    v.view.setRange('/views/v/protein', 0, 30);
    v.draw();
    const el = document.body.appendChild(document.createElement('div'));
    mountNavigator(el, v, 'strip');
    frames.flush();
    const part = el.querySelector<HTMLElement>('[data-navigator="strip"]')!;
    scaled(part);
    const click = (type: string, detail = 0) => part.dispatchEvent(at(type, 450, ReadoutLinePx + 10, { detail }));
    click('pointerdown');
    click('pointerup');
    click('click', 1);
    const range = v.view.get('/views/v/protein')!;
    expect((range.start + range.end) / 2).toBeCloseTo((450 / 600) * 300, 0);
  });

  it('a header’s secondary click and long press', () => {
    const el = document.body.appendChild(document.createElement('div'));
    scaled(el);
    const context = vi.fn(() => true);
    const off = headerGestures(el, 0, context, () => {});
    el.dispatchEvent(at('contextmenu', 100, 60));
    expect(context.mock.calls[0].slice(0, 2)).toEqual([100, 60]);
    off();
  });

  it('the header’s menu opens over its place', () => {
    const el = document.body.appendChild(document.createElement('div'));
    scaled(el);
    const port = contextMenuPort()(el);
    const menu = { target: {}, title: 'p', groups: [[{ name: 'a', kind: 'action', label: 'A', enabled: true }]] };
    port.show(menu as unknown as HeaderMenu, { x: 100, y: 60 }, {
      preview() {},
      closeMenu() {},
      submenuRestMs: 0,
    } as never);
    const box = el.querySelector<HTMLElement>('[role="menu"]')!;
    const [, x, y] = /translate\(([-\d.]+)px, ([-\d.]+)px\)/.exec(box.style.transform || box.style.translate)!;
    expect([+x, +y]).toEqual([Left + 100 * Scale, Top + 60 * Scale]);
    port.hide();
  });

  it('the hover card stands by its anchor', () => {
    const Size = { width: 120, height: 60 };
    vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockReturnValue(Size.width);
    vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockReturnValue(Size.height);
    const el = document.body.appendChild(document.createElement('div'));
    scaled(el, 600, 400);
    const port = cardDomPort()(el);
    const place: HoverCardPlace = {
      anchor: { x: 100, y: 200, width: 8, height: 12 },
      pointer: { x: 104, y: 206 },
      view: { x: 0, y: 0, width: 600, height: 400 },
      side: 'above',
      x: 0,
      y: 0,
    };
    port.show({ title: 'p 12', rows: [], text: '' }, place);
    const box = el.querySelector<HTMLElement>('.seq-hover-card')!;
    const [, x, y] = /translate\(([-\d.]+)px, ([-\d.]+)px\)/.exec(box.style.transform)!;
    // the card is not scaled with the canvas: in the canvas's px it is twice its size
    const p = placeCard(place.anchor, place.pointer, place.view, { width: 240, height: 120 });
    expect([+x, +y]).toEqual([Left + p.x * Scale, Top + p.y * Scale]);
    port.dispose?.();
  });
});
