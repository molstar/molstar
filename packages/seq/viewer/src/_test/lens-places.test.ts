// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ready places (_spec/composition.md "Hover card", A lens): one surface with the hover card; pinned, a popover of its
// own that takes the pointer; in an element of the page; the marks on the first; nothing left at the end.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { HoverCardProvider } from '../behaviors/hover-card.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import type { HoverCard, HoverCardPlace } from '../hover-card.js';
import { cardDomPort } from '../hover-card-dom.js';
import { createLenses, type LensOptions, type Lenses } from '../lens.js';
import { lensIn, lensPopover, loadLensDom } from '../lens-places.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import type { SeqViewerSpec } from '../viewer-spec.js';
import { stubCanvasContext } from './canvas-stub.js';
import { Protein, proteinOnGene, ProteinSection } from './fixture.js';
import { type Frames, installFrames } from './frames.js';

let host: HTMLElement;
let viewer: SeqViewer;
let lenses: Lenses;
let frames: Frames;

beforeEach(() => {
  stubCanvasContext();
  frames = installFrames();
  // jsdom lays nothing out: a window for a popover to be kept in
  vi.spyOn(document.documentElement, 'clientWidth', 'get').mockReturnValue(1000);
  vi.spyOn(document.documentElement, 'clientHeight', 'get').mockReturnValue(700);
});
afterEach(() => {
  lenses?.dispose();
  viewer?.retire();
  host?.remove();
  frames.restore();
  vi.restoreAllMocks();
});

/** The card's port at once, not its lazy chunk's. */
const card = (spec: SeqViewerSpec, port: (c: HTMLElement | undefined) => any): SeqViewerSpec => ({
  ...spec,
  behaviors: spec.behaviors.map((b) => (b.provider === HoverCardProvider ? { ...b, params: { port } } : b)),
});

async function make(options: LensOptions, spec: SeqViewerSpec = card(base(), (c) => cardDomPort()(c!))) {
  await loadLensDom();
  host = document.createElement('div');
  host.className = 'msui-root';
  document.body.append(host);
  viewer = createSeqViewer(spec, host);
  await viewer.load(proteinOnGene());
  viewer.resize(600);
  await viewer.settle();
  lenses = createLenses(viewer, options);
}
const base = (): SeqViewerSpec => ({ ...DefaultSeqViewerSpec(), ui: { canvas: true } });
const show = (position = 1) => {
  lenses.follower.value.show({ section: ProteinSection, system: Protein, position });
  frames.flush();
};
const surface = () => document.querySelector<HTMLElement>('.seq-hover-card')!;
const pins = () => [...document.querySelectorAll<HTMLElement>('.seq-lens-pin')];

describe('at the pointer', () => {
  it('is the first part of the card’s surface, the card’s rows its second', async () => {
    await make({ place: lensPopover(), values: {} });
    show();
    expect(surface().querySelector('.seq-lens canvas')).toBeTruthy();
    expect(surface().querySelector<HTMLElement>('.seq-lens')!.inert).toBe(true);
    const port = viewer.behaviors.get('hoverCard') as { lens(l: undefined): boolean };
    expect(surface().style.display).toBe('flex');
    lenses.follower.value.show(undefined);
    frames.flush();
    expect(surface().style.display).toBe('none');
    expect(surface().querySelector('.seq-lens')).toBeNull();
    expect(port.lens(undefined)).toBe(true);
  });

  it('keeps its place in the surface as rows come and go', async () => {
    await make({ place: lensPopover() });
    const port = cardDomPort()(host);
    const element = document.createElement('div');
    const at = { x: 0, y: 0, side: 'above', room: 400 } as const;
    port.lens!({ element, place: () => at });
    const el = element.closest<HTMLElement>('.seq-hover-card')!;
    const rows: HoverCard = { title: 'E 2', rows: [{ label: 'a', value: 'b' }], text: 'E 2' };
    const place: HoverCardPlace = {
      anchor: { x: 0, y: 0, width: 1, height: 1 },
      pointer: { x: 0, y: 0 },
      view: { x: 0, y: 0, width: 1, height: 1 },
      side: 'above',
      x: 0,
      y: 0,
    };
    port.show(rows, place, { lines: 3 });
    expect(el.textContent).toContain('E 2');
    port.hide();
    expect(el.style.display).toBe('flex');
    expect(el.querySelector<HTMLElement>('.msui-form')!.style.display).toBe('none');
    port.lens!(undefined);
    expect(el.style.display).toBe('none');
    port.dispose!();
  });

  it('says once that a host’s port draws no lens', async () => {
    await make(
      { place: lensPopover() },
      card(base(), () => ({ show() {}, hide() {} })),
    );
    show();
    show(2);
    expect(viewer.behaviorIssues.value.filter((i) => i.code === 'seq.viewer.lens.port')).toHaveLength(1);
    expect(document.querySelector('.seq-lens')).toBeNull();
  });

  it('has a surface of its own in a viewer with no card', async () => {
    const spec = base();
    await make(
      { place: lensPopover() },
      { ...spec, behaviors: spec.behaviors.filter((b) => b.provider !== HoverCardProvider) },
    );
    show();
    expect(surface().querySelector('.seq-lens canvas')).toBeTruthy();
  });
});

describe('pinned', () => {
  it('takes the pointer in a popover of its own, its canvas the same; the next one follows', async () => {
    await make({ place: lensPopover() });
    show();
    const canvas = surface().querySelector('.seq-lens canvas');
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'p', bubbles: true }));
    expect(pins()).toHaveLength(1);
    expect(pins()[0].querySelector('canvas')).toBe(canvas);
    expect(pins()[0].querySelector<HTMLElement>('.seq-lens')!.inert).toBe(false);
    expect(pins()[0].getAttribute('aria-label')).toBe('Pinned lens 1');
    show(2);
    expect(surface().querySelector('.seq-lens canvas')).not.toBe(canvas);
    // its number on the view and its popover light each other
    const mark = host.querySelector<HTMLElement>('.seq-lens-number')!;
    mark.dispatchEvent(new Event('pointerenter'));
    expect(pins()[0].hasAttribute('data-lit')).toBe(true);
    pins()[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(pins()).toHaveLength(0);
    expect(host.querySelector('.seq-lens-number')).toBeNull();
  });

  it('is pinned by a button where a finger left it; a press elsewhere ends it', async () => {
    await make({ place: lensPopover() });
    const { hold } = viewer.input;
    const finger = () => {
      show();
      hold.held = true;
      hold.lift();
    };
    const lens = () => surface().querySelector<HTMLElement>('.seq-lens')!;
    show();
    expect(lens().inert).toBe(true);
    finger();
    expect([lens().inert, surface().getAttribute('aria-hidden')]).toEqual([false, 'false']);
    lens().querySelector('button')!.click();
    expect([pins().length, lenses.left.value]).toEqual([1, false]);
    expect(surface().getAttribute('aria-hidden')).toBe('true');
    finger();
    document.body.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    expect([lenses.follower.value.shown.value, lenses.left.value]).toEqual([undefined, false]);
  });

  it('says where it is in the application’s words, else its range and what it is of; a pin too', async () => {
    let words: string | undefined = 'B 142–172';
    await make({ place: lensPopover(), where: () => words });
    const line = (el: Element) =>
      [...el.querySelectorAll('.seq-lens-line > strong, .seq-lens-what')].map((e) => e.textContent);
    show();
    expect(line(surface()).slice(-2)).toEqual(['B 142–172', '']);
    lenses.pin();
    expect(line(pins()[0])).toEqual(['1', 'B 142–172', '']);
    words = undefined;
    show(2);
    const { follower } = lenses;
    expect(line(surface()).slice(-2)).toEqual([follower.value.rangeText(), follower.value.shown.value!.label]);
  });

  it('is its line alone while a lens at the pointer could not stand beside it', async () => {
    await make({ place: lensPopover() });
    vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockReturnValue(420);
    const folded = () => !!pins()[0].querySelector('.seq-lens[data-folded]');
    show();
    lenses.pin();
    show(2);
    // 1000 px: both side by side
    expect(folded()).toBe(false);
    lenses.follower.value.show(undefined);
    frames.flush();
    vi.spyOn(document.documentElement, 'clientWidth', 'get').mockReturnValue(430);
    show(3);
    expect(folded()).toBe(true);
    lenses.follower.value.show(undefined);
    frames.flush();
    expect(folded()).toBe(false);
  });

  it('goes where it is dragged by its line, never by a button on it', async () => {
    await make({ place: lensPopover() });
    show();
    lenses.pin();
    const [pin] = pins();
    const at = () => pin.style.transform;
    const was = at();
    const line = pin.querySelector('.seq-lens-line')!;
    const press = (el: Element, type: string, x: number, y: number) =>
      el.dispatchEvent(new MouseEvent(type, { bubbles: true, button: 0, clientX: x, clientY: y }));
    press(line.querySelector('button')!, 'pointerdown', 0, 0);
    press(line, 'pointermove', 300, 300);
    expect(at()).toBe(was);
    press(line, 'pointerdown', 0, 0);
    press(line, 'pointermove', 300, 300);
    press(line, 'pointerup', 300, 300);
    expect(at()).not.toBe(was);
  });
});

it('is in an element of the page from the start; its pins in another one', async () => {
  const el = document.createElement('div');
  const kept = document.createElement('div');
  await make({ place: lensIn(el, { pinsIn: kept }) });
  expect(el.querySelector('canvas')).toBeTruthy();
  const lens = lenses.follower.value;
  lens.viewer.resize(300);
  expect(lens.shown.value).toBeDefined();
  lenses.pin();
  expect(kept.querySelectorAll('.seq-lens')).toHaveLength(1);
  expect(el.querySelectorAll('.seq-lens')).toHaveLength(1);
  lenses.dispose();
  expect([el.childElementCount, kept.childElementCount]).toEqual([0, 0]);
  expect(host.querySelector('.seq-lens-marks')).toBeNull();
});
