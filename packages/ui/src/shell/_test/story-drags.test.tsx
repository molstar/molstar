/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Drags in the Placements stories as a person makes them (shell §3.10, §2.1 A view's handle): stepped pointer paths in
// the browser's event order onto the content's compass, the stories drawn as Storybook draws them. jsdom lays nothing
// out: the shell, its main area and the content's pane are a 1000 × 600 box at the origin, the left column its
// `sizes.left`; the main area's size is told by its resize.

import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, flushFrame } from '../../dom/index.js';
import { dockLoader } from '../dock-load.js';
import * as Stories from '../_stories/placements.stories.js';
import { microtasks, stubResizeObserver } from './fixture.js';

beforeAll(() => dockLoader.load());

let left = 0;
let sizes: ReturnType<typeof stubResizeObserver>;
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
  sizes = stubResizeObserver();
  const box = (x: number, width: number) =>
    ({ left: x, top: 0, width, height: 600, right: x + width, bottom: 600, x, y: 0, toJSON() {} }) as DOMRect;
  vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(function (this: Element) {
    if (this.matches('[data-msui-shell-main], [data-pane="content"], [data-msui-shell]')) return box(0, 1000);
    if (this.matches('[data-group="left"]')) return box(0, left);
    return box(0, 0);
  });
});
afterEach(() => {
  document.body.innerHTML = '';
});

/** A story drawn, its main area 1000 × 600 (the left column `width` wide). */
async function draw(s: unknown, width: number): Promise<HTMLElement> {
  left = width;
  const el = (s as { render: () => HTMLElement }).render();
  document.body.append(el);
  await microtasks();
  sizes.resize(el.querySelector('[data-msui-shell-main]')!, { width: 1000, height: 600 });
  await microtasks();
  return el;
}

type Point = readonly [number, number];

function pointer(type: string, [x, y]: Point): PointerEvent {
  return new PointerEvent(type, {
    bubbles: true,
    cancelable: true,
    composed: true,
    clientX: x,
    clientY: y,
    button: 0,
    buttons: type === 'pointerup' ? 0 : 1,
    pointerType: 'mouse',
    pointerId: 1,
  });
}

const overlay = () => document.querySelector<HTMLElement>('[data-msui-dock]');
const zone = () => overlay()?.getAttribute('data-zone');
const pill = () => overlay()?.querySelector('[class*="pill"]')?.textContent;
/** The compass's guides shown, by pictogram. */
const guides = () =>
  new Map(
    [...(overlay()?.querySelectorAll<HTMLElement>('[data-pictogram]') ?? [])]
      .filter((g) => !g.hidden)
      .map((g) => [g.getAttribute('data-pictogram')!, g]),
  );
/** A guide's centre (its box 40 px from its left top). */
const centre = (g: HTMLElement): Point => [Number.parseFloat(g.style.left) + 20, Number.parseFloat(g.style.top) + 20];

/** `steps` moves from `from` to `to`, each a frame. */
function moveTo(el: HTMLElement, from: Point, to: Point, steps = 4): void {
  for (let i = 1; i <= steps; i++) {
    const at: Point = [from[0] + ((to[0] - from[0]) * i) / steps, from[1] + ((to[1] - from[1]) * i) / steps];
    el.dispatchEvent(pointer('pointermove', at));
    flushFrame();
  }
}

/** Press at `from`, past the slop, then eight moves to `to`. */
function press(el: HTMLElement, from: Point, to: Point): void {
  const past: Point = [from[0] + 6, from[1] + 2];
  el.dispatchEvent(pointer('pointerdown', from));
  el.dispatchEvent(pointer('pointermove', past));
  moveTo(el, past, to, 8);
}

function release(el: HTMLElement, at: Point): void {
  el.dispatchEvent(pointer('pointerup', at));
  el.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
  flush();
}

/** A view's frame where it is drawn, and whether nothing hides it. */
function frame(root: HTMLElement, ref: string) {
  const f = root.querySelector<HTMLElement>(`[data-msui-view="${ref}"]`);
  return { f, shown: !!f && !f.closest('[hidden]') };
}

// Shell/Placements KeptReplace: Table in the content's place keeping its chrome, Files at the left (180 px).
describe('KeptReplace: a pane dragged by its header to the content’s centre', () => {
  it('Files by its header: the compass says Window there, and the release floats it, drawn', async () => {
    const el = await draw(Stories.KeptReplace, 180);
    const header = el.querySelector<HTMLElement>('[data-group="left"] header')!;
    const c: Point = [590, 300];
    press(header, [90, 16], c);
    expect(overlay()!.hidden).toBe(false);
    expect(zone()).toBe('float');
    expect(pill()).toBe('Window');
    release(header, c);
    expect(overlay()!.hidden).toBe(true);
    const files = frame(el, 'files');
    expect(files.shown).toBe(true);
    expect(files.f!.closest('[data-window]')).not.toBeNull();
    // Table stays in place, drawn
    expect(frame(el, 'table').f!.closest('[data-in-place-view]')).not.toBeNull();
  });

  it('Files released over its own group (a refused target): nothing moves', async () => {
    const el = await draw(Stories.KeptReplace, 180);
    const header = el.querySelector<HTMLElement>('[data-group="left"] header')!;
    press(header, [90, 16], [120, 300]);
    expect(zone()).toBe('refused');
    release(header, [120, 300]);
    const files = frame(el, 'files');
    expect(files.shown).toBe(true);
    expect(files.f!.closest('[data-group="left"]')).not.toBeNull();
  });

  it('Table by its header (in place: not a drag source): no target shows, the release leaves it in place', async () => {
    const el = await draw(Stories.KeptReplace, 180);
    const header = el.querySelector<HTMLElement>('[data-in-place-view] header')!;
    const c: Point = [590, 300];
    press(header, [500, 60], c);
    expect(overlay()?.hidden ?? true).toBe(true);
    release(header, c);
    const table = frame(el, 'table');
    expect(table.shown).toBe(true);
    expect(table.f!.closest('[data-in-place-view]')).not.toBeNull();
  });
});

// Shell/Placements DragByHandle: Outline's grip in its body, the Crop and Legend chips on the line (220 px at the left).
describe('DragByHandle: a handle dragged onto the content’s compass', () => {
  const handle = (el: HTMLElement, ref: string) =>
    ref === 'outline'
      ? el.querySelector<HTMLElement>('[data-msui-view-handle="outline"]')!
      : el.querySelector<HTMLElement>(`[data-msui-stage-toolbar] [data-msui-view-handle="${ref}"]`)!;
  const starts: Record<string, Point> = { outline: [60, 120], crop: [600, 30], legend: [640, 30] };

  for (const ref of ['outline', 'crop', 'legend']) {
    it(`${ref}: the compass shows its targets; released on In place, the view takes the content’s place`, async () => {
      const el = await draw(Stories.DragByHandle, 220);
      const h = handle(el, ref);
      expect(h).toBeTruthy();
      press(h, starts[ref], [610, 300]);
      expect(overlay()!.hidden).toBe(false);
      const g = guides();
      expect(g.has('replace')).toBe(true);
      expect(g.has('over')).toBe(true);
      expect(g.get('over')!.hasAttribute('data-refused')).toBe(ref === 'legend');
      const on = centre(g.get('replace')!);
      moveTo(h, [610, 300], on);
      expect(zone()).toBe('replace');
      expect(pill()).toBe('Replace the content');
      release(h, on);
      expect(overlay()!.hidden).toBe(true);
      const f = frame(el, ref);
      expect(f.shown).toBe(true);
      expect(f.f!.closest('[data-pane]')).not.toBeNull();
    });
  }

  it('Crop released on Over lies over the content; Legend’s Over refused moves nothing', async () => {
    const el = await draw(Stories.DragByHandle, 220);
    for (const ref of ['crop', 'legend']) {
      const h = handle(el, ref);
      press(h, starts[ref], [610, 300]);
      const on = centre(guides().get('over')!);
      moveTo(h, [610, 300], on);
      expect(zone()).toBe(ref === 'crop' ? 'over' : 'refused');
      release(h, on);
    }
    expect(frame(el, 'crop').f!.closest('[data-over-view]')).not.toBeNull();
    expect(frame(el, 'crop').shown).toBe(true);
    expect(frame(el, 'legend').f).toBeNull();
  });
});
