/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Whose the wheel and a swipe are over a scene in a page (viewer › Hosts › A scene in a page, Scrolling and keys). The canvas is not changed: what is the page's never reaches it.

import { Binding } from '@molstar/core/util/binding';
import { ButtonsType, ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { DefaultTrackballBindings } from '@molstar/graphics/canvas3d/controls/trackball';
import type { StructPluginSpec } from '@molstar/struct-plugin';

const Wheel = ButtonsType.Flag.Auxilary;

/**
 * A flavor's config with what a page's scene adds: the wheel with ⌘ or Ctrl zooms too, moves are cuts where
 * asked, and the sequence's code waits for a place to show it. */
export function pageConfig(config: StructPluginSpec['config']): StructPluginSpec['config'] {
  const own = (config ?? {}) as Record<string, any>;
  const zoom = DefaultTrackballBindings.scrollZoom;
  const held = [ModifiersKeys.create({ control: true }), ModifiersKeys.create({ meta: true })];
  const scrollZoom = Binding(
    [...zoom.triggers, ...held.map((m) => Binding.Trigger(Wheel, m))],
    zoom.action,
    zoom.description,
  );
  const isReduced =
    typeof matchMedia === 'function' && matchMedia('(prefers-reduced-motion: reduce)')?.matches === true;
  const overrides = own.settings?.overrides ?? {};
  return {
    ...own,
    sequence: { onDemand: true, ...own.sequence },
    camera: { ...own.camera, bindings: { ...DefaultTrackballBindings, scrollZoom, ...own.camera?.bindings } },
    ...(isReduced
      ? {
          settings: {
            ...own.settings,
            overrides: { ...overrides, device: { reducedMotion: true, ...overrides.device } },
          },
        }
      : {}),
  } as StructPluginSpec['config'];
}

/** Calls `then` once, as the reader takes hold of the picture: a press in it, a key, the wheel where that zooms. */
export function firstTouch(element: HTMLElement, then: () => void): () => void {
  const stop = new AbortController();
  const touch = (e: Event) => {
    if (e instanceof WheelEvent && !(e.ctrlKey || e.metaKey)) return;
    if (e instanceof KeyboardEvent && /^(?:Tab|Shift|Control|Alt|Meta|Escape)$/.test(e.key)) return;
    stop.abort();
    then();
  };
  for (const type of ['pointerdown', 'keydown', 'wheel'])
    element.addEventListener(type, touch, { capture: true, passive: true, signal: stop.signal });
  return () => stop.abort();
}

/** Wheel events closer than this are one movement, a trackpad's glide too (ms). */
const GlidePause = 150;

const isCanvas = (e: Event) => e.target instanceof HTMLCanvasElement;

/**
 * Over the picture the wheel and one finger scroll the page, until the person presses in it; then they are the
 * picture's, until the pointer leaves it or presses elsewhere. Two fingers, a trackpad's pinch and the wheel with ⌘ or
 * Ctrl are always the picture's. `press` is told of each change. Returns its end.
 */
export function pageScrolls(element: HTMLElement, press: (isIn: boolean) => void): () => void {
  let isIn = false;
  /** Two fingers were down: the rest of this touch is the picture's. */
  let isPinch = false;
  const set = (to: boolean) => {
    if (isIn !== to) press((isIn = to));
  };
  /** The wheel's last event, and whose its run is: a glide begun on the page is not taken by a press in between. */
  let lastWheel = Number.NEGATIVE_INFINITY;
  let isPages = true;
  const wheel = (e: WheelEvent) => {
    if (e.ctrlKey || e.metaKey) return;
    if (!isIn || e.timeStamp - lastWheel > GlidePause) isPages = !isIn;
    lastWheel = e.timeStamp;
    if (isPages && isCanvas(e)) e.stopPropagation();
  };
  const touch = (e: TouchEvent) => {
    if (e.touches.length > 1) isPinch = true;
    if (!isIn && !isPinch && isCanvas(e)) e.stopPropagation();
    if (!e.touches.length) isPinch = false;
  };
  // a mouse's press, or what the browser makes of a tap (never of a swipe)
  const down = (e: Event) => isCanvas(e) && set(true);
  // (a button held is a drag: it ends where it is let go)
  const leave = (e: PointerEvent) => e.pointerType === 'mouse' && !e.buttons && set(false);
  const elsewhere = (e: Event) => !e.composedPath().includes(element) && set(false);
  const letGo = (e: PointerEvent) => e.pointerType === 'mouse' && elsewhere(e);
  const { ownerDocument: page } = element;
  const first = { capture: true, passive: true } as const;
  const touches = ['touchstart', 'touchmove', 'touchend', 'touchcancel'] as const;
  element.addEventListener('wheel', wheel, first);
  for (const t of touches) element.addEventListener(t, touch, first);
  element.addEventListener('mousedown', down, first);
  element.addEventListener('pointerleave', leave);
  page.addEventListener('pointerdown', elsewhere, first);
  page.addEventListener('pointerup', letGo, first);
  return () => {
    element.removeEventListener('wheel', wheel, first);
    for (const t of touches) element.removeEventListener(t, touch, first);
    element.removeEventListener('mousedown', down, first);
    element.removeEventListener('pointerleave', leave);
    page.removeEventListener('pointerdown', elsewhere, first);
    page.removeEventListener('pointerup', letGo, first);
  };
}
